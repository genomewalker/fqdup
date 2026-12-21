#pragma once
#include <isa-l/igzip_lib.h>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>

namespace fqinput {
struct Fd {
    int fd;
    explicit Fd(int handle) : fd(handle) {
        if (fd < 0) throw std::runtime_error(std::strerror(errno));
    }
    Fd(const Fd&) = delete;
    ~Fd() { if (fd >= 0) ::close(fd); }
    void finish() {
        int f = fd;
        fd = -1;
        if (::close(f)) throw std::runtime_error("cannot close decompressed file");
    }
};
constexpr unsigned block = 256 * 1024;
void write_full(int fd, const unsigned char *p, size_t n) {
    while (n) {
        auto z = ::write(fd, p, n);
        if (z < 0 && errno == EINTR) continue;
        if (z <= 0) throw std::runtime_error("cannot write temporary file, check free space");
        p += z;
        n -= z;
    }
}

// Deliver one sequential stream of verified-format gzip members. A block
// may be consumed speculatively, but publication waits for both verified ends.
class Reader {
    Fd input;
    std::unique_ptr<inflate_state> state{new inflate_state{}};
    std::unique_ptr<unsigned char[]> in{new unsigned char[block]};
    bool finished=false, eof=false;
    void member(unsigned char* p, unsigned n) {
        isal_inflate_init(state.get());
        state->crc_flag=ISAL_GZIP;
        state->next_in=p;
        state->avail_in=n;
    }
public:
    explicit Reader(const char* path) : input(::open(path,O_RDONLY|O_CLOEXEC)) {
        member(in.get(),0);
    }
    unsigned get(char* dest, unsigned length) {
        unsigned n=0;
        while (n<length) {
            if (!state->avail_in && !eof) {
                ssize_t r;
                do { r=::read(input.fd,in.get(),block); } while (r<0 && errno==EINTR);
                if (r<0) throw std::runtime_error("read failed");
                eof=(r==0);
                state->next_in=in.get();
                state->avail_in=static_cast<unsigned>(r);
            }
            if (finished) {
                if (eof && !state->avail_in) break;
                member(state->next_in,state->avail_in);
                finished=false;
            }
            state->next_out=reinterpret_cast<unsigned char*>(dest+n);
            state->avail_out=length-n;
            const auto before=state->avail_in;
            const int code=isal_inflate(state.get());
            if (code!=ISAL_DECOMP_OK)
                throw std::runtime_error("invalid gzip member or checksum (" + std::to_string(code) + ")");
            const auto end=length-state->avail_out;
            finished=(state->block_state==ISAL_BLOCK_FINISH);
            if (!finished && end==n && before==state->avail_in)
                throw std::runtime_error("truncated or invalid gzip member");
            n=end;
        }
        return n;
    }
};
[[noreturn]] void error(int side,const char* why) {
    std::fprintf(stderr,"fqdup - cannot decompress R%d. %s\n",side,why);
    std::fflush(stderr);
    std::_Exit(2);
}
// Producers spend their time in the gzip decoder. The workers write
// complete rows to the backing file after finding newline positions.
// Three bounded slots per mate. No spinning and no detached thread.
class Prefetch {
    static constexpr unsigned slots=3;
    struct Slot {
        std::unique_ptr<char[]> data{new char[block]};
        unsigned n=0;
    } ring[slots];
    Reader decoder;
    const unsigned side;
    std::mutex mutex;
    std::condition_variable ready,free_slot;
    unsigned available=0; // includes a slot currently being consumed
    bool stop=false;
    unsigned head=0,pos=0;
    std::thread producer;
    void produce() noexcept {
        try {
            for (unsigned next=0;;next=(next+1)%slots) {
                {
                    std::unique_lock<std::mutex> hold(mutex);
                    free_slot.wait(hold,[&]{return stop || available<slots;});
                    if (stop) return;
                }
                Slot& s=ring[next];
                s.n=decoder.get(s.data.get(),block);
                const bool final=(s.n==0);
                {
                    std::lock_guard<std::mutex> hold(mutex);
                    ++available;
                }
                ready.notify_one();
                if (final) return;
            }
        } catch (const std::exception& e) { error(side,e.what()); }
    }
public:
    Prefetch(const char* path,int mate) :
        decoder(path), side(mate), producer(&Prefetch::produce,this) {}
    ~Prefetch() {
        {
            std::lock_guard<std::mutex> hold(mutex);
            stop=true;
        }
        free_slot.notify_one();
        producer.join();
    }
    unsigned get(char* dest,unsigned max) {
        auto& s=ring[head];
        if (!pos) {
            {
                std::unique_lock<std::mutex> hold(mutex);
                ready.wait(hold,[&]{return available!=0;});
            }
            if (!s.n) return 0;
        }
        auto n=std::min(s.n-pos,max);
        std::memcpy(dest,s.data.get()+pos,n);
        pos+=n;
        if (pos==s.n) {
            pos=0;
            head=(head+1)%slots;
            {
                std::lock_guard<std::mutex> hold(mutex);
                --available;
            }
            free_slot.notify_one();
        }
        return n;
    }
};
// The adapter decision consumes at most 2,048 fastq records per mate.
// Keep the sample private. Its bytes are never published as complete input.
int prefix(int argc,char** argv) {
    if (argc!=5 || (std::strcmp(argv[2],"1") && std::strcmp(argv[2],"2"))) return 2;
    const int side=argv[2][0]-'0';
    try {
        Reader src(argv[3]);
        Fd out(::open(argv[4],O_CREAT|O_EXCL|O_WRONLY|O_CLOEXEC,0600));
        std::unique_ptr<char[]> data(new char[65536]);
        size_t lines=0,bytes=0;
        while (lines<4*2048) {
            auto n=src.get(data.get(),65536);
            if (!n) break;
            bytes+=n;
            if (bytes>(1u<<24)) throw std::runtime_error("input exceeds the FASTQ batch limit");
            for (unsigned i=0;i<n;++i) lines+=data[i]=='\n';
            write_full(out.fd,reinterpret_cast<unsigned char*>(data.get()),n);
        }
        out.finish();
        return 0;
    } catch (const std::exception& e) { error(side,e.what()); }
}
} // namespace fqinput
