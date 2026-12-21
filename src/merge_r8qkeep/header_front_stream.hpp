#pragma once
// Exact header-only adapter. Integration and measurement remain main-owned.
#include "header_front_codec.hpp"
#include <utility>
namespace fqdup::r8qkeep::header_front {
struct Cursor {
    std::size_t next=std::numeric_limits<std::size_t>::max(),offset=0;
    std::string header;
    const Encoded* owner=nullptr;
    std::uint64_t identity=0,generation=0;
    // Scratch contents/capacities are not logical cursor state. No borrowed views
    // escape read(); separate cursors own separate buffers.
    std::string scratch,tail;
    void reserve(std::size_t max_header) {
        header.reserve(max_header);scratch.reserve(max_header);tail.reserve(max_header);
    }
};
namespace detail {
inline void read(const Encoded& e,std::size_t index,Cursor& cursor,std::string& out,
                 bool cursor_mutant=false) {
    if(!e.interval)throw std::runtime_error("zero interval");
    if(index>=e.rows)throw std::out_of_range("row");
    if(&out==&cursor.scratch || &out==&cursor.tail)throw std::invalid_argument("private cursor scratch alias");
    if(HEADER_FRONT_MUTANT==15){static Cursor* shared=nullptr;if(shared&&shared!=&cursor)shared->header.clear();shared=&cursor;}
    auto next=cursor.next,at=cursor.offset;
    auto& previous=cursor.scratch;
    if((HEADER_FRONT_MUTANT!=3 && cursor.owner!=&e) ||
       (HEADER_FRONT_MUTANT!=4 && (cursor.identity!=e.identity || cursor.generation!=e.generation)) ||
       (HEADER_FRONT_MUTANT!=5 && (next>index || index-next>=e.interval))) {
        next=index/e.interval*e.interval;
        at=e.restarts.at(index/e.interval);previous.clear();
    }else previous.assign(cursor.header.data(),cursor.header.size());
    if(at>e.bytes.size())throw std::runtime_error("cursor offset");
    while(next<=index) {
        if(cursor_mutant)cursor.next=next+1; // retained old deliberate mutant
        if(HEADER_FRONT_MUTANT==8){std::string discarded(previous);if(discarded.size()!=previous.size())throw std::runtime_error("copy");}
        // Deliberate fault: mutate aliased logical state before real decode growth.
        if(HEADER_FRONT_MUTANT==18 && &out==&cursor.header)cursor.header.clear();
        row_inplace(e,next,at,previous,cursor.tail);++next;
        if(HEADER_FRONT_MUTANT==17)cursor.header.assign(previous.data(),previous.size());
    }
    if(HEADER_FRONT_MUTANT==6)cursor.next=next;
    // All allocations happen before changing logical header/output/metadata.
    if(&out!=&cursor.header&&out.capacity()<previous.size())out.reserve(previous.size());
    // Default-string swap is nonthrowing. Scratch now owns the OLD header;
    // distinct output must be copied from the new logical header.
    cursor.header.swap(previous);
    if(&out!=&cursor.header || HEADER_FRONT_MUTANT==7) {
        if(HEADER_FRONT_MUTANT==7 && &out==&cursor.header)out.clear();
        else if(HEADER_FRONT_MUTANT==30)out.assign(previous.data(),previous.size());
        else out.assign(cursor.header.data(),cursor.header.size());
    }
    cursor.next=next;cursor.offset=at;cursor.owner=&e;
    cursor.identity=e.identity;cursor.generation=e.generation;
}
}
class Stream {
    Encoded encoded_;
    std::string previous_;
public:
    explicit Stream(std::size_t interval=16) {
        if(!interval)throw std::runtime_error("zero interval");
        encoded_.interval=HEADER_FRONT_MUTANT==14&&interval==16?32:interval;
    }
    Stream(const Stream& s):encoded_(s.encoded_),previous_(s.previous_){}
    Stream(Stream&& s) noexcept:encoded_(std::move(s.encoded_)),previous_(std::move(s.previous_)){s.previous_.clear();}
    Stream& operator=(const Stream& s){if(this!=&s){Stream next(s);*this=std::move(next);}return *this;}
    Stream& operator=(Stream&& s) noexcept{if(this!=&s){encoded_=std::move(s.encoded_);previous_=std::move(s.previous_);s.previous_.clear();}return *this;}
    void reserve(std::size_t bytes,std::size_t restarts,std::size_t max_header) {
        encoded_.bytes.reserve(bytes);encoded_.restarts.reserve(restarts);previous_.reserve(max_header);
    }
    void append(std::string_view header){header_front::append(encoded_,header,previous_);}
    const Encoded& encoded()const{return encoded_;}
    std::size_t owned_bytes()const {
        return encoded_.bytes.capacity()+sizeof(std::size_t)*encoded_.restarts.capacity()+previous_.capacity();
    }
    void read(std::size_t index,Cursor& cursor,std::string& out)const{detail::read(encoded_,index,cursor,out);}
    // Destination is restart-aligned in PHYSICAL header rows (16 by default).
    // Bytes/restarts splice directly; donor is immutable. No decode/re-encode.
    void append_stream(const Stream& donor) {
        if(this==&donor){if(HEADER_FRONT_MUTANT==20)return;throw std::invalid_argument("header self join");}
        if(encoded_.interval!=donor.encoded_.interval){if(HEADER_FRONT_MUTANT==21)return;throw std::invalid_argument("header join interval");}
        if(!donor.encoded_.rows){if(HEADER_FRONT_MUTANT==22)++encoded_.rows;return;}
        if(HEADER_FRONT_MUTANT!=19&&encoded_.rows%encoded_.interval)throw std::invalid_argument("header join alignment");
        can_mutate(encoded_);
        auto identity=encoded_.identity;
        const auto bytes=encoded_.bytes.size(),restarts=encoded_.restarts.size();
        if(donor.encoded_.rows>std::numeric_limits<std::size_t>::max()-encoded_.rows ||
           donor.encoded_.bytes.size()>encoded_.bytes.max_size()-bytes ||
           donor.encoded_.restarts.size()>encoded_.restarts.max_size()-restarts)throw std::length_error("header join size");
        for(auto offset:donor.encoded_.restarts)if(offset>std::numeric_limits<std::size_t>::max()-bytes)throw std::length_error("header join offset");
        if(previous_.capacity()<donor.previous_.size())previous_.reserve(donor.previous_.size());
        try {
            encoded_.bytes.insert(encoded_.bytes.end(),donor.encoded_.bytes.begin(),donor.encoded_.bytes.end());
            for(auto offset:donor.encoded_.restarts)encoded_.restarts.push_back((HEADER_FRONT_MUTANT==9?0:bytes)+offset);
            if(!identity)identity=new_identity();
        }catch(...) {if(HEADER_FRONT_MUTANT!=11){encoded_.bytes.resize(bytes);encoded_.restarts.resize(restarts);}throw;}
        if(HEADER_FRONT_MUTANT!=10)previous_.assign(donor.previous_.data(),donor.previous_.size());
        encoded_.identity=identity;encoded_.rows+=donor.encoded_.rows;++encoded_.generation;
    }
    // Checked replacement invalidates same-address retained cursors by identity.
    void replace(Encoded encoded) {
        if(HEADER_FRONT_MUTANT==13)encoded_=encoded;
        validate(encoded);std::string last;
        if(encoded.rows)last=decode(encoded,encoded.rows-1,false);
        encoded_=std::move(encoded);previous_.swap(last);
    }
};
class CheckedHeaders {
    const Encoded encoded_;
public:
    explicit CheckedHeaders(Encoded encoded):encoded_(std::move(encoded)){validate(encoded_);}
    void read(std::size_t index,Cursor& cursor,std::string& out)const{detail::read(encoded_,index,cursor,out);}
};
}
