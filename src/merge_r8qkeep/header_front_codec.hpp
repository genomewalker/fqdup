#pragma once
// Checked C01 codec; production store activation is gated separately.
#include <algorithm>
#include <atomic>
#include <utility>
#ifndef HEADER_FRONT_MUTANT
#define HEADER_FRONT_MUTANT 0
#endif
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
namespace fqdup::r8qkeep::header_front {
// Object-incarnation identity prevents same-address replacement and branching
// copy histories from accidentally accepting a retained cursor.
inline std::uint64_t new_identity() {
    static std::atomic<std::uint64_t> sequence{0};
    auto n=sequence.load(std::memory_order_relaxed);
    do {if(n==std::numeric_limits<std::uint64_t>::max())throw std::overflow_error("header identity");}
    while(!sequence.compare_exchange_weak(n,n+1,std::memory_order_relaxed));
    return n+1;
}
struct Encoded {
    std::size_t rows=0, interval=16;
    std::vector<unsigned char> bytes;
    std::vector<std::size_t> restarts;
    std::uint64_t identity=new_identity(),generation=0;
    Encoded()=default;
    Encoded(const Encoded& e):rows(e.rows),interval(e.interval),bytes(e.bytes),restarts(e.restarts),identity(HEADER_FRONT_MUTANT==28?e.identity:new_identity()),generation(e.generation){}
    Encoded(Encoded&& e) noexcept
      :rows(e.rows),interval(e.interval),bytes(std::move(e.bytes)),
       restarts(std::move(e.restarts)),identity(e.identity),generation(e.generation) {
        if(HEADER_FRONT_MUTANT==25){auto copy=bytes;bytes.swap(copy);}
        e.rows=0;e.bytes.clear();e.restarts.clear();if(HEADER_FRONT_MUTANT!=29){e.identity=0;}e.generation=0;
    }
    void take(Encoded& e) noexcept {
        rows=e.rows;interval=e.interval;bytes.swap(e.bytes);restarts.swap(e.restarts);
        identity=e.identity;generation=e.generation;
    }
    Encoded& operator=(const Encoded& e) {if(this!=&e){Encoded next(e);take(next);}return *this;}
    Encoded& operator=(Encoded&& e) noexcept {
        if(this!=&e){rows=e.rows;interval=e.interval;bytes=std::move(e.bytes);restarts=std::move(e.restarts);
            identity=e.identity;generation=e.generation;e.rows=0;e.bytes.clear();e.restarts.clear();if(HEADER_FRONT_MUTANT!=29){e.identity=0;}e.generation=0;}
        return *this;
    }
};
inline void can_mutate(const Encoded& e) {
    if(e.generation==std::numeric_limits<std::uint64_t>::max())throw std::overflow_error("header generation");
}

inline void put(Encoded& e,std::size_t n) {
    do {const auto b=n&127;n>>=7;e.bytes.push_back(b|(n?128:0));}while(n);
}
inline std::size_t get(const Encoded& e,std::size_t& at) {
    std::size_t n=0;
    for(unsigned shift=0;shift<std::numeric_limits<std::size_t>::digits;shift+=7) {
        if(at>=e.bytes.size())throw std::runtime_error("truncated varint");
        const auto b=e.bytes[at++];
        if(std::size_t(b&127)>(std::numeric_limits<std::size_t>::max()>>shift))
            throw std::runtime_error("varint overflow");
        n|=std::size_t(b&127)<<shift;
        if(!(b&128))return n;
    }
    throw std::runtime_error("varint continuation");
}
// Append-owned state only: previous is the last successfully appended header.
// A failed allocation leaves the logical encoding and previous unchanged.
inline void append(Encoded& e,std::string_view s,std::string& previous) {
    if(!e.interval)throw std::runtime_error("zero interval");
    if(e.rows==std::numeric_limits<std::size_t>::max())throw std::length_error("row count");
    can_mutate(e);
    auto identity=e.identity;
    if(HEADER_FRONT_MUTANT==26&&!identity)e.identity=new_identity();
    if(HEADER_FRONT_MUTANT==12){std::string copy(s);if(copy.size()!=s.size())throw std::runtime_error("copy");}
    if(HEADER_FRONT_MUTANT==16)previous.clear();
    std::size_t p=0,z=0;
    const auto bytes=e.bytes.size(),restarts=e.restarts.size();
    try {
        if(e.rows%e.interval==0)e.restarts.push_back(e.bytes.size());
        else {
            const auto bound=std::min(previous.size(),s.size());
            while(p<bound && previous[p]==s[p])++p;
            while(z<bound-p && previous[previous.size()-1-z]==s[s.size()-1-z])++z;
        }
        put(e,p);put(e,z);put(e,s.size()-p-z);
        if(s.size()>p+z)e.bytes.insert(e.bytes.end(),s.begin()+p,s.end()-z);
        if(previous.capacity()<s.size())previous.reserve(s.size());
        if(!identity&&HEADER_FRONT_MUTANT!=27)identity=new_identity();
    }catch(...) {
        if(HEADER_FRONT_MUTANT!=1){e.bytes.resize(bytes);e.restarts.resize(restarts);}throw;
    }
    if(s.empty())previous.clear();else previous.assign(s.data(),s.size());e.identity=identity;++e.rows;++e.generation;
}
inline Encoded encode(const std::vector<std::string>& rows,std::size_t interval) {
    if(!interval)throw std::runtime_error("zero interval");
    Encoded e;e.interval=interval;std::string previous;
    for(const auto& s:rows)append(e,s,previous);
    return e;
}
inline std::string row(const Encoded& e,std::size_t i,std::size_t& at,
                const std::string& previous,bool mutant) {
    const auto p=get(e,at),z=get(e,at),m=get(e,at);
    if(i%e.interval==0 && (p||z))throw std::runtime_error("restart dependency");
    if(p>previous.size() || z>previous.size()-p || m>e.bytes.size()-at)
        throw std::runtime_error("row bounds");
    std::string next=previous.substr(0,p);
    if(m>next.max_size()-next.size() || z>next.max_size()-next.size()-m)
        throw std::runtime_error("row overflow");
    next.append(reinterpret_cast<const char*>(e.bytes.data()+at),m);at+=m;
    if(z) {
        const auto& source=mutant?next:previous;
        if(z>source.size())throw std::runtime_error("SUFFIX_SOURCE");
        const auto tail=source.substr(source.size()-z,z);next+=tail;
    }
    return next;
}
// Work strings are retained by Cursor. Parse/length checks and capacity growth
// precede reconstruction; suffix bytes are saved BEFORE shrinking the header.
inline void row_inplace(const Encoded& e,std::size_t i,std::size_t& at,
                        std::string& previous,std::string& tail) {
    auto pos=at;
    const auto p=get(e,pos),z=get(e,pos),m=get(e,pos);
    if(!e.interval || (i%e.interval==0 && (p||z)))throw std::runtime_error("restart dependency");
    if(p>previous.size() || z>previous.size()-p || m>e.bytes.size()-pos){
        if(HEADER_FRONT_MUTANT==23){at=pos;return;}
        throw std::runtime_error("row bounds");
    }
    if(m>previous.max_size()-p || z>previous.max_size()-p-m)throw std::runtime_error("row overflow");
    if(HEADER_FRONT_MUTANT==2)previous.resize(p);
    if(z>previous.size())throw std::runtime_error("SUFFIX_SOURCE");
    tail.assign(previous.data()+previous.size()-z,z);
    if(previous.capacity()<p+m+z)previous.reserve(p+m+z);
    previous.resize(p);
    previous.append(reinterpret_cast<const char*>(e.bytes.data()+pos),m);
    previous.append(tail.data(),tail.size());at=pos+m;
    if(HEADER_FRONT_MUTANT==24&&!previous.empty())previous[0]^=1;
}
inline void validate(const Encoded& e) {
    if(!e.interval || e.restarts.size()!=e.rows/e.interval+(e.rows%e.interval!=0))
        throw std::runtime_error("restart count");
    if(e.rows>e.bytes.size()/3)throw std::runtime_error("row count");
    std::size_t at=0;std::string previous;
    for(std::size_t i=0;i<e.rows;++i) {
        if(i%e.interval==0) {
            if(e.restarts[i/e.interval]!=at)throw std::runtime_error("restart offset");
            previous.clear();
        }
        previous=row(e,i,at,previous,false);
    }
    if(at!=e.bytes.size())throw std::runtime_error("trailing bytes");
}
inline std::string decode(const Encoded& e,std::size_t index,bool mutant) {
    if(index>=e.rows)throw std::out_of_range("row");
    const auto start=index/e.interval*e.interval;
    std::size_t at=e.restarts.at(index/e.interval);std::string previous;
    for(auto i=start;i<=index;++i)previous=row(e,i,at,previous,mutant);
    return previous;
}
}
