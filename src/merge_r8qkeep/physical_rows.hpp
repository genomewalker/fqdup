#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>
#include <vector>
#ifndef C04_MUTANT
#define C04_MUTANT 0
#endif
namespace fqdup_storage {
  using u64=std::uint64_t;
  using Escape=std::pair<u64,u64>;
  struct LengthMetadata {
    u64 rows=0,total=0,length=0;
    bool fixed=true;
    std::vector<std::uint16_t> lengths;
    std::vector<u64> anchors;
    std::vector<Escape> escapes;
  };
  inline u64 length_add(u64 a,u64 b){
    if(b>std::numeric_limits<u64>::max()-a)throw std::overflow_error("C04_SYMBOL_OVERFLOW");
    return a+b;
  }
  inline u64 length_multiply(u64 a,u64 b){
    if(C04_MUTANT!=6&&a&&b>std::numeric_limits<u64>::max()/a)throw std::overflow_error("C04_SYMBOL_OVERFLOW");
    return a*b;
  }
  #ifdef C04_TEST_FAULTS
  namespace length_test {
    inline thread_local std::int64_t allocation_budget=-1;
    inline void allocation_point(){
      if(allocation_budget==0)throw std::bad_alloc();
      if(allocation_budget>0)--allocation_budget;
    }
  }
  #endif
  // Physical rows only. Canonical/logical row mapping belongs to the caller.
  class PhysicalRows {
    static constexpr u64 block_rows=32,literal_max=65535;
    bool fixed_=true;
    u64 rows_=0,total_=0,length_=0;
    std::vector<std::uint16_t> lengths_;
    std::vector<u64> anchors_;
    std::vector<Escape> escapes_;
    static std::size_t count(u64 n){
      if(n>std::numeric_limits<std::size_t>::max())throw std::length_error("C04_ROW_STORAGE_BOUND");
      return std::size_t(n);
    }
    static u64 anchor_count(u64 n)noexcept{
      return n/32+(n%32!=0);
    }
    template<class V> static void reserve_more(V& v,u64 n){
      const auto required=count(n);
      if(required>v.max_size())throw std::length_error("C04_ROW_STORAGE_BOUND");
      if(required<=v.capacity())return;
      const auto remaining=v.max_size()-v.capacity();
      const auto extra=std::min(remaining,std::max<std::size_t>(8,v.capacity()/2));
      const auto grown=v.capacity()+extra;
      #ifdef C04_TEST_FAULTS
      length_test::allocation_point();
      #endif
      v.reserve(std::max(required,grown));
    }
    void reserve_all(u64 rows,u64 escapes){
      // All shape/max_size checks precede the first allocator call.
      if(count(rows)>lengths_.max_size()||count(anchor_count(rows))>anchors_.max_size()||count(escapes)>escapes_.max_size())throw std::length_error("C04_ROW_STORAGE_BOUND");
      reserve_more(lengths_,rows);
      reserve_more(anchors_,anchor_count(rows));
      reserve_more(escapes_,escapes);
    }
    u64 row_length_unchecked(u64 row)const noexcept{
      if(fixed_)return length_;
      const auto code=lengths_[std::size_t(row)];
      if(code!=literal_max)return code;
      const auto found=std::lower_bound(escapes_.begin(),escapes_.end(),row,[](const Escape& e,u64 r){
        return e.first<r;
      });
      return found!=escapes_.end()&&found->first==row?found->second:(C04_MUTANT==4?u64(65536):u64(code));
    }
    void push_reserved(u64 value,u64 escape_row)noexcept{
      if(rows_%block_rows==0)anchors_.push_back(total_);
      lengths_.push_back(std::uint16_t(value>literal_max?literal_max:value));
      if(value>literal_max)escapes_.emplace_back(escape_row,value);
      ++rows_;
      total_+=value;
    }
    void swap_data(PhysicalRows& other)noexcept{
      using std::swap;
      swap(fixed_,other.fixed_);
      swap(rows_,other.rows_);
      swap(total_,other.total_);
      swap(length_,other.length_);
      lengths_.swap(other.lengths_);
      anchors_.swap(other.anchors_);
      escapes_.swap(other.escapes_);
    }
    void copy_into_empty(const PhysicalRows& source){
      reserve_all(source.fixed_?0:source.rows_,source.escapes_.size());
      lengths_.insert(lengths_.end(),source.lengths_.begin(),source.lengths_.end());
      anchors_.insert(anchors_.end(),source.anchors_.begin(),source.anchors_.end());
      escapes_.insert(escapes_.end(),source.escapes_.begin(),source.escapes_.end());
      fixed_=source.fixed_;
      rows_=source.rows_;
      total_=source.total_;
      length_=source.length_;
    }
    void append_source_reserved(const PhysicalRows& source,u64 source_rows,u64 destination_rows)noexcept{
      const u64 base_symbols=total_;
      for(u64 i=0;i<source_rows;++i){
        const u64 value=source.row_length_unchecked(i);
        const u64 escape_row=C04_MUTANT==3?destination_rows/2+i:rows_;
        push_reserved(value,escape_row);
      }
      if(C04_MUTANT==2&&destination_rows%block_rows){
        const u64 slot=anchor_count(destination_rows);
        if(slot<anchors_.size())anchors_[std::size_t(slot)]=base_symbols;
      }
    }
    public:
    struct Range {
      u64 start,length,next_start;
    };
    PhysicalRows()=default;
    PhysicalRows(const PhysicalRows& source){
      copy_into_empty(source);
    }
    PhysicalRows& operator=(const PhysicalRows& source){
      if(this!=&source){
        PhysicalRows next(source);
        swap_data(next);
      }
      return *this;
    }
    PhysicalRows(PhysicalRows&& source)noexcept{
      swap_data(source);
    }
    PhysicalRows& operator=(PhysicalRows&& source)noexcept{
      if(this!=&source){
        PhysicalRows next(std::move(source));
        swap_data(next);
      }
      return *this;
    }
    u64 size()const noexcept{
      return rows_;
    }
    u64 symbols()const noexcept{
      return total_;
    }
    bool uniform()const noexcept{
      return fixed_;
    }
    u64 uniform_length()const{
      if(!fixed_)throw std::logic_error("C04_NOT_UNIFORM");
      return length_;
    }
    u64 length(u64 row)const{
      if(row>=rows_)throw std::out_of_range("C04_ROW");
      return row_length_unchecked(row);
    }
    u64 start(u64 row)const{
      if(row>rows_)throw std::out_of_range("C04_ROW");
      if(row==rows_)return C04_MUTANT==11?rows_:total_;
      if(fixed_)return row*length_;
      auto anchor=row/block_rows;
      if(C04_MUTANT==1&&anchor+1<anchors_.size())++anchor;
      u64 position=anchors_[std::size_t(anchor)];
      for(u64 i=row-row%block_rows;i<row;++i)position=length_add(position,row_length_unchecked(i));
      return position;
    }
    Range range(u64 row)const{
      const u64 n=length(row),s=start(row);
      return {
        s,n,length_add(s,n)
      };
    }
    u64 address(u64 row,u64 offset)const{
      const auto r=range(row);
      if(C04_MUTANT==12?offset>r.length:offset>=r.length)throw std::out_of_range("C04_EDIT_POSITION");
      return length_add(r.start,offset);
    }
    void append(u64 value){
      const u64 new_rows=C04_MUTANT==10?rows_+1:length_add(rows_,1),new_total=length_add(total_,value);
      if(!rows_){
        fixed_=true;
        rows_=1;
        total_=value;
        length_=value;
        return;
      }
      if(fixed_&&value==length_){
        if(C04_MUTANT==15)reserve_more(lengths_,1);
        rows_=new_rows;
        total_=new_total;
        return;
      }
      if(fixed_){
        PhysicalRows next;
        next.fixed_=false;
        const u64 escaped=length_add(length_>literal_max?rows_:0,value>literal_max?1:0);
        next.reserve_all(new_rows,escaped);
        for(u64 i=0;i<rows_;++i)next.push_reserved(length_,i);
        next.push_reserved(value,next.rows_);
        swap_data(next);
        return;
      }
      if(C04_MUTANT==7)++rows_;
      reserve_all(new_rows,length_add(escapes_.size(),value>literal_max?1:0));
      push_reserved(value,rows_);
    }
    // Strong logical guarantee; source may alias *this. No header-alignment rule.
    void join(const PhysicalRows& source){
      const u64 source_rows=source.rows_,destination_rows=rows_;
      if(C04_MUTANT==9?source.total_==0:!source_rows)return;
      const u64 final_rows=length_add(rows_,source_rows),final_total=length_add(total_,source.total_);
      if(!rows_){
        PhysicalRows next(source);
        swap_data(next);
        return;
      }
      if(fixed_&&source.fixed_&&length_==source.length_){
        rows_=final_rows;
        total_=final_total;
        return;
      }
      const u64 source_escapes=source.fixed_?(source.length_>literal_max?source_rows:0):u64(source.escapes_.size());
      if(fixed_){
        PhysicalRows next;
        next.fixed_=false;
        next.reserve_all(final_rows,length_add(length_>literal_max?rows_:0,source_escapes));
        for(u64 i=0;i<rows_;++i)next.push_reserved(length_,i);
        next.append_source_reserved(source,source_rows,destination_rows);
        swap_data(next);
        return;
      }
      if(C04_MUTANT==8)total_=final_total;
      reserve_all(final_rows,length_add(escapes_.size(),source_escapes));
      // Self-join reads only the original prefix, never vector pointers/iterators.
      append_source_reserved(source,source_rows,destination_rows);
    }
    static void validate(const LengthMetadata& e){
      if(e.fixed){
        if(!e.lengths.empty()||!e.anchors.empty()||!e.escapes.empty())throw std::invalid_argument("C04_FIXED_TABLES");
        if(length_multiply(e.rows,e.length)!=e.total||(!e.rows&&e.length))throw std::invalid_argument("C04_FIXED_TOTAL");
        return;
      }
      if(e.length||u64(e.lengths.size())!=e.rows||u64(e.anchors.size())!=anchor_count(e.rows))throw std::invalid_argument("C04_TABLE_COUNTS");
      for(std::size_t i=0;i<e.escapes.size();++i){
        const auto& x=e.escapes[i];
        if(x.first>=e.rows||(C04_MUTANT!=13&&x.second<=literal_max)||(i&&e.escapes[i-1].first>=x.first)||e.lengths[std::size_t(x.first)]!=literal_max)throw std::invalid_argument("C04_ESCAPE");
      }
      u64 total=0;
      std::size_t escape=0;
      for(u64 row=0;row<e.rows;++row){
        if(row%block_rows==0&&(C04_MUTANT!=14||row==0)&&e.anchors[std::size_t(row/block_rows)]!=total)throw std::invalid_argument("C04_ANCHOR_SUM");
        u64 value=e.lengths[std::size_t(row)];
        if(escape<e.escapes.size()&&e.escapes[escape].first==row)value=e.escapes[escape++].second;
        total=length_add(total,value);
      }
      if(escape!=e.escapes.size()||(C04_MUTANT!=5&&total!=e.total))throw std::invalid_argument("C04_VARIABLE_TOTAL");
    }
    static PhysicalRows from_metadata(const LengthMetadata& e){
      validate(e);
      PhysicalRows out;
      out.reserve_all(e.fixed?0:e.rows,e.escapes.size());
      out.lengths_.insert(out.lengths_.end(),e.lengths.begin(),e.lengths.end());
      out.anchors_.insert(out.anchors_.end(),e.anchors.begin(),e.anchors.end());
      out.escapes_.insert(out.escapes_.end(),e.escapes.begin(),e.escapes.end());
      out.fixed_=e.fixed;
      out.rows_=e.rows;
      out.total_=e.total;
      out.length_=e.length;
      return out;
    }
    LengthMetadata metadata()const{
      return {
        rows_,total_,length_,fixed_,lengths_,anchors_,escapes_
      };
    }
    u64 allocated_row_bytes()const{
      return length_add(length_add(length_multiply(lengths_.capacity(),sizeof(std::uint16_t)),length_multiply(anchors_.capacity(),sizeof(u64))),length_multiply(escapes_.capacity(),sizeof(Escape)));
    }
  };
}
