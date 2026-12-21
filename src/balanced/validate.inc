// Stream the occurrence directory in lockstep with the two sorted edit lists.
// No name hash, header table, speculation, JSON restore or second parse.
void finished_outcomes(const fs::path& src,const fs::path& dst,Changes& changes){
    if(!changes.size())return;
    using Entry=foresight::Revision;
    File directory(src/"fq.occurrences"),json(src/"outcomes.jsonl");
    require(directory.size%sizeof(Entry)==0,"outcome directory size");
    std::array<size_t,2> seen{},next{};
    std::vector<stitch::Cut> cuts;
    std::vector<Entry> rows(16384);
    S row;
    size_t end=0;
    for(size_t p=0;p<directory.size;){
        size_t bytes=std::min(directory.size-p,rows.size()*sizeof(Entry));
        directory.get(reinterpret_cast<char*>(rows.data()),bytes,p);p+=bytes;
        for(size_t i=0;i<bytes/sizeof(Entry);++i){
            const auto& r=rows[i];
            const unsigned c=r.kind==3;
            const auto kind=foresight::before(r.kind);
            require((r.kind==1||r.kind==3)&&r.row>=end&&r.row<r.field&&r.field<=json.size&&
                    json.size-r.field>=kind.size()+3,"invalid outcome index");
            end=r.field+kind.size()+3;
            const auto& actions=changes.ordered[c];
            const size_t ordinal=seen[c]++;
            if(next[c]==actions.size()||ordinal!=actions[next[c]].ordinal)continue;
            const auto& change=actions[next[c]++];
            row.resize(end-r.row);
            json.get(row.data(),row.size(),r.row);
            const size_t at=r.field-r.row;
            require(at>=foresight::field.size()&&V(row).substr(0,foresight::prefix.size())==foresight::prefix&&
                    V(row).substr(at-foresight::field.size(),foresight::field.size())==foresight::field&&
                    V(row).substr(at,kind.size())==kind&&V(row).substr(at+kind.size())=="\"}\n"&&
                    same_name(V(row).substr(0,at),change.name),"outcome occurrence mismatch");
            cuts.push_back({r.field,kind.size(),change.value});
        }
    }
    require(cuts.size()==changes.size(),"missing outcome changes");
    stitch::finish(src/"outcomes.jsonl",dst/"outcomes.jsonl",json,cuts);
    changes.used=cuts.size();
}

