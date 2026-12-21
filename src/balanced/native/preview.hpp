#include "foresight.hpp"
#include "short_join.hpp"
struct Preview {
    vector<short_join::Proposal> joins;
    vector<foresight::Revision> events;
};
class PreviewWriter {
    FILE *events,*proposals;
    uint64_t left=0,merged=0,count=0;
    uint64_t offset=0;
public:
    explicit PreviewWriter(const string& path):
        events(write_decisions?fopen((path+"/fq.occurrences").c_str(),"wbx"):nullptr),
        proposals(fopen((path+"/fq.junction").c_str(),"wbx")){
        if((write_decisions&&!events)||!proposals)fail("create private preview");
    }
    void append(Preview& block,size_t bytes,size_t left_bytes,size_t merged_bytes) {
        for(auto& q:block.joins){q.left+=left;q.before+=merged;}
        if(!block.joins.empty()&&fwrite(block.joins.data(),sizeof(short_join::Proposal),block.joins.size(),proposals)!=block.joins.size())
            fail("short join write");
        left+=left_bytes; merged+=merged_bytes; count+=block.joins.size();
        if(!events)return;
        for(auto& e:block.events){e.row+=offset;e.field+=offset;}
        if(
           (!block.events.empty() && fwrite(block.events.data(),sizeof(foresight::Revision),
                block.events.size(),events)!=block.events.size()))fail("write private preview");
        offset+=bytes;
    }
    void finish(){
        short_join::Proposal end{left,merged,count,0,0,0};
        if(fwrite(&end,sizeof end,1,proposals)!=1||fclose(proposals)||(events&&fclose(events)))fail("close private preview");
    }
};
