// Explicit SS route shared by the native short profile and split commands.
// Scan the original records again to preserve every unselected molecule.
#include "taph/ss_overlap.hpp"
#include "taph/read_evidence.hpp"
namespace {
void ss_overlap_run(const std::string& path, bool split, const std::string& selected,
                    const std::string& rest, const std::string& unknown,
                    fqdup::SplitPreview& result) {
    using namespace taph::ss_overlap;
    std::vector<Input> reads;
    auto source=make_fastq_reader(path);
    taph::ends::Fingerprint in, replay;
    FastqRecord row;
    size_t bases=0;
    while(source->read(row)) {
        profile_cli::check_record(row);
        if(std::any_of(row.qual.begin(),row.qual.end(),[](unsigned char q){return q<33 || q>126;}))
            throw std::invalid_argument("Invalid Phred+33 quality");
        in.add(row.seq,row.qual);
        if(!result.ss_capped && !result.ss_blocked) {
            bases+=row.seq.size();
            if(in.count>250000 || bases>50000000) {
                result.ss_capped=true; reads.clear();
            } else reads.push_back({row.seq,row.qual});
        }
    }
    source.reset();
    Result evidence;
    if(!result.ss_capped && !result.ss_blocked) evidence=classify(std::move(reads));
    result.ss_capped=result.ss_capped || evidence.limited;
    result.ss_overlap=true;
    result.ss_graph=evidence.graph && !result.ss_capped;
    result.fraction_unresolved=true;
    result.ss_usable=evidence.usable;
    result.ss_ambiguous=evidence.ambiguous;
    result.ss_outside=evidence.outside_length;
    result.ss_duplicate=evidence.duplicate;
    result.ss_support=evidence.support;
    result.ss_quartets=evidence.quartets;
    result.ss_divergence=evidence.divergence;
    result.ss_residual=evidence.residual;
    result.selected=std::count(evidence.selected.begin(),evidence.selected.end(),1);
    result.unresolved=in.count-result.selected;
    if(!split)return;
    FastqWriter yes(selected,true,1,1u<<20),no(unknown,true,1,1u<<20);
    FastqWriter(rest,true,1,1u<<20).close();
    auto again=make_fastq_reader(path);
    while(again->read(row)){
        profile_cli::check_record(row);
        replay.add(row.seq,row.qual);
        if(replay.count>in.count)throw std::runtime_error("Input grew during SS scoring");
        if(!result.ss_capped && !result.ss_blocked && evidence.selected.at(replay.count-1))
            yes.write(row);
        else no.write(row);
    }
    if(replay.digest()!=in.digest())throw std::runtime_error("Input changed during SS scoring");
    yes.close();no.close();
}
}
