#pragma once
#include <cstdint>
#include <fstream>
#include <memory>
#include <iostream>
#include <string>

namespace fqdup {
// Short-form commands share this snapshot across the independent scorers.
// An inferred model is not a laboratory preparation label.
struct LibraryDecision {
    bool supplied = false, evaluable = false, ends_preserved = false;
    bool end_support_available = false, depleted = false;
    int skew_window = -1;
    std::string preliminary_call = "unknown";
    std::string effective_call = "unknown";
    std::string override_reason;

    void write(std::ostream& out, bool all_unresolved) const {
        const char* source = supplied ? "supplied" :
            (effective_call == "unknown" ? "undetermined" : "inferred");
        out << "\"library_decision\":{\"source\":\"" << source
            << "\",\"preliminary_call\":\"" << preliminary_call
            << "\",\"automatic_call\":";
        // With a supplied protocol, the final damage veto is skipped.
        // Never reconstruct a hypothetical automatic verdict from the first fit.
        if (supplied) out << "null";
        else out << "\"" << effective_call << "\"";
        out << ",\"auto_evaluable\":" << (evaluable ? "true" : "false")
            << ",\"merged_ends_preserved\":" << (ends_preserved ? "true" : "false")
            << ",\"depleted_3prime_purines\":"
            << (!end_support_available ? "null" : depleted ? "true" : "false")
            << ",\"composition_window_3prime\":"
            << (skew_window < 0 ? "null" : std::to_string(skew_window))
            << ",\"auto_override_reason\":";
        // Only internal rule identifiers are valid here.
        if (override_reason.empty() || override_reason.find_first_not_of(
                "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_") != std::string::npos)
            out << "null";
        else out << "\"" << override_reason << "\"";
        out << "},\"all_reads_unresolved\":" << (all_unresolved ? "true" : "false");
    }
};

struct SplitPreview {
    uint64_t selected = 0, remainder = 0, unresolved = 0;
    uint64_t direct = 0, inferred = 0, flagged = 0;
    bool composition = false, reciprocal = false;
    uint64_t clear = 0, without_partner = 0, fallback = 0;
    bool extended_ct = false, t_without_c_loss = false;

    bool fraction_unresolved = false, ss_blocked = false, ss_capped = false;
    bool ss_overlap=false, ss_graph=false;
    uint64_t ss_usable=0,ss_ambiguous=0,ss_outside=0,ss_duplicate=0,ss_quartets=0;
    double ss_support=0,ss_divergence=0,ss_residual=0;
    std::shared_ptr<SplitPreview> recovery;
    uint64_t recovered=0;
    bool supplemented=false;
    uint64_t witness_input=0, witness_filtered=0, witness_shared=0, witness_used=0;
    uint64_t two_sites=0, replicated=0, external_only=0;
    bool joint_enabled[2]{};
    uint64_t joint_sites[2]{},joint_skipped=0;
    bool joint=false, joint_complete=false, joint_active=false;
    uint64_t joint_scored=0, joint_hits[2]{}, joint_trials[2]{}, joint_control_hits[2]{}, joint_controls[2]{};
    double joint_rate[2][2]{}, joint_peaks[2]{}, joint_noise[2]{};
    void print(const std::string& type) const {
        const auto n = selected + remainder + unresolved + recovered;
        std::cout << "\nSplit (" << type << ")  selected=" << selected << "  remainder=" << remainder
                  << "  unresolved=" << unresolved << " (" << (n ? 100.0 * unresolved / n : 0.) << "%)\n";
        if (joint) {
            if (recovery)
                std::cout << "Supplemental witnesses used: " << recovery->witness_used
                          << ". Recovered separately: " << recovered << ".\n";
            std::cout << "Joint split: " << (joint_active ? "terminal mismatches supported by other reads"
                          : "insufficient terminal evidence in the query alone")
                      << (joint_active ? (joint_enabled[0] && joint_enabled[1] ? " at both ends" :
                              joint_enabled[0] ? " at the 5-prime end only" : " at the 3-prime end only") : "")
                      << ". No molecular age assigned.\n";
            return;
        }
        if (type == "ds") {
            if (!extended_ct) {
                std::cout << "CT recovery inactive. The standard model selected " << fallback << " reads.\n";
            } else {
                std::cout << "Overlap evidence    " << direct << " selected (" << clear
                          << " with a clear hit, " << direct-clear << " with weaker support)\n"
                          << "Model only          " << inferred << " selected (" << without_partner
                          << " without a usable comparison, " << inferred-without_partner << " with one)\n";
            }
            if (composition || reciprocal) {
                if (t_without_c_loss)
                    std::cout << "Caution: Terminal T enrichment lacks matching C depletion.\n";
                else if (composition)
                    std::cout << "Caution: Base composition at read ends may affect the estimates.\n";
                if (reciprocal)
                    std::cout << "Caution: Reciprocal substitutions may reflect different source sequences.\n";
                if (direct)
                    std::cout << "An overlap mismatch alone does not establish damage.\n";
                if (flagged)
                    std::cout << "Treat " << flagged << " model-only selections as uncertain. They remain selected.\n";
            }
        }
        if (ss_overlap) {
            std::cout << "Experimental SS overlap evidence. "
                      << (ss_capped ? "Resource limit. " : ss_blocked ? "Composition blocked. " :
                          ss_graph ? "Graph model. " : "Direct model. ")
                      << "All other reads remain unresolved." << std::endl;
            return;
        }
        if (type == "ss" && fraction_unresolved && selected) {
            std::cout << "Selected reads have direct C-to-T overlap evidence. The SS fraction is unknown. All other reads remain unresolved.\n";
            return;
        }
        if (type == "ss" && fraction_unresolved) {
            std::cout << "The damaged fraction could not be estimated for splitting. "
                         "All reads are unresolved. This does not establish absence of damage.\n";
            return;
        }
        if (type == "unknown")
            std::cout << "Library type uncertain. All reads are unresolved. If known, use --library-type ds or ss.\n";
        else
            std::cout << "Remainder reads can still carry damage.\n";
    }

    void save(const std::string& path, const std::string& type, const LibraryDecision& decision) const {
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(path);
        out << "{\"library\":\"" << type << "\",\"records\":" << selected + remainder + unresolved + recovered
            << ",\"selected\":" << selected << ",\"remainder\":" << remainder
            << ",\"unresolved\":" << unresolved;
        if (joint) {
            if (recovery) {
                const auto& w=*recovery;
                out << ",\"recovered\":" << recovered
                    << ",\"witness_fastq\":{\"version\":1,\"input\":" << w.witness_input
                    << ",\"ineligible\":" << w.witness_filtered << ",\"duplicates\":" << w.witness_shared
                    << ",\"used\":" << w.witness_used << ",\"two_sites\":" << w.two_sites
                    << ",\"no_query_precursor_hit\":" << w.external_only
                    << ",\"replicated_first_base_only\":" << w.replicated
                    << ",\"active_5p\":" << (w.joint_enabled[0]?"true":"false")
                    << ",\"active_3p\":" << (w.joint_enabled[1]?"true":"false")
                    << ",\"excluded_windows\":" << w.joint_skipped << "}";
            }
            out << ",\"joint_split\":{\"version\":" << (supplemented?3:2) << ",\"scored\":" << joint_scored
                << ",\"complete\":" << (joint_complete?"true":"false")
                << ",\"active\":" << (joint_active?"true":"false")
                << ",\"composition_blocked\":" << (ss_blocked?"true":"false")
                << ",\"excluded_windows\":" << joint_skipped
                << ",\"ends\":[";
            for(int e=0;e<2;++e) {
                if(e) out << ",";
                if(!joint_complete) {out << "null"; continue;}
                out << "{\"active\":" << (joint_enabled[e]?"true":"false")
                    << ",\"selected_sites\":" << joint_sites[e] << ",\"peak\":" << joint_peaks[e] << ",\"background\":" << joint_noise[e]
                    << ",\"short_background\":" << joint_rate[e][0] << ",\"long_background\":" << joint_rate[e][1]
                    << ",\"hits\":" << joint_hits[e] << ",\"tested\":" << joint_trials[e]
                    << ",\"internal_hits\":" << joint_control_hits[e] << ",\"internal_tested\":" << joint_controls[e] << "}";
            }
            out << "]}";
        } else if (type == "ss")
            out << ",\"split_status\":\"" << (fraction_unresolved ? (selected ? (ss_overlap ? "overlap_evidence_only" : "direct_evidence_only") : "fraction_unresolved") : "scored")
                << "\",\"fraction_unresolved\":" << (fraction_unresolved ? "true" : "false")
                << ",\"ss_evidence_limit\":" << (ss_capped ? (ss_overlap ? "\"resource_budget\"" : "\"anchor_budget\"") : ss_blocked ? "\"composition\"" : "null");
        out << ",";
        if (ss_overlap) {
            out << "\"ss_overlap\":{\"version\":309,\"mode\":\""
                << (ss_capped || ss_blocked ? "abstain" : ss_graph ? "graph" : "direct")
                << "\",\"usable\":" << ss_usable << ",\"ambiguous\":" << ss_ambiguous
                << ",\"outside_length\":" << ss_outside << ",\"duplicate_interiors\":" << ss_duplicate
                << ",\"two_partner_fraction\":" << ss_support << ",\"quartets\":" << ss_quartets
                << ",\"divergence_proxy\":" << ss_divergence << ",\"residual\":" << ss_residual << "},";
        }
        decision.write(out, unresolved && !selected && !remainder && !recovered);
        out << "}\n";
        out.close();
    }
};
}
int split_with_preview(int, char**, fqdup::SplitPreview*);
int read_damage_with_preview(bool, int, char**, fqdup::SplitPreview*,
                             const fqdup::LibraryDecision* = nullptr);
