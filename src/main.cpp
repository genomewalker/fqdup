// fqdup - FASTQ utilities for paired-end deduplication
// Subcommands:
//   fqdup sort        - External merge sort by read ID
//   fqdup extend      - De Bruijn graph extension of merged reads (replaces Tadpole)
//   fqdup derep       - Single-file deduplication with damage-aware hashing + error correction

#include <iostream>
#include <string>
#ifdef FQDUP_BALANCED_DIR
#include "balanced_merge.hpp"
#endif

int sort_main(int argc, char** argv);
int extend_main(int argc, char** argv);
int derep_main(int argc, char** argv);
int ds_rank_main(int argc, char** argv);
int ds_event_main(int argc, char** argv);
int simple_profile_split(bool split, int argc, char** argv);
int read_damage_main(bool split, int argc, char** argv);
int split_main(int argc, char** argv);
int profile_main(int argc, char** argv);
int gen_main(int argc, char** argv);
int view_main(int argc, char** argv);
int trim_main(int argc, char** argv);
#ifndef FQDUP_BALANCED_DIR
int merge_r8qkeep_main(int argc, char** argv);
#endif
// consensus_main: TEMP DISABLED — WIP refactor (task #20). Stubbed to keep linker happy.
static int consensus_main(int, char**) {
    std::cerr << "fqdup consensus: temporarily disabled (WIP refactor, task #20)\n";
    return 2;
}

static void usage(const char* prog, bool advanced = false) {
    std::cerr << "Usage: " << prog << " <subcommand> [options]\n"
              << "\nSubcommands:\n"
              << "  sort        Sort FASTQ by read ID (external merge sort)\n"
              << "  extend      Extend merged reads via self-referential k-mer graph\n"
              << "  derep       Deduplicate sorted reads with optional extension and PCR correction\n"
              << "  split       Separate reads by damage evidence (no deduplication)\n"
              << "  profile     Profile deamination damage and preview split counts\n"
              << "  view        Inspect .fqcl cluster genealogy files\n"
              << "  trim        Adapter stubs; --single-end for explicit raw-read trimming\n"
              << "  merge       Overlap-detect and merge paired-end reads (aDNA-optimised)\n"
              << "  consensus   Emit per-cluster consensus FASTQ from .fqcl\n";
    if (advanced)
        std::cerr << "\nResearch and simulation:\n"
                  << "  ds-rank     Experimental DS ranking of deduplicated full fragments\n"
                  << "  ds-event    Experimental conditional DS conversion probabilities\n"
                  << "  gen         Generate synthetic FASTQ with configurable damage patterns\n";
    std::cerr << "\nRun '" << prog << " --help-advanced' for research and simulation commands.\n"
              << "\nRun '" << prog << " <subcommand> --help' for subcommand options.\n"
              << "Run '" << prog << " --version' for the fqdup commit and the pinned libtaph revision.\n"
              << "\nTypical workflow:\n"
              << "  " << prog << " sort        -i merged.fq.gz  -o merged.sorted.fq.gz  --max-memory 64G\n"
              << "  " << prog << " derep       -i merged.sorted.fq.gz -o merged.final.fq.gz --extend\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        usage(argv[0]);
        return 1;
    }

    std::string sub = argv[1];

    if (sub == "sort")        return sort_main(argc - 1, argv + 1);
    if (sub == "extend")      return extend_main(argc - 1, argv + 1);
    if (sub == "derep")       return derep_main(argc - 1, argv + 1);
    if (sub == "ds-rank") return ds_rank_main(argc - 1, argv + 1);
    if (sub == "ds-event") return ds_event_main(argc - 1, argv + 1);
    if (sub == "profile" || sub == "split") {
        const bool split = sub == "split";
        if (argc > 2 && std::string(argv[2]) == "--read-damage")
            return read_damage_main(split, argc - 1, argv + 1);
        const int result = simple_profile_split(split, argc - 1, argv + 1);
        if (result != -1) return result;
        // The short-form parser delegates only explicit legacy options.
        return split ? split_main(argc - 1, argv + 1) : profile_main(argc - 1, argv + 1);
    }
    if (sub == "gen")         return gen_main(argc - 1, argv + 1);
    if (sub == "view")        return view_main(argc - 1, argv + 1);
    if (sub == "trim")        return trim_main(argc - 1, argv + 1);
    if (sub == "merge") {
#ifdef FQDUP_BALANCED_DIR
        return fqdup::balanced_merge(argc, argv);
#else
        return merge_r8qkeep_main(argc - 1, argv + 1);
#endif
    }
    if (sub == "consensus")   return consensus_main(argc - 1, argv + 1);

    if (sub == "-V" || sub == "--version") {
        std::cout << "fqdup " << FQDUP_GIT_COMMIT << "\nlibtaph " << FQDUP_LIBTAPH_SHA << "\n";
        return 0;
    }

    if (sub == "-h" || sub == "--help" || sub == "--help-advanced") {
        usage(argv[0], sub == "--help-advanced");
        return 0;
    }

    std::cerr << "Error: unknown subcommand '" << sub << "'\n\n";
    usage(argv[0]);
    return 1;
}
