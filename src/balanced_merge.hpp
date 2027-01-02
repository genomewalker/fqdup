#pragma once

#include <cerrno>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <string_view>
#include <unistd.h>

namespace fqdup {
// exec preserves argument boundaries, exit status, and foreground signals.
// The frozen launcher already expects "merge" in argv[1].
inline int balanced_merge(int argc, char** argv) {
    std::error_code ec;
    const auto exe = std::filesystem::read_symlink("/proc/self/exe", ec);
    if (ec || !exe.is_absolute()) {
        std::cerr << "fqdup merge requires /proc/self/exe on Linux\n";
        return 2;
    }
    auto path = (exe.parent_path() / FQDUP_BALANCED_DIR / "fqdup").string();
    const std::string_view option = argc > 2 ? argv[2] : "";
    if (argc == 2 || option == "--help" || option == "-h" || option == "--help-advanced") {
        auto& out = argc == 2 ? std::cerr : std::cout;
        out << "Usage: fqdup merge -1 FILE -2 FILE -o DIR [options]\n\n"
               "Merge overlapping mates and quality-trim remaining reads with Balanced Ends.\n\n"
               "Input and output\n"
               "  -1, --read1 FILE      First mates (required)\n"
               "  -2, --read2 FILE      Second mates in matching order (required)\n"
               "  -o, --output DIR      New directory in an existing parent (required)\n"
               "      --output-dir DIR  Alias for --output\n\n"
               "Options\n"
               "      --adapter2 DNA    Supply a known R2 adapter (at least 12 A/C/G/T bases)\n"
               "      --preserve-alleles  Keep all calls both mates support in the final vote\n"
               "      --copy-consensus    Use the copy score alone in the final vote\n"
               "                          Default limits unlabelled overrides to stable transversions\n"
               "      --derep-evidence  Write evidence.bin for guarded derep of merged.fq\n"
               "      --debug            Write outcomes.jsonl and print stage timings\n"
               "      --scratch-dir DIR  Use local temporary storage, then publish to the output directory\n"
               "      --check           Check the installed merger and processor support\n"
               "      --version         Show the merger version\n"
               "  -h, --help            Show help\n"
               "      --help-advanced   Show adapter and trimming assumptions\n\n"
               "Use one library of four-line Phred+33 FASTQ (uppercase ACGTN, Unix line endings).\n"
               "Plain or gzip input. Allow space for decompressed inputs in scratch or beside the output.\n"
               "Outputs are merged.fq, r1.fq, r2.fq, orphan.fq and alleles.tsv.\n"
               "alleles.tsv records proposed copy edits that contradict both mates.\n\n"
               "Example\n  fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o new_library\n";
        if (option == "--help-advanced")
            out << "\nBalanced Ends assumes standard R1. The first 2,048 pairs distinguish standard\n"
                   "and short R2 adapters. Without evidence the default is standard R2.\n"
                   "The Mott threshold is fixed at 0.01 for unmerged mates.\n";
        return argc == 2 ? 2 : 0;
    }
    if (option == "--check" || option == "--version" || option == "-V") {
        if (argc != 3) {
            std::cerr << "Use fqdup merge " << option << " by itself\n";
            return 2;
        }
        ++argv;
        --argc;
    }
    for (int i = 2; i < argc; ++i) {
        if (std::string_view(argv[i]) == "--scratch-dir") {
            path = (exe.parent_path() / FQDUP_BALANCED_DIR / "balanced_scratch.sh").string();
            break;
        }
    }
    argv[0] = path.data();
    execv(path.c_str(), argv);
    const int error = errno;
    std::cerr << "Cannot launch Balanced Ends at " << path << " (" << std::strerror(error)
              << "). Restore the complete fqdup package.\n";
    return 2;
}
}
