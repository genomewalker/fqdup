#include "named_arg.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/profile_cli.hpp"
#include <iostream>
#include "taph/ds_estimator.hpp"
#include <filesystem>
#include <iomanip>

// Separate from split so a conditional probability cannot authorize a split.
int ds_event_main(int argc, char** argv) try {
    const auto usage = [](std::ostream& out) {
        out << "Usage: fqdup ds-event -i FILE --auto\n"
               "       fqdup ds-event -i FILE --fraction F --dmax D --decay-length L --gc G\n\n"
               "Experimental double-stranded model. Use -i or --input for FASTQ.\n"
               "Automatic fitting requires a regular file. It reports NA on abstention\n"
               "or for reads shorter than 30 bases. Manual parameters require independent calibration.\n"
               "Output: record number and P(any conversion), NA for non-ACGT.\n";
    };
    if (argc == 1) { usage(std::cerr); return 2; }
    bool automatic = false;
    std::string path, fraction, dmax, decay, gc;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-h" || a == "--help") { usage(std::cout); return 0; }
        if (a == "-i" || a == "--input") fqdup::take_once(i, argc, argv, path);
        else if (a == "--fraction") fqdup::take_once(i, argc, argv, fraction);
        else if (a == "--dmax") fqdup::take_once(i, argc, argv, dmax);
        else if (a == "--decay-length") fqdup::take_once(i, argc, argv, decay);
        else if (a == "--gc") fqdup::take_once(i, argc, argv, gc);
        else if (a == "--auto") {
            if (automatic) throw std::invalid_argument("Repeated --auto");
            automatic = true;
        } else throw std::invalid_argument("Unexpected argument '" + a +
                                           "'. Use -i FILE and named options. See fqdup ds-event --help.");
    }
    if (path.empty()) throw std::invalid_argument("Specify -i FILE");
    if (automatic && (!fraction.empty() || !dmax.empty() || !decay.empty() || !gc.empty()))
        throw std::invalid_argument("Cannot combine --auto with manual parameters");
    if (!automatic && (fraction.empty() || dmax.empty() || decay.empty() || gc.empty()))
        throw std::invalid_argument("Specify --auto or all of --fraction, --dmax, --decay-length and --gc");
    std::optional<taph::DsEventModel> model;
    if (automatic) {
        if (path=="-" || !std::filesystem::is_regular_file(path))
            throw std::invalid_argument("--auto requires a regular FASTQ file");
        taph::DsEstimator estimator;
        auto input = make_fastq_reader(path);
        FastqRecord row;
        while (input->read(row)) {
            profile_cli::check_record(row);
            estimator.add(row.seq);
        }
        const auto fit = estimator.fit();
        model = fit.model;
        std::cerr << "ds-event status=" << fit.reason;
        if (model) std::cerr << " gc=" << fit.gc << " mean=" << fit.mean
                             << " decay=" << fit.decay << " fraction=" << fit.fraction
                             << " amplitude=" << fit.amplitude;
        std::cerr << '\n';
    } else {
        model.emplace(profile_cli::number(fraction), profile_cli::number(dmax),
                      profile_cli::number(decay), profile_cli::number(gc));
    }
    auto reader = make_fastq_reader(path);
    FastqRecord rec;
    uint64_t n = 0;
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    std::cout << std::setprecision(12);
    while (reader->read(rec)) {
        profile_cli::check_record(rec);
        auto p = model && (!automatic || taph::DsEstimator::eligible(rec.seq))
            ? model->probability(rec.seq) : std::nullopt;
        std::cout << ++n << '\t';
        if (p) std::cout << *p;
        else std::cout << "NA";
        std::cout << '\n';
    }
    std::cout.flush();
    return 0;
} catch (const std::exception& e) {
    std::cerr << "ds-event: " << e.what() << '\n';
    return 1;
}

