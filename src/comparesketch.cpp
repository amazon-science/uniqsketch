// Before any header: the readers of this tool end the run when they are refused
// memory (MemoryUtil.hpp; FileUtil.hpp and vendor/kseq_gz.h read the name).
#define UNIQSKETCH_READERS_END_FOR_MEMORY

#include <getopt.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

#include "CompareSketchUtil.hpp"
#include "ntcard.hpp"
#include "FileUtil.hpp"
#include "OptionUtil.hpp"
#include "MemoryUtil.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#define PROGRAM "comparesketch"

static const char VERSION_MESSAGE[] =
    PROGRAM " Version 2.0.0\n";

static const char USAGE_MESSAGE[] =
    "Usage: " PROGRAM " [OPTION] LIST1 LIST2\n"
    "Compare two sets of fasta reference files |LIST1|*|LIST2|.\n"
    "Two lists of files containing file paths in each row.\n"
    "\n"
    " Output: one row per pair of a LIST2 genome and a LIST1 genome, tab-separated,\n"
    " in list order (the LIST1 genomes in their order and, for each, LIST2 in its order):\n"
    "  ref1\t\tthe LIST2 genome, whose k-mers are counted\n"
    "  ref2\t\tthe LIST1 genome, whose Bloom filter they are looked up in\n"
    "  uniq_ref1\tk-mer positions of ref1 not found in ref2 (a repeated k-mer counts\n"
    "\t\tat each of its positions); never too high, and too low by the filter's\n"
    "\t\tfalse-positive rate (0.55% on 120 x 120 E. coli at the defaults)\n"
    "  all_ref1\tk-mer positions of ref1\n"
    "  similarity\t(all_ref1 - uniq_ref1) / all_ref1\n"
    "\n"
    " Options:\n"
    "\n"
    "  -t, --threads=N\tuse N parallel threads [1]\n"
    "  -k, --kmer=N\t\tthe length of kmer [81]\n"
    "  -b, --bit=N\t\tuse N bits per element in Bloom filter [16]\n"
    "  -d, --hash=N\t\tBloom filter hash number [3]\n"
    "  -g, --gsize=N\t\tapproximate size for reference sequence [5000000]\n"
    "  -o, --out=STRING\tthe output similarity file name [reference_similarity.tsv]\n"
    "  -m, --mem=N\t\tmemory budget in GB for reference caching (0 = stream) [64]\n"
    "      --auto-gsize\tsize the Bloom filter from the largest input genome\n"
    "      --auto\t\tsize the Bloom filter from an ntCard cardinality estimate\n"
    "      --fpr=F\t\ttarget Bloom-filter false-positive rate (sets bits; e.g. 0.001)\n"
    "      --low-mem\t\talias for --mem 0 (stream: minimal memory, more I/O)\n"
    "      --help\t\tdisplay this help and exit\n"
    "      --version\t\toutput version information and exit\n"
    "\n";

static const char shortopts[] = "t:k:d:b:g:o:m:";

enum { OPT_HELP = 1, OPT_VERSION, OPT_AUTO, OPT_AUTOGSIZE, OPT_FPR, OPT_LOWMEM };

static const struct option longopts[] = {
    {"threads", required_argument, nullptr, 't'},
    {"kmer",    required_argument, nullptr, 'k'},
    {"hash",    required_argument, nullptr, 'd'},
    {"bit",     required_argument, nullptr, 'b'},
    {"bits",    required_argument, nullptr, 'b'},
    {"gsize",   required_argument, nullptr, 'g'},
    {"out",     required_argument, nullptr, 'o'},
    {"mem",     required_argument, nullptr, 'm'},
    {"auto-gsize", no_argument,    nullptr, OPT_AUTOGSIZE},
    {"auto",    no_argument,       nullptr, OPT_AUTO},
    {"fpr",     required_argument, nullptr, OPT_FPR},
    {"low-mem", no_argument,       nullptr, OPT_LOWMEM},
    {"help",    no_argument,       nullptr, OPT_HELP},
    {"version", no_argument,       nullptr, OPT_VERSION},
    {nullptr, 0, nullptr, 0}
};

int main(int argc, char** argv) {
#ifdef _OPENMP
    double sTime = omp_get_wtime();
#endif
    endOnMemoryFailure("the comparison; fewer bits per element (-b, --fpr), fewer elements (-g), fewer threads, each of "
                       "which has a filter, or a smaller budget for the cached genomes (-m) need less", emptyTable);

    CompareSketchConfig cfg;
    bool die = false;
    int longIndex = -1;     // set by getopt_long for a long option only, so reset for every option
    for (int c; (c = getopt_long(argc, argv, shortopts, longopts, &longIndex)) != -1; longIndex = -1) {
        std::istringstream arg(optarg != nullptr ? optarg : "");
        // What is wrong with the argument of a numeric option, if anything (optionValue,
        // OptionUtil.hpp). Values that are numbers and that no comparison can use are
        // refused after the loop (unusableOptions).
        std::string refusal;
        switch (c) {
        case '?':
            die = true;
            break;
        case 't': refusal = optionValue(arg, cfg.threads, 0u, MAX_THREADS); break;
        case 'k': refusal = optionValue(arg, cfg.kmerLen); break;
        case 'b': refusal = optionValue(arg, cfg.bits);    break;
        case 'd': refusal = optionValue(arg, cfg.nhash, 0u, MAX_HASHES); break;
        case 'g': refusal = optionValue(arg, cfg.dbfSize); break;
        case 'o': arg >> cfg.outfile; break;
        // The budget is turned into bytes: more GB than a size_t of bytes holds wrapped.
        case 'm': refusal = optionValue(arg, cfg.memBudgetGB, size_t(0), std::numeric_limits<size_t>::max() >> 30); break;
        case OPT_AUTOGSIZE: cfg.autoGsize = true; break;
        case OPT_AUTO: cfg.autoSize = true; break;
        // A rate: 0 leaves the bits to -b; a negative one and 1 or more were ignored
        // without a word.
        case OPT_FPR:
            refusal = optionValue(arg, cfg.targetFpr, 0.0);
            if (refusal.empty() && cfg.targetFpr >= 1.0) refusal = "is not below 1";
            break;
        case OPT_LOWMEM: cfg.memBudgetGB = 0; break;
        case OPT_HELP:
            std::cerr << USAGE_MESSAGE;
            exit(EXIT_SUCCESS);
        case OPT_VERSION:
            std::cerr << VERSION_MESSAGE;
            exit(EXIT_SUCCESS);
        }
        if (optarg != nullptr && (!refusal.empty() || !arg.eof())) {
            // By name: a long option without a short form has a code below 32, which
            // printed as a control character.
            if (longIndex >= 0) std::cerr << PROGRAM ": invalid value for --" << longopts[longIndex].name;
            else std::cerr << PROGRAM ": invalid value for -" << static_cast<char>(c);
            std::cerr << ": `" << optarg << "'" << (refusal.empty() ? "" : " ") << refusal << "\n";
            exit(EXIT_FAILURE);
        }
    }

    if (argc - optind < 2) {
        std::cerr << PROGRAM ": missing arguments\n";
        die = true;
    }
    if (cfg.outfile.empty()) {
        std::cerr << PROGRAM ": missing outfile argument\n";
        die = true;
    }
    // Values no comparison can use (unusableOptions, CompareSketchUtil.hpp).
    const std::string unusable = unusableOptions(cfg);
    if (!unusable.empty()) {
        std::cerr << PROGRAM ": " << unusable << "\n";
        die = true;
    }
    if (die) {
        std::cerr << "Try `" << PROGRAM << " --help' for more information.\n";
        exit(EXIT_FAILURE);
    }

    std::vector<std::string> refSet1;
    std::vector<std::string> refSet2;

    std::string inName;

    if (!validateFile(argv[optind], "list file 1")) exit(EXIT_FAILURE);
    if (!validateFile(argv[optind + 1], "list file 2")) exit(EXIT_FAILURE);

    std::ifstream inList1(argv[optind]);
    std::ifstream inList2(argv[optind + 1]);

    // A carriage return before the line feed (a list saved with CRLF line endings)
    // is not part of the path.
    while (std::getline(inList1, inName)) {
        if (!inName.empty() && inName.back() == '\r') inName.pop_back();
        if (!inName.empty()) refSet1.push_back(inName);
    }
    while (std::getline(inList2, inName)) {
        if (!inName.empty() && inName.back() == '\r') inName.pop_back();
        if (!inName.empty()) refSet2.push_back(inName);
    }

    if (refSet1.empty()) {
        std::cerr << "Error: list file 1 is empty: " << argv[optind] << "\n";
        exit(EXIT_FAILURE);
    }
    if (refSet2.empty()) {
        std::cerr << "Error: list file 2 is empty: " << argv[optind + 1] << "\n";
        exit(EXIT_FAILURE);
    }

    if (!validateFiles(refSet1, "reference file (list 1)")) exit(EXIT_FAILURE);
    if (!validateFiles(refSet2, "reference file (list 2)")) exit(EXIT_FAILURE);
    // GzInput reads plain text and gzip and passes anything else through as it is: a
    // bzip2, xz or zip reference was read as a text without a header line and got
    // rows of zeros, with exit status 0. Refused as uniqsketch refuses them.
    {
        bool bad = false;
        for (const std::vector<std::string>* refSet : {&refSet1, &refSet2}) {
            for (const std::string& f : *refSet) {
                if (const char* format = unsupportedCompression(f)) {
                    std::cerr << "Error: " << f << " is " << format << "-compressed; references must be plain or gzip-compressed\n";
                    bad = true;
                }
            }
        }
        if (bad) exit(EXIT_FAILURE);
    }
    // Written as the comparison runs, and opened without a check before.
    if (!canWriteFile(cfg.outfile)) {
        std::cerr << "Error: cannot write the output file (-o): " << cfg.outfile << "\n";
        exit(EXIT_FAILURE);
    }

#ifdef _OPENMP
    omp_set_num_threads(cfg.threads);
#endif

    // Optional: derive bits-per-element from a target false-positive rate (fprBits;
    // unusableOptions has refused a rate whose bits the field cannot hold).
    if (cfg.targetFpr > 0.0 && cfg.targetFpr < 1.0) {
        cfg.bits = static_cast<unsigned>(fprBits(cfg.targetFpr, cfg.nhash));
        std::cerr << PROGRAM ": target FPR " << cfg.targetFpr
                  << " -> " << cfg.bits << " bits/element\n";
    }

    // Optional Bloom-filter sizing. --auto uses an ntCard cardinality estimate of
    // the reference set; --auto-gsize uses the largest input genome size. Both fix
    // the load factor (bits per distinct k-mer) so the false-positive rate is the
    // design value rather than depending on a manually chosen --gsize.
    if (cfg.autoSize) {
        size_t kmerNum = 0, dbsize = 0, sbsize = 0;
        getCardinality(kmerNum, dbsize, sbsize, cfg.kmerLen, cfg.threads, refSet1);
        if (dbsize > 0) cfg.dbfSize = dbsize;
        std::cerr << PROGRAM ": ntCard cardinality F0=" << dbsize
                  << " -> dbfSize=" << cfg.dbfSize << "\n";
    } else if (cfg.autoGsize) {
        std::vector<std::string> allRefs(refSet1);
        allRefs.insert(allRefs.end(), refSet2.begin(), refSet2.end());
        cfg.dbfSize = estimateMaxGenomeSize(allRefs);
        std::cerr << PROGRAM ": largest input genome -> dbfSize=" << cfg.dbfSize << "\n";
    }
    {
        double load = static_cast<double>(cfg.nhash) / cfg.bits;  // h*n/m at n=dbfSize
        double fpr = std::pow(1.0 - std::exp(-load), cfg.nhash);
        std::cerr << PROGRAM ": bits=" << cfg.bits << ", dbfSize=" << cfg.dbfSize
                  << ", design FPR=" << fpr << "\n";
    }

    comparisonTable() = cfg.outfile;    // opened, and so emptied, as the comparison begins
    identifyDifference(cfg, refSet1, refSet2);

#ifdef _OPENMP
    std::cout << "Runtime(sec): " << std::setprecision(4) << std::fixed
              << omp_get_wtime() - sTime << "\n";
#endif
    return 0;
}