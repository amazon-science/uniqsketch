#ifndef COMPARESKETCHUTIL_HPP_
#define COMPARESKETCHUTIL_HPP_

#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <limits>
#include <sstream>

#include "SequenceUtil.hpp"
#include "BloomFilter.hpp"
#include "ntHashIterator.hpp"
#include "FileUtil.hpp"
#include "MemoryUtil.hpp"
#include "kseq_gz.h"

/**
 * Settings for one pairwise comparison run. Passed explicitly; see
 * UniqSketchConfig for why these are no longer file-scope globals.
 */
struct CompareSketchConfig {
    std::string outfile = "reference_similarity.tsv";   // output similarity filename
    unsigned threads = 1;                               // number of threads
    unsigned kmerLen = 81;                              // k-mer length

    // Bloom filter sizing
    unsigned bits = 16;                                 // bits per element
    unsigned nhash = 3;                                 // hash functions
    size_t dbfSize = 5000000;                           // element count (approx. largest genome size)
    bool autoSize = false;                              // --auto: size from an ntCard cardinality estimate
    bool autoGsize = false;                             // --auto-gsize: size from the largest input genome
    double targetFpr = 0.0;                             // --fpr: target false-positive rate (0 = use bits)

    // Memory
    size_t memBudgetGB = 64;                            // budget for caching refSet2 hashes; 0 = stream
};

/**
 * Bits per element that give a Bloom filter of `nhash` hash functions the
 * false-positive rate `fpr` when it holds the elements it was sized for:
 * FPR p = (1 - e^(-h/b))^h  =>  b = -h / ln(1 - p^(1/h)), rounded up. Not a finite
 * number when p^(1/h) is too small to be told from 0 beside 1 (p of 1.7e-49 or less
 * with three hash functions), and 0 when it cannot be told from 1 (the one double
 * below 1 with three hash functions, the 255 below 1 with 512).
 */
double fprBits(double fpr, unsigned nhash) {
    const double h = static_cast<double>(nhash);
    const double b = -h / std::log(1.0 - std::pow(fpr, 1.0 / h));
    return std::ceil(b);
}

/**
 * Option values no comparison can use. Returns an empty string, or what is wrong.
 *
 * -k 0 and -b 0 were taken as given and wrote a table with exit status 0. With
 * -k 0 a sequence counts one position more than it has bases and every one is
 * found, so every row says similarity 1. With -b 0 the filter is asked for no
 * bit: the blocked filter is then its smallest size, 16 KB, in which unrelated
 * phages come out at similarity 0.94, and the standard filter divides by zero
 * (exit status 136). -d 0 is no filter at all: every k-mer counts as found,
 * after ntHashIterator has written one hash value into an array of none
 * (AddressSanitizer: heap-buffer-overflow); while all hash values of a position
 * were kept it ended on a division by zero (exit status 136, an empty file).
 */
std::string unusableOptions(const CompareSketchConfig& cfg) {
    if (cfg.kmerLen < 1 || cfg.bits < 1 || cfg.nhash < 1) return "-k, -b and -d must be at least 1";
    // -g 0 asks for a filter of no element, so of no bit, as -b 0 does, and gave the
    // table of the smallest filter with exit status 0: two unrelated genomes of 40
    // and 31 kb at similarity 0.14 and 0.22, where the default size gives 0 (the
    // standard filter: exit status 136). It is refused beside --auto and
    // --auto-gsize too, which would have replaced it, as -b 0 is beside --fpr.
    if (cfg.dbfSize < 1) return "-g must be at least 1";
    // The bits per element are -b, or what --fpr asks for (fprBits). A rate that asks
    // for more than the field holds (3.4e-28 or less with three hash functions) was
    // converted all the same: --fpr 1e-60 gave "0 bits/element", from an infinite
    // number, and with it the table of the -b 0 that the line above refuses. So did
    // a rate too close to 1 for the formula (--fpr 0.9999999999999999), which is
    // written with the 16 digits that tell it from 1.
    size_t bits = cfg.bits;
    if (cfg.targetFpr > 0.0 && cfg.targetFpr < 1.0) {
        const double asked = fprBits(cfg.targetFpr, cfg.nhash);
        std::ostringstream what;
        if (asked == 0.0) {
            what << "--fpr " << std::setprecision(16) << cfg.targetFpr << " gives 0 bits per element with -d "
                 << cfg.nhash << ": the rate is too close to 1";
            return what.str();
        }
        if (!(asked >= 1.0 && asked <= static_cast<double>(UINT_MAX))) {
            what << "--fpr " << cfg.targetFpr << " asks for more than " << UINT_MAX << " bits per element with -d "
                 << cfg.nhash;
            return what.str();
        }
        bits = static_cast<size_t>(asked);
    }
    // A LIST1 genome's filter has that many bits for each of -g elements. A product
    // beyond a size_t wrapped: -g 1152921504606846976 at 16 bits was a filter of no
    // bits. One within 511 of that limit wrapped where the blocked filter rounds its
    // bits up to blocks of 512 (-g 1152921504606846945 at 16 bits; the standard
    // filter rounds up to bytes). Either was the smallest filter, 16 KB, and wrote
    // its table with exit status 0.
    if (cfg.dbfSize > (std::numeric_limits<size_t>::max() - 511) / bits) {
        std::ostringstream what;
        what << "-g " << cfg.dbfSize << " at " << bits << (bits == 1 ? " bit" : " bits")
             << " per element is more bits than a filter can have";
        return what.str();
    }
    return std::string();
}

/**
 * Load all k-mer hashes from a FASTA/FASTA.gz reference into a vector.
 * Each entry stores nhash hash values for one k-mer.
 *
 * identifyDifference no longer goes through this function and the two after it
 * (see loadLeadingHashes); with loadBloomFilter and checkBloomFilter they are
 * what the unit tests hold its counts to.
 *
 * @param fPath  Path to a reference file (plain or gzipped).
 * @param nhash  Number of hash functions.
 * @param kmerLen  K-mer length.
 * @return Vector of hash value arrays (flattened: nhash values per k-mer).
 */
std::vector<uint64_t> loadKmerHashes(const std::string& fPath,
                                     unsigned nhash, unsigned kmerLen) {
    std::vector<uint64_t> hashes;
    gzFile fp = gzopen(fPath.c_str(), "r");
    kseq_t* ks = kseq_init(fp);
    while (kseq_read(ks) >= 0) {
        std::string seq(ks->seq.s, ks->seq.l);
        ntHashIterator itr(seq, nhash, kmerLen);
        while (itr != itr.end()) {
            const uint64_t* hVec = *itr;
            for (unsigned h = 0; h < nhash; h++) {
                hashes.push_back(hVec[h]);
            }
            ++itr;
        }
    }
    kseq_destroy(ks);
    gzclose(fp);
    return hashes;
}

/**
 * Insert precomputed k-mer hashes into a Bloom filter.
 *
 * @param hashes  Flattened hash array (nhash values per k-mer).
 * @param nhash  Number of hash functions.
 * @param dbFilter  Bloom filter to populate.
 */
void loadBloomFilterFromHashes(const std::vector<uint64_t>& hashes,
                               unsigned nhash, BloomFilter& dbFilter) {
    for (size_t i = 0; i < hashes.size(); i += nhash) {
        dbFilter.insert(&hashes[i]);
    }
}

/**
 * Check precomputed k-mer hashes against a Bloom filter.
 *
 * @param hashes  Flattened hash array (nhash values per k-mer).
 * @param nhash  Number of hash functions.
 * @param dbFilter  Bloom filter to query against.
 * @param countAll  Total number of k-mers (output).
 * @param countUnique  Number of k-mers not found in BF (output).
 * @return Similarity rate (fraction of k-mers found in BF).
 */
double checkBloomFilterFromHashes(const std::vector<uint64_t>& hashes,
                                  unsigned nhash, const BloomFilter& dbFilter,
                                  size_t& countAll, size_t& countUnique) {
    countAll = hashes.size() / nhash;
    countUnique = 0;
    for (size_t i = 0; i < hashes.size(); i += nhash) {
        if (!dbFilter.contains(&hashes[i])) {
            ++countUnique;
        }
    }
    if (countAll == 0) return 0.0;
    return static_cast<double>(countAll - countUnique) / countAll;
}

/**
 * Load k-mers from a FASTA reference directly into a Bloom filter, reading the
 * file once and not retaining the hashes. Used by the unit tests.
 */
void loadBloomFilter(const CompareSketchConfig& cfg, const std::string& fPath, BloomFilter& dbFilter) {
    auto hashes = loadKmerHashes(fPath, cfg.nhash, cfg.kmerLen);
    loadBloomFilterFromHashes(hashes, cfg.nhash, dbFilter);
}

/**
 * Check a FASTA reference's k-mers against a Bloom filter, reading the file once
 * and not retaining the hashes. Used by the unit tests.
 */
double checkBloomFilter(const CompareSketchConfig& cfg, const std::string& fPath, const BloomFilter& dbFilter,
                        size_t& countAll, size_t& countUnique) {
    auto hashes = loadKmerHashes(fPath, cfg.nhash, cfg.kmerLen);
    return checkBloomFilterFromHashes(hashes, cfg.nhash, dbFilter, countAll, countUnique);
}

/**
 * Sort hash values ascending: an LSD radix sort, one byte a pass. The 5 M k-mer
 * positions of an E. coli genome take it 0.12 s (0.15 s when eight threads sort
 * at once), std::sort 0.33 s (0.34 s).
 *
 * @param hashes  Values to sort, in place.
 * @param scratch  The sort's second array, resized as needed; a caller that sorts
 *                 many vectors passes the same one so that it is allocated once.
 */
void sortHashes(std::vector<uint64_t>& hashes, std::vector<uint64_t>& scratch) {
    const size_t n = hashes.size();
    if (n < 2) return;
    scratch.resize(n);
    size_t count[8][256] = {};
    for (size_t i = 0; i < n; i++)
        for (unsigned d = 0; d < 8; d++) count[d][(hashes[i] >> (8 * d)) & 255]++;
    uint64_t* from = hashes.data();
    uint64_t* to = scratch.data();
    for (unsigned d = 0; d < 8; d++) {
        size_t next = 0;
        for (unsigned v = 0; v < 256; v++) {
            const size_t c = count[d][v];
            count[d][v] = next;
            next += c;
        }
        for (size_t i = 0; i < n; i++) to[count[d][(from[i] >> (8 * d)) & 255]++] = from[i];
        std::swap(from, to);
    }
    // Eight passes: the sorted values are back in `hashes`.
}

/**
 * A reference as the comparison reads it, kseq over zlib, with what the two leave
 * unsaid. kseq passes over whatever stands before the first header line, and ends
 * a file like a complete one when zlib could not read it to its end; zlib hands
 * over what a gzip stream cut short still held and says so only when asked. The
 * comparison asked neither, so with exit status 0:
 *   - a gzip reference cut to half its bytes was a shorter genome (19 030 k-mer
 *     positions of a 40 kb genome's 39 920, at similarity 1 to the whole one);
 *   - a file without a header line was a genome without k-mers, and one with
 *     sequence before its first header lost that sequence;
 *   - a genome without a k-mer of length k (shorter than k, empty, only N) got
 *     rows of zeros, similarity 0 to every genome, itself included, and nothing
 *     was said of it.
 * uniqsketch stops on the first (scanFasta) and warns of the last; so does the
 * comparison now (defect, noKmer): the file without a k-mer is the genome of no
 * k-mer positions it reads as, and its rows are what they were.
 */
struct ReferenceFile {
    std::string path;
    gzFile fp;
    kseq_t* ks;
    int first = -1;             // the first character that is no white space, byte order mark or comment; -1: none
    size_t firstLine = 1;       // the line it stands in
    int64_t last = 0;           // what kseq_read returned last
    size_t records = 0;         // sequences read
    size_t longest = 0;         // bases of the longest of them

    explicit ReferenceFile(const std::string& fPath) : path(fPath), fp(gzopen(fPath.c_str(), "r")) {
        // What the file starts with is asked of zlib before kseq skips to the first
        // '>' or '@' wherever it stands. What holds no sequence is passed over, as
        // kseq passes over it and as these files were compared before: white space,
        // a UTF-8 byte order mark, and comment lines, which begin with ';' (the
        // comment line of the original FASTA format) or with '#'. A comment is
        // passed over to the end of its line, a '>' or '@' in it included. The
        // character of a header line is handed back for kseq to find.
        if (fp) {
            first = gzgetc(fp);
            for (;;) {
                if (first == ';' || first == '#') {
                    while (first != -1 && first != '\n') first = gzgetc(fp);
                } else if (first == 0xEF) {
                    if (gzgetc(fp) != 0xBB || gzgetc(fp) != 0xBF) break;
                    first = gzgetc(fp);
                } else if (first != -1 && std::isspace(first)) {
                    if (first == '\n') ++firstLine;
                    first = gzgetc(fp);
                } else {
                    break;
                }
            }
            if (first == '>' || first == '@') gzungetc(first, fp);
        }
        ks = kseq_init(fp);
    }
    ~ReferenceFile() {
        kseq_destroy(ks);
        if (fp) gzclose(fp);
    }
    ReferenceFile(const ReferenceFile&) = delete;
    ReferenceFile& operator=(const ReferenceFile&) = delete;

    /** The next sequence into ks->seq; false at the end of the file and where reading stopped. */
    bool next() {
        last = kseq_read(ks);
        if (last < 0) return false;
        ++records;
        longest = std::max(longest, static_cast<size_t>(ks->seq.l));
        return true;
    }

    /**
     * Once next() has returned false: an empty string, or why the file cannot be
     * compared, the file named: it could not be opened or read to its end, or text
     * stands before its first header line.
     */
    std::string defect() const {
        if (!fp) return path + ": cannot be opened";
        // kseq_read ends on -1 at the end of the file, -2 on a FASTQ record without
        // (all of) its quality line, -3 on a read error; zlib ends a gzip stream cut
        // short like a complete one and keeps the error for gzerror, which has to be
        // asked twice for a stream cut where kseq's buffer was full (gzErrorAtEnd).
        int zcode = Z_OK;
        const char* zmsg = gzErrorAtEnd(fp, &zcode);
        const bool zfailed = zcode != Z_OK && zcode != Z_STREAM_END;
        if (last != -1 || zfailed) {
            std::string what = zfailed && zmsg && *zmsg ? std::string(zmsg) :
                               last == -2 ? std::string("incomplete or malformed FASTQ record") : std::string("read error");
            if (what.find(path) != 0) what = path + ": " + what;       // zlib's message names the file itself
            return what + " (truncated or corrupt file?)";
        }
        // Text that kseq would pass over on its way to the first '>' or '@': sequence
        // that lost its header line, or a file that is not FASTA. Its first character
        // is shown, by its value when it cannot be seen.
        if (first != -1 && first != '>' && first != '@') {
            char shown[8];
            if (first > 0x20 && first < 0x7F) std::snprintf(shown, sizeof shown, "'%c'", first);
            else std::snprintf(shown, sizeof shown, "0x%02X", static_cast<unsigned>(first) & 0xFFu);
            return path + ": text before the first header line: line " + std::to_string(firstLine) + " starts with " +
                   shown + ", not '>' (sequence without its header line, or not a FASTA file?)";
        }
        return std::string();
    }

    /**
     * Once next() has returned false and defect() is empty: an empty string, or that
     * the file holds no k-mer of length kmerLen, the file named, with what it holds
     * instead. Such a file is compared, as the genome of no k-mer positions it is
     * (0 positions and similarity 0 in every row of it), and is warned of, as
     * uniqsketch warns of the same file; what is not FASTA is told by defect().
     *
     * @param anyKmer  A sequence of the file held a k-mer of length kmerLen.
     */
    std::string noKmer(bool anyKmer, unsigned kmerLen) const {
        if (anyKmer) return std::string();
        std::string what = path + ": no k-mer of length " + std::to_string(kmerLen);
        if (records == 0) return what + " (no sequence)";
        what += " (" + std::to_string(records) + " sequence(s), the longest of " + std::to_string(longest) + " bases";
        if (longest >= kmerLen) what += ", none with " + std::to_string(kmerLen) + " bases A, C, G or T in a row";
        return what + ")";
    }
};

/**
 * The leading hash of every k-mer position of a reference, in file order: hVal[0]
 * of ntHashIterator, the canonical ntHash, one value per position, so a k-mer that
 * occurs m times in the reference is m values. This is what the comparison caches
 * of a refSet2 genome. The other nhash - 1 values of a k-mer are functions of the
 * leading one (NTE64) and are derived when the filter is probed
 * (BloomFilter::countAbsent), so a position takes 8 bytes whatever nhash is.
 *
 * @param fPath  Path to a reference file (plain or gzipped).
 * @param kmerLen  K-mer length.
 * @param defect  Gets why the file cannot be compared (ReferenceFile::defect), or an
 *                empty string. What is returned of such a file is not its genome.
 * @param warning  Gets that a file that can be compared holds no k-mer of length
 *                 kmerLen (ReferenceFile::noKmer), or an empty string. What is
 *                 returned of such a file is its genome: no position.
 * @return Leading hash values, one per k-mer position.
 */
std::vector<uint64_t> loadLeadingHashes(const std::string& fPath, unsigned kmerLen, std::string& defect,
                                        std::string& warning) {
    std::vector<uint64_t> hashes;
    // The file's bytes, an upper bound of its k-mer positions. Grown by doubling
    // instead, the vector of a 5 Mb genome took 0.18 s to fill where it takes
    // 0.06 s, with eight threads loading at once (0.08 and 0.05 s with one).
    hashes.reserve(uncompressedSize(fPath));
    ReferenceFile ref(fPath);
    while (ref.next()) {
        std::string seq(ref.ks->seq.s, ref.ks->seq.l);
        for (ntHashIterator itr(seq, 1, kmerLen); itr != itr.end(); ++itr) {
            hashes.push_back((*itr)[0]);
        }
    }
    defect = ref.defect();
    warning = defect.empty() ? ref.noKmer(!hashes.empty(), kmerLen) : std::string();
    return hashes;
}

/**
 * Insert every k-mer of a reference into a Bloom filter as the file is read; no
 * hash is kept. The filter gets the bits loadBloomFilter sets. It must be the
 * calling thread's own: the inserts are plain stores (insert_exclusive).
 *
 * @param fPath  Path to a reference file (plain or gzipped).
 * @param dbFilter  Bloom filter to populate; its hash number and k-mer size are used.
 * @param defect  Gets why the file cannot be compared (ReferenceFile::defect), or an
 *                empty string. The filter then holds what was read of such a file.
 * @param warning  Gets that a file that can be compared holds no k-mer of the
 *                 filter's length (ReferenceFile::noKmer), or an empty string. The
 *                 filter is then as empty as the genome.
 */
void insertReference(const std::string& fPath, BloomFilter& dbFilter, std::string& defect, std::string& warning) {
    ReferenceFile ref(fPath);
    bool anyKmer = false;
    while (ref.next()) {
        std::string seq(ref.ks->seq.s, ref.ks->seq.l);
        ntHashIterator itr(seq, dbFilter.getHashNum(), dbFilter.getKmerSize());
        anyKmer = anyKmer || itr != itr.end();
        for (; itr != itr.end(); ++itr) {
            dbFilter.insert_exclusive(*itr);
        }
    }
    defect = ref.defect();
    warning = defect.empty() ? ref.noKmer(anyKmer, dbFilter.getKmerSize()) : std::string();
}

/**
 * The similarity column: the fraction of countAll k-mers that were found, 0 for a
 * reference without k-mers.
 */
double similarityRate(size_t countAll, size_t countUnique) {
    if (countAll == 0) return 0.0;
    return static_cast<double>(countAll - countUnique) / countAll;
}

/**
 * Check a reference's k-mers, given by their leading hashes (loadLeadingHashes
 * with the filter's k-mer size, in any order), against a Bloom filter. The numbers
 * are those of checkBloomFilterFromHashes on the same reference.
 *
 * @param leading  Leading hash value of every k-mer position.
 * @param dbFilter  Bloom filter to query against.
 * @param countAll  Total number of k-mers (output).
 * @param countUnique  Number of k-mers not found in BF (output).
 * @return Similarity rate (fraction of k-mers found in BF).
 */
double checkBloomFilterFromLeading(const std::vector<uint64_t>& leading, const BloomFilter& dbFilter,
                                   size_t& countAll, size_t& countUnique) {
    countAll = leading.size();
    countUnique = dbFilter.countAbsent(leading.data(), leading.size());
    return similarityRate(countAll, countUnique);
}

/**
 * The refSet2 genomes identifyDifference caches at a time: as many as fit the
 * budget, at least one, at most all of them. A genome counts 8 bytes per byte
 * of the largest refSet2 file: one hash value per k-mer position, and a file
 * holds no more positions than bytes. The hash number does not enter: while all
 * hash values of a position were kept a genome counted 8 bytes for each hash
 * function, and the default 64 GB held 572 genomes of 5 000 000 bytes where it
 * holds 1 717.
 *
 * @param memBudgetGB  Budget for the cached hashes, in GB; 0 = one genome at a time.
 * @param largestGenome  Bytes of the largest refSet2 file (estimateMaxGenomeSize).
 * @param genomes  Number of refSet2 genomes.
 * @return Genomes per batch.
 */
size_t refSet2BatchSize(size_t memBudgetGB, size_t largestGenome, size_t genomes) {
    const size_t hashPerGenome = std::max<size_t>(1, largestGenome) * sizeof(uint64_t);
    const size_t memBudget = memBudgetGB * 1024ULL * 1024 * 1024;
    return std::min(std::max<size_t>(1, memBudget / hashPerGenome), genomes);
}

/**
 * The table (-o) of the comparison, from the moment it is opened; empty until then.
 * One for the process: the ending for want of memory (emptyTable) is taken where a
 * request fails, or by std::terminate's handler, which has nothing else of the run.
 */
inline std::string& comparisonTable() {
    static std::string table;
    return table;
}

/**
 * What a comparison that ends for want of memory takes back (endOnMemoryFailure):
 * the rows it has written. The table is left without a row, as it is for a
 * reference that cannot be compared (identifyDifference, stopOnDefects), so that
 * what is found beside the error is not a table cut short. truncate() empties a
 * regular file and fails on anything else, which stays as it is.
 */
inline void emptyTable() {
    if (comparisonTable().empty()) return;
    const bool emptied = truncate(comparisonTable().c_str(), 0) == 0;
    (void)emptied;
}

/**
 * What is said of a thread's filter that the machine has no memory for
 * (filterOrEnd): its size, what the size comes from, and what would need less.
 * Every thread of the comparison has a filter of its own, of the bits per element
 * (-b, or what --fpr asks for) for each of the elements it is sized for (-g, or
 * what --auto and --auto-gsize put in its place).
 */
inline std::string filterOfComparison(const CompareSketchConfig& cfg, size_t bits) {
    return "the Bloom filter that each thread has (" + megabytes(bits / 8) + ": " + std::to_string(cfg.bits) +
           " bits per element, -b or --fpr, for " + std::to_string(cfg.dbfSize) + " elements, -g, --auto or --auto-gsize; "
           "threads, -t: " + std::to_string(cfg.threads) + "); fewer bits per element, fewer elements or fewer threads "
           "need less";
}

/**
 * Pairwise similarity between two reference sets (M x N), under a memory budget.
 *
 * refSet2 is cached in batches sized to fit cfg.memBudgetGB, and refSet1 is
 * streamed (loaded per entry, per batch). This one function spans the whole
 * memory/speed range:
 *   - a budget large enough to hold all of refSet2 -> a single batch, so every
 *     file is read once (M+N reads: fastest, highest memory);
 *   - cfg.memBudgetGB == 0 (or a genome bigger than the budget) -> batch size 1,
 *     i.e. one refSet2 genome cached at a time -> M x N reads (lowest memory).
 * The --low-mem flag is simply an alias for memBudgetGB == 0. The table is the
 * same file for any budget and any number of threads; only the memory/I/O
 * profile changes.
 *
 * Rows are written in list order, refSet1 outer and refSet2 inner, which is the
 * order one thread and one batch always gave. They used to be written as they
 * were computed: batch after batch, so the budget decided the order, and within
 * a batch as the threads finished, so two runs of one command on several
 * threads could give two files. A refSet1 genome's counts are now kept until the
 * genomes before it are written. With one batch that is a few genomes' rows at
 * a time; with several batches a genome is complete only in the last one, and
 * the counts of every pair are held until then, 8 bytes each (0.24 GB for
 * 5 493 x 5 493), beside the budget. No row is written before the last batch,
 * so a run with several batches that is stopped earlier leaves an empty file,
 * where it used to leave the rows of the batches done.
 *
 * What is cached of a refSet2 genome is the leading hash of each k-mer position
 * (loadLeadingHashes), 8 bytes a position, and a genome is checked with one call
 * of BloomFilter::countAbsent; a refSet1 genome goes into its thread's filter as
 * its file is read (insertReference). Before, both were held as all nhash values
 * of every position, 24 bytes a position at the default, and each position was
 * checked with BloomFilter::contains.
 *
 * The batch size is derived from a per-genome hash-memory estimate
 * (largest input genome x 8 bytes), independent of the Bloom-filter
 * sizing, so --auto (which sets dbfSize to the whole-set cardinality) does not
 * distort it.
 *
 * @param refSet1  List of references in the first set.
 * @param refSet2  List of references in the second set.
 */
void identifyDifference(const CompareSketchConfig& cfg, const std::vector<std::string>& refSet1,
                        const std::vector<std::string>& refSet2) {
    std::vector<std::string> names1(refSet1.size());
    std::vector<std::string> names2(refSet2.size());
    for (unsigned i = 0; i < refSet1.size(); i++) names1[i] = getBaseId(refSet1[i]);
    for (unsigned j = 0; j < refSet2.size(); j++) names2[j] = getBaseId(refSet2[j]);

    std::ofstream simOut(cfg.outfile);
    simOut << "ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity\n";

    size_t bfBits = cfg.bits * cfg.dbfSize;

    // Per-genome hash-memory estimate (bases ~ k-mers), independent of BF sizing.
    const size_t batchSize = refSet2BatchSize(cfg.memBudgetGB, estimateMaxGenomeSize(refSet2), refSet2.size());

    std::cerr << "comparesketch: " << refSet1.size() << " x " << refSet2.size()
              << " pairwise, refSet2 batch=" << batchSize << "/" << refSet2.size()
              << " (budget " << cfg.memBudgetGB << " GB)\n";

    // Ascending leading hashes make a genome's probes walk the blocked filter front
    // to back, its block being chosen by the leading hash. Sorting takes 0.12 s a
    // genome and is made from two refSet1 genomes on. With the default filter
    // (10 MB) alone in a 32 MB cache, on one thread, it saves 15.6 ms a pair
    // (12.1 ms for the k-mers of a 5 Mb genome where the file's order takes
    // 27.7 ms, BlockedBloomFilter::countAbsent) and pays only from eight genomes
    // on: 2 x 16 E. coli take 3.4 s sorted and 2.0 s in file order, 4 x 16 4.0
    // and 3.1 s, 7 x 16 4.9 and 4.7 s. With one hash function, where one value a
    // position was stored before as well, the sorted run is slower than the run
    // before below seven genomes (-d 1: 2 x 16 take 3.2 s for 2.1 s, 4 x 16 3.5 s
    // for 2.9 s, 7 x 16 4.0 s either way). A filter that is not in the cache makes
    // the probes in the file's order cost more than those on the stored values
    // did before, and the sort pays from two genomes on. One thread with 80 MB
    // (-b 128): 2 x 16 take 3.9 s sorted and 5.4 s in file order (6.5 s before),
    // 7 x 16 6.5 and 16.4 s (15.1); with the default filter and eight threads on
    // the eight cores of one 32 MB cache 7 x 120 take 5.6 and 15.2 s (15.7 s
    // before). One refSet1 genome is probed in file order, the sort costing more
    // than one genome's probes save on one thread; with 80 MB (-b 128) and eight
    // threads that run is slower than before (1 x 120: 15.7 s for 14.7 s), with
    // 40 MB (-b 64) it is not (12.1 s for 12.8 s). The standard filter has no such
    // order to offer and keeps the file's.
    const bool sorted = BloomFilter::kPartitioned && refSet1.size() >= 2;

    // The k-mer positions of every refSet2 genome and, for each refSet1 genome whose
    // rows are not written yet, the positions of every refSet2 genome not found in it.
    std::vector<size_t> countAll(refSet2.size(), 0);
    std::vector<std::vector<size_t>> countUnique(refSet1.size());
    std::vector<char> complete(refSet1.size(), 0);
    size_t nextRow = 0;     // the first refSet1 genome whose rows are not written

    // A reference that can be compared and holds no k-mer of length k
    // (ReferenceFile::noKmer) is the genome of no k-mer positions it reads as, and
    // its rows are what every such reference got: 0 positions and similarity 0 as a
    // refSet2 genome, every position of the other genome absent and similarity 0 as
    // a refSet1 genome. It is named once on stderr, as uniqsketch names such a file,
    // with the others of its list in list order, once the loop that read it is over:
    // a refSet2 genome when its batch is loaded, a refSet1 genome, which is read once
    // a batch, in the first batch.
    auto warnOf = [](const std::vector<std::string>& warnings) {
        for (const std::string& warning : warnings) {
            if (!warning.empty()) std::cerr << "Warning: " << warning << "; its rows have similarity 0\n";
        }
    };

    // A reference that cannot be compared (ReferenceFile::defect) ends the run with
    // exit status 1 once the loop that read it is over: every such file the loop met
    // is named, in list order. A file is met when it is read: a refSet2 genome when
    // its batch is loaded, with several batches after the batches before it were
    // compared, and a refSet1 genome when its turn comes. The table is left without
    // a row when it is a regular file, so that what is found beside the error is not
    // a table cut short: with one batch the rows of the refSet1 genomes before the
    // file are written by then. They stay where the table is a pipe (-o /dev/stdout),
    // which cannot be emptied; no row of the file itself is written.
    auto stopOnDefects = [&](const std::vector<std::string>& defects) {
        bool any = false;
        for (const std::string& defect : defects) {
            if (defect.empty()) continue;
            std::cerr << "Error: " << defect << "\n";
            any = true;
        }
        if (!any) return;
        simOut.close();
        // truncate() empties a regular file and fails on anything else, which stays as
        // it is. The path is not opened again: a named pipe would wait for a reader.
        const bool emptied = truncate(cfg.outfile.c_str(), 0) == 0;
        (void)emptied;
        exit(EXIT_FAILURE);
    };

    // Process refSet2 in batches that fit the budget; stream refSet1 within each.
    for (size_t bStart = 0; bStart < refSet2.size(); bStart += batchSize) {
        size_t bEnd = std::min(bStart + batchSize, refSet2.size());
        size_t bCount = bEnd - bStart;
        const bool lastBatch = bEnd == refSet2.size();

        std::vector<std::vector<uint64_t>> batchHashes(bCount);
        std::vector<std::string> defects2(bCount);           // per genome of the batch: why it cannot be compared
        std::vector<std::string> warnings2(bCount);          // per genome of the batch: that it holds no k-mer
        #pragma omp parallel
        {
            std::vector<uint64_t> scratch;                   // the sort's second array, one per thread
            #pragma omp for schedule(dynamic)
            for (size_t b = 0; b < bCount; b++) {
                batchHashes[b] = loadLeadingHashes(refSet2[bStart + b], cfg.kmerLen, defects2[b], warnings2[b]);
                if (sorted) sortHashes(batchHashes[b], scratch);
            }
        }
        warnOf(warnings2);
        stopOnDefects(defects2);
        for (size_t b = 0; b < bCount; b++) countAll[bStart + b] = batchHashes[b].size();

        // Per refSet1 genome: why it cannot be compared, and that it holds no k-mer.
        // Once one cannot be compared, the genomes not yet started are passed over;
        // the ones being read are finished.
        std::vector<std::string> defects1(refSet1.size());
        std::vector<std::string> warnings1(refSet1.size());
        bool unusable = false;

        #pragma omp parallel
        {
            // A filter the machine has no memory for ends the run here, on the thread
            // that asked: the exception cannot leave the region, and unhandled it was
            // an abort (-b 2147483647: "terminate called after throwing an instance
            // of 'std::bad_alloc'"). No row has been written by then.
            BloomFilter dbFilter = filterOrEnd<BloomFilter>(bfBits, cfg.nhash, cfg.kmerLen, filterOfComparison(cfg, bfBits));
            unsigned char* filterPtr = dbFilter.getFilter();
            size_t filterBytes = dbFilter.sizeBytes();   // the allocation: the blocked filter rounds up

            #pragma omp for schedule(dynamic)
            for (unsigned i = 0; i < refSet1.size(); i++) {
                bool stop;
                #pragma omp atomic read
                stop = unusable;
                if (stop) continue;
                std::memset(filterPtr, 0, filterBytes);
                insertReference(refSet1[i], dbFilter, defects1[i], warnings1[i]);
                if (!defects1[i].empty()) {
                    #pragma omp atomic write
                    unusable = true;
                    continue;
                }

                // One thread at a time has genome i, in every batch.
                std::vector<size_t>& unique = countUnique[i];
                if (unique.empty()) unique.resize(refSet2.size());
                for (size_t b = 0; b < bCount; b++) {
                    size_t all = 0;     // the genome's positions, in countAll since its batch was loaded
                    checkBloomFilterFromLeading(batchHashes[b], dbFilter, all, unique[bStart + b]);
                }
                if (!lastBatch) continue;

                // Genome i is complete: write every complete genome from the first
                // unwritten one on, and stop at the first that is still running.
                #pragma omp critical(simout)
                {
                    complete[i] = 1;
                    for (; nextRow < refSet1.size() && complete[nextRow]; ++nextRow) {
                        std::vector<size_t>& done = countUnique[nextRow];
                        for (size_t j = 0; j < refSet2.size(); j++) {
                            simOut << names2[j] << "\t" << names1[nextRow]
                                   << "\t" << done[j] << "\t" << countAll[j]
                                   << "\t" << similarityRate(countAll[j], done[j]) << "\n";
                        }
                        std::vector<size_t>().swap(done);
                    }
                }
            }
        }
        if (bStart == 0) warnOf(warnings1);
        stopOnDefects(defects1);
    }
    simOut.close();
    if (!simOut) {
        std::cerr << "Error: could not write " << cfg.outfile << "\n";
        exit(EXIT_FAILURE);
    }
}

#endif // COMPARESKETCHUTIL_HPP_
