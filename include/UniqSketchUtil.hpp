#ifndef UNIQSKETCHUTIL_HPP_
#define UNIQSKETCHUTIL_HPP_

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "SequenceUtil.hpp"
#include "FileUtil.hpp"
#include "BloomFilter.hpp"
#include "ntHashIterator.hpp"

/**
 * Settings for one index build.
 *
 * Passed explicitly to every function that needs it. Previously these lived in a
 * mutable `namespace opt` defined in this header, which meant three things: no
 * two *Util headers could be included in one translation unit (each defined the
 * same names), no function could be tested under two settings in one process,
 * and the tree path had to save and restore nine globals around every level
 * because buildSketch mutated one of them as a side effect. A value type fixes
 * all three: copy it, change the copy, pass the copy.
 */
struct UniqSketchConfig {
    // Inputs and outputs
    std::string outdir = "outdir_uniqsketch";           // dir for per-reference unique k-mer candidates
    std::string refstat = "db_uniq_count.tsv";          // unique k-mer stat filename
    std::string outfile = "sketch_uniq.tsv";            // output sketch filename
    unsigned numRef = 0;                                // number of references in the universe

    // Core parameters
    unsigned threads = 1;                               // number of threads
    unsigned kmerLen = 81;                              // k-mer length
    int sketchnum = 100;                                // signatures per reference (-c)

    // Bloom filters
    unsigned bits = 128;                                // bits per element
    unsigned nhash1 = 5;                                // hashes, distinct BF
    unsigned nhash2 = 5;                                // hashes, solid BF
    size_t dbfSize = 0;                                 // distinct BF element count (from ntCard)
    size_t sbfSize = 0;                                 // solid BF element count (from ntCard)

    // Signature filters
    unsigned kRange = 5;                                // k'-mer spectrum range for the entropy filter
    double entropyThreshold = 0.65;                     // low-complexity threshold (fraction of max entropy)
    unsigned minMargin = 1;                             // min Hamming distance to other references (1 = off)
    unsigned maxHomopolymer = 0;                        // max homopolymer run in a signature (0 = off)
    unsigned runMargin = 0;                             // --run-margin: shortest run whose misreading by one base is guarded against (0 = off; hasRunNeighbour)
    bool strictMargin = false;                          // --min-margin is a hard requirement (no fallback)
    bool circular = false;                              // --circular: references are circular molecules
    bool keepCandidates = true;                         // false with --discard-candidates: remove each candidate file once selected from
    // Build context, for messages only (set by uniqsketch.cpp): whether this sketch
    // is part of a --tree build, and which coarse level it is for ("tree level N";
    // empty for the leaf sketch and for a flat build).
    bool treeBuild = false;
    std::string levelLabel;

    // Derived Bloom-filter bit sizes.
    size_t m1() const { return static_cast<size_t>(bits) * dbfSize; }
    size_t m2() const { return static_cast<size_t>(bits) * sbfSize; }

    /**
     * Maximum aggregate entropy A_K for a signature of length kmerLen: 2k' for
     * k' <= 3 (all 4^k' k'-mers can appear), log2(kmerLen - k' + 1) beyond that
     * (bounded by the number of k'-mer positions). Was previously accumulated into
     * a global by buildSketch, which is why the tree path had to snapshot it.
     */
    double maxEntropy() const {
        double e = 12.0;                                // 2 + 4 + 6 for k' = 1, 2, 3
        for (unsigned i = 4; i <= kRange; i++) e += std::log2(kmerLen - i + 1);
        return e;
    }

    /**
     * The largest aggregate entropy a signature of kmerLen bases can have, for a
     * kmerLen above kRange. A spectrum of n = kmerLen - k' + 1 k'-mers has its
     * largest entropy when the counts of the 4^k' possible ones are as equal as
     * they can be: log2(n) while n is at most 4^k', and beyond that the entropy of
     * 4^k' counts that are n / 4^k' rounded down or up. This is the sum of the five.
     *
     * maxEntropy(), the A_K the aggregate is divided by, is above it: its 2k' for
     * k' <= 3 is reached only where n is a multiple of 4^k', and its log2(n) for
     * k' = 4 and 5 only up to n = 256 and 1024. So the rate that lowComplexity
     * holds against the threshold is at most highestEntropy() / maxEntropy(), to
     * the rounding of its sums, and a threshold past that refuses every k-mer
     * (entropyThresholdDefect): 0.6051 at k = 6, 0.6700 at 7, 0.9457 at 31, 0.9969
     * at 81, 0.9963 to 0.99999 from 64 to 260, 0.9384 at 1000, and below 0.65
     * again from k = 138254.
     */
    double highestEntropy() const {
        double e = 0.0;
        for (unsigned i = 1; i <= kRange; i++) {
            const uint64_t n = static_cast<uint64_t>(kmerLen) - i + 1, bins = uint64_t(1) << (2 * i);
            e += std::log2(static_cast<double>(n));
            if (n <= bins) continue;
            const uint64_t low = n / bins, more = n % bins;         // `more` counts of low + 1, the others of low
            const double sum = static_cast<double>(bins - more) * low * std::log2(static_cast<double>(low)) +
                               static_cast<double>(more) * (low + 1) * std::log2(static_cast<double>(low + 1));
            e -= sum / static_cast<double>(n);
        }
        return e;
    }
};

/**
 * What is said of a reference in which sequence precedes the first header line:
 * line `lineNo` (from 1) is its first line that holds text and begins with the
 * byte `first`, which is not '>'. A byte outside the visible ASCII range is given
 * by its value: a byte-order mark before the '>' (0xEF) and a blank cannot be
 * seen in the file.
 */
inline std::string noHeaderLine(const std::string& fPath, size_t lineNo, char first) {
    const unsigned byte = static_cast<unsigned char>(first);
    char shown[8];
    if (byte > 0x20 && byte < 0x7f) std::snprintf(shown, sizeof shown, "'%c'", first);
    else std::snprintf(shown, sizeof shown, "0x%02X", byte);
    return fPath + ": sequence precedes the first header line: line " + std::to_string(lineNo) + " starts with " +
           shown + ", not '>' (not FASTA, or the first header line is missing?)";
}

/**
 * What may stand before the first header line of a reference and is no sequence: an
 * empty line, a line of blanks and tabs, and a comment line, whose first character
 * after blanks is ';' (the comment line of the original FASTA format) or '#'.
 * comparesketch passes over the same before a file's first header (ReferenceFile),
 * and b7a7892 indexed a file behind one such line as the file without it.
 */
inline bool passedOverBeforeHeader(const std::string& line) {
    const size_t text = line.find_first_not_of(" \t");
    return text == std::string::npos || line[text] == ';' || line[text] == '#';
}

/**
 * A line read before the first header line, as it counts: without a UTF-8
 * byte-order mark when it is the file's first line, and without the blanks that
 * stand before a '>'. kseq, through which the k-mers are counted and the tree is
 * clustered, finds that '>' as the header's; taken as it stands, the line named
 * the contig after its second byte on (two bytes of the mark and the '>').
 */
inline void trimBeforeHeader(std::string& line, bool firstLine) {
    if (firstLine && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    const size_t text = line.find_first_not_of(" \t");
    if (text != std::string::npos && text > 0 && line[text] == '>') line.erase(0, text);
}

/**
 * Walk a FASTA file contig by contig: fn(header, sequence). `header` is the
 * '>' line without the '>' and with spaces replaced by '_', the form the
 * sketch's contig column uses; `sequence` is the concatenation of the lines up
 * to the next '>' line, passed by non-const reference so a caller may move it.
 * Every scanner of a reference goes through this, so a position recorded by
 * one of them means the same base to all of them. The line handling is the one
 * the scanners had when each carried its own copy of the loop, kept exactly:
 * a header line of just ">" leaves the previous header in force, and an empty
 * line inside a record is skipped. A carriage return before the line feed is
 * part of the line ending (a FASTA written on Windows): left in, it sat inside
 * the sequence, so every k-mer spanning a line break was lost (all of them at
 * k = 81 with 60-column lines: the reference got no signatures) and every
 * position was shifted by the line breaks before it. The k-mer counts and the
 * tree's sketches, which read through kseq, never saw it.
 *
 * The first line that holds text must be a header line: a file in which sequence
 * precedes it (a FASTA that lost its first line, a FASTQ, bare sequence) is
 * refused, with a message and exit status 1. The first line used to be taken
 * for the header whatever it began with: it named the contig, less its first
 * byte, its k-mers were never indexed and every position was counted from the
 * second line, with exit status 0 (in a build of two references the contig
 * column of one was 107 bases of its sequence). Empty lines before that line
 * are read as they were, as a contig without a name and without sequence, and
 * so are an empty file and a file of header lines only. Lines of blanks and
 * comment lines before it (passedOverBeforeHeader) are read as empty lines are,
 * but for the name of that contig, which is the first line's less its first byte,
 * as it was; a byte-order mark and blanks before the first '>' are not part of
 * the header line (trimBeforeHeader).
 */
template <typename Fn>
inline void scanFasta(const std::string& fPath, Fn fn, unsigned padK = 0) {
    GzLineReader refFile(fPath);          // plain or gzip
    std::string line;
    auto getLine = [&refFile](std::string& l) {
        const bool more = refFile.getline(l);
        if (!l.empty() && l.back() == '\r') l.pop_back();
        return more;
    };
    // Sequence before the first header line. Refused as a file cut short is, at the
    // end of this function: one string, written once, and the exit taken here. The
    // scanners call this from inside parallel loops, where several of them may be
    // writing a message, and none of them has a way to hand an error on.
    auto noHeader = [&fPath, &line](size_t lineNo) {
        std::cerr << "Error: " + noHeaderLine(fPath, lineNo, line[0]) + "\n";
        exit(EXIT_FAILURE);
    };
    bool good = getLine(line);
    if (good) trimBeforeHeader(line, true);
    size_t lineNo = 1;                              // of `line`, until a line that holds text has been read
    bool headed = good && !passedOverBeforeHeader(line);    // a line that holds text has been read: a header line
    if (headed && line[0] != '>') noHeader(lineNo);
    std::string header = line.empty() ? std::string() : line.substr(1);
    std::replace(header.begin(), header.end(), ' ', '_');
    while (good) {
        std::string faSeq;
        good = getLine(line);
        if (good && !headed) trimBeforeHeader(line, false);
        while (good && line[0] != '>') {
            if (!headed) {                          // only lines that are passed over so far
                ++lineNo;
                if (!passedOverBeforeHeader(line)) noHeader(lineNo);
                line.clear();                       // nothing of such a line is sequence
            }
            faSeq += line;
            good = getLine(line);
            if (good && !headed) trimBeforeHeader(line, false);
        }
        headed = true;                              // the record ended at a header line, or the file has ended
        // Soft-masked (lower-case) sequence is sequence. get_canonical folds the
        // case only of a k-mer it reverse-complements, so a signature spanning a
        // case boundary was written with lower-case letters, which no read k-mer
        // equalled; upper-case here and every scanner sees one alphabet. A letter
        // a to z loses 32, any other byte value stays as it is. Written without a
        // branch so that the loop is vectorised as make and CMake build it: with
        // the store under `if (c >= 'a' && c <= 'z')` it went a byte at a time
        // (GCC 7.3 and 10.5 at -O3 report "control flow in loop" unless the
        // target has masked byte stores, AVX-512BW; 16 bytes a step now), and
        // every pass of the build reads every genome through here. Measured on
        // the 120-genome build at 8 and at 32 threads: 0.9 to 1.8 % of its CPU.
        for (char& c : faSeq)
            c = static_cast<char>(c - (static_cast<unsigned char>(c - 'a') < 26 ? 32 : 0));
        // A circular molecule rendered linearly loses the k-1 k-mers that span
        // its end-to-start join: they are in the genome but not in the file.
        // Appending the first k-1 bases restores exactly those k-mers and no
        // others, so a contig of length L yields L k-mers, which is what a
        // circular sequence of length L has. Their start positions are all <= L,
        // so the candidate positions stay in the file's own coordinate frame and
        // nothing downstream needs to translate them. The true length is passed
        // separately so the padding cannot leak into a genome length.
        const size_t trueLen = faSeq.size();
        // Positions are 32-bit wherever they are kept (candidate files, the sketch,
        // the selection's windows). A longer sequence would wrap them, and a wrapped
        // position names another k-mer, which selection would then write as a
        // signature. Every scanner passes here, so this is the one place to stop.
        if (trueLen > UINT32_MAX) {
            std::cerr << "Error: " + fPath + ": a sequence of " + std::to_string(trueLen) +
                         " bases; positions are 32-bit, the longest sequence is 4 294 967 295 bases\n";
            exit(EXIT_FAILURE);
        }
        if (padK != 0 && trueLen != 0) faSeq += faSeq.substr(0, std::min<size_t>(padK, trueLen));
        fn(header, faSeq, trueLen);
        if (line.size() > 1) {
            header = line.substr(1);
            std::replace(header.begin(), header.end(), ' ', '_');
        }
    }
    // The file ended on an error, not at its end (a gzip stream cut short, corrupt
    // data): what was read is part of the genome. The reference used to be indexed
    // from that part, its signatures all from the first half, without a word.
    if (refFile.failed()) {
        std::cerr << "Error: " + (refFile.error().find(fPath) == 0 ? std::string() : fPath + ": ") + refFile.error() +
                     " (truncated or corrupt file?)\n";
        exit(EXIT_FAILURE);
    }
}

/**
 * What scanFasta refuses a reference for at its beginning, asked without scanning
 * it: noHeaderLine's message when sequence precedes the first header line, an
 * empty string when the first line that holds text is a header line or no line
 * holds text. The lines are read as scanFasta reads them.
 *
 * uniqsketch asks this of every reference before it reads any. The first scan of
 * a build comes after the tree is clustered and the k-mers are counted, both
 * through kseq, which passes over whatever precedes the first header: a build of
 * such files alone stopped there on "insufficient k-mer content", and a tree
 * build was refused with its tree already written. --cluster scans the cluster
 * representatives only: with 16 references, one of them with sequence before its
 * header and clustered under another, the build ended with exit status 0.
 */
inline std::string headerLineDefect(const std::string& fPath) {
    GzLineReader refFile(fPath, 1 << 13);
    std::string line;
    for (size_t lineNo = 1; refFile.getline(line); ++lineNo) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        trimBeforeHeader(line, lineNo == 1);
        if (!passedOverBeforeHeader(line)) return line[0] == '>' ? std::string() : noHeaderLine(fPath, lineNo, line[0]);
    }
    return std::string();
}

/**
 * Are two paths, each as stat gave it, one file? Told by the device and the inode
 * together: an inode number is a file's own within its device alone, so that one
 * number on two devices is two files.
 */
inline bool isOneFile(const struct stat& a, const struct stat& b) {
    return a.st_dev == b.st_dev && a.st_ino == b.st_ino;
}

/**
 * What uniqsketch refuses a sketch file (-o) for before it writes anything: the
 * file is one this build reads, a reference, a list of references or the tree of
 * --tree-file (`treeFile`, empty without the option). The message names -o as it
 * was given, says which input the file is and names that as it was given; an empty
 * string when -o names no such file.
 *
 * A build writes its sketch over whatever is under -o, and late. With -o on a
 * reference, on the list or on the tree file, a build that came to its sketch wrote
 * the sketch over that file (7 of 7 builds of two generated genomes, flat and tree,
 * 5 of them with exit status 0), and one that ended without a signature left the
 * file at 0 bytes (21 of 21).
 *
 * The file is told by its device and inode, so under another spelling of its path,
 * under a second name (a hard link) and through a symbolic link as well. A path
 * with nothing under it, which is what a build is usually given, has no defect, and
 * neither has any other file: an earlier sketch, or a copy of a reference, is
 * written over as it was. Nor is anything under -o that is no regular file asked
 * about: nothing is lost where the sketch goes to a device or a pipe, so that
 * -o /dev/null is what it was whatever the build reads.
 *
 * uniqsketch asks this once its references, its lists and its tree file are known
 * to be there, and before it makes its output directory, the first thing a build
 * creates. And once more when it has made that directory: an -o whose path leads
 * through the directory (-f D -o D/../list.txt, or a symbolic link to such a path)
 * has nothing under it until the directory is there, so the first question finds
 * no file for it, and the build went on to write its sketch over the input.
 */
inline std::string sketchFileDefect(const std::string& sketch, const std::vector<std::string>& references,
                                    const std::vector<std::string>& lists, const std::string& treeFile) {
    struct stat under;
    if (stat(sketch.c_str(), &under) != 0 || !S_ISREG(under.st_mode)) return std::string();
    auto isUnder = [&under](const std::string& path) {
        struct stat input;
        return stat(path.c_str(), &input) == 0 && isOneFile(input, under);
    };
    auto defect = [&sketch](const std::string& input) {
        return "the sketch file (-o) " + sketch + " is " + input + ", which this build reads; nothing was written";
    };
    for (const std::string& f : references)
        if (isUnder(f)) return defect("the reference file " + f);
    for (const std::string& f : lists)
        if (isUnder(f)) return defect("the list file " + f);
    if (!treeFile.empty() && isUnder(treeFile)) return defect("the tree file " + treeFile + " (--tree-file)");
    return std::string();
}

/** Wrap padding for a build: k-1 bases with --circular, none without. */
inline unsigned wrapPad(const UniqSketchConfig& cfg) {
    return cfg.circular && cfg.kmerLen > 1 ? cfg.kmerLen - 1 : 0;
}

/**
 * The k-mers of a sequence in position order, each announced before it is used.
 *
 * The build's passes over the genomes ask one question per k-mer of a table far
 * larger than the cache: a Bloom filter block, four counters of the carriage
 * filter, a slot of a hash table. Asked one k-mer at a time, every question waits
 * for its own memory round trip and the processor has nothing else to do, since
 * the next k-mer's address is not known until the next hash is computed. Here a
 * k-mer is hashed, request(hVal) is called so the caller can ask for the lines it
 * will touch (BloomFilter::prefetch and the like), and use(hVal, pos) is called
 * KMER_LOOKAHEAD k-mers later, by which time the lines have arrived; the round
 * trips of sixteen k-mers overlap instead of queueing.
 *
 * For k >= 1, use() sees exactly the k-mers a plain ntHashIterator loop yields, with
 * the same hash values and positions, in the same order (a ring, first in first out,
 * drained at the end of the sequence), so a pass rewritten with this performs the
 * same operations in the same order; request() must not read or write anything the
 * result depends on. Nothing is called for k = 0, which the tools refuse: there the
 * iterator yields one position more than the sequence has bytes, each with hash
 * values of 0. `hVal` points at the `nh` hash values of the k-mer (nh >= 1) and is
 * valid for the duration of the call.
 */
static constexpr unsigned KMER_LOOKAHEAD = 16;

template <typename Request, typename Use>
inline void forEachKmerAhead(const std::string& seq, unsigned nh, unsigned k, Request request, Use use) {
    std::vector<uint64_t> ringStore(static_cast<size_t>(KMER_LOOKAHEAD) * nh);
    uint64_t* const ring = ringStore.data();
    size_t pos[KMER_LOOKAHEAD];
    size_t n = 0;                                     // k-mers hashed so far
    const NtRoll roll(k);
    // The k-mers, positions and hash values of ntHashIterator(seq, nh, k) for k >= 1:
    // the leading value from forEachNtHash, the others derived from it as NTMC64
    // derives them, all written straight into the ring (they were copied there from
    // the iterator's array). For k = 0 forEachNtHash calls nothing.
    forEachNtHash(seq.data(), seq.size(), roll, [&](size_t p, uint64_t h0) {
        const size_t slot = n % KMER_LOOKAHEAD;
        uint64_t* hVal = ring + slot * nh;
        if (n >= KMER_LOOKAHEAD) use(static_cast<const uint64_t*>(hVal), pos[slot]);   // hashed KMER_LOOKAHEAD ago
        hVal[0] = h0;
        for (unsigned i = 1; i < nh; i++) hVal[i] = roll.extra(h0, i);
        pos[slot] = p;
        request(static_cast<const uint64_t*>(hVal));
        ++n;
    });
    for (size_t i = n > KMER_LOOKAHEAD ? n - KMER_LOOKAHEAD : 0; i < n; i++)             // the tail, oldest first
        use(static_cast<const uint64_t*>(ring + (i % KMER_LOOKAHEAD) * nh), pos[i % KMER_LOOKAHEAD]);
}

/** Candidate file of a reference: <outdir>/<basename without extension>.cand. */
inline std::string candidatePath(const std::string& outdir, const std::string& refPath) {
    return outdir + "/" + getBaseId(refPath) + ".cand";
}
/**
 * A tree node's carried candidates (NodeCarrierUtil.hpp), beside its candidate
 * file: <outdir>/<basename>.carried. One extension, so getBaseId names the same
 * reference from either file.
 */
inline std::string carriedCandidatePath(const std::string& candPath) {
    const std::string ext = ".cand";
    if (candPath.size() >= ext.size() && candPath.compare(candPath.size() - ext.size(), ext.size(), ext) == 0)
        return candPath.substr(0, candPath.size() - ext.size()) + ".carried";
    return candPath + ".carried";
}

/**
 * Per-reference candidate file: the reference's unique k-mers, as positions in
 * its own FASTA file, one run per contig in file order.
 *
 *   "UQSKCAND"  u32 version  u32 k  u32 pathLen  path             header
 *   u32 nameLen  name  u64 seqLen  u64 count  u32 pos[count]       per contig
 *
 * `path` is the reference FASTA as given to uniqsketch; `name` is the contig
 * header as scanFasta reports it; `seqLen` lets a reader notice a genome that
 * changed under it. A candidate's sequence is the canonical k-mer at `pos` of
 * its contig, which the reader recomputes for the candidates it examines, a
 * few thousand of the millions in the file. Native byte order: the file is
 * scratch for the build that writes it.
 *
 * These used to be text, one line per k-mer with the sequence spelled out and
 * the contig header repeated: 162 bytes each, 22 GB written, read back, parsed
 * and sorted for a 120-genome tree index, about a quarter of the build and a
 * hundred megabytes of strings per thread during selection. This is 4 bytes
 * per k-mer.
 */
class CandidateWriter {
public:
    static constexpr const char* MAGIC = "UQSKCAND";
    static constexpr uint32_t FORMAT_VERSION = 1;

    CandidateWriter(const std::string& path, unsigned k, const std::string& refPath)
        : out_(path, std::ios::binary | std::ios::trunc) {
        out_.write(MAGIC, 8);
        put32(FORMAT_VERSION);
        put32(k);
        put32(static_cast<uint32_t>(refPath.size()));
        out_.write(refPath.data(), static_cast<std::streamsize>(refPath.size()));
    }

    void beginContig(const std::string& name, uint64_t seqLen) {
        put32(static_cast<uint32_t>(name.size()));
        out_.write(name.data(), static_cast<std::streamsize>(name.size()));
        put64(seqLen);
        countAt_ = out_.tellp();
        put64(0);                       // patched by endContig
        count_ = 0;
    }

    void add(uint32_t pos) {
        buf_.push_back(pos);
        ++count_;
        if (buf_.size() == BUF_ENTRIES) flush();
    }

    void endContig() {
        flush();
        std::streampos end = out_.tellp();
        out_.seekp(countAt_);
        put64(count_);
        out_.seekp(end);
    }

    bool good() const { return out_.good(); }

    /**
     * Close the file. False if it could not be opened, if any write to it failed
     * or if the close did: the file is then not the reference's candidates. A
     * contig's count is patched in by endContig, so the contig a write failed in
     * still says 0, with the positions that were written after it.
     */
    bool close() {
        out_.close();
        return !out_.fail();
    }

private:
    static constexpr size_t BUF_ENTRIES = size_t(1) << 14;

    void put32(uint32_t v) { out_.write(reinterpret_cast<const char*>(&v), sizeof v); }
    void put64(uint64_t v) { out_.write(reinterpret_cast<const char*>(&v), sizeof v); }
    void flush() {
        if (!buf_.empty())
            out_.write(reinterpret_cast<const char*>(buf_.data()),
                       static_cast<std::streamsize>(buf_.size() * sizeof(uint32_t)));
        buf_.clear();
    }

    std::ofstream out_;
    std::vector<uint32_t> buf_;
    std::streampos countAt_{};
    uint64_t count_ = 0;
};

struct CandidateRun {
    std::string name;                   // contig header, as scanFasta reports it
    uint64_t seqLen = 0;                // contig length when the candidates were written
    std::vector<uint32_t> pos;          // positions of the unique k-mers, ascending
};

struct CandidateSet {
    unsigned k = 0;
    std::string refPath;                // the reference FASTA the positions index into
    std::vector<CandidateRun> runs;     // one per contig, in file order
    size_t total = 0;
};

/**
 * Read a candidate file. False, with a message on stderr, if it is not one or is
 * cut short.
 *
 * Every length the file states (of the path, of a contig's name, of its position
 * list) is held against the bytes the file has left before anything is allocated
 * for it. A file cut by a write that failed has, for the contig the write failed
 * in, the count 0 that beginContig wrote and the positions that still reached the
 * disk. Read on, those positions are the next contig record, and the fourth and
 * fifth of them its count: 3 + 4 * 2^32 for candidates at 0, 1, 2, ..., which
 * was allocated and zeroed before any read could fail. On the 16 genomes of
 * test/tree_rules with every file cut at 100 KB a build on one thread held
 * 64 GiB, and one whose address space is limited to 16 GB died of an uncaught
 * std::bad_alloc.
 */
inline bool readCandidates(const std::string& path, CandidateSet& out) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);      // opened at its end: tellg() is the size
    const std::streamoff size = in ? static_cast<std::streamoff>(in.tellg()) : -1;
    in.seekg(0, std::ios::beg);
    uint64_t left = size > 0 ? static_cast<uint64_t>(size) : 0;    // bytes of the file not read yet
    auto take = [&](char* to, uint64_t n) {
        if (n > left || !in.read(to, static_cast<std::streamsize>(n))) return false;
        left -= n;
        return true;
    };
    auto get32 = [&](uint32_t& v) { return take(reinterpret_cast<char*>(&v), sizeof v); };
    auto get64 = [&](uint64_t& v) { return take(reinterpret_cast<char*>(&v), sizeof v); };
    auto getStr = [&](std::string& s) {
        uint32_t n = 0;
        if (!get32(n) || n > left) return false;
        s.resize(n);
        return n == 0 || take(&s[0], n);
    };
    // One string, written once: selection reads the files inside a parallel loop,
    // and this line is the build's last word when the file ends it. Written in
    // five pieces it came out torn (100 builds in which the candidate files of a
    // level read back empty, 8 threads: 324 whole lines, 264 that were pieces of
    // one or several run together).
    auto bad = [&](const char* why) {
        std::cerr << "Error: " + path + ": " + why + "\n";
        return false;
    };

    char magic[8];
    uint32_t version = 0, k = 0;
    if (!take(magic, 8) || std::memcmp(magic, CandidateWriter::MAGIC, 8) != 0)
        return bad("not a uniqsketch candidate file");
    if (!get32(version) || version != CandidateWriter::FORMAT_VERSION)
        return bad("unsupported candidate file version");
    if (!get32(k) || !getStr(out.refPath)) return bad("truncated header");
    out.k = k;
    out.runs.clear();
    out.total = 0;
    while (left > 0) {
        CandidateRun run;
        uint64_t count = 0;
        if (!getStr(run.name) || !get64(run.seqLen) || !get64(count)) return bad("truncated contig record");
        if (count > left / sizeof(uint32_t)) return bad("truncated position list");
        run.pos.resize(count);
        if (count && !take(reinterpret_cast<char*>(run.pos.data()), count * sizeof(uint32_t)))
            return bad("truncated position list");
        out.total += count;
        out.runs.push_back(std::move(run));
    }
    return true;
}

/**
 * Insert k-mers from a FASTA reference into distinct and solid Bloom filters.
 *
 * @param fPath  Path to a reference file.
 * @param dbFilter  Distinct Bloom filter for tracking distinct k-mers.
 * @param sbFilter  Solid Bloom filter for tracking repeat k-mers.
 */
void loadBFfa(const UniqSketchConfig& cfg, const std::string& fPath, BloomFilter& dbFilter, BloomFilter& sbFilter) {
    scanFasta(fPath, [&](const std::string&, const std::string& faSeq, size_t) {
        ntHashIterator itr(faSeq, std::max(cfg.nhash1, cfg.nhash2), cfg.kmerLen);
        while (itr != itr.end()) {
            if (!dbFilter.insert_make_change(*itr)) {
                sbFilter.insert(*itr);
            }
            ++itr;
        }
    }, wrapPad(cfg));
}

/**
 * Scan a reference and record its unique k-mers: every k-mer not in the solid
 * filter, as a position in the reference's candidate file (see CandidateWriter).
 *
 * @param fPath  Path to a reference file.
 * @param refId  Integer id assigned to the reference.
 * @param sbFilter  Solid Bloom filter for tracking repeat k-mers.
 * @param refCount  Vector of unique k-mer counts per reference.
 */
void checkRef(const UniqSketchConfig& cfg, const std::string& fPath, int refId,
              const BloomFilter& sbFilter, std::vector<int>& refCount) {
    const std::string candPath = candidatePath(cfg.outdir, fPath);
    // A reference scanned by this rule has no carried pool, and buildSketch takes
    // the existence of <name>.carried as the sign that one was made for it
    // (checkRefCarried writes or removes its own). One left in the directory by an
    // earlier build would be drawn from: rebuilding the 8-phage index over a
    // directory holding such a file gave a single leaf 500 level signatures for
    // 496, with carriers off.
    std::remove(carriedCandidatePath(candPath).c_str());
    CandidateWriter cand(candPath, cfg.kmerLen, fPath);
    size_t countUnique = 0, countAll = 0;
    scanFasta(fPath, [&](const std::string& header, const std::string& faSeq, size_t trueLen) {
        // The contig length recorded is the genome's, not the padded sequence's,
        // so a wrap pad can never be mistaken for sequence by a reader of the
        // candidate file or by the window layout in getUniqSet.
        cand.beginContig(header, trueLen);
        // One probe of the solid filter per k-mer, its block asked for ahead
        // (forEachKmerAhead); the candidates are added in position order as before.
        forEachKmerAhead(faSeq, cfg.nhash2, cfg.kmerLen,
            [&](const uint64_t* hVal) { sbFilter.prefetch(hVal[0]); },
            [&](const uint64_t* hVal, size_t pos) {
                ++countAll;
                if (!sbFilter.contains(hVal)) {
                    ++countUnique;
                    cand.add(static_cast<uint32_t>(pos));
                }
            });
        cand.endContig();
    }, wrapPad(cfg));
    // A candidate file that could not be written ends the build. It used to be
    // said and passed over: selection then read a file cut short (readCandidates)
    // or none, the reference got no signature, and the build went on to exit
    // status 0 with an index that lacks it (the 16 genomes of test/tree_rules
    // with the directory of level 1 read-only: nine such lines, an empty
    // sketch_level_1.tsv, exit status 0).
    if (!cand.close()) {
        std::cerr << "Error: could not write " + candPath + " (disk full or not writable?)\n";
        exit(EXIT_FAILURE);
    }
    // A reference that contributes nothing is almost always an input problem
    // (not FASTA, empty, sequences shorter than k) or a duplicate of another
    // reference. Either way it gets no signatures and cannot be detected, which
    // used to pass in silence. One message each, built first: this runs inside
    // a parallel loop.
    if (countAll == 0) {
        std::cerr << "Warning: " + fPath + ": no k-mers of length " + std::to_string(cfg.kmerLen) +
                     " (empty, not FASTA, or every sequence shorter than k); it will get no signatures\n";
    } else if (countUnique == 0) {
        std::cerr << "Warning: " + fPath + ": no unique k-mers (identical to another reference?); "
                     "it will get no signatures\n";
    }
    refCount[refId] = static_cast<int>(countUnique);
}

/**
 * Insert the k-mers of a group of genomes into the distinct/solid filters,
 * counting each k-mer at most once for the whole group.
 *
 * A tree node stands for several genomes. Its signatures should be k-mers that
 * occur in the node's members and nowhere else, and a k-mer shared by all the
 * members is the best kind. Fed through loadBFfa one file at a time, such a
 * k-mer is seen twice and lands in the solid filter as a repeat. Here a
 * group-private "seen" filter admits each k-mer to the global filters once, so
 * the solid filter ends up holding k-mers present in two or more *groups*, and
 * "distinct but not solid" means unique to one group.
 *
 * The seen filter is sized generously (64 bits per element it can hold, five
 * hashes; seenFilterBits). A full filter of that size is at ~6e-6 in the blocked
 * layout, and the seen filters run at about half their design load (0.55 of it at
 * the most in the 120-genome E. coli build, 0.57 in the 1000-genome one): 12 false
 * positives in the first, 7e-8 a first sighting, and 81 in the second. They are
 * sized so because a false positive
 * here is not conservative: it drops the group's only insertion of a k-mer, so
 * a k-mer this group shares with one other group is counted once and handed to
 * that group as a signature.
 *
 * Counting once per group must not also hide a k-mer that occurs twice inside a
 * single genome. loadBFfa marks such a k-mer solid on its second sighting and a
 * leaf therefore never gets one as a signature; left to the seen filter alone
 * the second sighting never reaches the solid filter and the repeat survives as
 * a group signature. Multi-copy k-mers sit in mobile elements, so they are the
 * sequence most likely to be present in organisms outside the index entirely: a
 * two-copy erm(B) in one representative took ~250 reads of a human gut
 * metagenome, from no Escherichia at all, and turned them into a family call.
 * Candidates are drawn from the representative only (see identifyGroupUniqKmers
 * and the checkRef call there), so the representative is the one genome whose
 * internal multiplicity can reach a signature, and repSeen restores loadBFfa's
 * rule for it. A false positive in repSeen costs a signature rather than
 * admitting a bad one, the opposite of the seen filter's exposure. Marking the
 * k-mer solid cannot harm another group: one present in two groups is already
 * solid by way of the seen/distinct path above.
 */

/**
 * Size of a group's seen filter, in bits: 64 per element it can be asked to
 * hold. The elements are the group's distinct k-mers, which are no more than
 * the group's bases and no more than the distinct k-mers of the whole index
 * (cfg.dbfSize, ntCard's estimate, which every tree level scans against), so
 * the smaller of the two sizes it; a configuration without a cardinality
 * (dbfSize 0, as in a unit test) keeps the base count. Sized by bases alone,
 * the filter of the largest node of a 5493-genome E. coli index, 896 genomes
 * of 5.1 Mb, was 36.6 GB and the build's memory peak (42.6 GB), where the
 * index has 332 M distinct k-mers in all: 2.7 GB. The bound binds for a node
 * whose bases exceed the universe's distinct k-mers (on the 120-genome index
 * its 20-genome node alone; 25 of 1143 nodes at 5493 genomes), and there it
 * moves the filter's false positives, as any resizing does; the rate stays at
 * or below the 64-bit one.
 */
inline size_t seenFilterBits(const UniqSketchConfig& cfg, size_t bases) {
    size_t elems = std::max<size_t>(bases, 1);
    if (cfg.dbfSize > 0) elems = std::min(elems, cfg.dbfSize);
    return elems * 64;
}

void loadBFfaGroup(const UniqSketchConfig& cfg, const std::vector<std::string>& files,
                   BloomFilter& dbFilter, BloomFilter& sbFilter) {
    if (files.size() == 1) {
        loadBFfa(cfg, files[0], dbFilter, sbFilter);
        return;
    }
    size_t bases = 0;
    for (const auto& f : files) bases += uncompressedSize(f);
    BloomFilter seen(seenFilterBits(cfg, bases), cfg.nhash1, cfg.kmerLen);
    BloomFilter repSeen(std::max<size_t>(uncompressedSize(files[0]), 1) * 64,
                        cfg.nhash1, cfg.kmerLen);
    for (size_t fi = 0; fi < files.size(); ++fi) {
        const bool isRep = (fi == 0);
        scanFasta(files[fi], [&](const std::string&, const std::string& faSeq, size_t) {
            ntHashIterator itr(faSeq, std::max(cfg.nhash1, cfg.nhash2), cfg.kmerLen);
            while (itr != itr.end()) {
                if (isRep && !repSeen.insert_make_change(*itr)) {
                    sbFilter.insert(*itr);
                }
                if (seen.insert_make_change(*itr)) {
                    if (!dbFilter.insert_make_change(*itr)) {
                        sbFilter.insert(*itr);
                    }
                }
                ++itr;
            }
        }, wrapPad(cfg));
    }
}

/**
 * Scan groups of genomes into a distinct/solid filter pair in a fixed order,
 * with the result the serial scan would produce, on any number of threads.
 *
 * The serial scan is loadBFfaGroup on each group in turn (loadBFfa for a group
 * of one). Running the groups one per thread was simple but not equivalent:
 * which k-mers a Bloom filter mistakes for present depends on which bits were
 * set before them, so the filters' decisions, and through them the candidates
 * and the signatures, depend on the order of insertion, and groups scanned
 * concurrently have no fixed order. Measured on the 120-genome E. coli tree
 * build, one run in three differed from the other two in one reference's
 * candidate count (one k-mer), which selection turned into a thousand or two
 * redrawn signatures because the slot width is total / needed; -t1 and -t32
 * differed in two to five references per level. It also left a level waiting
 * on its largest group: the top level's 20-genome cluster took 11 s of a 12 s
 * phase on one thread while 31 threads finished the other 58 groups in 3 s.
 *
 * Here the k-mers are split by hash instead. Every filter is blocked
 * (BlockedBloomFilter): a k-mer touches one 512-bit block per filter, chosen by
 * its leading hash h0, and block counts are multiples of BloomFilter::PARTITIONS,
 * so the k-mers with h0 in the p-th slice of the hash space own the p-th slice
 * of the blocks of every filter, shared or group-private. Contigs are read in
 * file order and hashed in parallel pieces, each piece's h0 values sorted into
 * their partitions in position order; then one thread per partition replays its
 * k-mers piece by piece, deriving the remaining hashes from h0 as ntHashIterator
 * does (NTE64). Every block therefore sees exactly the sequence of operations
 * the serial scan performs on it, from a single writer, so the stripe locks are
 * skipped (insert_make_change_exclusive) and the filters come out bit for bit
 * the same whatever the thread count. A flush at the end of a group's
 * representative keeps the "second sighting in the representative" rule on
 * exactly the representative's k-mers. Each thread's slice of the filters is
 * 1/PARTITIONS of their size, a few megabytes on a bacterial set, so the replay
 * also runs near cache speed where the one-genome-per-thread scan paid a memory
 * round trip per probe.
 *
 * With the standard filter a k-mer's bits are spread over the whole array,
 * partitions isolate nothing, and the groups are scanned one per thread as
 * before: fast, but with the order dependence above.
 *
 * The scratch (one 8-byte h0 per k-mer of a flush, 256 MB at the default flush
 * size) belongs to the object so that repeated loads, as in the within-group
 * build, reuse it. So does the pair of group-private filters, which every group
 * of two or more genomes empties and uses again (loadGroup); it is released with
 * the object, at the end of a level's load when the object is loadBFfaGroups's.
 */
class GroupScanner {
public:
    explicit GroupScanner(const UniqSketchConfig& cfg, size_t flushBases = size_t(32) << 20)
        : cfg_(cfg), flushBases_(flushBases) {}

    /**
     * Insert the k-mers of every group, in list order, into dbFilter/sbFilter.
     * Nothing else may touch the two filters during the call.
     */
    void load(const std::vector<std::vector<std::string>>& groups,
              BloomFilter& dbFilter, BloomFilter& sbFilter) {
        if (!BloomFilter::kPartitioned) {
            loadUnordered(groups, dbFilter, sbFilter);
            return;
        }
        // A run of single-genome groups is one stream: every k-mer of every one of
        // them gets the same treatment (distinct, else solid; no group filter), so the
        // run is flushed by size, as the members of a node are, where it was flushed
        // after every genome. A flush is two parallel regions; one per 5 Mb genome is
        // twenty hashing pieces for however many threads there are, and a fifth of a
        // second of work between two fork-joins. Each partition still replays its
        // k-mers in list order, so every block sees the same operations in the same
        // order and the filters are bit for bit the same.
        for (size_t g = 0; g < groups.size();) {
            if (groups[g].size() != 1) { loadGroup(groups[g++], dbFilter, sbFilter); continue; }
            std::vector<std::string> run;
            while (g < groups.size() && groups[g].size() == 1) run.push_back(groups[g++][0]);
            feed(run, false, nullptr, nullptr, dbFilter, sbFilter);
            flush(false, nullptr, nullptr, dbFilter, sbFilter);
        }
    }

    /**
     * Bytes of memory the group-private pair holds between groups: none until a
     * group of two or more genomes is loaded, and none ever with the standard
     * filter, whose groups have pairs of their own (loadUnordered).
     */
    size_t pairBytesHeld() const {
        return (seen_ ? seen_->heldBytes() : 0) + (repSeen_ ? repSeen_->heldBytes() : 0);
    }

private:
    static constexpr unsigned P = BloomFilter::PARTITIONS;
    static constexpr size_t PIECE_KMERS = size_t(1) << 18;     // hashing work unit
    static constexpr size_t DECODE_FLUSHES = 8;                // bytes of files read ahead of the replay, in flushes (feed)

    /** Standard filter: one group per thread, largest first. */
    void loadUnordered(const std::vector<std::vector<std::string>>& groups,
                       BloomFilter& dbFilter, BloomFilter& sbFilter) {
        std::vector<unsigned> order(groups.size());
        std::iota(order.begin(), order.end(), 0u);
        std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
            return groups[a].size() > groups[b].size();
        });
        #pragma omp parallel for schedule(dynamic)
        for (size_t j = 0; j < order.size(); ++j) {
            loadBFfaGroup(cfg_, groups[order[j]], dbFilter, sbFilter);
        }
    }

    void loadGroup(const std::vector<std::string>& files, BloomFilter& dbFilter, BloomFilter& sbFilter) {
        if (files.empty()) return;
        const unsigned k = cfg_.kmerLen;
        // Group-private filters, sized as loadBFfaGroup sizes them; none for a
        // group of one, which loadBFfa scans without them. The pair is the
        // scanner's, emptied for each group at that group's sizes
        // (BloomFilter::reset: the block count of a filter constructed with the
        // size and those blocks cleared, so the bits a new pair would have). A
        // pair constructed and destroyed per group was, for each group, a munmap
        // of up to gigabytes on the calling thread with the others waiting, and a
        // page fault for every page of the next pair: on 1000 E. coli genomes at
        // 32 threads the filter loads of the four levels took 68.8 to 70.1 s that
        // way and 56.5 to 58.6 s this way. The memory of the largest pair so far
        // stays with the scanner until it is destroyed.
        BloomFilter* seen = nullptr;
        BloomFilter* repSeen = nullptr;
        if (files.size() > 1) {
            size_t bases = 0;
            for (const auto& f : files) bases += uncompressedSize(f);
            // reset() leaves a filter the hash count and k-mer size it was
            // constructed with, so a pair made under others is replaced, not
            // emptied: the scanner refers to its configuration, and a pair per
            // group had the configuration's values at each group.
            const auto emptied = [&](std::unique_ptr<BloomFilter>& filter, size_t bits) {
                if (filter && filter->getHashNum() == cfg_.nhash1 && filter->getKmerSize() == k) filter->reset(bits);
                else filter.reset(new BloomFilter(bits, cfg_.nhash1, k));
                return filter.get();
            };
            seen = emptied(seen_, seenFilterBits(cfg_, bases));
            repSeen = emptied(repSeen_, std::max<size_t>(uncompressedSize(files[0]), 1) * 64);
        }
        // The representative, flushed on its own (repSeen applies to exactly its
        // k-mers), then the other members.
        feed({files[0]}, true, seen, repSeen, dbFilter, sbFilter);
        flush(true, seen, repSeen, dbFilter, sbFilter);
        if (files.size() > 1) {
            feed(std::vector<std::string>(files.begin() + 1, files.end()), false,
                 seen, repSeen, dbFilter, sbFilter);
            flush(false, seen, repSeen, dbFilter, sbFilter);
        }
    }

    /**
     * Append the contigs of `files`, in list order, to the pending ones, flushing
     * whenever the pending bases reach the flush size: the loop over scanFasta that
     * loadGroup had, with the files read a window at a time by every thread where
     * they were read one after another on the calling thread (decompressing and
     * joining the lines of a genome is serial work that every filter pass of the
     * build repeated for every genome while the other threads waited). The contigs
     * reach contigs_ in the same order and the flushes fall after the same contigs,
     * so the filters see the same sequence of operations on any thread count. A
     * window is at most one file per thread and at most DECODE_FLUSHES flushes' worth
     * of bytes on disk (but always one file), which bounds the decoded sequence held
     * at once whatever the genome size; a compressed file decodes to a few times its
     * size on disk, and sizing it exactly would mean reading a multi-member gzip
     * file twice (uncompressedSize).
     */
    void feed(const std::vector<std::string>& files, bool isRep, BloomFilter* seen, BloomFilter* repSeen,
              BloomFilter& dbFilter, BloomFilter& sbFilter) {
        size_t threads = 1;
#ifdef _OPENMP
        threads = static_cast<size_t>(std::max(1, omp_get_max_threads()));
#endif
        for (size_t b = 0; b < files.size();) {
            size_t e = b, bytes = 0;
            while (e < files.size() && e - b < threads) {
                struct stat st;
                const size_t size = stat(files[e].c_str(), &st) == 0 ? static_cast<size_t>(st.st_size) : 0;
                if (e > b && bytes + size > DECODE_FLUSHES * flushBases_) break;
                bytes += size;
                ++e;
            }
            std::vector<std::vector<std::string>> decoded(e - b);
            #pragma omp parallel for schedule(dynamic) if(e - b > 1)
            for (size_t i = b; i < e; i++) {
                scanFasta(files[i], [&](const std::string&, std::string& faSeq, size_t) {
                    decoded[i - b].push_back(std::move(faSeq));
                }, wrapPad(cfg_));
            }
            for (std::vector<std::string>& contigs : decoded) {
                for (std::string& faSeq : contigs) {
                    pendingBases_ += faSeq.size();
                    contigs_.push_back(std::move(faSeq));
                    if (pendingBases_ >= flushBases_) flush(isRep, seen, repSeen, dbFilter, sbFilter);
                }
            }
            b = e;
        }
    }

    /**
     * Hash the pending contigs and replay their k-mers. `seen` is null for a
     * group of one (loadBFfa's rule applies); otherwise `isRep` says whether the
     * pending contigs are the representative's, to which repSeen applies.
     */
    void flush(bool isRep, BloomFilter* seen, BloomFilter* repSeen,
               BloomFilter& dbFilter, BloomFilter& sbFilter) {
        const unsigned k = cfg_.kmerLen;
        const unsigned nh = std::max(cfg_.nhash1, cfg_.nhash2);
        // Pieces of at most PIECE_KMERS k-mer start positions, in file order. Each
        // owns a region of h0_ with one slot per position (fewer are used where
        // the sequence has N), holding its k-mers partition by partition.
        struct Piece { size_t contig, begin, end, base; };
        std::vector<Piece> pieces;
        size_t slots = 0;
        for (size_t c = 0; c < contigs_.size(); c++) {
            if (contigs_[c].size() < k) continue;
            const size_t n = contigs_[c].size() - k + 1;
            for (size_t b = 0; b < n; b += PIECE_KMERS) {
                const size_t e = std::min(n, b + PIECE_KMERS);
                pieces.push_back({c, b, e, slots});
                slots += e - b;
            }
        }
        if (h0_.size() < slots) h0_.resize(slots);
        off_.assign(pieces.size() * (P + 1), 0);   // off_[i*(P+1)+p]: partition p's start in piece i

        #pragma omp parallel
        {
            std::vector<uint64_t> inOrder;                 // one piece, position order
            inOrder.reserve(PIECE_KMERS);
            uint32_t count[P], cursor[P];
            const NtRoll roll(k);
            #pragma omp for schedule(dynamic)
            for (size_t i = 0; i < pieces.size(); i++) {
                const Piece& pc = pieces[i];
                inOrder.clear();
                // The piece's k-mers in position order, hashed where they lie in the
                // contig: the values ntHashIterator gave on a copy of the piece (substr),
                // which it copied once more.
                forEachNtHash(contigs_[pc.contig].data() + pc.begin, pc.end - pc.begin + k - 1, roll,
                              [&](size_t, uint64_t h0) { inOrder.push_back(h0); });
                std::memset(count, 0, sizeof count);
                for (uint64_t h0 : inOrder) ++count[BloomFilter::partition(h0)];
                uint32_t* off = &off_[i * (P + 1)];
                off[0] = 0;
                for (unsigned p = 0; p < P; p++) off[p + 1] = off[p] + count[p];
                std::memcpy(cursor, off, sizeof cursor);
                uint64_t* region = h0_.data() + pc.base;
                for (uint64_t h0 : inOrder) region[cursor[BloomFilter::partition(h0)]++] = h0;
            }
        }
        // One thread per partition: its blocks of every filter, nobody else's.
        // A partition's slice of the filters is megabytes to tens of megabytes on a
        // set of hundreds of genomes or more, well beyond the cache, so the blocks of
        // the k-mer KMER_LOOKAHEAD places further on are asked for while this one is
        // replayed (BloomFilter::prefetch); the order of the operations is untouched.
        auto request = [&](uint64_t h0) {
            dbFilter.prefetch(h0);
            sbFilter.prefetch(h0);
            if (seen) {
                seen->prefetch(h0);
                if (isRep) repSeen->prefetch(h0);
            }
        };
        #pragma omp parallel for schedule(dynamic)
        for (unsigned p = 0; p < P; p++) {
            uint64_t hVal[nh];
            for (size_t i = 0; i < pieces.size(); i++) {
                const uint32_t* off = &off_[i * (P + 1)];
                const uint64_t* from = h0_.data() + pieces[i].base + off[p];
                const uint64_t* to = h0_.data() + pieces[i].base + off[p + 1];
                for (const uint64_t* q = from; q != to && q - from < static_cast<std::ptrdiff_t>(KMER_LOOKAHEAD); ++q) request(*q);
                for (; from != to; ++from) {
                    if (to - from > static_cast<std::ptrdiff_t>(KMER_LOOKAHEAD)) request(from[KMER_LOOKAHEAD]);
                    const uint64_t h0 = *from;
                    hVal[0] = h0;
                    for (unsigned j = 1; j < nh; j++) hVal[j] = NTE64(h0, k, j);
                    if (seen) {
                        if (isRep && !repSeen->insert_make_change_exclusive(hVal)) {
                            sbFilter.insert_exclusive(hVal);
                        }
                        if (seen->insert_make_change_exclusive(hVal)) {
                            if (!dbFilter.insert_make_change_exclusive(hVal)) {
                                sbFilter.insert_exclusive(hVal);
                            }
                        }
                    } else if (!dbFilter.insert_make_change_exclusive(hVal)) {
                        sbFilter.insert_exclusive(hVal);
                    }
                }
            }
        }
        contigs_.clear();
        pendingBases_ = 0;
    }

    const UniqSketchConfig& cfg_;
    size_t flushBases_;
    std::vector<std::string> contigs_;      // pending, in file order
    size_t pendingBases_ = 0;
    std::vector<uint64_t> h0_;              // a flush's leading hashes, by piece then partition
    std::vector<uint32_t> off_;             // partition offsets within each piece's region
    std::unique_ptr<BloomFilter> seen_, repSeen_;   // the group-private pair, kept from group to group (loadGroup)
};

/** GroupScanner::load for a single call site. */
void loadBFfaGroups(const UniqSketchConfig& cfg, const std::vector<std::vector<std::string>>& groups,
                    BloomFilter& dbFilter, BloomFilter& sbFilter,
                    size_t flushBases = size_t(32) << 20) {
    GroupScanner(cfg, flushBases).load(groups, dbFilter, sbFilter);
}

/**
 * Identify all unique k-mers in the reference universe.
 *
 * @param refFiles  Vector of all reference file paths.
 * @param dbFilter  Distinct Bloom filter, owned by the caller so it can be
 *                  reused for the cross-reference margin check in buildSketch.
 */
void identifyUniqKmers(const UniqSketchConfig& cfg, const std::vector<std::string>& refFiles, BloomFilter& dbFilter) {
    std::cout << "k-mer length: " << cfg.kmerLen << "\n"
              << "Number of distinct k-mers: " << cfg.dbfSize << "\n"
              << "Number of repeat k-mers: " << cfg.sbfSize << "\n"
              << "Number of unique k-mers: " << cfg.dbfSize - cfg.sbfSize << "\n";

    BloomFilter sbFilter(cfg.m2(), cfg.nhash2, cfg.kmerLen);

    // Every reference is a group of one; GroupScanner says why they are not
    // simply scanned one per thread.
    std::vector<std::vector<std::string>> singles;
    singles.reserve(refFiles.size());
    for (const std::string& f : refFiles) singles.push_back({f});
    loadBFfaGroups(cfg, singles, dbFilter, sbFilter);

    std::vector<int> refCount(cfg.numRef);
    #pragma omp parallel for schedule(dynamic)
    for (unsigned i = 0; i < refFiles.size(); ++i) {
        checkRef(cfg, refFiles[i], i, sbFilter, refCount);
    }

    std::ofstream tsvOut(cfg.refstat);
    for (size_t i = 0; i < refCount.size(); i++) {
        tsvOut << candidatePath(cfg.outdir, refFiles[i]) << "\t"
               << refCount[i] << "\t" << i << "\n";
    }
    closeWritten(tsvOut, cfg.refstat);       // buildSketch reads it back

    std::cout << "Distinct BF actual fpr: " << std::setprecision(4) << std::fixed
              << std::pow(static_cast<double>(dbFilter.get_pop()) / cfg.m1(), cfg.nhash1) << "\n"
              << "Solid BF actual fpr: " << std::setprecision(4) << std::fixed
              << std::pow(static_cast<double>(sbFilter.get_pop()) / cfg.m2(), cfg.nhash2) << "\n";
}

/**
 * identifyUniqKmers for a universe of genome groups.
 *
 * Each group is a tree-level entry: its first file is the representative whose
 * k-mers are the candidates, the rest are the other members of the node (none
 * for a leaf standing for itself). A candidate is a k-mer that occurs once in
 * the representative and in no other group, members included (see
 * loadBFfaGroup). Built over the complete partition of the leaves at a level,
 * this makes every coarse-level signature unique against every genome in the
 * index, not just against the other representatives.
 *
 * Output layout matches identifyUniqKmers: one candidate file per group named
 * after the representative, and a stat file buildSketch can consume.
 */
void identifyGroupUniqKmers(const UniqSketchConfig& cfg,
                            const std::vector<std::vector<std::string>>& groups,
                            BloomFilter& dbFilter) {
    size_t members = 0;
    for (const auto& g : groups) members += g.size();
    std::cout << "k-mer length: " << cfg.kmerLen << "\n"
              << "Groups: " << groups.size() << " over " << members << " genomes\n";

    BloomFilter sbFilter(cfg.m2(), cfg.nhash2, cfg.kmerLen);

    loadBFfaGroups(cfg, groups, dbFilter, sbFilter);

    std::vector<int> refCount(groups.size());
    #pragma omp parallel for schedule(dynamic)
    for (unsigned i = 0; i < groups.size(); ++i) {
        checkRef(cfg, groups[i][0], i, sbFilter, refCount);
    }

    std::ofstream tsvOut(cfg.refstat);
    for (size_t i = 0; i < refCount.size(); i++) {
        tsvOut << candidatePath(cfg.outdir, groups[i][0]) << "\t"
               << refCount[i] << "\t" << i << "\n";
    }
    closeWritten(tsvOut, cfg.refstat);
}

/**
 * Digitize a DNA sequence into an integer representation.
 *
 * @param seq  DNA sequence to digitize.
 * @return Integer representation of the DNA sequence.
 */
unsigned digitize(const UniqSketchConfig& cfg, const std::string& seq) {
    if (seq.length() > cfg.kRange) {
        return 0;
    }
    uint64_t hVal = 0;
    for (unsigned i = 0; i < seq.length(); i++) {
        hVal = (hVal << 2) | b2f[static_cast<unsigned char>(seq[i])];
    }
    return static_cast<unsigned>(hVal);
}

/**
 * Check whether a signature contains a homopolymer run longer than the allowed
 * maximum. Aggregate entropy dilutes a short local run across the full k-mer, so
 * this is a direct local-run-length gate for indel-prone tracts (e.g. poly-G).
 *
 * @param signature  Signature sequence to check.
 * @return True if the longest single-base run exceeds cfg.maxHomopolymer.
 */
bool hasLongHomopolymer(const UniqSketchConfig& cfg, const std::string& signature) {
    if (cfg.maxHomopolymer == 0) return false;   // filter disabled
    unsigned run = 1;
    for (size_t i = 1; i < signature.size(); i++) {
        if (signature[i] == signature[i - 1]) {
            if (++run > cfg.maxHomopolymer) return true;
        } else {
            run = 1;
        }
    }
    return false;
}

/**
 * The aggregate entropy of a string, in bits: the sum over k' = 1..kRange of the
 * Shannon entropy of its k'-mer spectrum, each from a scan of the spectrum's 4^k'
 * counters with one logarithm for every k'-mer present (194 on average for an
 * 81-mer of a genome). This is the sum lowComplexity always took, and the one it
 * still takes where the table (EntropyTable) does not decide.
 *
 * For a string lowComplexity has not answered already: kRange bases or more, of
 * A, C, G, T only, and a kRange of 5 at most.
 */
inline double aggregateEntropy(const UniqSketchConfig& cfg, const std::string& signature) {
    // Max spectrum size for kRange=5 is 4^5 = 1024
    static constexpr unsigned MAX_SPEC = 1024;
    unsigned kmerSpec[MAX_SPEC];

    double aggEntropy = 0.0;
    for (unsigned k = 1; k <= cfg.kRange; k++) {
        unsigned specSize = 1u << (2 * k);
        unsigned mask = specSize - 1;
        std::memset(kmerSpec, 0, specSize * sizeof(unsigned));

        // Seed the rolling hash with the first k-mer
        unsigned hVal = 0;
        for (unsigned j = 0; j < k; j++) {
            hVal = (hVal << 2) | b2f[static_cast<unsigned char>(signature[j])];
        }
        kmerSpec[hVal]++;

        // Roll through remaining positions: shift out old base, shift in new base
        for (unsigned i = 1; i <= signature.length() - k; i++) {
            hVal = ((hVal << 2) | b2f[static_cast<unsigned char>(signature[i + k - 1])]) & mask;
            kmerSpec[hVal]++;
        }

        double entropy = 0.0;
        double denom = signature.size() - k + 1;
        for (unsigned i = 0; i < specSize; i++) {
            if (kmerSpec[i]) {
                double p = static_cast<double>(kmerSpec[i]) / denom;
                entropy -= p * std::log2(p);
            }
        }
        aggEntropy += entropy;
    }
    return aggEntropy;
}

/**
 * The aggregate entropy without a logarithm at run time.
 *
 * The entropy of a spectrum of n k'-mers with counts c is log2(n) - sum(c log2 c) / n.
 * A k'-mer met for the (c+1)-th time adds (c+1) log2(c+1) - c log2(c) to that sum,
 * which is one entry of a table, so the five sums are taken in one pass over the
 * string, the k'-mer that ends at a base being the low 2k' bits of one rolling
 * code, and no counter is read back: 395 table entries and five divisions for an
 * 81-mer, where aggregateEntropy reads 1364 counters back and takes its 194
 * logarithms.
 *
 * The two sums differ by their rounding and by nothing else. Each addition rounds
 * by at most 2^-53 of a partial sum that n log2(n) bounds, so for a string of up
 * to LONGEST bases each sum is within 1e-11 bit of the aggregate, and the two
 * rates, the sums over maxEntropy() (14.58 bits or more), are within 2e-12 of
 * each other; the largest difference seen is 2e-14 bit over 18.5 million 81-mers
 * of 320 genomes. GUARD is 500 times that bound: lowComplexity takes this sum's
 * answer only for a rate that is not within GUARD of the threshold, and
 * aggregateEntropy's otherwise, so its answer is the one aggregateEntropy gives,
 * for every string and every threshold.
 */
struct EntropyTable {
    static constexpr unsigned LONGEST = 1024;       // bases of the longest string the table serves
    static constexpr unsigned MAX_RANGE = 5;        // k' = 1..5: 4 + 16 + 64 + 256 + 1024 counters
    static constexpr double GUARD = 1e-9;           // of the rate, the aggregate over maxEntropy()

    double step[LONGEST];                           // step[c] = (c + 1) log2(c + 1) - c log2(c)
    double log2of[LONGEST + 1];                     // log2of[n] = log2(n) for n >= 1

    EntropyTable() {
        double below = 0.0;                         // c log2(c) of the count before: 0 for 0 and for 1
        log2of[0] = 0.0;
        for (unsigned c = 0; c < LONGEST; c++) {
            log2of[c + 1] = std::log2(static_cast<double>(c + 1));
            const double here = (c + 1) * log2of[c + 1];
            step[c] = here - below;
            below = here;
        }
    }

    /**
     * The aggregate entropy of the n bases at s, for kRange <= n <= LONGEST,
     * kRange <= MAX_RANGE and bases A, C, G, T only (as for aggregateEntropy).
     */
    double aggregate(const char* s, size_t n, unsigned kRange) const {
        static const unsigned first[MAX_RANGE] = {0, 4, 20, 84, 340};      // where the counters of the k'-mers begin
        uint16_t count[4 + 16 + 64 + 256 + 1024];
        std::memset(count, 0, sizeof count);
        double sum[MAX_RANGE] = {0.0, 0.0, 0.0, 0.0, 0.0};                  // sum(c log2 c) of each spectrum so far
        unsigned code = 0;
        for (size_t i = 0; i < n; i++) {
            code = ((code << 2) | b2f[static_cast<unsigned char>(s[i])]) & 1023u;
            const unsigned ends = i + 1 < kRange ? static_cast<unsigned>(i + 1) : kRange;   // the k'-mers that end here
            for (unsigned k = 0; k < ends; k++) {
                uint16_t& c = count[first[k] + (code & ((4u << (2 * k)) - 1))];
                sum[k] += step[c];
                ++c;
            }
        }
        double aggEntropy = 0.0;
        for (unsigned k = 0; k < kRange; k++) {
            const size_t kmers = n - k;
            aggEntropy += log2of[kmers] - sum[k] / static_cast<double>(kmers);
        }
        return aggEntropy;
    }
};

/**
 * Check a signature for low-complexity content using aggregate Shannon entropy.
 *
 * The answer is defined for every string. Where the aggregate is not, the string is
 * low-complexity, which is the answer that keeps it out of a sketch:
 *   - a string that holds a byte other than A, C, G, T (either case). For most
 *     such bytes no pass of the build hands the k-mer on: forEachNtHash gives a
 *     k-mer with an N, another IUPAC letter or a gap no hash and starts again
 *     behind the byte, so it is no candidate. The bytes 0x01, 0x03, 0x04 and 0x07
 *     are another matter: ntHash's seed table has a seed for them (the slots it
 *     reads the complements of A, C, T and G from), so a k-mer of a reference
 *     whose sequence holds one of them is hashed, is a candidate, and comes here
 *     from selection with the byte as it stands, or as the N that get_canonical
 *     makes of it. The spectra have no place for either: b2f gives 0xFF for it,
 *     and the first k'-mer of a spectrum was counted without a mask. With the
 *     byte among the first three bases the count went to a counter past the 1024,
 *     up to 258 kB beyond them on the stack, and the build ended in a segmentation
 *     fault; with the byte further on, it and the three bases before it were
 *     counted as T, the k-mer passed as that other k-mer, and the sketch got a
 *     signature with the byte or the N in it, which querysketch refuses to load.
 *     Refused here, such a k-mer is never a signature, and the reference gets
 *     its signatures from the k-mers beside it;
 *   - a string of fewer than kRange bases, which lacks a k'-mer for some k', as
 *     every string has been low-complexity for a k of kRange or less;
 *   - any string for a kRange above 5, which the counters are not sized for
 *     (kRange is 5 and no option sets it).
 *
 * @param signature  Signature sequence to check.
 * @return True if the signature is low-complexity, false otherwise.
 */
bool lowComplexity(const UniqSketchConfig& cfg, const std::string& signature) {
    if (cfg.kmerLen <= cfg.kRange || cfg.kRange > EntropyTable::MAX_RANGE || signature.size() < cfg.kRange) {
        return true;
    }
    for (const char base : signature) {
        if (b2f[static_cast<unsigned char>(base)] > 3) return true;
    }

    const double ceiling = cfg.maxEntropy();
    if (signature.size() <= EntropyTable::LONGEST) {
        static const EntropyTable table;
        const double rate = table.aggregate(signature.data(), signature.size(), cfg.kRange) / ceiling;
        if (std::fabs(rate - cfg.entropyThreshold) >= EntropyTable::GUARD) return rate <= cfg.entropyThreshold;
    }
    return (aggregateEntropy(cfg, signature) / ceiling <= cfg.entropyThreshold);
}

/**
 * What is wrong with the entropy threshold of a build (-e) at its k, if anything:
 * an empty string, or why lowComplexity refuses every k-mer of cfg.kmerLen bases
 * with it, so that the build can select no signature. The text follows the
 * threshold in the message of uniqsketch ("-e 1 refuses every k-mer at -k 81: ...").
 *
 * The threshold was taken whatever it was. With -e 0.99 or -e 1 a flat build of the
 * 8 phages ran to its end and stopped there with an empty sketch and exit status
 * 1, and their tree build ended with exit status 0 and an index without one
 * signature (the same on the 17 genomes of test/tree_rules).
 *
 * What is taken, for every k from 1 on:
 *   - at a k of kRange (5) or less, nothing: lowComplexity refuses every k-mer
 *     there whatever the threshold, a negative one too, so -k is refused;
 *   - at a larger k, every number below highestEntropy() / maxEntropy(), the
 *     highest rate a k-mer of k bases can have, and the numbers up to a
 *     millionth of a millionth of it above (ROUNDING): a k-mer passes when its
 *     rate is above the threshold, and the rate is a rounded sum. The sum
 *     lowComplexity decides by near a threshold (aggregateEntropy) gives a most
 *     even k-mer a rate up to a few doubles above that quotient (5 at k = 81 and
 *     9 at k = 100, with the log2 of glibc 2.26), and with a threshold among
 *     those doubles that k-mer passes and is a signature, so the refusal cannot
 *     begin at the quotient. The sum adds at most 4, 16, 64, 256 and 1024
 *     terms of spectra of at most 2, 4, 6, 8 and 10 bits, each addition rounding
 *     by at most 2^-53 of its partial sum: within 1.5e-12 bit in all of an
 *     aggregate that is 8.8 bits or more at its highest, 2e-13 of the rate, and
 *     ROUNDING is five times that. So a threshold is refused only where no k-mer
 *     passes it, and one in the margin is taken and left to the build, which
 *     ends without a signature if nothing passes. That is -e below 0.9969 at the
 *     default k of 81, and it leaves the default 0.65 refused at k = 6 and from
 *     k = 138254. A k-mer with the highest rate exists for every k from 6 to 13
 *     (all 4^k k-mers tried) and for the 25 values of k tried from 14 to 151
 *     (found by a search), so there the range is, to that margin, exactly the
 *     thresholds at which something passes.
 * A negative threshold is taken: no rate is below 0, the rate of one base
 * repeated, so it refuses no k-mer and switches the filter off; 0 refuses that
 * k-mer alone.
 *
 * The message gives the lowest threshold refused, which no rate reaches, rounded
 * up, so that "at most" holds: to six places where that number is at or below the
 * threshold given, and otherwise to nine, to twelve, or in full, as shortestNumber
 * writes it, which is how uniqsketch writes the threshold before it: the two
 * numbers of the message are written alike, and a threshold that is the bound
 * reads as the bound. A threshold between the rate and its six places
 * (-e 0.9968927 at k = 81, where the rate is 0.99689261 and six places make
 * 0.996893 of it) is refused with a bound that is not above it, so that the
 * reason given entails the refusal.
 */
inline std::string entropyThresholdDefect(const UniqSketchConfig& cfg) {
    static constexpr double ROUNDING = 1e-12;       // of the highest rate: what the sums' rounding stays within
    const std::string k = std::to_string(cfg.kmerLen);
    if (cfg.kmerLen <= cfg.kRange)
        return "refuses every k-mer at -k " + k + ", as any -e does: the low-complexity filter takes no k-mer of " +
               std::to_string(cfg.kRange) + " bases or fewer; -k must be at least " + std::to_string(cfg.kRange + 1);
    const double least = cfg.highestEntropy() / cfg.maxEntropy() * (1.0 + ROUNDING);    // the lowest threshold refused
    if (cfg.entropyThreshold < least) return std::string();
    std::string shown = shortestNumber(least);                          // that number itself, which the threshold is not below
    static const struct { int places; double unit; } rounding[] = {{12, 1e12}, {9, 1e9}, {6, 1e6}};
    for (const auto& r : rounding) {                                    // the fewest places that hold are the last to be tried
        char text[40];
        std::snprintf(text, sizeof text, "%.*f", r.places, std::ceil(least * r.unit) / r.unit);
        const double said = std::strtod(text, nullptr);
        if (least <= said && said <= cfg.entropyThreshold) shown = text;
    }
    return "refuses every k-mer at -k " + k + ": a k-mer is low-complexity when its aggregate entropy rate is at or "
           "below -e, and that rate is at most " + shown + " for " + k + " bases; give a smaller -e (a negative one "
           "refuses no k-mer) or another -k";
}

/**
 * Selection statistics returned by getUniqSet for a single reference.
 */
struct SketchStat {
    size_t selected;   // signatures written for this reference
    size_t safe;       // of those, how many satisfied the cross-reference margin
};

/**
 * Test whether a candidate signature is "2-safe": no k-mer in the reference
 * universe lies at Hamming distance 1 from it. Signatures are already unique, so
 * this makes the minimum distance to any foreign k-mer >= 2, meaning a single
 * substitution read error cannot turn a foreign k-mer into this signature.
 *
 * The distinct Bloom filter records only presence, not which reference a k-mer
 * belongs to, so a neighbor that occurs solely within this signature's own
 * reference also triggers a reject. This is deliberately conservative: it may
 * drop an otherwise-good signature but never keeps an unsafe one. ntHash is
 * canonical, so probing a mutated neighbor is reverse-complement-correct.
 *
 * The k-mer is hashed once; each of the 3k neighbors' hashes is then derived
 * from it in O(1) with NTMC64sub (ntHash is an XOR of per-base terms), so a
 * candidate costs one O(k) hash plus 3k Bloom probes instead of 3k O(k) hashes.
 *
 * The answer is a property of the k-mer and the filter, so the order in which the
 * neighbors are probed cannot change it, and a caller walking overlapping candidates
 * can say where to look first. A candidate one substitution away from a relative's
 * k-mer fails at the base where the two genomes differ, and so does every candidate
 * beside it that covers the same base. `failedAt` carries that base from one call to
 * the next as an offset into `sig` (-1: none): its three neighbors are probed before
 * the others, and on return it is the offset at which a neighbor was found, or -1
 * when the k-mer is 2-safe. A hint that is wrong costs three probes.
 *
 * @param sig  Candidate signature (length cfg.kmerLen).
 * @param dbFilter  Distinct Bloom filter over all universe k-mers.
 * @param failedAt  Optional, in and out: the offset to probe first / the offset that failed.
 * @return True if no Hamming-1 neighbor is present in the universe.
 */
bool isTwoSafe(const UniqSketchConfig& cfg, const std::string& sig, const BloomFilter& dbFilter,
               int* failedAt = nullptr) {
    static const char BASES[4] = {'A', 'C', 'G', 'T'};
    uint64_t fhVal = 0, rhVal = 0;
    NTC64(sig.c_str(), cfg.kmerLen, fhVal, rhVal);
    uint64_t hVal[cfg.nhash1];
    auto neighborPresent = [&](unsigned i) {
        const char orig = sig[i];
        for (char b : BASES) {
            if (b == orig) continue;
            NTMC64sub(fhVal, rhVal, i, orig, b, cfg.kmerLen, cfg.nhash1, hVal);
            if (dbFilter.contains(hVal)) return true;
        }
        return false;
    };
    const int first = (failedAt && *failedAt >= 0 && static_cast<unsigned>(*failedAt) < cfg.kmerLen) ? *failedAt : -1;
    if (first >= 0 && neighborPresent(static_cast<unsigned>(first))) return false;
    for (unsigned i = 0; i < cfg.kmerLen; ++i) {
        if (static_cast<int>(i) == first) continue;
        if (neighborPresent(i)) {
            if (failedAt) *failedAt = static_cast<int>(i);
            return false;
        }
    }
    if (failedAt) *failedAt = -1;
    return true;
}

/**
 * (a) and (b) of hasRunNeighbour, below, for one run of `sig`: the bases sig[i, j),
 * all the same, with another base of `sig` before them and after them
 * (0 < i < j < k); `least` is the N of --run-margin and `probe` is scratch.
 */
inline bool innerRunNeighbour(size_t least, const std::string& sig, size_t i, size_t j, const BloomFilter& dbFilter,
                              std::string& probe) {
    static const char BASES[4] = {'A', 'C', 'G', 'T'};
    const size_t k = sig.size(), n = j - i;
    if (n + 1 < least) return false;
    probe.reserve(k + 1);
    // (a) sig[0, j), one more of the run's base, sig[j, k)
    probe.assign(sig, 0, j).append(1, sig[i]).append(sig, j, k - j);
    if (dbFilter.contains(probe.c_str()) && dbFilter.contains(probe.c_str() + 1)) return true;
    if (n < least + 1) return false;
    // (b) sig without one base of the run, behind each base and then before each
    probe.assign(1, sig[i]).append(sig, 0, i).append(sig, i + 1, k - i - 1);
    for (char b : BASES) {
        probe[0] = b;
        if (dbFilter.contains(probe.c_str())) return true;
    }
    probe.erase(0, 1).append(1, sig[i]);
    for (char b : BASES) {
        probe[k - 1] = b;
        if (dbFilter.contains(probe.c_str())) return true;
    }
    return false;
}

/**
 * The margin against a run-length error (--run-margin=N, cfg.runMargin; 0 = off):
 * whether the universe holds a sequence that a read shows as `sig` after one base
 * gained or lost in a single-base run of N bases or more.
 *
 * isTwoSafe keeps a signature two substitutions away from every other k-mer of the
 * universe and says nothing of an insertion or a deletion. The one a sequencer makes
 * is a run of one base read a base too long or too short, the more often the longer
 * the run, and the length of such a run is also what most often differs between two
 * close genomes: the k-mers that tell them apart by it are unique, pass the
 * substitution margin, and are what a read of the other genome with that one error
 * shows.
 *
 * N counts the bases of the run as the other genome has it, the run that is misread,
 * because that length is what the rate of the error depends on. A run of n bases of
 * `sig`, with r its base, makes `sig` such a neighbour in three ways:
 *   (a) a base lost. The run has a base of `sig` on either side, n + 1 >= N, and the
 *       universe holds `sig` with the run one base longer: k + 1 bases, asked as
 *       their two k-mers, both of which it must hold. A read of that sequence that
 *       loses a base of its n + 1 shows `sig`.
 *   (b) a base gained. The run has a base of `sig` on either side, n - 1 >= N, and
 *       the universe holds `sig` with the run one base shorter: k - 1 bases, asked as
 *       the eight k-mers that are those bases behind a base or before one, of which
 *       it must hold one (whatever stands beside the k - 1 bases in the other genome,
 *       the read that gains a base in its n - 1 shows `sig`).
 *   (c) a base gained, at an end. The run is the first or the last n bases of `sig`,
 *       n - 1 >= N, and the universe holds `sig` with that first or last base another
 *       one than r: the other genome has n - 1 of r there and that base beside them,
 *       and the read that gains a base in the run shows `sig`. This k-mer is one
 *       substitution from `sig`, so isTwoSafe has refused the candidate already where
 *       the substitution margin is on; it is asked here so that the answer does not
 *       depend on that margin.
 * A run at an end of `sig` is no neighbour by a base lost: the read that loses a base
 * of the longer run shows, where its k-mer ends in the run, a k-mer of its own genome.
 * So at --run-margin=N a run of N - 1 or N bases inside `sig` is asked about (a)
 * alone, a longer one about (b) as well, and a run at an end from N + 1 bases on.
 *
 * Like isTwoSafe the test asks the distinct filter, which holds presence and not
 * which reference: a neighbour inside the candidate's own reference, or inside its
 * own node at a tree level, refuses it as well, and a false positive of the filter
 * refuses a candidate and never admits one. The answer is the same for `sig` and for
 * its reverse complement (the filter's hash is canonical). What is not asked: a run
 * of the other genome that begins or ends a contig or lies in a contig shorter than
 * k (a contig of k - 1 bases has no k-mer for the filter to hold, and a read of it
 * that gains a base shows one), an insertion or deletion that is no step of a run of
 * N or more (N = 1, every base, is not taken: uniqsketch.cpp), and a tandem repeat of
 * a longer unit.
 *
 * A caller walking overlapping candidates can say which run to ask about first, as
 * with isTwoSafe's hint: the candidates beside one that was refused for a run hold
 * that run too, with the neighbour's next k-mer, until their k-mer begins or ends in
 * it. innerRunNeighbour is the question for one run, and `inner` gives the run of a
 * refusal by (a) or (b) back: its bases are sig[inner->first, inner->second), and
 * {0, 0} says that there is none (no neighbour, or one by (c)).
 *
 * @param sig  Candidate signature (length cfg.kmerLen).
 * @param dbFilter  Distinct Bloom filter over all universe k-mers.
 * @param inner  Optional, out: the run inside `sig` at which a neighbour was found.
 * @return True if the universe holds such a neighbour (the candidate is not usable).
 */
inline bool hasRunNeighbour(const UniqSketchConfig& cfg, const std::string& sig, const BloomFilter& dbFilter,
                            std::pair<size_t, size_t>* inner = nullptr) {
    static const char BASES[4] = {'A', 'C', 'G', 'T'};
    const size_t least = cfg.runMargin, k = cfg.kmerLen;
    if (inner) *inner = {0, 0};
    if (least == 0 || sig.size() != k) return false;
    std::string probe;                                    // a k-mer, or the k + 1 bases of (a)
    for (size_t i = 0, j; i < k; i = j) {
        for (j = i + 1; j < k && sig[j] == sig[i]; ++j) {}
        if (i > 0 && j < k) {
            if (innerRunNeighbour(least, sig, i, j, dbFilter, probe)) {
                if (inner) *inner = {i, j};
                return true;
            }
        } else if (j - i >= least + 1) {
            // (c) the base of sig at the run's end of the k-mer, replaced
            for (const size_t at : {size_t(0), k - 1}) {
                if (at == 0 ? i != 0 : j != k) continue;
                probe = sig;
                for (char b : BASES) {
                    if (b == sig[i]) continue;
                    probe[at] = b;
                    if (dbFilter.contains(probe.c_str())) return true;
                }
            }
        }
    }
    return false;
}

/**
 * A reference's candidates as selection takes them: the candidate file `fPath`
 * read back (readCandidates) and held against this build's k and against the
 * reference as it is now, with the reference's contigs, split as checkRef split
 * them. False, with one line on stderr, for a file that cannot be read, a file
 * written for another k, and a file whose contigs are not the reference's by
 * number, name and length: a file cut at the end of a contig's record reads as
 * a candidate file with fewer contigs, and a genome that changed since the
 * candidates were written is refused rather than mis-read. A file without a
 * candidate is taken as it is and its reference is not read: `contigs` stays
 * empty.
 *
 * @param contigs  Receives the reference's sequences (with the wrap pad of --circular).
 */
inline bool loadCandidates(const UniqSketchConfig& cfg, const std::string& fPath, CandidateSet& cand,
                           std::vector<std::string>& contigs) {
    if (!readCandidates(fPath, cand)) return false;
    if (cand.total == 0) return true;
    if (cand.k != cfg.kmerLen) {
        std::cerr << "Error: " + fPath + " was written for k=" + std::to_string(cand.k) +
                     ", not k=" + std::to_string(cfg.kmerLen) + "\n";
        return false;
    }
    std::vector<std::string> names;
    std::vector<size_t> trueLens;
    scanFasta(cand.refPath, [&](const std::string& header, std::string& seq, size_t trueLen) {
        names.push_back(header);
        trueLens.push_back(trueLen);
        contigs.push_back(std::move(seq));
    }, wrapPad(cfg));
    bool same = contigs.size() == cand.runs.size();
    for (size_t r = 0; same && r < cand.runs.size(); r++)
        same = trueLens[r] == cand.runs[r].seqLen && names[r] == cand.runs[r].name;
    if (!same) {
        std::cerr << "Error: " + cand.refPath + " does not match the candidates in " + fPath +
                     " (changed since the build started?)\n";
        return false;
    }
    return true;
}

/**
 * Extract the unique k-mer set for a given reference.
 *
 * @param fPath  Path to a reference's candidate file (see CandidateWriter).
 * @param refId  Integer id assigned to the reference.
 * @param out  Stream receiving this reference's signatures. buildSketch passes a
 *             per-reference buffer so output order is independent of thread
 *             scheduling.
 * @param dbFilter  Distinct Bloom filter over the whole universe (margin check).
 * @return Number of signatures selected and how many met the margin.
 */
SketchStat getUniqSet(const UniqSketchConfig& cfg, const std::string& fPath, unsigned refId,
                      std::ostream& out, const BloomFilter& dbFilter) {
    // The candidate file is one this build wrote a moment ago. One that cannot be
    // read back, is of another k or does not fit its reference (loadCandidates)
    // ends the build: each was said and passed over, the reference got no
    // signature and the build its exit status 0.
    CandidateSet cand;
    std::vector<std::string> contigs;
    if (!loadCandidates(cfg, fPath, cand, contigs)) exit(EXIT_FAILURE);
    if (cand.total == 0) return {0, 0};

    // Candidates in the order selection walks them: by contig name, as the
    // sketch's contig column compares (byte order, shorter first on a tie),
    // then by position. With distinct names that is the runs in name order.
    // Two contigs with the same header interleave by position; that case
    // starts from file order and sorts, which is what always happened.
    const size_t nRuns = cand.runs.size();
    std::vector<uint32_t> runOrder(nRuns);
    std::iota(runOrder.begin(), runOrder.end(), 0u);
    auto nameLess = [&](uint32_t a, uint32_t b) {
        const std::string& x = cand.runs[a].name;
        const std::string& y = cand.runs[b].name;
        int c = std::strncmp(x.c_str(), y.c_str(), std::min(x.size(), y.size()));
        if (c != 0) return c < 0;
        return x.size() < y.size();
    };
    std::stable_sort(runOrder.begin(), runOrder.end(), nameLess);
    bool duplicateNames = false;
    for (size_t i = 1; i < nRuns; i++)
        if (!nameLess(runOrder[i - 1], runOrder[i])) duplicateNames = true;

    struct Cand { uint32_t run, pos; };
    std::vector<Cand> cands;
    cands.reserve(cand.total);
    if (!duplicateNames) {
        for (uint32_t r : runOrder)
            for (uint32_t p : cand.runs[r].pos) cands.push_back({r, p});
    } else {
        std::vector<uint32_t> rank(nRuns);
        for (size_t i = 0, k = 0; i < nRuns; i++) {
            if (i && nameLess(runOrder[i - 1], runOrder[i])) ++k;
            rank[runOrder[i]] = static_cast<uint32_t>(k);
        }
        for (uint32_t r = 0; r < nRuns; r++)
            for (uint32_t p : cand.runs[r].pos) cands.push_back({r, p});
        std::sort(cands.begin(), cands.end(), [&](const Cand& a, const Cand& b) {
            if (rank[a.run] != rank[b.run]) return rank[a.run] < rank[b.run];
            return a.pos < b.pos;
        });
    }
    for (CandidateRun& r : cand.runs) r.pos = std::vector<uint32_t>();
    if (cands.empty()) return {0, 0};

    // The contig column of the sketch: the header's first whitespace-delimited
    // token, which is what parsing the text candidate lines yielded. A header
    // without one gives "-": that of a file whose first line is ">" alone (a
    // later line of ">" alone leaves the header before it in force, scanFasta),
    // and a line of ">" and a tab wherever it stands (a blank after the ">" is
    // "_" by now, scanFasta, and is the contig's name). The column was left
    // empty, and a line with an empty column is five fields to the readers that
    // split it at runs of white space, the query's loader and the within-group
    // selection. One such reference among the 16 genomes of test/tree_rules
    // built with exit status 0 an index of which every tree query stopped
    // ("Error in parsing uniqsketch entry"), and the reference's within-group
    // signatures, read back from these lines, were dropped without a word (599
    // of 599).
    std::vector<std::string> contigToken(nRuns);
    for (size_t r = 0; r < nRuns; r++) {
        const std::string& n = cand.runs[r].name;
        size_t b = 0;
        while (b < n.size() && std::isspace(static_cast<unsigned char>(n[b]))) ++b;
        size_t e = b;
        while (e < n.size() && !std::isspace(static_cast<unsigned char>(n[e]))) ++e;
        contigToken[r] = e > b ? n.substr(b, e - b) : "-";
    }
    const std::string baseId = getBaseId(fPath);

    // Selection: spread the signatures along the genome.
    //
    // The genome (its contigs laid end to end in the order above) is cut into
    // `quota` windows of equal length, and the first usable candidate of every
    // window is taken. Windows left empty, because they hold no candidate or no
    // candidate passes the margin, do not hand their place to anyone; the quota
    // that remains goes to the windows that did supply one, each in proportion
    // to its candidates and capped at a common level when the shares exceed the
    // quota (pass 2 below; they usually add up to less, see there). The cap
    // binds only when the supplied windows' shares exceed the quota: a
    // reference that reaches it gets a flat density, one signature per window when
    // the windows outnumber the quota. Below the quota the cap is idle and a
    // window's share is its candidate share, which is the old allocation with
    // the slots the old grid left empty now filled: on a 120-genome E. coli
    // index at -c5000 no reference reaches the quota, the sketch grows from
    // 352797 to 373001 signatures, and the share of each reference's
    // signatures in its densest 2-kb window is unchanged (median 0.027).
    //
    // Selection used to space its slots over the candidate list instead, one per
    // total/quota candidates, and fill rates differ by locus: in the core of a
    // bacterial genome most candidates are a substitution away from a relative
    // and fail the strict margin, while every position of a foreign insertion
    // is a candidate and every one passes. On that 120-genome index a 785-bp
    // insertion holding 3 % of one genome's candidates took 21 % of its
    // chromosomal signatures (191 per kb against 0.15 elsewhere), a 65-kb
    // plasmid took 72 % of the whole set, and 717 reads of a human gut
    // metagenome with no Escherichia in it hit 155 of those signatures and
    // called the strain. Mobile sequence is both the most candidate-dense and
    // the most likely to turn up in organisms outside the index, which is
    // the same mechanism as the family-level erm(B) call fixed in the group
    // scan. Spacing by position does not cure that below the quota (the
    // insertion keeps its 150 signatures; that genome has 2-safe candidates in
    // 63 of 5000 windows, so any rule that honours the quota gives each of
    // them dozens), and the two rules that flattened regardless of the quota
    // were rejected on the sweep (pass 2 below); the query's breadth floor
    // (QuerySketchUtil.hpp, breadthRatio) is what closes the gut call. What
    // selection by position guarantees is a floor, one signature in every
    // window that has a usable candidate, and a flat layout for a reference at
    // its quota.
    //
    // Candidates are examined lazily, and only as far as needed: a window is
    // walked in position order until one candidate is usable (low-complexity
    // and homopolymer filters, the run margin when cfg.runMargin is set, and
    // the margin when cfg.minMargin >= 2; see examine for the order they are
    // tested in), so a dense window costs one margin check and a sparse one at
    // most its size.
    // In soft-margin mode a window with no 2-safe candidate takes its first
    // margin-1 one; strict mode leaves it empty.
    const size_t total = cands.size();
    const bool useMargin = (cfg.minMargin >= 2);
    const size_t quota = static_cast<size_t>(std::max(cfg.sketchnum, 1));

    // Global coordinate: contigs end to end in sorted order. Same-named contigs
    // share one span (their positions interleave in `cands`), so rank, not run,
    // indexes the offsets; with distinct names rank is the sorted position.
    std::vector<uint32_t> rankOf(nRuns);
    std::vector<uint64_t> rankLen;
    for (size_t i = 0; i < nRuns; i++) {
        if (i == 0 || nameLess(runOrder[i - 1], runOrder[i])) rankLen.push_back(0);
        rankOf[runOrder[i]] = static_cast<uint32_t>(rankLen.size() - 1);
        rankLen.back() = std::max<uint64_t>(rankLen.back(), cand.runs[runOrder[i]].seqLen);
    }
    std::vector<uint64_t> rankOffset(rankLen.size(), 0);
    for (size_t r = 1; r < rankLen.size(); r++) rankOffset[r] = rankOffset[r - 1] + rankLen[r - 1];
    const uint64_t genomeLen = std::max<uint64_t>(rankOffset.back() + rankLen.back(), 1);
    const size_t windows = static_cast<size_t>(std::min<uint64_t>(quota, genomeLen));
    auto windowOf = [&](const Cand& c) -> size_t {
        const uint64_t g = rankOffset[rankOf[c.run]] + c.pos;
        return static_cast<size_t>(std::min<uint64_t>(windows - 1, g * windows / genomeLen));
    };
    // cands is sorted by (rank, pos), so windows are contiguous ranges of it.
    std::vector<size_t> wBegin(windows + 1, total);
    for (size_t i = 0, w = 0; i < total; i++) {
        const size_t wi = windowOf(cands[i]);
        while (w <= wi) wBegin[w++] = i;
    }

    struct Pick { size_t index; std::string seq; bool safe; };
    std::vector<Pick> picks;
    picks.reserve(std::min(quota, total));
    std::vector<char> noSafeLeft(windows, 0);       // a full walk of the window found no 2-safe candidate

    // Where the last margin failure was, as (contig, base): the next candidate that
    // covers that base probes it first (isTwoSafe's hint).
    uint32_t failRun = UINT32_MAX;
    uint64_t failBase = 0;
    // Where the run margin last refused a candidate for a run inside it
    // (hasRunNeighbour, (a) and (b)): the bases [nearBegin, nearEnd) of contig
    // nearRun. The candidates that follow hold the same run, nearly all of them
    // beside the neighbour's next k-mer, until their k-mer begins in it. Each is
    // asked about that run first and refused on it: left to the order below it
    // would first pass the margin's 3k probes, as a k-mer that differs from the
    // other genome by a base of a run mostly does, and then be refused all the
    // same. The candidates picked are the same, because the question is put only
    // to a candidate of that contig whose k-mer holds the run with a base before
    // it and a base behind it, and is then the one hasRunNeighbour puts for that
    // run. innerRunNeighbour takes the bases it is given for a run of the
    // signature: asked of a candidate of another contig, of a k-mer that begins
    // or ends in the run, or at the offsets of the other strand, it would ask
    // about a run that is not there and could refuse a candidate the rule keeps.
    uint32_t nearRun = UINT32_MAX;
    uint64_t nearBegin = 0, nearEnd = 0;
    std::string nearProbe;
    // 0: unusable; 1: usable, margin 1 (or margin not required); 2: usable, 2-safe.
    //
    // `exact` says whether the caller needs to tell 0 from 1 when the margin is
    // checked. It does only while it is looking for a soft-margin fallback; in strict
    // mode, and once a fallback is in hand, a candidate matters only if it is usable
    // AND 2-safe, and then any value other than 2 means "not this one". The two
    // conditions are independent, so they are then tested cheapest-to-refute first:
    // the margin, which the hint settles in three probes for a candidate beside one
    // that failed (most of a dense lineage's candidates), before the entropy, which
    // was five k'-mer spectra and a few hundred logarithms per candidate until it
    // was taken from a table (EntropyTable), and used to be computed for every
    // candidate the margin then rejected. The candidates picked are the same.
    auto examine = [&](size_t i, bool checkMargin, bool exact, std::string& useq) -> int {
        const Cand& c = cands[i];
        const std::string fwd = contigs[c.run].substr(c.pos, cfg.kmerLen);
        useq = get_canonical(fwd);
        // The signature is the canonical k-mer: an offset into it counts from the
        // other end of the candidate when the canonical form is the reverse complement.
        const bool rc = (useq != fwd);
        const size_t k = cfg.kmerLen;
        if (cfg.runMargin != 0 && nearRun == c.run && c.pos < nearBegin && nearEnd < c.pos + k) {
            const size_t b = nearBegin - c.pos, e = nearEnd - c.pos;      // the run in the candidate as the contig has it
            if (innerRunNeighbour(cfg.runMargin, useq, rc ? k - e : b, rc ? k - b : e, dbFilter, nearProbe)) return 0;
        }
        // The run margin is asked last, and with the others only of a candidate that
        // has passed the substitution margin wherever the caller needs no exact
        // answer: it probes the filter, a memory round trip for every k-mer it asks.
        auto unusable = [&]() {
            if (lowComplexity(cfg, useq) || hasLongHomopolymer(cfg, useq)) return true;
            std::pair<size_t, size_t> inner;
            if (!hasRunNeighbour(cfg, useq, dbFilter, &inner)) return false;
            if (inner.second != 0) {
                nearRun = c.run;
                nearBegin = c.pos + (rc ? k - inner.second : inner.first);
                nearEnd = c.pos + (rc ? k - inner.first : inner.second);
            }
            return true;
        };
        if (!checkMargin) return unusable() ? 0 : 1;
        if (exact && unusable()) return 0;
        const int last = static_cast<int>(cfg.kmerLen) - 1;
        int at = -1;
        if (failRun == c.run && failBase >= c.pos && failBase - c.pos < cfg.kmerLen) {
            const int off = static_cast<int>(failBase - c.pos);
            at = rc ? last - off : off;
        }
        if (isTwoSafe(cfg, useq, dbFilter, &at)) return (exact || !unusable()) ? 2 : 0;
        failRun = c.run;
        failBase = c.pos + static_cast<uint64_t>(rc ? last - at : at);
        return 1;
    };
    // Take the first usable candidate in [a, b), a range inside window w, or
    // report that it has none. On the window's first call, in soft-margin mode,
    // a window with no 2-safe candidate yields its first margin-1 one; strict
    // mode leaves it empty. Either way a window once found to have no 2-safe
    // candidate is not probed for the margin again.
    auto takeIn = [&](size_t w, size_t a, size_t b) -> bool {
        const bool wantSafe = useMargin && !noSafeLeft[w];
        const bool wholeWindow = (a == wBegin[w] && b == wBegin[w + 1]);
        // The margin-1 fallback is taken only from a walk of the whole window in
        // soft-margin mode, and it is the first one: until it is found the walk
        // needs examine's exact answer, afterwards (and everywhere else) it does not.
        const bool wantFallback = wantSafe && wholeWindow && !cfg.strictMargin;
        size_t fallback = total;
        std::string fallbackSeq, useq;
        for (size_t i = a; i < b; i++) {
            const bool exact = wantFallback && fallback == total;
            const int v = examine(i, wantSafe, exact, useq);
            if (v == 2 || (v == 1 && !wantSafe)) {
                picks.push_back({i, useq, v == 2});
                return true;
            }
            if (exact && v == 1) { fallback = i; fallbackSeq = useq; }
        }
        if (wantSafe && wholeWindow) {
            noSafeLeft[w] = 1;
            if (!cfg.strictMargin && fallback != total) {
                picks.push_back({fallback, fallbackSeq, false});
                return true;
            }
        }
        return false;
    };

    // Pass 1: the first usable candidate of every window.
    std::vector<size_t> active;             // windows that supplied
    std::vector<size_t> firstPick(windows, total);
    for (size_t w = 0; w < windows && picks.size() < quota; w++) {
        if (wBegin[w] == wBegin[w + 1]) continue;
        if (takeIn(w, wBegin[w], wBegin[w + 1])) { active.push_back(w); firstPick[w] = picks.back().index; }
    }
    // Pass 2: the unfilled quota goes to the windows that supplied. A window's
    // share is its share of the candidates, quota * (its candidates / total),
    // capped at a common level chosen so that the shares add up to the quota.
    // The share is laid out as equal runs of the window's candidate list, one
    // pick per run (the first usable), which inside a window is what the old
    // slots did over the whole list.
    //
    // The candidate share alone was the old rule, and it concentrated: a
    // 785-bp foreign insertion that held 3 % of a genome's candidates took 21 %
    // of its chromosomal signatures, because every one of its positions is a
    // candidate and every one passes the margin while the core's mostly do not.
    // An equal share for every supplied window (tried first) concentrated the
    // other way: a window whose supply is one 74-bp cluster of
    // substitution-overlapping k-mers got the same dozen picks as a window with
    // candidates throughout, 12 to 17 signatures within one read length, where
    // the candidate share had given it 2 to 4. A read from a close relative
    // carrying the two coincident errors that make this genome's k-mers look
    // like its own hits every signature whose k-mer covers both sites, so a
    // dozen in one cluster is a single-read call: four false rows on the
    // 120-genome sweep that had none. Taking a window's share as its next
    // usable candidates (tried second) put the share at consecutive positions
    // (18 such rows). Capping the candidate share at a common level is the old
    // allocation for a reference below its quota, and a flat one for a
    // reference at it. The picks move either way, since a run is laid over a
    // window's candidates where a slot was laid over the whole list: on the
    // 8-phage index at -c500 the four phages that take their whole pool are
    // unchanged and the other four keep 1 to 101 of 500 (1834 of 2835
    // signatures change); on the 120-genome index 7 of 119 references are
    // unchanged and 24 % of the old signatures are kept. No row of either
    // 280-mixture sweep changes, nor the abundance error.
    if (!active.empty() && picks.size() < quota) {
        // Each window's candidate share, then the water level: the largest cap L
        // with sum(min(candShare, L)) <= quota, and the remainder as one more to
        // the first windows (in position order) still above L. A share is
        // ceil(nw * quota / total), and `total` counts every candidate of the
        // reference, those of the windows that supplied nothing included, so the
        // shares of the supplying windows add up to about quota * (their
        // candidates / total) and reach the quota only when nearly every
        // candidate lies in a supplying window: for 32 of the 525 selections
        // below the quota on the 120-genome E. coli index, 92 of 3866 on the
        // 1000-genome one and 350 of 18348 on the 5493-genome one. The picks
        // fall short of the shares in turn: a share
        // is laid out below as equal runs of the window's candidates, and a run
        // gives its first usable candidate or nothing. A run whose candidates
        // all fail the margin loses its place; a run of usable ones gives one.
        // On 5493 E. coli one leaf reaches -c5000, and 3468 leaves with 5000
        // candidates or more hold fewer signatures (median 1638).
        std::vector<size_t> candShare(windows, 0);
        size_t maxShare = 1;
        for (size_t w : active) {
            const size_t nw = wBegin[w + 1] - wBegin[w];
            candShare[w] = std::max<size_t>(1, static_cast<size_t>(
                (static_cast<unsigned __int128>(nw) * quota + total - 1) / total));
            maxShare = std::max(maxShare, candShare[w]);
        }
        auto sumAt = [&](size_t L) {
            size_t s = 0;
            for (size_t w : active) s += std::min(candShare[w], L);
            return s;
        };
        size_t lo = 1, hi = maxShare;                     // largest L with sumAt(L) <= quota
        while (lo < hi) {
            const size_t mid = lo + (hi - lo + 1) / 2;
            if (sumAt(mid) <= quota) lo = mid; else hi = mid - 1;
        }
        const size_t level = lo;
        size_t remainder = quota - std::min(quota, sumAt(level));
        std::vector<size_t> share(windows, 0);
        for (size_t w : active) {
            share[w] = std::min(candShare[w], level);
            if (remainder && candShare[w] > level) { ++share[w]; --remainder; }
        }
        for (size_t sub = 1, more = true; more && picks.size() < quota; sub++) {
            more = false;
            for (size_t w : active) {
                if (picks.size() >= quota) break;
                if (sub >= share[w]) continue;
                more = true;
                const size_t wb = wBegin[w], nw = wBegin[w + 1] - wb;
                const size_t a = wb + sub * nw / share[w];
                const size_t b = wb + (sub + 1) * nw / share[w];
                if (b <= firstPick[w] || a >= b) continue;          // pass 1's run, or an empty one
                takeIn(w, std::max(a, firstPick[w] + 1), b);
            }
        }
    }

    // Position order, as the candidates are, so two builds of the same index
    // are comparable line by line.
    std::sort(picks.begin(), picks.end(), [](const Pick& a, const Pick& b) { return a.index < b.index; });
    size_t safeCount = 0;
    for (const Pick& p : picks) {
        const Cand& c = cands[p.index];
        safeCount += p.safe;
        // `out` is this reference's private buffer, so no lock is needed. No
        // claim filter across references either: a candidate is a k-mer the
        // solid filter does not contain, and a Bloom filter has no false
        // negatives, so a k-mer in two references, or twice in one, is a
        // candidate for neither (see GroupScanner for why the filter went).
        out << p.seq << "\t" << refId << "\t" << baseId
            << "\t" << cfg.numRef << "\t" << contigToken[c.run] << "\t" << c.pos << "\n";
    }
    return SketchStat{picks.size(), safeCount};
}

/**
 * Get the unique k-mer count from a stat line for sorting.
 *
 * @param sketchLine  Tab-separated line: path, count, refId.
 * @return Number of unique k-mers.
 */
inline int sketchRank(const std::string& sketchLine) {
    std::istringstream ss(sketchLine);
    std::string sketchPath;
    int sketchCount;
    ss >> sketchPath >> sketchCount;
    return sketchCount;
}

/**
 * Construct the unique sketch for the reference universe.
 *
 * @param statFile  Path to the unique k-mer stat file for all references.
 * @param dbFilter  Distinct Bloom filter over the whole universe (margin check).
 */
void buildSketch(const UniqSketchConfig& cfg, const std::string& statFile, const BloomFilter& dbFilter) {
    std::ifstream tsvIn(statFile);
    std::vector<std::string> uniqStats;
    std::string line;
    while (std::getline(tsvIn, line)) {
        uniqStats.push_back(line);
    }

    std::sort(uniqStats.begin(), uniqStats.end(),
              [](const std::string& s1, const std::string& s2) {
                  return sketchRank(s1) < sketchRank(s2);
              });

    // Each reference writes its signatures into its own buffer, and the buffers
    // are emitted in reference order once the parallel loop is done. Writing
    // straight to the file from inside the loop (as this used to) made the block
    // order follow thread completion, so two builds of the same index produced
    // the same signatures in a different line order -- a real reproducibility
    // gap, invisible to any check that sorted the file first.
    std::vector<std::ostringstream> perRef(uniqStats.size());

    // A reference that ends the build with no signatures can never be reported by
    // any query, at any threshold. The candidate scan already warns when the pool
    // itself is empty (an identical reference, or a file yielding no k-mers), but a
    // reference whose pool is non-empty and is then consumed entirely by the
    // entropy, homopolymer and margin filters used to pass in silence. On an
    // internal 40-reference set 14 references held no signatures and only 7 said
    // so; the 7 that did not had pools of 56 to 560 candidates, and one of them was
    // the dominant vector of a sample the screen then reported nothing for.
    size_t totalSel = 0, totalSafe = 0;
    std::vector<size_t> refSelected(uniqStats.size(), 0);
    std::vector<size_t> refCandidates(uniqStats.size(), 0);
    std::vector<std::string> refPath(uniqStats.size());
    // Node signatures with carriers (NodeCarrierUtil.hpp): a tree node whose unique
    // candidates leave its quota short draws the rest from its carried pool, a
    // second candidate file beside the first, with the same selection on the
    // shortfall as its quota. The unique signatures are exactly those selected
    // without the pool; the carried ones follow them in the reference's block.
    const size_t quota = static_cast<size_t>(std::max(cfg.sketchnum, 1));
    size_t totalFill = 0, refsFilled = 0, refsShort = 0;
    #pragma omp parallel for schedule(dynamic) reduction(+:totalSel, totalSafe, totalFill, refsFilled, refsShort)
    for (unsigned i = 0; i < uniqStats.size(); i++) {
        std::istringstream uniqstm(uniqStats[i]);
        std::string sketchPath;
        size_t sketchCount, sketchRefId;
        uniqstm >> sketchPath >> sketchCount >> sketchRefId;
        SketchStat st = getUniqSet(cfg, sketchPath, sketchRefId, perRef[i], dbFilter);
        const std::string carriedPath = carriedCandidatePath(sketchPath);
        if (st.selected < quota && fileExists(carriedPath)) {
            UniqSketchConfig fill = cfg;
            fill.sketchnum = static_cast<int>(quota - st.selected);
            SketchStat ft = getUniqSet(fill, carriedPath, sketchRefId, perRef[i], dbFilter);
            st.selected += ft.selected;
            st.safe += ft.safe;
            totalFill += ft.selected;
            refsFilled += ft.selected > 0;
            refsShort += st.selected < quota;
        }
        // The candidate files are scratch from here on: nothing in the build reads
        // them again and no query opens them (45 % of a 5493-genome index directory,
        // 24119 of its 25259 files).
        if (!cfg.keepCandidates) {
            std::remove(sketchPath.c_str());
            std::remove(carriedPath.c_str());
        }
        refSelected[i] = st.selected;
        refCandidates[i] = sketchCount;
        refPath[i] = sketchPath;
        totalSel += st.selected;
        totalSafe += st.safe;
    }

    std::ofstream out(cfg.outfile);
    for (const auto& buf : perRef) out << buf.str();
    out.close();
    if (!out) {
        // The product of the build: a sketch that is missing or cut short (a full
        // disk) must not end in exit status 0.
        std::cerr << "Error: could not write the sketch " << cfg.outfile << "\n";
        exit(EXIT_FAILURE);
    }

    if (totalFill || refsShort) {
        std::cout << "Node carriers: " << totalFill << " signatures from carried candidates fill "
                  << refsFilled << " representative(s) below quota";
        if (refsShort) std::cout << " (" << refsShort << " still below it)";
        std::cout << "\n";
    }

    if (cfg.minMargin >= 2) {
        std::cout << "Signatures satisfying margin >= " << cfg.minMargin << ": "
                  << totalSafe << " / " << totalSel;
        if (totalSel) {
            std::cout << " (" << std::setprecision(1) << std::fixed
                      << 100.0 * static_cast<double>(totalSafe) / totalSel << "%)";
        }
        std::cout << "\n";
    }

    // What "no signatures" means depends on the build. In a flat index the
    // reference can never be reported. In a tree index the leaf sketch is not the
    // only way to a leaf: within-group signatures or a family row reach it as
    // well, where it has them, so the leaf-level message says what is missing and
    // what such a reference needs, not that it is lost and not that it is reached.
    // Which of the two a reference has, if either, is found after this function,
    // when the within-group signatures are selected and the reachability scan has
    // run (reportReachability, whose line says it). A coarse level's
    // representatives get one summary line and no advice: a representative
    // without level signatures just has no family row at that level, and the
    // candidate scan has already named the empty pools.
    size_t noSignature = 0, consumed = 0;
    const size_t namedMax = 20;   // per-reference lines before "and N more"
    const bool coarse = !cfg.levelLabel.empty();
    for (unsigned i = 0; i < refSelected.size(); i++) {
        if (refSelected[i] != 0) continue;
        noSignature++;
        // Pools that were empty to begin with were already named by the candidate
        // scan; naming them twice would bury the ones nobody has heard about.
        if (refCandidates[i] == 0 || coarse) continue;
        if (++consumed > namedMax) continue;
        std::cerr << "Warning: " << getBaseId(refPath[i]) << ": no signatures selected from "
                  << refCandidates[i] << " unique k-mer(s) (entropy, homopolymer"
                  << (cfg.runMargin ? ", margin or run-margin" : " or margin") << " filter consumed the pool)"
                  << (cfg.treeBuild ? "; it has no leaf signatures of its own\n"
                                    : "; it can never be reported\n");
    }
    if (consumed > namedMax) {
        std::cerr << "Warning: ... and " << consumed - namedMax
                  << " more references whose candidate pool the filters consumed\n";
    }
    if (noSignature == 0) return;
    if (coarse) {
        std::cerr << cfg.levelLabel << ": " << noSignature << " of " << refSelected.size()
                  << " representatives hold no signatures at this level (no family row there)\n";
    } else if (cfg.treeBuild) {
        // The words that say the need are compiled where the translation unit
        // defines UNIQSKETCH_LEAF_SUMMARY_SAYS_NEED before its includes, as
        // uniqsketch does, the one tool that calls this function. Without the name
        // the function is what it was, token for token: querysketch, which includes
        // this header and so compiles the function without ever calling it, does not
        // define the name and is the same binary. The words under #else said of
        // every such reference what holds of those alone that have within-group
        // signatures or a family row in an index that a query takes.
        std::cerr << noSignature << " of " << refSelected.size()
#ifdef UNIQSKETCH_LEAF_SUMMARY_SAYS_NEED
                  << " references hold no leaf signatures; they need within-group signatures or"
                     " a family row to be reported at all\n";
#else
                  << " references hold no leaf signatures; they are reachable only through"
                     " within-group signatures and family rows\n";
#endif
    } else {
        // What would reach them is said for each margin in force, side by side,
        // because which filter consumed a pool is not known here: the remedies of
        // the substitution margin, and before them that of the run margin when a
        // pool that held candidates gave no signature. So a remedy is named where
        // it reaches nothing: a lower --min-margin where the run margin alone
        // consumed the pool, a larger --run-margin where another filter did, and
        // at N = k - 1, the largest N. A pool that was empty to begin with is not
        // the run margin's doing: with nothing but such pools it is not named.
        const bool margin = cfg.strictMargin || cfg.minMargin >= 2;
        const bool run = cfg.runMargin != 0 && consumed != 0;
        std::cerr << noSignature << " of " << refSelected.size()
                  << " references hold no signatures and can never be reported";
        if (margin || run) {
            std::cerr << ";";
            if (run) std::cerr << " a larger --run-margin or none," << (margin ? "" : " or");
            if (margin) std::cerr << " a lower --min-margin, dropping --strict-margin or";
            std::cerr << " a --tree index (which adds within-group signatures and family-level calls) would reach them";
        }
        std::cerr << "\n";
    }
}

#endif // UNIQSKETCHUTIL_HPP_