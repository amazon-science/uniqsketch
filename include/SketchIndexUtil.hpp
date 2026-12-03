#ifndef SKETCHINDEXUTIL_HPP_
#define SKETCHINDEXUTIL_HPP_

/**
 * The index of a query as flat arrays.
 *
 * A query used to hold every sketch as string-keyed maps: per file a seq -> ref map
 * and one seq -> hits map per reference, so every line was two map nodes and two heap
 * strings, and every within-group line a struct of four strings and a vector. On
 * the 5 493-genome tree index (35.0 M lines in six files, 9.25 GB of text) that was
 * 17.2 to 17.9 GiB and 25.5 to 27.4 s of load at 32 threads, 40.3 to 44.4 s at 4
 * (measured in review), most of a query.
 *
 * Nothing the queries compute needs a map. They need, per sketch, which reference a
 * k-mer counts for when several lines hold it (the first), which references have it
 * as a signature (above the last level that one alone; in the last level each that
 * lists it, hit or not: SketchLevel), whether it has carriers and which (those
 * of the first line that names any), above the last level which leaves hold the
 * k-mer of a line that is no signature of its reference, a counter per signature,
 * and the k-mer itself to confirm a hash hit and to print a log line. Here every
 * line is a number: its k-mer is packed two bits a base into one array, the lines
 * of all files are sorted once by the k-mer's hash, and what the maps decided line
 * by line is decided run by run of equal k-mers. The entries of the query index
 * (QueryIndex) come out of that order as they are, and the rest is a dozen arrays
 * indexed by line, by reference or by signature.
 *
 * The files are read with ordinary reads, in byte ranges on the team, and nothing of
 * their text is kept: a sketch that is rewritten while a query runs cannot end the
 * query with a signal, and the text is not part of the query's memory (a thread
 * holds the range it parses, 8 MB and the rest of its last line). A sketch is
 * opened once and read through that one descriptor, so what is read, and what is
 * judged to have changed meanwhile, is the file the query opened, whatever becomes
 * of its name. Every line goes through splitSketchLine (SketchLineUtil.hpp) and is
 * held to what a sketch line is; a line that the load refuses ends the query with
 * its file and its number. SketchIndex::load says which lines those are, and which
 * are taken although no build writes them (blanks around the fields, fields after
 * those that are read, a k-mer on several lines of a leaf sketch or of a flat
 * build's, lower case, a level line of six fields, CR LF line ends).
 *
 * The arrays follow the number of lines, where the maps followed the number of
 * distinct signatures: a sketch that repeats its lines, which no build writes,
 * takes more here than it did (a 4.32 GB leaf sketch of repeated lines: 2.84 GB
 * where the maps took 0.64 GB at 4 threads, measured in review).
 */

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "QuerySketchUtil.hpp"
#include "SketchLineUtil.hpp"

// The read a load makes of an open sketch: pread(2). The unit suite defines another
// before it includes this header, one that can bring a part of what it was asked
// for and that a signal can interrupt, which a local file system does to no read
// of a file (SketchIndex::readAt). The tools are compiled with pread itself.
#ifndef UNIQSKETCH_SKETCH_PREAD
#define UNIQSKETCH_SKETCH_PREAD ::pread
#endif

/** A line of the index under the hash of its k-mer: what the lines are sorted by (parallelSort). */
struct HashedLine {
    uint64_t first;         // the hash
    uint32_t second;        // the line
    bool operator<(const HashedLine& o) const { return first != o.first ? first < o.first : second < o.second; }
};

/**
 * A carrier list in the index: the ids as the difference from the id before, sign
 * folded into the lowest bit, seven bits a byte. The lists the build writes ascend,
 * so nearly every id is one byte where it was four: the within-group sketch of the
 * 5 493-genome index holds 308.7 M carrier ids (measured in review).
 */
inline void appendCarrier(std::vector<uint8_t>& out, uint32_t id, uint32_t& before) {
    const int64_t d = static_cast<int64_t>(id) - static_cast<int64_t>(before);
    uint64_t z = (static_cast<uint64_t>(d) << 1) ^ static_cast<uint64_t>(d >> 63);
    while (z >= 0x80) {
        out.push_back(static_cast<uint8_t>(z) | 0x80);
        z >>= 7;
    }
    out.push_back(static_cast<uint8_t>(z));
    before = id;
}

/** The ids of the carrier list in [p, e), in the list's order; fn(id) returns false to stop. */
template <class F>
inline void forEachCarrier(const uint8_t* p, const uint8_t* e, F&& fn) {
    uint32_t id = 0;
    while (p < e) {
        uint64_t z = 0;
        unsigned shift = 0;
        while (*p & 0x80) {
            z |= static_cast<uint64_t>(*p++ & 0x7F) << shift;
            shift += 7;
        }
        z |= static_cast<uint64_t>(*p++) << shift;
        const int64_t d = static_cast<int64_t>(z >> 1) ^ -static_cast<int64_t>(z & 1);
        id = static_cast<uint32_t>(static_cast<int64_t>(id) + d);
        if (!fn(id)) return;
    }
}

/**
 * The byte ranges in which the map loader read a sketch of `bytes` bytes when the
 * query had `threads` threads and loaded `files` sketches side by side (1 for a flat
 * query): one thread per file, each file in as many ranges of `minBytes` or more as
 * the remaining threads allowed. The ranges decided how a reference's signature map
 * was put together, and that map's order is the order of its lines in the log_ file
 * (SketchIndex::mapOrder).
 *
 * @param minBytes  the smallest range the map loader made, 32 MB (tests lower it).
 */
inline unsigned mapLoaderRanges(unsigned threads, size_t files, uint64_t bytes, uint64_t minBytes = uint64_t(32) << 20) {
    const uint64_t inner = std::max<uint64_t>(1, threads / std::max<size_t>(files, 1));     // the threads a file had: one, or more
    return static_cast<unsigned>(std::min<uint64_t>(inner, bytes / std::max<uint64_t>(1, minBytes) + 1));
}

/** One sketch of the index: a tree level, the leaf level, or the sketch of a flat query. */
struct SketchLevel {
    unsigned level = 0;                     // the tree level (0 in a flat query)
    std::string path;
    uint64_t bytes = 0;                     // size of the file
    unsigned kmerLen = 0;                   // length of its first signature (0: the file has no byte)
    uint32_t numRef = 0;                    // the number of references its first line names (0: the file has no byte)
    std::vector<std::string> ref;           // refId -> name, that of the reference's last line (empty: no line)
    // The signatures of each reference, in the order of their first lines. A k-mer
    // that two references list counts for the reference of its first line in the
    // file alone. Above the last level it is a signature of that reference alone:
    // the build writes such a k-mer where two nodes of a level are both filled
    // from sequence they share (a carried signature of each, NodeCarrierUtil.hpp),
    // and the second node's line can never be hit. Kept in that node's set, as the
    // per-reference maps had it, it stayed in the sigs_total of the node's family
    // row, which was judged on signatures no read could give it: the abundance low
    // by their share, the breadth under the floor where they were the larger part.
    // In the last level it is a signature of both and the other's counter stays at
    // zero, as it did: no build writes a k-mer under two references into a leaf
    // sketch or into the sketch of a flat build, and a level sketch that a flat
    // query is given as its one sketch is read as one of those.
    std::vector<uint32_t> memberBegin;      // per reference: its signatures are [memberBegin[r], memberBegin[r + 1])
    std::vector<uint32_t> memberLine;       // per signature: its first line under the reference (a line of the index)
    std::vector<uint32_t> cnt;              // per signature: hits
    std::vector<uint8_t> dead;              // per signature: set aside for this sample (SketchLevel::erase)
    std::vector<uint32_t> live;             // per reference: signatures not set aside
    // Above the last level, the lines that are no signature of their reference
    // because an earlier line gives their k-mer to another: per reference, the
    // leaves that hold the k-mer of such a line, and of how many of its lines each.
    // Which leaves hold a k-mer the level says itself: its carriers are the genomes
    // outside the first node that hold it, the members of the other nodes that list
    // it among them. The build counts for a member every line of its node whose
    // k-mer its genome holds (ancestor_signatures.tsv), these lines too, and the
    // query takes them from that count (cededCarried). Empty where the level has
    // no such line, or none whose k-mer names carriers.
    std::vector<uint32_t> cededBegin;       // per reference: its leaves are [cededBegin[r], cededBegin[r + 1]) of
    std::vector<uint32_t> cededLeaf;        //   cededLeaf, ascending, each with
    std::vector<uint32_t> cededLines;       //   the number of such lines whose k-mer it holds
    size_t distinct = 0;                    // distinct k-mers of the sketch
    unsigned targetBase = 0;                // reference r is target targetBase + r of the query index
    unsigned slotBase = 0;                  // signature m is slot slotBase + m
    uint32_t lineBase = 0;                  // its lines are lineBase .. lineBase + lines - 1 of the index, in file order
    uint32_t lines = 0;

    /** Signatures of reference r that were hit and are not set aside. */
    size_t sigsHit(unsigned r) const {
        size_t n = 0;
        for (uint32_t m = memberBegin[r]; m < memberBegin[r + 1]; m++) n += (!dead[m] && cnt[m] != 0);
        return n;
    }
    /** Signature m leaves the set of reference r for this sample. */
    void erase(unsigned r, uint32_t m) {
        if (!dead[m]) { dead[m] = 1; --live[r]; }
    }
    /** Of the lines of reference r that are no signature of it (cededBegin), those whose k-mer leaf `leaf` holds. */
    size_t cededCarried(unsigned r, uint32_t leaf) const {
        if (static_cast<size_t>(r) + 1 >= cededBegin.size()) return 0;
        const auto begin = cededLeaf.begin() + cededBegin[r], end = cededLeaf.begin() + cededBegin[r + 1];
        const auto at = std::lower_bound(begin, end, leaf);
        return at != end && *at == leaf ? cededLines[static_cast<size_t>(at - cededLeaf.begin())] : 0;
    }
};

struct SketchIndex {
    /** A coarse-level signature with carriers: a signature of its node, and a target of its own. */
    struct Carried {
        uint32_t level;                     // index into `levels`
        uint32_t ref;                       // the node's position at that level
        uint32_t member;                    // the signature (SketchLevel::memberLine)
        uint64_t listBegin, listEnd;        // its carriers, in levelLists
    };

    /**
     * What a load holds itself to. The defaults are the query's; tests lower them
     * to meet, on files of a few kilobytes, what the query meets on files of
     * gigabytes.
     */
    struct Limits {
        uint64_t rangeBytes = uint64_t(8) << 20;        // the bytes a thread reads and parses at a time
        uint64_t mapRangeBytes = uint64_t(32) << 20;    // the smallest byte range of the map loader (mapLoaderRanges)
        // The longest line taken, without its line end. A within-group line that
        // names every one of a million leaves as a carrier is under 8 MB; the
        // longest line of the 5 493-genome index has 22 165 bytes (22 166 with its
        // line end). A file without line ends, zeros where a sketch was, is
        // refused at its first line, not read whole by every thread whose range
        // lies in it.
        uint64_t lineBytes = uint64_t(64) << 20;
        // What a query numbers in 32 bits: the lines of the index, and its targets,
        // which are at most the references the level sketches number and the lines.
        uint64_t lines = UINT32_MAX - 1;
    };
    Limits limits;
    // The bytes read of the sketches so far: what a load costs. A sketch is read
    // three times. When it is opened: its first line, a block at a time, up to
    // the block that holds its line end and at most one byte beyond the longest
    // line. When its lines are counted: every byte but its last. When they are
    // parsed, range by range: of a range in which a line begins, every byte, the
    // byte before it and, where it does not end with a line end, the rest of its
    // last line, as a first line is read; of a range in which none begins, which
    // is counted again, every byte but its last and the byte before it. Tests hold
    // a load to that count, on files that cost more read any other way (zeros
    // where the first line, or the rest of the last one, was).
    std::atomic<uint64_t> bytesRead{0};

    unsigned kmerLen = 0;                   // the index's k
    std::vector<SketchLevel> levels;        // coarsest first; the last is the leaf level, or the flat query's sketch
    QueryIndex index;                       // every signature, by hash

    // Per line of the index (the levels' lines, then the within-group ones), in file order.
    RawVector<uint64_t> kmers;              // the k-mer, two bits a base (QueryIndex::kmerWords words)
    RawVector<uint8_t> lineFlag;            // LOWER_CASE and what the load decides (see the enum)
    std::vector<uint32_t> rawLine;          // the lines whose signature holds a lower-case letter, ascending,
    std::vector<std::string> rawText;       // and their text as it is in the file

    // The last level, for the log_ file's order and the signature loci.
    std::vector<uint32_t> refLineBegin;     // per reference: its lines, repeats included, are refLine[refLineBegin[r] ..
    std::vector<uint32_t> refLine;          //   refLineBegin[r + 1]), in file order
    std::vector<uint32_t> mapRangeLine;     // the first line of each range the map loader read after its first (mapLoaderRanges)
    RawVector<uint64_t> leafContig;         // per line of the last level: std::hash of its contig name, and
    RawVector<uint32_t> leafPos;            //   its position (kept when load() is asked for positions)

    // Within-group signatures (sketch_group.tsv), in file order.
    std::string groupPath;                  // empty: not asked for
    uint64_t groupBytes = 0;
    uint32_t groupNumRef = 0;               // the number of references its first line names (0: no byte, or not there)
    bool groupFound = false;                // the file is there
    uint32_t groupLineBase = 0;             // within-group signature g is line groupLineBase + g of the index
    uint32_t groups = 0;
    RawVector<uint32_t> groupRef;           // the leaf it belongs to
    RawVector<uint32_t> groupPos;
    RawVector<uint64_t> groupContig;        // std::hash of its contig name
    RawVector<uint32_t> groupFirst;         // the first within-group signature with its k-mer
    RawVector<uint64_t> groupListBegin;     // its carriers are groupLists[groupListBegin[g] .. groupListBegin[g + 1])
    RawVector<uint8_t> groupLists;          //   (appendCarrier)
    std::vector<std::string> groupRefName;  // per leaf id: the name on its first within-group line (empty: none)
    unsigned groupBase = 0;                 // within-group signature g is target groupBase + g

    std::vector<Carried> carried;           // carried node signatures: number j is target carriedBase + j
    RawVector<uint8_t> levelLists;          // the carrier lists of the level sketches (appendCarrier)
    unsigned carriedBase = 0;

    enum : uint8_t {
        LOWER_CASE = 1,     // the signature holds a lower-case letter: its text is in rawText
        HAS_LIST = 2,       // a level line that names carriers
        MEMBER = 4,         // a level line whose k-mer is a signature of its reference: an OWNER, and in the
                            //   last level the first line of any other reference with that k-mer
        OWNER = 8,          // a level line: the first of its level with its k-mer
        CARRIED = 16,       // an OWNER whose k-mer has carriers: a line of the level names some
        DROPPED = 32        // a within-group line whose k-mer is a leaf signature
    };

    bool groupDropped(size_t g) const { return (lineFlag[groupLineBase + g] & DROPPED) != 0; }
    bool groupHasCarriers(size_t g) const { return groupListBegin[g] != groupListBegin[g + 1]; }
    /** The carriers of within-group signature g; fn(id) returns false to stop. */
    template <class F> void groupCarriers(size_t g, F&& fn) const {
        forEachCarrier(groupLists.data() + groupListBegin[g], groupLists.data() + groupListBegin[g + 1], fn);
    }
    /** The carriers of carried signature j; fn(id) returns false to stop. */
    template <class F> void carriedCarriers(size_t j, F&& fn) const {
        forEachCarrier(levelLists.data() + carried[j].listBegin, levelLists.data() + carried[j].listEnd, fn);
    }

    /** The signature on a line of the index, as the file has it. */
    std::string signature(uint32_t line) const {
        if (lineFlag[line] & LOWER_CASE) return rawText[rawAt(line)];
        return unpackKmer(kmers.data() + static_cast<size_t>(line) * index.kmerWords, kmerLen);
    }

    /**
     * Per reference of the last level, the (contig hash, position) of each of its
     * lines and of its within-group signatures that are not dropped, for
     * countSignatureLoci (NodeCarrierUtil.hpp). Asks for load() with positions.
     */
    SignaturePositions signaturePositions() const {
        const SketchLevel& L = levels.back();
        SignaturePositions pos(L.ref.size());
        for (size_t r = 0; r < L.ref.size(); r++) {
            pos[r].reserve(refLineBegin[r + 1] - refLineBegin[r]);
            for (uint32_t i = refLineBegin[r]; i < refLineBegin[r + 1]; i++)
                pos[r].push_back({leafContig[refLine[i] - L.lineBase], leafPos[refLine[i] - L.lineBase]});
        }
        for (size_t g = 0; g < groups; g++)
            if (!groupDropped(g) && groupRef[g] < L.ref.size()) pos[groupRef[g]].push_back({groupContig[g], groupPos[g]});
        return pos;
    }

    /**
     * A reference's signature -> hits map as the map loader and the query left it,
     * for the order of its lines in the log_ file, which is the order in which that
     * map is walked. The map loader put a reference's lines into a map of their own
     * per byte range it read (mapLoaderRanges), in file order, took the first
     * range's map whole and merged the others' into it; the counters were set, and
     * the within-group signatures admitted for the reference were added in their
     * order. The same calls are made here on the same strings, so the order is the
     * same under any standard library, and it is made for the references that have
     * a line to print only.
     *
     * @param extra  the reference's admitted within-group signatures: (number, hits).
     */
    std::unordered_map<std::string, unsigned> mapOrder(unsigned r, const std::vector<std::pair<uint32_t, unsigned>>& extra) const {
        typedef std::unordered_map<std::string, unsigned> Map;
        const SketchLevel& L = levels.back();
        Map all, part;
        auto join = [](Map& dst, Map& src) {
            if (src.empty()) return;
            if (dst.empty()) dst.swap(src);
            else dst.merge(src);
            src = Map();
        };
        size_t range = 0;
        for (uint32_t i = refLineBegin[r]; i < refLineBegin[r + 1]; i++) {
            const uint32_t line = refLine[i];
            size_t at = range;
            while (at < mapRangeLine.size() && line >= mapRangeLine[at]) ++at;
            if (at != range) { join(all, part); range = at; }
            part.emplace(signature(line), 0);
        }
        join(all, part);
        for (uint32_t m = L.memberBegin[r]; m < L.memberBegin[r + 1]; m++)
            if (L.cnt[m]) all.find(signature(L.memberLine[m]))->second = L.cnt[m];
        for (const auto& x : extra) all.emplace(signature(groupLineBase + x.first), x.second);
        return all;
    }

    SketchIndex() = default;
    SketchIndex(const SketchIndex&) = delete;
    SketchIndex& operator=(const SketchIndex&) = delete;
    ~SketchIndex() { closeFiles(); }

    /**
     * First step of a load: each sketch opened, its size, and what its first line
     * says: the length of its signature (SketchLevel::kmerLen, 0 for a file of no
     * byte) and the number of references (SketchLevel::numRef), from which the
     * caller says what k the index has before anything is sized. The first line is
     * held to what a sketch line is here (lineValues), as every line is in the
     * parse, because the arrays are sized by what it says: megabytes of zeros
     * before the first tab, as a sketch whose first block is lost begins with,
     * would be the k of a flat query's index.
     *
     * A sketch that is there and is not a file that can be read ends the query. It
     * is asked for with stat before it is opened, so a pipe in its place is not
     * opened and does not hold the query, and a within-group sketch counts as there
     * when anything has its name (pathExists): one without read permission was an
     * index without within-group signatures.
     *
     * A sketch stays open until its last byte has been read (parse), and every read
     * of it is made through the descriptor opened here.
     *
     * @param sketches  (level, file), coarsest first, the leaf sketch last; one
     *                  sketch for a flat query.
     * @param groupSketch  sketch_group.tsv, or empty to leave the within-group
     *                     signatures out; a file that is not there is an index
     *                     without them.
     */
    void open(const std::vector<std::pair<unsigned, std::string>>& sketches, const std::string& groupSketch) {
        closeFiles();
        levels.assign(sketches.size(), SketchLevel());
        files_.assign(sketches.size() + 1, File());
        for (size_t li = 0; li < sketches.size(); li++) {
            levels[li].level = sketches[li].first;
            levels[li].path = sketches[li].second;
            files_[li].path = sketches[li].second;
            files_[li].kind = li + 1 == sketches.size() ? LAST_LEVEL : COARSE_LEVEL;
            openFile(files_[li]);
            levels[li].bytes = files_[li].bytes;
            levels[li].kmerLen = files_[li].kmerLen;
            levels[li].numRef = files_[li].numRef;
        }
        groupPath = groupSketch;
        groupFound = !groupSketch.empty() && pathExists(groupSketch);
        if (groupFound) {
            files_.back().path = groupSketch;
            files_.back().kind = GROUP;
            openFile(files_.back());
            groupBytes = files_.back().bytes;
            groupNumRef = files_.back().numRef;
        }
    }

    /**
     * Second step: every line of every sketch into the arrays, and the query index.
     * Two passes over the files, count() and parse(), which tests call apart to
     * change a file between them.
     *
     * A line ends at its line end, or at the carriage return just before it: a
     * sketch with CR LF line ends is its copy with LF, as build_params.tsv, the
     * references, the list files and the tree files are read. A line that is not
     * a sketch line ends the query with exit status 1 and a message that names its
     * file and its number, before anything is made of the index: a carriage return
     * anywhere else in it; fewer fields than the six of a sketch line or the eight
     * of a within-group one; a signature that is not `k` bases A, C, G or T, in
     * either case; a reference id, a number of references or a position that is
     * not a plain number, a reference id that is not below the number of
     * references, a number of references other than the one on the file's first
     * line; carriers that are neither `-` nor numbers separated by commas; a line
     * longer than Limits::lineBytes; a last line without a line end, which is a
     * sketch cut inside a line. Taken, though no build writes them: blanks before,
     * between and after the fields, fields after those that are read, a k-mer on
     * several lines of a leaf sketch or of a flat build's (above the last level a
     * build writes one on a line of two nodes: SketchLevel), a signature in lower
     * case, a level line of six fields.
     *
     * The map loader stopped on a line with fewer than six fields and on a
     * reference id, a number of references or a position that strtoul did not take
     * whole (which every line of a leaf sketch with CR LF line ends was), and named
     * neither the file nor the line. It took the rest: a signature of another
     * length or with another character stayed in the index and could not be hit, a
     * sign or an eleventh digit in a reference id ended in a segmentation fault or
     * in gigabytes of empty maps, a within-group line with fewer than eight fields
     * was passed over, as was the rest of a carrier list after its first character
     * that is no digit, and a sketch cut inside the last field of a line was read up
     * to there.
     *
     * A file that is no longer what it was when the query opened it ends the query
     * as well: a read that comes back short, another number of lines in a range
     * when it is parsed than when they were counted, and another size or time of
     * modification when all of it has been read than before any of it was. The two
     * are asked of the open file (fstat), not of its name: a sketch that another
     * file is renamed onto, or that is removed, while the query reads it is read
     * whole as it was and is no error, and neither is a file system that gives a
     * file another number between two questions. What cannot be told from a whole
     * sketch is one cut just after a line end, the files holding no count of their
     * lines, and one written again in place within the second it was opened in,
     * with the size it had.
     *
     * @param k  the index's k: the length every signature must have.
     * @param threads  the team; with the number of level sketches and the size of
     *                 the last it also says in how many byte ranges the map loader
     *                 read the last level's sketch (mapLoaderRanges), which the
     *                 order of the log_ file follows (mapOrder).
     * @param positions  keep the last level's contigs and positions (signaturePositions).
     */
    void load(unsigned k, unsigned threads, bool positions = false) {
        count(threads);
        parse(k, threads, positions);
    }

    /**
     * The first pass: the byte ranges of every file and the lines that begin in
     * each, so that every line has its number and its place in the arrays before it
     * is parsed.
     */
    void count(unsigned threads) {
        const int nt = static_cast<int>(std::max(1u, threads));
        const size_t nLevels = levels.size();
        const size_t nFiles = groupFound ? nLevels + 1 : nLevels;
        const uint64_t rangeBytes = std::max<uint64_t>(1, limits.rangeBytes);
        tasks_.clear();
        for (size_t f = 0; f < nFiles; f++) {
            const uint64_t bytes = files_[f].bytes;
            const uint64_t ranges = bytes ? (bytes + rangeBytes - 1) / rangeBytes : 0;
            for (uint64_t c = 0; c < ranges; c++) {
                Task t;
                t.file = f;
                t.begin = bytes / ranges * c + std::min<uint64_t>(c, bytes % ranges);
                t.end = bytes / ranges * (c + 1) + std::min<uint64_t>(c + 1, bytes % ranges);
                tasks_.push_back(std::move(t));
            }
        }
        std::vector<RawVector<char>> text(static_cast<size_t>(nt));     // a thread's buffer
        onTeam(nt, tasks_.size(), [&](size_t t, size_t thread) { countLines(tasks_[t], text[thread]); });
        lines_ = 0;
        uint64_t references = 0;
        for (size_t f = 0, t = 0; f < nFiles; f++) {
            files_[f].lineBase = lines_;
            uint64_t lines = 0;
            for (; t < tasks_.size() && tasks_[t].file == f; t++) {
                if (tasks_[t].shortRead) readError(files_[f].path);
                tasks_[t].firstLine = lines;
                lines += tasks_[t].lines;
            }
            files_[f].lines = lines;
            lines_ += lines;
            if (f < nLevels) references += files_[f].numRef;
        }
        // A line has a number of 32 bits, and so has a target: a reference of a
        // level, a within-group line, or a level line whose signature is carried.
        // Unchecked, the targets of an index a few thousand lines short of 2^32
        // were a sum that had wrapped, and the tally was sized by it.
        if (lines_ + references > limits.lines) {
            std::cerr << "Error: " << levels.back().path << ": the index holds " << lines_ << " signature lines and its level "
                      << "sketches number " << references << " references, more than the " << limits.lines
                      << " a query can number together\n";
            exit(EXIT_FAILURE);
        }
        const uint64_t levelLines = nFiles > nLevels ? files_[nLevels].lineBase : lines_;
        for (size_t li = 0; li < nLevels; li++) {
            levels[li].lineBase = static_cast<uint32_t>(files_[li].lineBase);
            levels[li].lines = static_cast<uint32_t>(files_[li].lines);
        }
        groupLineBase = static_cast<uint32_t>(levelLines);
        groups = static_cast<uint32_t>(lines_ - levelLines);
    }

    /**
     * The second pass, after count(): the lines into the arrays, each range by one
     * thread, then the decisions the maps made and the query index. The arrays are
     * sized by the lines counted and by k. A request the machine cannot meet (an
     * index larger than its memory; a first signature of megabytes of bases, which
     * is a k) ends the query with a message: left to itself the exception ends it
     * with an abort and no word about the index. The requests made here are those
     * of the thread that calls; those of the team's work are onTeam's.
     */
    void parse(unsigned k, unsigned threads, bool positions = false) {
        try {
            build(k, threads, positions);
        } catch (const std::bad_alloc&) {
            memoryError();
        } catch (const std::length_error&) {
            // Beside std::bad_alloc for a request that is larger than a vector can
            // be. No request of a load is: its counts are 32 bits and a line is at
            // most Limits::lineBytes. Kept as the other half of "no memory", and
            // held by no test.
            memoryError();
        }
    }

private:
    /** What a sketch is to the load: which fields of its lines are read. */
    enum Kind : uint8_t {
        COARSE_LEVEL,       // a level sketch above the last: six fields, and the carriers if there is a seventh
        LAST_LEVEL,         // the leaf sketch, or the sketch of a flat query: six fields
        GROUP               // the within-group sketch: eight fields
    };
    struct File {
        std::string path;
        Kind kind = LAST_LEVEL;
        int fd = -1;                        // the file, open from open() until its last byte has been read
        uint64_t bytes = 0;                 // its size and
        int64_t modified = 0;               //   its time of modification, in seconds, before it was first read
        unsigned kmerLen = 0;               // length of the first field of its first line
        uint32_t numRef = 0;                // the number of references its first line names
        uint64_t lineBase = 0, lines = 0;   // its first line among the index's, and how many it has
    };
    /** A byte range of a file: the lines that start in it are counted, then parsed, by one thread. */
    struct Task {
        size_t file = 0;
        uint64_t begin = 0, end = 0;
        uint64_t firstLine = 0;             // in the file, of the first line that starts in the range
        uint64_t lines = 0;                 // that start in it
        bool shortRead = false;             // a read of it came back short
        bool recount = false;               // it held another number of lines when it was parsed than when they were counted
        std::string error;                  // what is wrong with the first line that is not a sketch line,
        uint64_t errorLine = 0;             //   and its number among the range's lines
        std::vector<std::pair<uint32_t, std::string>> names;       // (reference, name): a level's runs of lines of one reference
                                                                   //   with the name on the run's last line; the within-group
                                                                   //   sketch's with the name on its first
        std::vector<std::pair<uint32_t, std::string>> raw;         // (line, signature) of the lines with a lower-case letter
        std::vector<uint8_t> lists;                                 // carrier lists
        std::vector<std::pair<uint32_t, uint64_t>> listAt;          // (line, where its list begins in `lists`): a level's lines with carriers
        std::vector<std::pair<size_t, uint32_t>> mapRange;          // (map-loader range, first line at or after its start)
    };
    /** The numbers of a line. */
    struct LineValues {
        uint32_t refId = 0, numRef = 0, pos = 0;
    };
    static constexpr uint64_t BLOCK = 1 << 16;      // the bytes read at a time of a line that goes on: a first line, the rest of a range's last

    std::vector<File> files_;               // the levels' sketches, then the within-group sketch
    std::vector<Task> tasks_;               // the files' byte ranges, in file order: made by count(), read by parse()
    uint64_t lines_ = 0;                    // the lines of all files
    // What the load needs and the query does not.
    RawVector<uint32_t> lineRef_;           // per level line: its reference
    RawVector<uint32_t> lineNumber_;        // per level line: its signature's number under its reference, or, for a
                                            //   line that owns a carried signature, that signature's number in `carried`
    HashedLine* keyed_ = nullptr;           // the lines under their hashes, while they are parsed
    std::vector<uint64_t> mapBounds_;       // where the map loader's ranges of the last level's sketch began, in bytes
    std::vector<uint32_t> listLine_;        // the level lines with carriers, ascending, and where each one's list
    std::vector<uint64_t> listBegin_;       //   begins in levelLists (one more: the end of the last)

    [[noreturn]] static void fileError(const std::string& path, const std::string& what) {
        std::cerr << "Error: " << path << ": " << what << "\n";
        exit(EXIT_FAILURE);
    }
    /** A read came back short or failed: the file is shorter than it was when the query opened it, or cannot be read. */
    [[noreturn]] static void readError(const std::string& path) {
        fileError(path, "could not be read to the end it had when the query opened it (cut or rewritten meanwhile, or a read "
                        "error); run the query again when the index is complete");
    }
    /** The file is not what it was when the query opened it. */
    [[noreturn]] static void changedError(const std::string& path, const std::string& how) {
        fileError(path, "changed while the query was reading it (" + how + "); run the query again when the index is complete");
    }
    [[noreturn]] static void lineError(const std::string& path, uint64_t line, const std::string& what) {
        std::cerr << "Error: " << path << ": line " << line << ": " << what << " (damaged index?)\n";
        exit(EXIT_FAILURE);
    }
    [[noreturn]] void memoryError() const {
        std::cerr << "Error: " << levels.back().path << ": not enough memory to load the index";
        if (lines_) std::cerr << " (" << lines_ << " signature lines of " << kmerLen << " bases)";
        std::cerr << "\n";
        exit(EXIT_FAILURE);
    }

    /**
     * work(i, thread) for every i below n, on a team of nt threads; `thread` is
     * the number, below nt, of the thread that does it. Every piece of the load
     * that asks for memory on the team is given out here. An exception may not
     * leave a thread of a team (the process ends with an abort), so a request for
     * memory that fails ends the work of its i there and is remembered, and the
     * load ends with memoryError when the team is done, before anything is made of
     * what that i left undone. `nt` is read by the pragma alone, here and in
     * collect and fillIndex: a unit compiled without OpenMP (headerstest, `make
     * OPENMP=`) has no other use of it, and says so under -Wextra unless told.
     */
    template <class Work> void onTeam([[maybe_unused]] int nt, size_t n, Work&& work) {
        std::atomic<bool> noMemory{false};
        #pragma omp parallel for schedule(dynamic) num_threads(nt)
        for (size_t i = 0; i < n; i++) {
            size_t thread = 0;
#ifdef _OPENMP
            thread = static_cast<size_t>(omp_get_thread_num());
#endif
            try {
                work(i, thread);
            } catch (const std::bad_alloc&) {
                noMemory = true;
            } catch (const std::length_error&) {        // as in parse(): no request is that large
                noMemory = true;
            }
        }
        if (noMemory) memoryError();
    }

    size_t rawAt(uint32_t line) const {
        return static_cast<size_t>(std::lower_bound(rawLine.begin(), rawLine.end(), line) - rawLine.begin());
    }
    /** Do two lines hold one signature, byte for byte? */
    bool sameSignature(uint32_t a, uint32_t b) const {
        const unsigned words = index.kmerWords;
        if (std::memcmp(kmers.data() + static_cast<size_t>(a) * words, kmers.data() + static_cast<size_t>(b) * words,
                        words * sizeof(uint64_t)) != 0) return false;
        const bool la = lineFlag[a] & LOWER_CASE, lb = lineFlag[b] & LOWER_CASE;
        if (!la && !lb) return true;
        return la && lb && rawText[rawAt(a)] == rawText[rawAt(b)];
    }
    /** The level a line of the index belongs to; levels.size() for a within-group line. */
    size_t levelOf(uint32_t line) const {
        size_t li = 0;
        while (li < levels.size() && line >= levels[li].lineBase + levels[li].lines) ++li;
        return li;
    }

    /** The fields of a line that the load reads, and the fewest it may have. */
    static size_t fieldsRead(Kind kind) {
        return kind == LAST_LEVEL ? SKETCH_POS + 1 : kind == COARSE_LEVEL ? SKETCH_CARRIERS + 1 : SKETCH_COLUMNS;
    }
    static size_t fieldsNeeded(Kind kind) { return kind == GROUP ? SKETCH_COLUMNS : SKETCH_POS + 1; }

    /** A field as a message shows it: its first bytes, when it is long, and `?` for a byte that is no character to print. */
    static std::string shown(const SketchField& field) {
        const size_t most = 40;
        std::string text(field.begin, field.begin + std::min(field.size(), most));
        for (char& c : text)
            if (static_cast<unsigned char>(c) < 0x20 || c == 0x7F) c = '?';
        return field.size() <= most ? text : text + "...";
    }
    std::string lengthError() const {
        return "it is longer than " + std::to_string(limits.lineBytes) + " bytes, the longest line a sketch can have";
    }

    /**
     * The checks every line gets, and its numbers: in open() on a file's first
     * line, before anything is sized by it, and in the parse on every line (which
     * holds a carrier list to what a list is as well, and a line to its end). Returns
     * what packKmer says of the signature, 0 or 1 for one with a lower-case letter,
     * with its packed form in `packed`; or -1, with what is wrong in `error`.
     *
     * The line is given without its line end (lineEndOf), which is LF or CR LF. A
     * carriage return left in it is refused first: uniqsketch writes none, and one
     * that is taken is part of a field (the node name of a within-group line is
     * free text) or, where CR alone ends the lines, makes one line of a whole
     * sketch (a within-group sketch, or a level sketch given to a flat query, was
     * read as its first line and the rest passed over as fields nobody reads).
     *
     * @param k  the length the signature must have; 0 in open(), where the first
     *           line is the one that says it.
     * @param numRef  the number of references on the file's first line, which
     *                every line names; null in open().
     * @param packed  room for the signature's packed words (packedKmerWords).
     */
    static int lineValues(const char* line, const char* lineEnd, const SketchField* field, size_t fields, Kind kind, unsigned k,
                          const uint32_t* numRef, uint64_t* packed, LineValues& v, std::string& error) {
        if (std::memchr(line, '\r', static_cast<size_t>(lineEnd - line))) {
            error = "it holds a carriage return that is not part of its line end";
            return -1;
        }
        if (fields < fieldsNeeded(kind)) {
            error = "it has " + std::to_string(fields) + " field(s), a line of " +
                    (kind == GROUP ? "the within-group sketch has eight" : "a sketch has six or more");
            return -1;
        }
        const SketchField& seq = field[SKETCH_SEQ];
        if (k && seq.size() != k) {
            error = "its signature has " + std::to_string(seq.size()) + " bases, the index's signatures " + std::to_string(k);
            return -1;
        }
        const int lower = packKmer(seq.begin, static_cast<unsigned>(seq.size()), packed);
        if (lower < 0) {
            error = "its signature holds a character other than A, C, G and T";
            return -1;
        }
        if (!sketchNumber(field[SKETCH_NUM_REF], v.numRef)) {
            error = "its number of references is `" + shown(field[SKETCH_NUM_REF]) + "', a number is expected";
            return -1;
        }
        if (numRef && v.numRef != *numRef) {
            error = "its number of references is " + std::to_string(v.numRef) + ", that of the file's first line " +
                    std::to_string(*numRef) + ": every line of a sketch names the same";
            return -1;
        }
        if (!sketchNumber(field[SKETCH_REF_ID], v.refId) || v.refId >= v.numRef) {
            error = "its reference id is `" + shown(field[SKETCH_REF_ID]) + "', a number below the " + std::to_string(v.numRef) +
                    " references of the file is expected";
            return -1;
        }
        if (!sketchNumber(field[SKETCH_POS], v.pos)) {
            error = "its position is `" + shown(field[SKETCH_POS]) + "', a number below 4294967296 is expected";
            return -1;
        }
        return lower;
    }

    /**
     * Where a line ends that begins at `line`: at its line end `nl`, or at the
     * carriage return just before that, which is then part of the line end (CR
     * LF); at `end`, where the text stops, when no line end follows (nl is null).
     * An empty line has no byte before its line end, and `nl > line` keeps the
     * byte before the line from being asked whether it is a carriage return: it
     * is the line feed of the line before, or, before the first line that was
     * read, no byte of the text. The parse meets that only in a sketch whose first
     * line was emptied after the query opened it (testSketchIndexRefusals); without
     * the condition it reads the byte before its buffer, which the suite built with
     * the sanitizers reports and a plain build does not.
     */
    static const char* lineEndOf(const char* line, const char* nl, const char* end) {
        if (!nl) return end;
        return nl > line && nl[-1] == '\r' ? nl - 1 : nl;
    }

    /**
     * `n` bytes of the open file from `offset` on, into `out`; false if fewer came:
     * the file ends before, or a read failed. A read that brings a part of what it
     * was asked for is asked for the rest, and one that a signal interrupts is
     * asked again. A local file system does neither to a read of a file, so the
     * unit suite puts reads that do in the place of pread (UNIQSKETCH_SKETCH_PREAD,
     * testSketchIndexRefusals); a load without the two took a slow file for one cut
     * short.
     */
    bool readAt(const File& f, uint64_t offset, char* out, uint64_t n) {
        uint64_t got = 0;
        while (got < n) {
            const ssize_t r = UNIQSKETCH_SKETCH_PREAD(f.fd, out + got, static_cast<size_t>(n - got), static_cast<off_t>(offset + got));
            if (r > 0) got += static_cast<uint64_t>(r);
            else if (r == 0 || errno != EINTR) break;
        }
        bytesRead += got;
        return got == n;
    }

    /** The files are closed: when all of them have been read, or with the index. */
    void closeFiles() {
        for (File& f : files_) {
            if (f.fd >= 0) close(f.fd);
            f.fd = -1;
        }
    }

    /**
     * A sketch as the query finds it (open): the file opened, its size and its time
     * of modification before a byte of it is read, and its first line.
     */
    void openFile(File& f) {
        struct stat st;
        // The name is asked first, and what is not a file is not opened: a pipe in
        // the place of a sketch would wait for a writer. From there on the open
        // file is asked, the name no more: what it is, its size and its time; a
        // sketch that was not opened is no file.
        if (stat(f.path.c_str(), &st) == 0 && S_ISREG(st.st_mode)) f.fd = ::open(f.path.c_str(), O_RDONLY);
        st = {};
        fstat(f.fd, &st);
        if (!S_ISREG(st.st_mode)) fileError(f.path, "cannot be read (not a file, or not readable?)");
        f.bytes = static_cast<uint64_t>(st.st_size);
        f.modified = static_cast<int64_t>(st.st_mtime);
        if (f.bytes == 0) return;
        // The first line, a block at a time, each block searched once for its line
        // end: to search all that has been read again for every block takes 144 s on
        // 512 MB of zeros without a line end (measured in review). No more is read
        // than one byte beyond the longest line, which tells that it is none.
        std::string head;
        std::vector<char> block(BLOCK);
        bool ended = false;
        for (uint64_t at = 0; !ended && at < f.bytes && head.size() <= limits.lineBytes;) {
            uint64_t n = std::min<uint64_t>(BLOCK, f.bytes - at);
            const uint64_t room = limits.lineBytes - head.size();
            if (room < n) n = room + 1;
            // Fewer bytes than the file had a moment ago: not a first line that is damaged.
            if (!readAt(f, at, block.data(), n)) readError(f.path);
            const char* nl = static_cast<const char*>(std::memchr(block.data(), '\n', static_cast<size_t>(n)));
            head.append(block.data(), nl ? static_cast<size_t>(nl - block.data()) : static_cast<size_t>(n));
            ended = nl != nullptr;
            at += n;
        }
        if (head.size() > limits.lineBytes) lineError(f.path, 1, lengthError());
        const char* line = head.data();
        const char* lineEnd = lineEndOf(line, ended ? line + head.size() : nullptr, line + head.size());
        SketchField field[SKETCH_COLUMNS];
        const size_t fields = splitSketchLine(line, lineEnd, fieldsNeeded(f.kind), field);
        std::vector<uint64_t> packed(fields ? packedKmerWords(static_cast<unsigned>(field[SKETCH_SEQ].size())) : 0);
        LineValues v;
        std::string error;
        if (lineValues(line, lineEnd, field, fields, f.kind, 0, nullptr, packed.data(), v, error) < 0) lineError(f.path, 1, error);
        f.kmerLen = static_cast<unsigned>(field[SKETCH_SEQ].size());
        f.numRef = v.numRef;
    }

    /**
     * The lines of a file that start in the byte range of a task. A line belongs to
     * the range its first byte lies in, so a range begins after the first line end
     * at or after the byte before it, and its last line is read to its end, past the
     * range's, a block at a time and no further than the block that holds its line
     * end. Of a last line longer than Limits::lineBytes the rest is not read: one
     * byte beyond the longest line past the range's end tells that it is none, and
     * the parse refuses the line.
     */
    struct RangeText {
        RawVector<char> text;               // a thread's buffer, kept from one range to the next
        const char* line = nullptr;         // the first line of the range
        const char* limit = nullptr;        // its lines begin before this
        const char* end = nullptr;          // of the text read
        uint64_t offset = 0;                // of text[0] in the file
    };
    bool readRange(const Task& t, RangeText& r) {
        const File& f = files_[t.file];
        const uint64_t from = t.begin ? t.begin - 1 : 0;
        r.offset = from;
        const size_t body = static_cast<size_t>(t.end - from);
        size_t have = body;
        if (r.text.size() < have) r.text.resize(have);
        if (!readAt(f, from, r.text.data(), have)) return false;
        for (uint64_t at = t.end; at < f.bytes && r.text[have - 1] != '\n' && have - body <= limits.lineBytes;) {
            uint64_t n = std::min<uint64_t>(BLOCK, f.bytes - at);
            const uint64_t room = limits.lineBytes - (have - body);
            if (room < n) n = room + 1;
            if (r.text.size() < have + n) r.text.resize(std::max<size_t>(have + n, r.text.size() + r.text.size() / 2));
            if (!readAt(f, at, r.text.data() + have, n)) return false;
            const char* nl = static_cast<const char*>(std::memchr(r.text.data() + have, '\n', static_cast<size_t>(n)));
            at += n;
            have = nl ? static_cast<size_t>(nl - r.text.data()) + 1 : have + static_cast<size_t>(n);
        }
        const char* b = r.text.data();
        r.end = b + have;
        r.limit = b + body;
        r.line = b;
        if (t.begin > 0) {
            const char* nl = static_cast<const char*>(std::memchr(b, '\n', have));
            r.line = nl ? nl + 1 : r.end;
        }
        return true;
    }

    /** The lines that start in the task's range: the line ends between the byte before it and the byte before its last. */
    void countLines(Task& t, RawVector<char>& text) {
        const File& f = files_[t.file];
        const uint64_t from = t.begin ? t.begin - 1 : 0, to = t.end - 1;
        t.lines = t.begin == 0 ? 1 : 0;
        // In blocks that stay in the cache between the read and the count.
        const uint64_t block = 1 << 18;
        if (text.size() < block) text.resize(block);
        for (uint64_t at = from; at < to; at += block) {
            const uint64_t n = std::min(block, to - at);
            if (!readAt(f, at, text.data(), n)) { t.shortRead = true; return; }
            t.lines += static_cast<uint64_t>(std::count(text.data(), text.data() + n, '\n'));
        }
    }

    /**
     * A range in which no line began when the lines were counted lies inside a line
     * of another range, which reads that line to its end. Its bytes are counted
     * again, to see that no line begins in it now, and nothing after them is read:
     * read like the others, to the end of the line it lies in, every such range
     * holds what is left of the file (5.3 to 5.5 GB at 4 threads for a within-group
     * sketch with 1 GB of zeros after it, measured in review).
     */
    void recount(Task& t, RawVector<char>& text) {
        Task now;
        now.file = t.file;
        now.begin = t.begin;
        now.end = t.end;
        countLines(now, text);
        t.shortRead = now.shortRead;
        t.recount = now.lines != 0;
    }

    /**
     * A line of a task into the arrays: its fields found and held to what a line
     * is (lineValues), its signature packed, its flag, its hash. False with what
     * is wrong with it in t.error.
     */
    bool lineInto(Task& t, const char* p, const char* lineEnd, SketchField* field, size_t& fields, uint32_t line, LineValues& v) {
        const File& f = files_[t.file];
        if (static_cast<uint64_t>(lineEnd - p) > limits.lineBytes) {
            t.error = lengthError();
            return false;
        }
        fields = splitSketchLine(p, lineEnd, fieldsRead(f.kind), field);
        const int lower = lineValues(p, lineEnd, field, fields, f.kind, kmerLen, &f.numRef,
                                     kmers.data() + static_cast<size_t>(line) * index.kmerWords, v, t.error);
        if (lower < 0) return false;
        lineFlag[line] = 0;
        if (lower > 0) {
            lineFlag[line] = LOWER_CASE;
            t.raw.emplace_back(line, std::string(field[SKETCH_SEQ].begin, field[SKETCH_SEQ].end));
        }
        // The canonical ntHash a read's k-mer has (forEachCanonicalHash), both strands in one
        // loop; every character is a base, so the hash is there.
        uint64_t fh = 0, rh = 0, h = 0;
        unsigned locN = 0;
        NTC64(field[SKETCH_SEQ].begin, kmerLen, fh, rh, h, locN);
        keyed_[line] = {h, line};
        return true;
    }

    /** A carriers field into the task's lists; false, with t.error set, if it is neither `-` nor a list of numbers. */
    static bool parseCarriers(Task& t, const SketchField& field) {
        uint32_t before = 0;
        if (forEachSketchCarrier(field, [&](uint32_t id) { appendCarrier(t.lists, id, before); })) return true;
        t.error = "its carriers are `" + shown(field) + "', `-' or numbers separated by commas are expected";
        return false;
    }
    /** A line that no line end follows is the last of a sketch that was cut inside it. */
    static bool lineEnded(Task& t, const char* nl) {
        if (nl) return true;
        t.error = "no line end follows it: the sketch ends inside its last line";
        return false;
    }

    void parseLevelLines(Task& t, bool positions, RangeText& r) {
        const size_t li = t.file;
        const bool lastLevel = li + 1 == levels.size();
        const uint32_t base = static_cast<uint32_t>(files_[li].lineBase + t.firstLine);
        size_t bound = 0;                   // the next map-loader range that begins in this task's range
        while (lastLevel && bound < mapBounds_.size() && mapBounds_[bound] < t.begin) ++bound;
        if (!t.lines) {
            recount(t, r.text);
        } else {
            if (!readRange(t, r)) { t.shortRead = true; return; }
            if (!lastLevel) t.lists.reserve(static_cast<size_t>(t.end - t.begin) / 16);
            const std::hash<std::string_view> contigHash;
            SketchField field[SKETCH_COLUMNS];
            std::string_view contig;
            uint64_t contigHashed = 0;
            const char* name = nullptr;
            const char* nameEnd = nullptr;
            uint32_t nameRef = 0;
            uint64_t n = 0;
            for (const char* p = r.line; p < r.limit && p < r.end; n++) {
                // More lines than were counted would be written past the arrays, which a
                // build with the sanitizers alone can see: the load ends with the same line.
                if (n >= t.lines) { t.recount = true; return; }
                const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(r.end - p)));
                const char* lineEnd = lineEndOf(p, nl, r.end);
                const uint32_t line = base + static_cast<uint32_t>(n);
                size_t fields = 0;
                LineValues v;
                t.errorLine = n;
                if (!lineInto(t, p, lineEnd, field, fields, line, v)) return;
                lineRef_[line] = v.refId;
                if (fields > SKETCH_CARRIERS) {
                    // `-` is a list of no carrier and leaves no byte.
                    const size_t listBegin = t.lists.size();
                    if (!parseCarriers(t, field[SKETCH_CARRIERS])) return;
                    if (t.lists.size() != listBegin) {
                        t.listAt.emplace_back(line, listBegin);
                        lineFlag[line] |= HAS_LIST;
                    }
                }
                if (!lineEnded(t, nl)) return;
                if (name && v.refId != nameRef) t.names.emplace_back(nameRef, std::string(name, nameEnd));
                name = field[SKETCH_REF_NAME].begin;
                nameEnd = field[SKETCH_REF_NAME].end;
                nameRef = v.refId;
                if (lastLevel) {
                    if (positions) {
                        const std::string_view c(field[SKETCH_CONTIG].begin, field[SKETCH_CONTIG].size());
                        if (n == 0 || c != contig) { contig = c; contigHashed = contigHash(c); }
                        leafContig[line - levels[li].lineBase] = contigHashed;
                        leafPos[line - levels[li].lineBase] = v.pos;
                    }
                    // A range of the map loader begins with the first line at or after its first byte.
                    const uint64_t at = r.offset + static_cast<uint64_t>(p - r.text.data());     // where the line begins in the file
                    for (; bound < mapBounds_.size() && mapBounds_[bound] <= at; bound++) t.mapRange.emplace_back(bound, line);
                }
                p = nl + 1;
            }
            // Fewer lines than were counted would leave lines of the arrays unwritten.
            if (n != t.lines) { t.recount = true; return; }
            if (name) t.names.emplace_back(nameRef, std::string(name, nameEnd));
        }
        // A range of the map loader that begins after this task's last line begins with the next task's first.
        for (; lastLevel && bound < mapBounds_.size() && mapBounds_[bound] < t.end; bound++)
            t.mapRange.emplace_back(bound, base + static_cast<uint32_t>(t.lines));
    }

    void parseGroupLines(Task& t, RangeText& r) {
        if (!t.lines) { recount(t, r.text); return; }
        if (!readRange(t, r)) { t.shortRead = true; return; }
        t.lists.reserve(static_cast<size_t>(t.end - t.begin) / 4);
        const uint32_t base = static_cast<uint32_t>(files_[t.file].lineBase + t.firstLine);
        const std::hash<std::string_view> contigHash;
        SketchField field[SKETCH_COLUMNS];
        std::string_view contig;
        uint64_t contigHashed = 0;
        bool named = false;
        uint32_t nameRef = 0;
        uint64_t n = 0;
        for (const char* p = r.line; p < r.limit && p < r.end; n++) {
            if (n >= t.lines) { t.recount = true; return; }
            const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(r.end - p)));
            const char* lineEnd = lineEndOf(p, nl, r.end);
            const uint32_t line = base + static_cast<uint32_t>(n);
            const size_t g = line - groupLineBase;
            size_t fields = 0;
            LineValues v;
            t.errorLine = n;
            if (!lineInto(t, p, lineEnd, field, fields, line, v)) return;
            groupRef[g] = v.refId;
            groupPos[g] = v.pos;
            const std::string_view c(field[SKETCH_CONTIG].begin, field[SKETCH_CONTIG].size());
            if (n == 0 || c != contig) { contig = c; contigHashed = contigHash(c); }
            groupContig[g] = contigHashed;
            groupListBegin[g] = t.lists.size();
            if (!parseCarriers(t, field[SKETCH_CARRIERS]) || !lineEnded(t, nl)) return;
            if (!named || v.refId != nameRef) {
                t.names.emplace_back(v.refId, std::string(field[SKETCH_REF_NAME].begin, field[SKETCH_REF_NAME].end));
                named = true;
                nameRef = v.refId;
            }
            p = nl + 1;
        }
        if (n != t.lines) t.recount = true;
    }

    /** parse(), under its guard against a request for memory that fails on the thread that calls. */
    void build(unsigned k, unsigned threads, bool positions) {
        const int nt = static_cast<int>(std::max(1u, threads));
        kmerLen = k;
        index.kmerLen = k;
        index.kmerWords = packedKmerWords(k);
        const size_t nLevels = levels.size();
        const size_t nFiles = groupFound ? nLevels + 1 : nLevels;
        const size_t total = static_cast<size_t>(lines_);

        kmers = RawVector<uint64_t>(total * index.kmerWords);
        lineFlag = RawVector<uint8_t>(total);
        lineRef_ = RawVector<uint32_t>(groupLineBase);
        RawVector<HashedLine> keyed(total);
        keyed_ = keyed.data();
        const SketchLevel& last = levels.back();
        if (positions) {
            leafContig = RawVector<uint64_t>(last.lines);
            leafPos = RawVector<uint32_t>(last.lines);
        }
        groupRef = RawVector<uint32_t>(groups);
        groupPos = RawVector<uint32_t>(groups);
        groupContig = RawVector<uint64_t>(groups);
        groupFirst = RawVector<uint32_t>(groups);
        groupListBegin = RawVector<uint64_t>(static_cast<size_t>(groups) + 1);
        // Where the map loader's ranges of the last level's sketch began.
        const unsigned mapRanges = mapLoaderRanges(threads, nLevels, last.bytes, limits.mapRangeBytes);
        mapBounds_.clear();
        for (unsigned c = 1; c < mapRanges; c++) mapBounds_.push_back(last.bytes * c / mapRanges);
        mapRangeLine.assign(mapBounds_.size(), last.lineBase + last.lines);

        std::vector<RangeText> text(static_cast<size_t>(nt));          // a thread's buffer
        onTeam(nt, tasks_.size(), [&](size_t i, size_t thread) {
            if (tasks_[i].file < nLevels) parseLevelLines(tasks_[i], positions, text[thread]);
            else parseGroupLines(tasks_[i], text[thread]);
        });
        text = std::vector<RangeText>();
        // What the files were while they were read comes before what a line of them
        // holds: a line of a sketch that is being rewritten is not a damaged line.
        for (const Task& t : tasks_) {
            if (t.shortRead) readError(files_[t.file].path);
            if (t.recount) changedError(files_[t.file].path, "it has another number of lines than when they were counted");
        }
        // The last byte has been read. Each open file is asked again what it was
        // asked before its first byte was: a sketch that grew after the query
        // opened it was read up to the size it had then, with nothing in the ranges
        // to show it, and one written again in place may have been read half as it
        // was and half as it is. The file is asked, not its name.
        for (size_t f = 0; f < nFiles; f++) {
            const File& file = files_[f];
            struct stat now;
            if (fstat(file.fd, &now) != 0)
                fileError(file.path, std::string("its size and its time of modification cannot be asked for now that it has been "
                                                 "read (") + std::strerror(errno) + ")");
            if (static_cast<uint64_t>(now.st_size) != file.bytes)
                changedError(file.path, "it has " + std::to_string(now.st_size) + " bytes and had " + std::to_string(file.bytes) +
                                        " when the query opened it");
            if (static_cast<int64_t>(now.st_mtime) != file.modified)
                changedError(file.path, "its time of modification is another than when the query opened it");
        }
        closeFiles();
        for (const Task& t : tasks_)
            if (!t.error.empty()) lineError(files_[t.file].path, t.firstLine + t.errorLine + 1, t.error);
        collect(nt);
        tasks_ = std::vector<Task>();

        parallelSort(keyed);
        const size_t pieces = static_cast<size_t>(nt) * 16;
        std::vector<std::pair<uint32_t, uint32_t>> carriedOwner;       // (owner line, the line whose carriers it has)
        std::vector<std::pair<uint32_t, uint32_t>> ceded;              // (a line whose k-mer is another reference's, the line with that k-mer's carriers)
        classify(keyed, pieces, nt, carriedOwner, ceded);
        numberSignatures(nt, carriedOwner);
        countCeded(ceded);
        fillIndex(keyed, pieces, nt);

        keyed_ = nullptr;
        lineRef_ = RawVector<uint32_t>();
        lineNumber_ = RawVector<uint32_t>();
        listLine_ = std::vector<uint32_t>();
        listBegin_ = std::vector<uint64_t>();
        index.kmers = kmers.data();
        index.finish();
    }

    /** What the tasks hold beside the arrays, put together in file order. */
    void collect([[maybe_unused]] int nt) {
        std::vector<Task>& tasks = tasks_;
        const size_t nLevels = levels.size();
        for (size_t li = 0; li < nLevels; li++) levels[li].ref.assign(files_[li].numRef, std::string());
        rawLine.clear();
        rawText.clear();
        listLine_.clear();
        listBegin_.clear();
        levelLists.clear();
        groupRefName.clear();
        size_t levelBytes = 0, groupListBytes = 0;
        for (const Task& t : tasks) (t.file < nLevels ? levelBytes : groupListBytes) += t.lists.size();
        levelLists.resize(levelBytes);
        groupLists.resize(groupListBytes);
        std::vector<uint64_t> listBase(tasks.size());
        levelBytes = groupListBytes = 0;
        for (size_t i = 0; i < tasks.size(); i++) {
            Task& t = tasks[i];
            for (auto& raw : t.raw) {
                rawLine.push_back(raw.first);
                rawText.push_back(std::move(raw.second));
            }
            if (t.file < nLevels) {
                for (auto& name : t.names) levels[t.file].ref[name.first] = std::move(name.second);
                for (const auto& at : t.listAt) {
                    listLine_.push_back(at.first);
                    listBegin_.push_back(levelBytes + at.second);
                }
                for (const auto& range : t.mapRange) mapRangeLine[range.first] = range.second;
                listBase[i] = levelBytes;
                levelBytes += t.lists.size();
            } else {
                for (auto& name : t.names) {
                    if (name.first >= groupRefName.size()) groupRefName.resize(static_cast<size_t>(name.first) + 1);
                    if (groupRefName[name.first].empty()) groupRefName[name.first] = std::move(name.second);
                }
                listBase[i] = groupListBytes;
                groupListBytes += t.lists.size();
            }
        }
        listBegin_.push_back(levelBytes);
        groupListBegin[groups] = groupListBytes;
        // Copies into what is made above: nothing in the loop asks for memory.
        #pragma omp parallel for schedule(dynamic) num_threads(nt)
        for (size_t i = 0; i < tasks.size(); i++) {
            Task& t = tasks[i];
            if (t.file < nLevels) {
                std::copy(t.lists.begin(), t.lists.end(), levelLists.begin() + static_cast<std::ptrdiff_t>(listBase[i]));
            } else {
                std::copy(t.lists.begin(), t.lists.end(), groupLists.begin() + static_cast<std::ptrdiff_t>(listBase[i]));
                const size_t g0 = static_cast<size_t>(files_[t.file].lineBase + t.firstLine) - groupLineBase;
                for (size_t g = g0; g < g0 + t.lines; g++) groupListBegin[g] += listBase[i];
            }
            t.lists = std::vector<uint8_t>();
        }
    }

    /**
     * Ask for what the passes over the sorted lines read of a line: its flag, its
     * reference and, for the pass that compares k-mers, its k-mer, for the other
     * its signature's number. The lines of one hash lie anywhere in the arrays, so
     * each of these is a memory access that misses the cache; asked for 32 lines
     * ahead they overlap.
     */
    void askAhead(uint32_t line, bool kmer) const {
        __builtin_prefetch(&lineFlag[line], 1, 0);
        if (line < groupLineBase) __builtin_prefetch(&lineRef_[line], 0, 0);
        if (kmer) __builtin_prefetch(&kmers[static_cast<size_t>(line) * index.kmerWords], 0, 0);
        else if (line < groupLineBase) __builtin_prefetch(&lineNumber_[line], 0, 0);
    }

    /** The lines sorted by hash in pieces that end where a run of one hash ends (a run belongs to the piece it begins in). */
    static std::pair<size_t, size_t> pieceRange(const RawVector<HashedLine>& keyed, size_t pieces, size_t pc) {
        const size_t n = keyed.size();
        size_t a = n * pc / pieces, b = n * (pc + 1) / pieces;
        while (a > 0 && a < n && keyed[a].first == keyed[a - 1].first) ++a;
        while (b > 0 && b < n && keyed[b].first == keyed[b - 1].first) ++b;
        return {a, b};
    }

    /**
     * What the maps decided line by line, decided per run of lines with one hash,
     * which holds every line of one k-mer in the order of the files. Of the lines of
     * a level with one k-mer the first is its OWNER (the reference the seq -> ref
     * map kept) and a MEMBER. In the last level the first line of each other
     * reference is a MEMBER too (the per-reference maps); above it no other line
     * is, where the maps made one of it (SketchLevel says why). The k-mer is
     * carried when a line of the level names carriers, whichever reference's, and its
     * carriers are those of the first that does (the carriers map). A within-group
     * line whose k-mer is a leaf signature is DROPPED, and of the within-group lines
     * with one k-mer the first is the one the others answer to (groupFirst).
     *
     * @param ceded  the lines above the last level whose k-mer an earlier line gives
     *               to another reference, each with the line whose carriers the
     *               k-mer has (countCeded); none for a k-mer without carriers.
     */
    void classify(const RawVector<HashedLine>& keyed, size_t pieces, int nt,
                  std::vector<std::pair<uint32_t, uint32_t>>& carriedOwner,
                  std::vector<std::pair<uint32_t, uint32_t>>& ceded) {
        const size_t nLevels = levels.size();
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> found(pieces), foundCeded(pieces);
        onTeam(nt, pieces, [&](size_t pc, size_t) {
            const std::pair<size_t, size_t> range = pieceRange(keyed, pieces, pc);
            // A k-mer of the run at a level: its first line, the first of its lines that
            // names carriers, the references that have it as a signature (the first
            // line's, and in the last level the others that list it, if there are any),
            // and above the last level the lines of other references that list it.
            struct Kmer {
                uint32_t line; size_t level; uint32_t listed; uint32_t ref;
                std::vector<uint32_t> others, ceded;
            };
            std::vector<Kmer> seen;                 // the k-mers of the run, per level
            std::vector<uint32_t> groupSeen;        // its within-group k-mers: the first line of each
            size_t ahead = range.first;             // the lines before this one have been asked for (askAhead)
            for (size_t i = range.first; i < range.second;) {
                size_t j = i + 1;
                while (j < range.second && keyed[j].first == keyed[i].first) ++j;
                for (; ahead < j + 32 && ahead < range.second; ahead++) askAhead(keyed[ahead].second, true);
                // The only line with its hash, which most lines are: a shorter way to what
                // the run below gives a run of one line.
                if (j == i + 1) {
                    const uint32_t line = keyed[i].second;
                    if (line >= groupLineBase) {
                        groupFirst[line - groupLineBase] = line - groupLineBase;
                    } else {
                        lineFlag[line] |= MEMBER | OWNER;
                        if (lineFlag[line] & HAS_LIST) {
                            lineFlag[line] |= CARRIED;
                            found[pc].emplace_back(line, line);
                        }
                    }
                    i = j;
                    continue;
                }
                seen.clear();
                groupSeen.clear();
                for (size_t x = i; x < j; x++) {
                    const uint32_t line = keyed[x].second;
                    const size_t li = levelOf(line);
                    if (li == nLevels) {
                        for (const Kmer& k : seen)
                            if (k.level + 1 == nLevels && sameSignature(k.line, line)) { lineFlag[line] |= DROPPED; break; }
                        uint32_t first = line;
                        for (uint32_t other : groupSeen)
                            if (sameSignature(other, line)) { first = other; break; }
                        if (first == line) groupSeen.push_back(line);
                        groupFirst[line - groupLineBase] = first - groupLineBase;
                        continue;
                    }
                    Kmer* k = nullptr;
                    for (Kmer& other : seen)
                        if (other.level == li && sameSignature(other.line, line)) { k = &other; break; }
                    const uint32_t listed = (lineFlag[line] & HAS_LIST) ? line : UINT32_MAX;
                    if (!k) {
                        seen.push_back({line, li, listed, lineRef_[line], {}, {}});
                        lineFlag[line] |= MEMBER | OWNER;
                    } else {
                        // A k-mer the level has on an earlier line. In the last level it is a
                        // signature of this line's reference as well, if that is another and
                        // this is its first line with it. Above the last level it is not: the
                        // hits are the owner's, and this line could only add to its node's
                        // signatures one that is never hit. There the line of another
                        // reference is kept for the count of what its members carry.
                        const uint32_t ref = lineRef_[line];
                        if (li + 1 == nLevels) {
                            if (ref != k->ref && std::find(k->others.begin(), k->others.end(), ref) == k->others.end()) {
                                k->others.push_back(ref);
                                lineFlag[line] |= MEMBER;
                            }
                        } else if (ref != k->ref) {
                            k->ceded.push_back(line);
                        }
                        if (k->listed == UINT32_MAX) k->listed = listed;
                    }
                }
                for (const Kmer& k : seen)
                    if (k.listed != UINT32_MAX) {
                        lineFlag[k.line] |= CARRIED;
                        found[pc].emplace_back(k.line, k.listed);
                        for (uint32_t line : k.ceded) foundCeded[pc].emplace_back(line, k.listed);
                    }
                i = j;
            }
        });
        for (auto& f : found) carriedOwner.insert(carriedOwner.end(), f.begin(), f.end());
        std::sort(carriedOwner.begin(), carriedOwner.end());
        for (auto& f : foundCeded) ceded.insert(ceded.end(), f.begin(), f.end());
        std::sort(ceded.begin(), ceded.end());
    }

    /**
     * Per reference above the last level, the leaves that hold the k-mer of a line of
     * it that is ceded to another reference, and of how many such lines each
     * (SketchLevel::cededBegin): the leaves are the carriers the k-mer names, each
     * once a line however often the list names it. An id that is no leaf of the last
     * level is left out; nothing asks for it.
     *
     * @param ceded  classify's: (line, the line whose carriers its k-mer has), by line.
     */
    void countCeded(const std::vector<std::pair<uint32_t, uint32_t>>& ceded) {
        const size_t nLeaves = levels.back().ref.size();
        std::vector<uint32_t> lines(nLeaves, 0), touched;
        std::vector<size_t> lastOf(nLeaves, 0);                     // per leaf: the number, from 1, of the last such line counted for it
        std::vector<std::pair<uint32_t, uint32_t>> ofLevel;         // (reference, the line with the carriers)
        size_t at = 0, counted = 0;
        for (size_t li = 0; li + 1 < levels.size(); li++) {
            SketchLevel& L = levels[li];
            L.cededBegin.clear();
            L.cededLeaf.clear();
            L.cededLines.clear();
            ofLevel.clear();
            for (; at < ceded.size() && ceded[at].first < L.lineBase + L.lines; at++)
                ofLevel.emplace_back(lineRef_[ceded[at].first], ceded[at].second);
            if (ofLevel.empty()) continue;
            std::sort(ofLevel.begin(), ofLevel.end());
            L.cededBegin.assign(L.ref.size() + 1, 0);
            for (size_t i = 0; i < ofLevel.size();) {
                const uint32_t ref = ofLevel[i].first;
                for (; i < ofLevel.size() && ofLevel[i].first == ref; i++) {
                    const size_t list = static_cast<size_t>(std::lower_bound(listLine_.begin(), listLine_.end(), ofLevel[i].second) -
                                                            listLine_.begin());
                    ++counted;
                    forEachCarrier(levelLists.data() + listBegin_[list], levelLists.data() + listBegin_[list + 1], [&](uint32_t leaf) {
                        if (leaf >= nLeaves || lastOf[leaf] == counted) return true;
                        lastOf[leaf] = counted;
                        if (lines[leaf]++ == 0) touched.push_back(leaf);
                        return true;
                    });
                }
                std::sort(touched.begin(), touched.end());
                for (uint32_t leaf : touched) {
                    L.cededLeaf.push_back(leaf);
                    L.cededLines.push_back(lines[leaf]);
                    lines[leaf] = 0;
                }
                touched.clear();
                L.cededBegin[ref + 1] = static_cast<uint32_t>(L.cededLeaf.size());
            }
            for (size_t r = 0; r < L.ref.size(); r++) L.cededBegin[r + 1] = std::max(L.cededBegin[r + 1], L.cededBegin[r]);
        }
    }

    /**
     * Each reference's signatures, the last level's lines by reference, and the
     * numbers of the query index: a target per reference of every level, then one
     * per within-group signature, then one per carried signature; a slot per
     * signature of a reference.
     */
    void numberSignatures(int nt, const std::vector<std::pair<uint32_t, uint32_t>>& carriedOwner) {
        const size_t nLevels = levels.size();
        lineNumber_ = RawVector<uint32_t>(groupLineBase);
        onTeam(nt, nLevels, [&](size_t li, size_t) {
            SketchLevel& L = levels[li];
            const size_t nRef = L.ref.size();
            L.memberBegin.assign(nRef + 1, 0);
            size_t distinct = 0;
            for (uint32_t line = L.lineBase; line < L.lineBase + L.lines; line++) {
                if (lineFlag[line] & MEMBER) ++L.memberBegin[lineRef_[line] + 1];
                distinct += (lineFlag[line] & OWNER) != 0;
            }
            L.distinct = distinct;
            for (size_t r = 0; r < nRef; r++) L.memberBegin[r + 1] += L.memberBegin[r];
            L.memberLine.resize(L.memberBegin[nRef]);
            std::vector<uint32_t> at(L.memberBegin.begin(), L.memberBegin.end() - 1);
            for (uint32_t line = L.lineBase; line < L.lineBase + L.lines; line++)
                if (lineFlag[line] & MEMBER) {
                    const uint32_t m = at[lineRef_[line]]++;
                    L.memberLine[m] = line;
                    lineNumber_[line] = m;
                }
            L.cnt.assign(L.memberLine.size(), 0);
            L.dead.assign(L.memberLine.size(), 0);
            L.live.resize(nRef);
            for (size_t r = 0; r < nRef; r++) L.live[r] = L.memberBegin[r + 1] - L.memberBegin[r];
        });
        {
            const SketchLevel& L = levels.back();
            const size_t nRef = L.ref.size();
            refLineBegin.assign(nRef + 1, 0);
            for (uint32_t line = L.lineBase; line < L.lineBase + L.lines; line++) ++refLineBegin[lineRef_[line] + 1];
            for (size_t r = 0; r < nRef; r++) refLineBegin[r + 1] += refLineBegin[r];
            refLine.resize(L.lines);
            std::vector<uint32_t> at(refLineBegin.begin(), refLineBegin.end() - 1);
            for (uint32_t line = L.lineBase; line < L.lineBase + L.lines; line++) refLine[at[lineRef_[line]]++] = line;
        }
        index.numTargets = 0;
        size_t slots = 0;
        for (SketchLevel& L : levels) {
            L.targetBase = index.numTargets;
            index.numTargets += static_cast<unsigned>(L.ref.size());
            L.slotBase = static_cast<unsigned>(slots);
            slots += L.memberLine.size();
        }
        index.numSlots = static_cast<unsigned>(slots);
        groupBase = index.numTargets;
        index.numTargets += groups;             // none, when the within-group sketch is not asked for or not there
        carriedBase = index.numTargets;
        carried.clear();
        carried.reserve(carriedOwner.size());
        for (const auto& owner : carriedOwner) {
            const size_t at = static_cast<size_t>(std::lower_bound(listLine_.begin(), listLine_.end(), owner.second) - listLine_.begin());
            carried.push_back({static_cast<uint32_t>(levelOf(owner.first)), lineRef_[owner.first], lineNumber_[owner.first],
                               listBegin_[at], listBegin_[at + 1]});
            lineNumber_[owner.first] = static_cast<uint32_t>(carried.size() - 1);
        }
        index.numTargets += static_cast<unsigned>(carried.size());
    }

    /**
     * The entries of the query index, straight from the sorted lines: a signature
     * without carriers counts for its owner's reference and has that signature's
     * slot; a within-group signature that is not dropped and a carried signature are
     * each a target of their own. Among the entries of one hash the levels'
     * signatures come first, by level, then the within-group ones, then the carried
     * ones, as the map-based build registered them. Within one of these, entries of
     * one hash are in the order of their lines; the map-based build had them in the
     * order it walked its maps. That is another order only for two signatures of
     * one hash in one sketch, which are a k-mer in two spellings, upper and lower
     * case, or a k-mer and its reverse complement, and nothing reads it: a read's
     * k-mer counts for every entry of its hash that it matches.
     */
    void fillIndex(const RawVector<HashedLine>& keyed, size_t pieces, [[maybe_unused]] int nt) {
        std::vector<size_t> pieceAt(pieces + 1, 0);
        // The two loops count and write into what is made outside them: neither asks for memory.
        #pragma omp parallel for schedule(dynamic) num_threads(nt)
        for (size_t pc = 0; pc < pieces; pc++) {
            const std::pair<size_t, size_t> range = pieceRange(keyed, pieces, pc);
            size_t n = 0;
            for (size_t x = range.first; x < range.second; x++) {
                const uint8_t flag = lineFlag[keyed[x].second];
                n += keyed[x].second >= groupLineBase ? !(flag & DROPPED) : (flag & OWNER) != 0;
            }
            pieceAt[pc + 1] = n;
        }
        for (size_t pc = 0; pc < pieces; pc++) pieceAt[pc + 1] += pieceAt[pc];
        index.entries.resize(pieceAt[pieces]);
        index.hashes.resize(pieceAt[pieces]);
        #pragma omp parallel for schedule(dynamic) num_threads(nt)
        for (size_t pc = 0; pc < pieces; pc++) {
            const std::pair<size_t, size_t> range = pieceRange(keyed, pieces, pc);
            size_t at = pieceAt[pc];
            size_t ahead = range.first;
            for (size_t i = range.first; i < range.second;) {
                size_t j = i + 1;
                while (j < range.second && keyed[j].first == keyed[i].first) ++j;
                for (; ahead < j + 32 && ahead < range.second; ahead++) askAhead(keyed[ahead].second, false);
                // 0: the levels' signatures, 1: within-group, 2: carried; a line alone has one pass.
                for (int pass = 0; pass < (j == i + 1 ? 1 : 3); pass++)
                    for (size_t x = i; x < j; x++) {
                        const uint32_t line = keyed[x].second;
                        const uint8_t flag = lineFlag[line];
                        const bool alone = j == i + 1;
                        if (line >= groupLineBase) {
                            if ((pass != 1 && !alone) || (flag & DROPPED)) continue;
                            index.entries[at] = {line, groupBase + (line - groupLineBase), NO_SLOT};
                        } else {
                            if (!(flag & OWNER) || (pass != ((flag & CARRIED) ? 2 : 0) && !alone)) continue;
                            if (flag & CARRIED) {
                                index.entries[at] = {line, carriedBase + lineNumber_[line], NO_SLOT};
                            } else {
                                const SketchLevel& L = levels[levelOf(line)];
                                index.entries[at] = {line, L.targetBase + lineRef_[line], L.slotBase + lineNumber_[line]};
                            }
                        }
                        index.hashes[at] = keyed[i].first;
                        ++at;
                    }
                i = j;
            }
        }
    }
};

/**
 * Flat query: every reference of one sketch against the sample.
 *
 * @param sampleFiles  All input read file paths.
 * @param ix  The sketch, loaded as an index of one level: one target per reference
 *            and one slot per signature of a reference. The hits of each signature
 *            are added to its counter (SketchLevel::cnt).
 * @param sketchCount  Per-reference signature hit counts (added to).
 * @param refRead  Per-reference distinct read id sets (added to).
 */
inline void querySampleBatch(const QuerySketchConfig& cfg, const std::vector<std::string>& sampleFiles, SketchIndex& ix,
                             std::vector<unsigned>& sketchCount,
                             std::vector<std::unordered_set<std::string>>& refRead) {
    SketchLevel& sketch = ix.levels.back();
    QueryTally tally(ix.index);
    queryReads(cfg, sampleFiles, ix.index, tally);

    for (unsigned ref = 0; ref < sketch.ref.size(); ref++) {
        sketchCount[ref] += tally.count[sketch.targetBase + ref];
        if (!tally.reads[sketch.targetBase + ref].empty()) {
            if (refRead[ref].empty()) refRead[ref].swap(tally.reads[sketch.targetBase + ref]);
            else refRead[ref].insert(tally.reads[sketch.targetBase + ref].begin(), tally.reads[sketch.targetBase + ref].end());
        }
    }
    for (uint32_t m = 0; m < sketch.cnt.size(); m++) sketch.cnt[m] += tally.slotCount[sketch.slotBase + m];

    // Adjust for the first occurrence the --solid filter swallowed.
    if (cfg.solid) {
        for (auto& count : sketchCount) {
            if (count) {
                ++count;
            }
        }
    }
}

/**
 * Write the per-signature hit log (`log_<out>`): one row per signature that was
 * seen at least once, with the number of distinct reads supporting its reference.
 * The rows of a reference are in the order of SketchIndex::mapOrder.
 *
 * @param extra  per reference of the last level, the within-group signatures
 *               admitted for it with their hits (tree query), or empty.
 * @param refRead  per reference, its reads.
 */
inline void writeSignatureLog(const QuerySketchConfig& cfg, const SketchIndex& ix,
                              const std::vector<std::vector<std::pair<uint32_t, unsigned>>>& extra,
                              const std::vector<std::unordered_set<std::string>>& refRead) {
    const SketchLevel& L = ix.levels.back();
    const std::vector<std::pair<uint32_t, unsigned>> none;
    std::ofstream logSig(prefixBasename(cfg.out, "log_"));
    logSig << "ref\ttotal_reads\tsignature\tcount\n";
    for (unsigned i = 0; i < L.ref.size(); i++) {
        // A signature with a count has a read behind it (queryReads leaves the read
        // of every hit it counts with the hit's target), so a reference without
        // reads has no line: 7.6 M signatures over the 5 493 leaves of that index,
        // of which 0 to 9 have reads in a mixture of its validation sweep.
        if (i < refRead.size() && refRead[i].empty()) continue;
        const std::vector<std::pair<uint32_t, unsigned>>& more = i < extra.size() ? extra[i] : none;
        bool any = false;
        for (uint32_t m = L.memberBegin[i]; m < L.memberBegin[i + 1] && !any; m++) any = L.cnt[m] != 0;
        for (size_t x = 0; x < more.size() && !any; x++) any = more[x].second != 0;
        if (!any) continue;
        for (const auto& [sig, count] : ix.mapOrder(i, more))
            if (count) logSig << L.ref[i] << "\t" << refRead[i].size() << "\t" << sig << "\t" << count << "\n";
    }
}

#endif // SKETCHINDEXUTIL_HPP_
