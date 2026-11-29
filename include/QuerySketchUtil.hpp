#ifndef QUERYSKETCHUTIL_HPP_
#define QUERYSKETCHUTIL_HPP_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <memory>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <numeric>
#include <thread>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "SequenceUtil.hpp"
#include "BloomFilter.hpp"
#include "ntHashIterator.hpp"
#include "FileUtil.hpp"
#include "SketchLineUtil.hpp"

#include "kseq_gz.h"

/**
 * Settings for one query run. Passed explicitly; see UniqSketchConfig for why
 * these are no longer file-scope globals.
 *
 * kmerLen is not a user option: loadSketch sets it from the signature length in
 * the index, which is why loadSketch takes the config by non-const reference and
 * every other function takes it by const reference.
 */
struct QuerySketchConfig {
    // Inputs and outputs
    std::string out = "out_sketch.tsv";                 // output filename
    std::string r1;                                     // read 1 input
    std::string r2;                                     // read 2 input
    std::string ref;                                    // uniqsketch index (leaf sketch in tree mode)

    // Core parameters
    unsigned kmerLen = 0;                               // k-mer length, read from the index by loadSketch
    unsigned threads = 1;                               // number of threads

    // Read Bloom filters (sized per sample by ntCard)
    unsigned bits = 64;                                 // bits per element
    unsigned nhash = 3;                                 // hash functions
    size_t dbfSize = 0;                                 // distinct BF element count
    size_t sbfSize = 0;                                 // solid BF element count
    int solid = 0;                                      // --solid: query only k-mers seen at least twice

    // Reporting thresholds
    int sketchHit = 10;                                 // min signature hits to call a reference (-h)
    int readCutoff = 2;                                 // min distinct supporting reads, exclusive (-s)
    double abundanceCutoff = 0.0;                       // min abundance to report, exclusive (-a)

    // Reporting thresholds, flat query
    double breadth = 0.5;                               // --breadth: min observed/expected signatures hit (0 = off)

    // Tree query
    int treePruneHit = 1;                               // min coarse-level hits to keep a sub-tree in play
    bool noGroupSignatures = false;                     // --no-group-signatures: leaf level uses global signatures only
    double treeBreadth = 0.5;                           // --tree-breadth: min observed/expected signatures hit (0 = off)
    // A family row beside a resolved member: kept when the node's distinct signatures
    // hit exceed what its resolved members carry by more than this fraction of the
    // node's signatures, and at least this many (see generateTreeQueryResult).
    double familyExcess = 0.10;
    size_t familyExcessMin = 50;
    // treeBreadth applies to family rows too, judged against the signatures a member
    // carries (see generateTreeQueryResult). Set by the tree query from the index:
    // true when its node signatures come from central representatives
    // (build_params.tsv node_representative central) and ancestor_signatures.tsv is
    // there; an index built with the largest member as representative keeps its
    // family rows unjudged, as before.
    bool familyBreadth = false;
    // A carrier of a node's carried signatures (NodeCarrierUtil.hpp) that shows no
    // hit of its own is excluded only when its own signature loci would have
    // collected at least this many reads at the coverage the node's hits imply;
    // otherwise it may be present and the signatures it carries are set aside.
    double carrierExcludeReads = 8.0;
    unsigned locusGap = 500;                            // bases between signatures of different loci
};

using SketchHash = std::unordered_map<std::string, unsigned>;

/**
 * One byte range of a sketch file, parsed into maps of its own (loadSketch).
 */
struct SketchPart {
    unsigned refNum = 0, kmerLen = 0;
    bool init = true;
    SketchHash hash;
    std::vector<SketchHash> sig;
    std::vector<std::string> ref;
    std::unordered_map<std::string, std::vector<unsigned>> carriers;
    std::vector<std::vector<std::pair<uint64_t, uint32_t>>> pos;   // per ref: (contig hash, position), if asked for
    std::string badLine;                 // the first line that did not parse, if any
    bool bad = false;
};

/** Per reference, the (contig hash, position) of each of its signatures (countSignatureLoci). */
using SignaturePositions = std::vector<std::vector<std::pair<uint64_t, uint32_t>>>;

/**
 * Parse the lines of a sketch file that start in [begin, end) into `part`.
 * Fields: seq, refId, refName, numRef, contig, pos, and in a level sketch of an
 * index with node carriers a seventh, the carriers (NodeCarrierUtil.hpp), read when
 * `withCarriers`. Split by splitSketchLine (SketchLineUtil.hpp): an istringstream
 * per line cost 1.2 us, which on a 120-genome tree index (1.5 M signatures over
 * five files) was 1.8 s of the query.
 */
inline void parseSketchRange(const std::string& fPath, uint64_t begin, uint64_t end, bool withCarriers,
                             bool withPositions, SketchPart& part) {
    const std::hash<std::string> hs;
    std::ifstream in(fPath, std::ios::binary);
    uint64_t pos = begin;
    if (begin > 0) {
        // A line that starts before the range belongs to the range before.
        in.seekg(static_cast<std::streamoff>(begin - 1));
        if (in.get() != '\n') {
            std::string skip;
            std::getline(in, skip);
            pos += skip.size() + 1;
        }
    }
    const size_t want = withCarriers ? SKETCH_CARRIERS + 1 : SKETCH_POS + 1;
    SketchField field[SKETCH_COLUMNS];
    std::string line;
    while (pos < end && std::getline(in, line)) {
        pos += line.size() + 1;
        // The fields point into the line, whose terminator ends the last of them
        // for strtoul.
        const size_t n = splitSketchLine(line.c_str(), line.c_str() + line.size(), want, field);
        auto number = [&](size_t f, unsigned& out) {
            char* e = nullptr;
            unsigned long v = std::strtoul(field[f].begin, &e, 10);
            if (e != field[f].end) return false;
            out = static_cast<unsigned>(v);
            return true;
        };
        unsigned refId = 0, refNum = 0, p = 0;
        if (n <= SKETCH_POS || !number(SKETCH_REF_ID, refId) || !number(SKETCH_NUM_REF, refNum) || !number(SKETCH_POS, p)) {
            part.badLine = line;
            part.bad = true;
            return;
        }
        std::string uniqSeq(field[SKETCH_SEQ].begin, field[SKETCH_SEQ].end);
        if (part.init) {
            part.kmerLen = static_cast<unsigned>(uniqSeq.length());
            part.refNum = refNum;
            part.sig.resize(refNum);
            part.ref.resize(refNum);
            part.init = false;
        }
        if (refId >= part.sig.size()) { part.sig.resize(refId + 1); part.ref.resize(refId + 1); }
        part.ref[refId].assign(field[SKETCH_REF_NAME].begin, field[SKETCH_REF_NAME].end);
        if (withPositions) {
            if (part.pos.size() < part.sig.size()) part.pos.resize(part.sig.size());
            part.pos[refId].push_back({hs(std::string(field[SKETCH_CONTIG].begin, field[SKETCH_CONTIG].end)), p});
        }
        if (withCarriers && n > SKETCH_CARRIERS && *field[SKETCH_CARRIERS].begin != '-') {
            std::vector<unsigned> c;
            const char* q = field[SKETCH_CARRIERS].begin;
            const char* e = field[SKETCH_CARRIERS].end;
            while (q < e) {
                char* r = nullptr;
                unsigned long v = std::strtoul(q, &r, 10);
                if (r == q) break;
                c.push_back(static_cast<unsigned>(v));
                q = (r < e && *r == ',') ? r + 1 : r;
            }
            if (!c.empty()) part.carriers.emplace(uniqSeq, std::move(c));
        }
        part.sig[refId].emplace(uniqSeq, 0);
        part.hash.emplace(std::move(uniqSeq), refId);
    }
}

/**
 * Load the uniqsketch index into a hash table.
 *
 * The file is parsed in byte ranges side by side, each into maps of its own, and
 * the parts are joined in file order by moving their nodes, so a k-mer with two
 * lines resolves to the first, as one pass had it, and a reference's name is its
 * last line's. Filling the maps is what the load costs (two string keys per line;
 * the 1.7 GB level-3 sketch of the 5 493-genome index, 8 M lines, took 12 s in one
 * thread), and the join moves nodes without copying the strings.
 *
 * @param fPath  Path to the uniqsketch file.
 * @param sketchHash  Hash table for the uniqsketch.
 * @param sketchRef  Vector mapping refId to refName.
 * @param refSigCount  Per-reference signature count map.
 * @param carriers  If given, filled with the carriers of each signature that has
 *                  them (the seventh column of a level sketch), keyed by signature.
 * @param threads  Byte ranges parsed side by side (1: one pass).
 * @param positions  If given, filled per reference with each signature's contig
 *                   hash and position (for countSignatureLoci, which otherwise
 *                   reads the file again).
 * @param minChunk  Smallest byte range worth a thread of its own (tests lower it).
 */
void loadSketch(QuerySketchConfig& cfg, const std::string& fPath, SketchHash& sketchHash,
                std::vector<std::string>& sketchRef,
                std::vector<SketchHash>& refSigCount,
                std::unordered_map<std::string, std::vector<unsigned>>* carriers = nullptr,
                unsigned threads = 1, SignaturePositions* positions = nullptr,
                uint64_t minChunk = 32u << 20) {
    std::ifstream probe(fPath, std::ios::binary | std::ios::ate);
    const uint64_t size = probe ? static_cast<uint64_t>(probe.tellg()) : 0;
    probe.close();
    if (size == 0) return;
    const unsigned chunks = static_cast<unsigned>(std::max<uint64_t>(1, std::min<uint64_t>(std::max(threads, 1u), size / minChunk + 1)));
    std::vector<SketchPart> parts(chunks);
    #pragma omp parallel for schedule(dynamic) num_threads(static_cast<int>(chunks))
    for (unsigned c = 0; c < chunks; c++)
        parseSketchRange(fPath, size * c / chunks, size * (c + 1) / chunks, carriers != nullptr, positions != nullptr, parts[c]);
    for (const SketchPart& part : parts) {
        if (!part.bad) continue;
        std::cerr << "Error in parsing uniqsketch entry:\n" << part.badLine << "\n";
        exit(EXIT_FAILURE);
    }
    // The join: the first part's maps are taken whole, the others' nodes moved in
    // (a key already present stays behind and is dropped). A sketch is written one
    // reference after another, so a reference's map is in one part, or two at a
    // range boundary, and the per-reference joins are swaps; the seq -> ref map
    // spans the parts and is sized once before the nodes come, so they are not
    // rehashed again as it grows.
    auto join = [](auto& dst, auto& src, size_t total) {
        if (src.empty()) { src = {}; return; }
        if (dst.empty()) dst.swap(src);
        else { if (total) dst.reserve(total); dst.merge(src); }
        src = {};
    };
    size_t totalSigs = 0, totalCarriers = 0;
    for (const SketchPart& part : parts) { totalSigs += part.hash.size(); totalCarriers += part.carriers.size(); }
    bool first = true;
    for (SketchPart& part : parts) {
        if (part.init) continue;             // no line started in this range
        if (first) { cfg.kmerLen = part.kmerLen; first = false; }
        if (sketchRef.size() < part.ref.size()) {
            sketchRef.resize(part.ref.size());
            refSigCount.resize(part.ref.size());
            if (positions) positions->resize(part.ref.size());
        }
        for (size_t r = 0; r < part.ref.size(); r++) {
            if (!part.ref[r].empty()) sketchRef[r] = std::move(part.ref[r]);
            join(refSigCount[r], part.sig[r], 0);
            if (positions && r < part.pos.size() && !part.pos[r].empty()) {
                auto& dst = (*positions)[r];
                if (dst.empty()) dst.swap(part.pos[r]);
                else dst.insert(dst.end(), part.pos[r].begin(), part.pos[r].end());
                part.pos[r] = {};
            }
        }
        join(sketchHash, part.hash, totalSigs);
        if (carriers) join(*carriers, part.carriers, totalCarriers);
    }
}

/**
 * Query an input read file against the uniqsketch index.
 *
 * @param in  Path to the input read file.
 * @param sketchHash  Hash table for the uniqsketch.
 * @param dbFilter  Bloom filter for tracking distinct k-mers.
 * @param sbFilter  Bloom filter for tracking solid k-mers.
 * @param sketchCount  Per-reference unique k-mer hit counts.
 * @param refSigCount  Per-reference per-signature counts.
 * @param refRead  Per-reference distinct read id sets.
 */
/**
 * Does the k-mer at `kp` equal the canonical signature `sig`, in either
 * orientation? Compares in place -- no substring or reverse-complement
 * allocation -- which matters because this runs on every hash-probe hit.
 *
 * @param kp  Pointer to the first base of the read k-mer (sig.size() bases).
 * @param sig  Canonical signature sequence.
 * @return True if the read k-mer matches sig forward or as its reverse complement.
 */
inline bool kmerMatches(const char* kp, const std::string& sig) {
    const size_t k = sig.size();
    if (std::memcmp(kp, sig.data(), k) == 0) return true;
    // Case does not matter, here as in the hash that led here (ntHash's tables
    // fold it); for a base, `& 0xDF` is its upper case. The forward test used to
    // be exact while the reverse-complement test folded the read's case, so a
    // lower-case read k-mer matched a signature in one orientation only: lower-
    // case reads lost half of their hits, and with them the breadth a call needs
    // (a main at 96 % of a sample was withheld). A signature stored with lower-
    // case letters (a soft-masked reference, in an index built before scanFasta
    // folded case) could not be hit at all.
    size_t f = 0;
    while (f < k && (kp[f] & 0xDF) == (sig[f] & 0xDF)) ++f;
    if (f == k) return true;
    for (size_t i = 0; i < k; i++) {
        char c;
        switch (kp[k - 1 - i]) {
            case 'A': case 'a': c = 'T'; break;
            case 'C': case 'c': c = 'G'; break;
            case 'G': case 'g': c = 'C'; break;
            case 'T': case 't': c = 'A'; break;
            default: return false;
        }
        if (c != (sig[i] & 0xDF)) return false;
    }
    return true;
}

/** The 64-bit words of a k-mer packed two bits a base (packKmer). */
inline unsigned packedKmerWords(unsigned k) { return (k + 31) / 32; }

/**
 * Pack the k bases at `seq` two bits a base (A 0, C 1, G 2, T 3, in either case):
 * base i into bits 2 (i mod 32) and up of word i / 32. The query index holds its
 * signatures this way, 24 bytes for 81 bases where a string in a map node took 160.
 *
 * @return 0 when every base is an upper-case letter, 1 when one is in lower case
 *         (packed as its upper case), -1 when a character is none of the four
 *         bases; the words are then not a k-mer.
 */
inline int packKmer(const char* seq, unsigned k, uint64_t* packed) {
    unsigned lower = 0, other = 0;
    for (unsigned i = 0; i < k;) {
        uint64_t word = 0;
        for (unsigned bit = 0; bit < 64 && i < k; bit += 2, i++) {
            const unsigned char c = static_cast<unsigned char>(seq[i]);
            const uint8_t code = b2f[c];                    // 0xFF: no base
            other |= code >> 7;
            lower |= c & 0x20;
            word |= static_cast<uint64_t>(code & 3) << bit;
        }
        *packed++ = word;
    }
    return other ? -1 : (lower ? 1 : 0);
}

/** The bases of a packed k-mer, in upper case. */
inline std::string unpackKmer(const uint64_t* packed, unsigned k) {
    std::string seq(k, 'A');
    for (unsigned i = 0; i < k; i++) seq[i] = "ACGT"[(packed[i >> 5] >> (2 * (i & 31))) & 3];
    return seq;
}

/**
 * kmerMatches for a signature packed by packKmer: does the k-mer at `kp` equal it,
 * in either orientation and in either case? A character of the read that is no base
 * matches nothing, as there.
 */
inline bool packedKmerMatches(const char* kp, const uint64_t* sig, unsigned k) {
    auto base = [&](unsigned i) { return static_cast<unsigned>((sig[i >> 5] >> (2 * (i & 31))) & 3); };
    unsigned f = 0;
    while (f < k && b2f[static_cast<unsigned char>(kp[f])] == base(f)) ++f;
    if (f == k) return true;
    for (unsigned i = 0; i < k; i++) {
        // The complement of a base has the code 3 minus its own; a character that
        // is no base has the code 0xFF, which leaves no code of a base.
        const unsigned code = b2f[static_cast<unsigned char>(kp[k - 1 - i])];
        if (3 - code != base(i)) return false;
    }
    return true;
}

/**
 * Every canonical ntHash value of a sequence's k-mers, in order: fn(position, hash).
 * The values and the positions are those ntHashIterator yields (a k-mer holding a
 * non-ACGT base is skipped the same way, by its init() and next()), with one hash
 * function instead of the iterator's h and without its per-read copy of the sequence
 * and per-step bounds checks. The loop is short enough that several iterations are in
 * the processor's window at once, which matters to the caller: each hash is followed
 * by a memory probe that misses the cache.
 */
template <class F>
inline void forEachCanonicalHash(const char* s, size_t len, unsigned k, F&& fn) {
    if (k == 0 || k > len) return;
    const size_t last = len - k;
    size_t pos = 0;
    uint64_t fh = 0, rh = 0, h = 0;
    unsigned locN = 0;
    auto init = [&]() -> bool {
        while (pos <= last && !NTC64(s + pos, k, fh, rh, h, locN)) pos += locN + 1;
        return pos <= last;
    };
    if (!init()) return;
    for (;;) {
        fn(pos, h);
        ++pos;
        if (pos > last) return;
        if (seedTab[static_cast<unsigned char>(s[pos + k - 1])] == seedN) {
            pos += k;
            if (!init()) return;
        } else {
            h = NTC64(static_cast<unsigned char>(s[pos - 1]), static_cast<unsigned char>(s[pos - 1 + k]), k, fh, rh);
        }
    }
}

/**
 * Does a sequence hold a k-mer the query hashes: k bases A, C, G or T, in either
 * case, in a row? forEachCanonicalHash and ntHashIterator yield a k-mer for every
 * window of that kind and pass over every other one, by the table asked here.
 */
inline bool holdsKmer(const char* s, size_t len, unsigned k) {
    if (k == 0) return false;
    size_t run = 0;
    for (size_t i = 0; i < len; i++) {
        run = seedTab[static_cast<unsigned char>(s[i])] == seedN ? 0 : run + 1;
        if (run >= k) return true;
    }
    return false;
}

/**
 * The query engine, shared by the flat and the tree query.
 *
 * Signatures are stored under their canonical ntHash value, the same value the
 * read iterator produces at every k-mer position, so a position is tested
 * against every signature in the index with one 64-bit probe and no string
 * work. On a probe hit the stored sequence is compared to the read's k-mer
 * before anything counts, so a hash collision can never produce a false hit:
 * results are identical to a string-keyed lookup, only the misses got cheap,
 * and in a typical query more than 99.99% of positions are misses.
 *
 * A hit counts toward a *target* and, optionally, a per-signature *slot*. The
 * flat query has one target per reference and one slot per signature. The tree
 * query puts every level's sketch and the within-group signatures into one index
 * (targets are (level, reference) pairs and individual group signatures), reads
 * the sample once, and applies the level-by-level narrowing to the tallies
 * afterwards. It used to run one pass over the reads per level: on a 120-genome
 * index that was six parses and six hashings of the same 3 M reads for one
 * result. The same k-mer may be a signature at several levels; every entry that
 * matches the read's k-mer counts, which is exactly what the separate passes
 * added up to.
 */
struct QueryEntry {
    uint32_t seq;           // the signature, for the verification of a hit: its number among QueryIndex::kmers
    unsigned target;        // what a hit counts toward
    unsigned slot;          // per-signature counter, or NO_SLOT
};

static const unsigned NO_SLOT = UINT32_MAX;

/**
 * A std::vector that does not write its elements when it is made or grown: they are
 * default-initialized, which for the numbers these vectors hold is nothing. The
 * arrays of the index are written once, by the team, each element by the thread that
 * parses its line or places its entry; a plain vector would first zero them on one
 * thread, 4 GB of them on the 5 493-genome index.
 */
template <class T>
struct DefaultInitAllocator {
    typedef T value_type;
    DefaultInitAllocator() = default;
    template <class U> DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
    T* allocate(size_t n) { return std::allocator<T>().allocate(n); }
    void deallocate(T* p, size_t n) noexcept { std::allocator<T>().deallocate(p, n); }
    template <class U> void construct(U* p) { ::new (static_cast<void*>(p)) U; }
    template <class U, class... Args> void construct(U* p, Args&&... args) {
        ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
    }
    template <class U> bool operator==(const DefaultInitAllocator<U>&) const noexcept { return true; }
    template <class U> bool operator!=(const DefaultInitAllocator<U>&) const noexcept { return false; }
};
template <class T> using RawVector = std::vector<T, DefaultInitAllocator<T>>;

/**
 * The index does not own its signatures: an entry names its k-mer by number in an
 * array of packed k-mers (packKmer) that the loader of the index holds
 * (SketchIndex::kmers), which must outlive the index.
 *
 * Layout: the entries sorted by hash, their hashes in an array of their own in
 * the same order, and a directory from a hash's top bits to the run of entries
 * that share them (QueryIndex::dir). A position that passes the prefilter reads
 * two neighbouring cells of the directory and the hashes between them, and an
 * entry only when its hash is the position's. The std::unordered_map of vectors
 * this replaced touched a bucket, a node and a vector's storage, and took 1.7 M
 * allocations and three seconds to build for that index; this builds in a sort.
 */
/**
 * std::sort of distinct (hash, position) keys, in a vector of pairs or of a type
 * with their members and order (HashedLine), in parallel: the keys are first
 * scattered into buckets by the hash's top bits (hashes are uniform, so the buckets
 * are even), then each bucket is sorted on its own thread. Distinct keys have one
 * sorted order, so the result is std::sort's whatever the thread count. On the
 * 5 493-genome tree index the 35 M entries took 3.2 s in one thread and 3.2 s as
 * sorted pieces merged pairwise, the top merges being serial.
 */
template <class Keys>
inline void parallelSort(Keys& v) {
    size_t threads = 1;
#ifdef _OPENMP
    threads = static_cast<size_t>(std::max(1, omp_get_max_threads()));
#endif
    if (threads <= 1 || v.size() < (1u << 18)) { std::sort(v.begin(), v.end()); return; }
    const unsigned bits = 10;                                 // 1 024 buckets
    const size_t buckets = size_t(1) << bits;
    const unsigned shift = 64 - bits;
    // Histogram per thread over a static split of the input, then prefix sums give
    // every (thread, bucket) its range in the output.
    const size_t parts = threads;
    std::vector<size_t> count(parts * buckets, 0);
    auto range = [&](size_t t) { return std::make_pair(v.size() * t / parts, v.size() * (t + 1) / parts); };
    #pragma omp parallel for schedule(static) num_threads(static_cast<int>(parts))
    for (size_t t = 0; t < parts; t++) {
        auto [b, e] = range(t);
        size_t* c = &count[t * buckets];
        for (size_t i = b; i < e; i++) c[v[i].first >> shift]++;
    }
    std::vector<size_t> start(buckets + 1, 0);
    for (size_t k = 0; k < buckets; k++) {
        size_t total = 0;
        for (size_t t = 0; t < parts; t++) { const size_t c = count[t * buckets + k]; count[t * buckets + k] = total; total += c; }
        start[k + 1] = start[k] + total;
    }
    Keys out(v.size());
    #pragma omp parallel for schedule(static) num_threads(static_cast<int>(parts))
    for (size_t t = 0; t < parts; t++) {
        auto [b, e] = range(t);
        size_t* c = &count[t * buckets];
        for (size_t i = b; i < e; i++) {
            const size_t k = v[i].first >> shift;
            out[start[k] + c[k]++] = v[i];
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for (size_t k = 0; k < buckets; k++) std::sort(out.begin() + start[k], out.begin() + start[k + 1]);
    v.swap(out);
}

struct QueryIndex {
    RawVector<QueryEntry> entries;      // sorted by hash
    // The entries' hashes, in the entries' order, and a directory over them by the
    // hash's top bits: dir[b] is the first entry whose hash has top bits b or more,
    // so the entries of a hash lie between dir[b] and dir[b + 1]. The buckets are a
    // power of two, as many as the entries or up to twice that, so a bucket holds
    // one entry on average or fewer. The open-addressing table this replaced had
    // two to four 16-byte slots for every entry, 2^27 of them on 5 493 genomes
    // (2.1 GB for 35 M entries), where a hash takes 8 bytes and a bucket 4: the
    // peak memory of a query on that index fell by 1.45 to 1.47 GiB. The table was
    // filled in the order of the sorted hashes, each at the slot of its low bits,
    // one cache miss per entry on one thread (1.2 s there); the directory is filled
    // in one sweep of the sorted hashes. Only the positions that pass the prefilter
    // come here.
    RawVector<uint64_t> hashes;
    RawVector<uint32_t> dir;            // one more cell than buckets: the last is entries.size()
    unsigned dirShift = 63;             // a hash's bucket is hash >> dirShift
    // One-hash Bloom filter over the keys, indexed by the hash's high bits (the
    // directory takes the same bits, at least four fewer). At 16+ bits per key it
    // answers ~94% of the misses from a table small enough to stay in cache (4 MB
    // for a 120-genome tree index), so the common case touches neither the
    // directory nor the hashes.
    std::vector<uint64_t> prefilter;
    unsigned prefilterShift = 64;
    unsigned numTargets = 0;
    unsigned numSlots = 0;
    // The signatures the entries name, kmerWords words each (see QueryEntry::seq).
    const uint64_t* kmers = nullptr;
    unsigned kmerLen = 0;
    unsigned kmerWords = 0;

    /** Does the k-mer at `kp` of a read equal the signature of entry `e`, in either orientation? */
    bool matches(const char* kp, const QueryEntry& e) const {
        return packedKmerMatches(kp, kmers + static_cast<size_t>(e.seq) * kmerWords, kmerLen);
    }

    /**
     * Build the directory and the prefilter. Call once, when `entries` and `hashes`
     * hold every signature, sorted by hash; entries of one hash are found in the
     * order they have there. The loader of the index sorts every line of the
     * sketches once and takes the entries from that order (SketchIndex::load).
     *
     * The hashes are sorted, so a range of buckets is a range of entries, and so
     * is a range of prefilter words: both tables are filled in pieces on the team,
     * each piece finding its first entry by bisection and writing cells that no
     * other piece writes.
     */
    void finish() {
        const size_t n = entries.size();
        unsigned dirBits = 1;
        while (dirBits < 32 && (size_t(1) << dirBits) < n) ++dirBits;
        dirShift = 64 - dirBits;
        const size_t buckets = size_t(1) << dirBits;
        dir.resize(buckets + 1);
        unsigned bits = 12;                                   // at least 4096 bits
        while ((size_t(1) << bits) < 16 * n) ++bits;
        prefilterShift = 64 - bits;
        const size_t words = (size_t(1) << bits) / 64;
        prefilter.assign(words, 0);
        const unsigned wordShift = prefilterShift + 6;        // from a hash to its prefilter word
        size_t pieces = 1;
#ifdef _OPENMP
        pieces = static_cast<size_t>(std::max(1, omp_get_max_threads())) * 4;
#endif
        // The first entry whose hash, shifted right, is `value` or more.
        auto firstAtLeast = [&](uint64_t value, unsigned shift) {
            return static_cast<size_t>(std::partition_point(hashes.begin(), hashes.end(),
                                                            [&](uint64_t h) { return (h >> shift) < value; }) - hashes.begin());
        };
        #pragma omp parallel for schedule(dynamic)
        for (size_t pc = 0; pc < pieces; pc++) {
            const size_t b0 = (buckets + 1) * pc / pieces, b1 = (buckets + 1) * (pc + 1) / pieces;
            size_t i = b0 < b1 ? firstAtLeast(b0, dirShift) : 0;
            for (size_t b = b0; b < b1; b++) {
                while (i < n && (hashes[i] >> dirShift) < b) ++i;
                dir[b] = static_cast<uint32_t>(i);
            }
            const size_t w0 = words * pc / pieces, w1 = words * (pc + 1) / pieces;
            for (size_t j = w0 < w1 ? firstAtLeast(w0, wordShift) : n; j < n && (hashes[j] >> wordShift) < w1; j++) {
                const uint64_t b = hashes[j] >> prefilterShift;
                prefilter[b >> 6] |= uint64_t(1) << (b & 63);
            }
        }
    }

    /**
     * Ask for the prefilter word of `h` ahead of find(h). On an index of thousands of
     * genomes the prefilter is larger than the cache (128 MB at 5 493 E. coli), so the
     * probe that decides nearly every position is a memory access of its own, and the
     * pass made those accesses one position after another. Asked for a few hundred
     * positions ahead they overlap.
     */
    void prefetch(uint64_t h) const {
        __builtin_prefetch(&prefilter[(h >> prefilterShift) >> 6], 0, 0);
    }

    /**
     * The entries whose signature hashes to `h`: a pointer to the first and their
     * number, or nullptr. The hashes of h's bucket are compared one after another;
     * equal hashes are neighbours, so the run of h lies inside the bucket.
     */
    const QueryEntry* find(uint64_t h, uint32_t& count) const {
        uint64_t b = h >> prefilterShift;
        if (!(prefilter[b >> 6] & (uint64_t(1) << (b & 63)))) return nullptr;
        const size_t bk = h >> dirShift;
        for (uint32_t i = dir[bk], e = dir[bk + 1]; i < e; i++) {
            if (hashes[i] != h) continue;
            uint32_t j = i + 1;
            while (j < e && hashes[j] == h) ++j;
            count = j - i;
            return &entries[i];
        }
        return nullptr;
    }
};

/** What one pass over the reads produced. */
struct QueryTally {
    std::vector<unsigned> count;                            // per target: signature hits
    std::vector<unsigned> slotCount;                        // per slot: hits on that signature
    std::vector<std::unordered_set<std::string>> reads;     // per target: distinct read ids
    size_t sampleReads = 0;                                 // reads of the sample, over its files
    bool sampleHasKmer = false;                             // one of them holds a k-mer (holdsKmer)

    explicit QueryTally(const QueryIndex& index)
        : count(index.numTargets, 0), slotCount(index.numSlots, 0), reads(index.numTargets) {}
};

/**
 * One pass over the sample: every k-mer of every read against the index.
 *
 * Reads are parsed by a thread of their own per file into batches that the
 * OpenMP team consumes, so parsing and hashing overlap; before, the team sat
 * idle while the main thread parsed the next batch and then parsed nothing
 * while the team hashed, which capped a 3 M-read query at six times the
 * single-thread speed no matter how many threads it had.
 *
 * The team is one parallel region for the whole sample. Each thread takes a
 * batch from the queue, hashes it, and merges its hits under a lock. Earlier
 * each batch was its own parallel region: the main thread took the batch and
 * merged alone, and the other threads, with nothing to do, spun at the barrier
 * until the next batch arrived. With gzip input the readers deliver a batch
 * every few milliseconds and the hashing takes a fraction of that, so the spin
 * was most of the process: 436 s of CPU for a 25 s query at 32 threads (27 s
 * with OMP_WAIT_POLICY=passive). A thread that finds the queue empty now sleeps
 * on the condition variable like the readers do. The merge order follows
 * scheduling, as the per-thread merge order did before; the results it feeds
 * are counts and, per target, the *set* of read names, which do not depend on
 * it.
 *
 * The hot loop records a hit as (target, slot, read); the merge counts and
 * remembers the read's name once. The per-target sets of distinct read names
 * are built at the end, in parallel over targets, from those names: inserting
 * into the sets from the merge cost as much as the hashing did, and held the
 * dominant reference's names once per tree level.
 *
 * The read filter for --solid is allocated only when --solid is given; it is
 * sized for the sample's distinct k-mers (138 M on a 3 M-read E. coli sample,
 * 1.1 GB at 64 bits each) and used to be allocated, and zeroed, on every query.
 *
 * The --solid adjustment (a reference with any hit gets one more, for the first
 * occurrence the filter swallowed) is the caller's, because it applies per
 * reference and a tree target may be one signature of a reference.
 */
void queryReads(const QuerySketchConfig& cfg, const std::vector<std::string>& sampleFiles,
                const QueryIndex& index, QueryTally& tally) {
    static const size_t BATCH_SIZE = 4096;
    static const size_t QUEUE_DEPTH = 4;
    struct Hit { unsigned target, slot, read; };
    struct Batch {
        std::vector<std::string> seq, name;
        bool last = false;
    };

    std::unique_ptr<BloomFilter> solidFilter;
    if (cfg.solid) {
        solidFilter.reset(new BloomFilter(cfg.dbfSize * cfg.bits, cfg.nhash, cfg.kmerLen));
    }

    int maxThreads = 1;
#ifdef _OPENMP
    maxThreads = omp_get_max_threads();
#endif
    std::vector<std::vector<Hit>> hits(maxThreads);

    // Names of the reads that hit anything, each once, and per target the ids of
    // its hit reads (with runs of the same read collapsed).
    std::vector<std::string> hitNames;
    std::vector<std::vector<uint32_t>> readIds(index.numTargets);
    std::vector<unsigned> hitTargets;       // the targets with at least one read, in the order they got it

    // Producers: one parser thread per input file (paired reads are two
    // independent streams), filling a bounded queue of batches. Consumers: the
    // OpenMP team. A batch marked `last` is the final one of its file; the
    // consumers stop once every file has delivered its last batch and the queue
    // is empty.
    std::mutex mu;
    std::condition_variable cvFull, cvEmpty;
    std::deque<std::unique_ptr<Batch>> ready, spare;
    size_t filesDone = 0;           // files whose last batch has been taken (under mu)
    std::vector<std::string> readErrors;   // files that ended on an error, not at their end (under mu)
    // One batch in hand per consumer, plus QUEUE_DEPTH per reader to fill ahead.
    const size_t queueDepth = static_cast<size_t>(maxThreads) + QUEUE_DEPTH * sampleFiles.size();
    for (size_t i = 0; i < queueDepth; i++) spare.emplace_back(new Batch);

    std::vector<std::thread> readers;
    for (const std::string& path : sampleFiles) {
        readers.emplace_back([&, path] {
            gzFile fp = gzopen(path.c_str(), "r");
            if (fp) gzbuffer(fp, 1 << 20);
            kseq_t* ks = kseq_init(fp);
            bool fastq = false;         // a record with a quality line has been read: the file is FASTQ
            bool withQuality = true;    // the last record read had one
            bool eof = false;
            while (!eof) {
                std::unique_ptr<Batch> b;
                {
                    std::unique_lock<std::mutex> lk(mu);
                    cvEmpty.wait(lk, [&] { return !spare.empty(); });
                    b = std::move(spare.front());
                    spare.pop_front();
                }
                b->seq.clear();
                b->name.clear();
                for (size_t i = 0; i < BATCH_SIZE; ++i) {
                    const int rc = static_cast<int>(kseq_read(ks));
                    if (rc < 0) {
                        // -1 is the end of the file, -2 a record without (all of) its
                        // quality line, -3 a read error. zlib ends a gzip stream that
                        // was cut short like a complete one and says so only when
                        // asked. The reads up to there used to be counted as the sample.
                        int zcode = Z_OK;
                        const char* zmsg = fp ? gzErrorAtEnd(fp, &zcode) : "cannot open";
                        const bool zfailed = !fp || (zcode != Z_OK && zcode != Z_STREAM_END);
                        // A FASTQ file that ends inside a record. kseq gives -2 only once
                        // it has read the '+' line. A record cut before that, in its name
                        // or its sequence, comes back as one without a quality line, which
                        // is what a FASTA record is, and a file that ends on the '@' of a
                        // record as the end of the file, with that character taken
                        // (last_char, which is 0 after a record with its quality line).
                        // A plain file of 10 000 reads cut at any of six such places was
                        // read as a complete sample: a table and exit status 0. The file
                        // is FASTQ once a record with a quality line has been read: a
                        // FASTA file, cut or not, is read as before.
                        const bool cut = rc == -1 && fastq && (!withQuality || ks->last_char != 0);
                        if (rc != -1 || zfailed || cut) {
                            // zlib's message names the file itself.
                            std::string what = zfailed && zmsg && *zmsg ? std::string(zmsg) :
                                               (rc == -2 || cut) ? std::string("incomplete or malformed FASTQ record") : std::string("read error");
                            if (what.find(path) != 0) what = path + ": " + what;
                            std::lock_guard<std::mutex> lk(mu);
                            readErrors.push_back(what);
                        }
                        eof = true;
                        break;
                    }
                    fastq = fastq || ks->is_fastq;
                    withQuality = ks->is_fastq != 0;
                    b->seq.emplace_back(ks->seq.s, ks->seq.l);
                    b->name.emplace_back(ks->name.s, ks->name.l);
                }
                b->last = eof;
                {
                    std::lock_guard<std::mutex> lk(mu);
                    ready.push_back(std::move(b));
                }
                cvFull.notify_one();
            }
            kseq_destroy(ks);
            gzclose(fp);
        });
    }

    std::mutex mergeMu;
    #pragma omp parallel
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        std::vector<Hit>& mine = hits[tid];
        std::vector<uint32_t> nameId;   // per read of the current batch: its hitNames index
        for (;;) {
            std::unique_ptr<Batch> b;
            {
                std::unique_lock<std::mutex> lk(mu);
                cvFull.wait(lk, [&] { return !ready.empty() || filesDone == sampleFiles.size(); });
                if (ready.empty()) break;
                b = std::move(ready.front());
                ready.pop_front();
                if (b->last && ++filesDone == sampleFiles.size()) cvFull.notify_all();
                // What the sample held, for the warning after the pass: its reads, and
                // whether one of them holds a k-mer. The reads are asked until one does,
                // which is the first read of a sample that has any.
                tally.sampleReads += b->seq.size();
                for (size_t r = 0; r < b->seq.size() && !tally.sampleHasKmer; ++r)
                    tally.sampleHasKmer = holdsKmer(b->seq[r].data(), b->seq[r].size(), cfg.kmerLen);
            }
            const std::vector<std::string>& seqBatch = b->seq;
            mine.clear();

            // Without --solid a position needs one hash and one probe, and the probes of
            // a read do not depend on each other: the hashes are taken a block at a time,
            // each one's prefilter word asked for as it is computed, and the block is
            // probed once they are on their way. The hits come out in the order the
            // position-by-position loop below gives.
            static const size_t BLOCK = 256;
            uint64_t blockHash[BLOCK];
            uint32_t blockPos[BLOCK];
            for (size_t r = 0; r < seqBatch.size() && !solidFilter; ++r) {
                const std::string& seq = seqBatch[r];
                if (seq.length() < cfg.kmerLen) continue;
                size_t nb = 0;
                auto probe = [&]() {
                    for (size_t j = 0; j < nb; j++) {
                        uint32_t n = 0;
                        if (const QueryEntry* e = index.find(blockHash[j], n)) {
                            const char* kp = seq.data() + blockPos[j];
                            for (uint32_t i = 0; i < n; i++) {
                                if (index.matches(kp, e[i])) {
                                    mine.push_back({e[i].target, e[i].slot, static_cast<unsigned>(r)});
                                }
                            }
                        }
                    }
                    nb = 0;
                };
                forEachCanonicalHash(seq.data(), seq.size(), cfg.kmerLen, [&](size_t pos, uint64_t h) {
                    blockHash[nb] = h;
                    blockPos[nb] = static_cast<uint32_t>(pos);
                    ++nb;
                    index.prefetch(h);
                    if (nb == BLOCK) probe();
                });
                probe();
            }

            // With --solid the read filter is updated position by position and takes
            // all of the iterator's hash values.
            for (size_t r = 0; r < seqBatch.size() && solidFilter; ++r) {
                const std::string& seq = seqBatch[r];
                if (seq.length() < cfg.kmerLen) continue;

                ntHashIterator itr(seq, cfg.nhash, cfg.kmerLen);
                while (itr != itr.end()) {
                    if (solidFilter && solidFilter->insert_make_change(*itr)) {
                        ++itr;
                        continue;
                    }
                    // One 64-bit probe decides the (overwhelmingly common) miss.
                    uint32_t n = 0;
                    if (const QueryEntry* e = index.find((*itr)[0], n)) {
                        const char* kp = seq.c_str() + itr.get_pos();
                        for (uint32_t i = 0; i < n; i++) {
                            if (index.matches(kp, e[i])) {
                                mine.push_back({e[i].target, e[i].slot, static_cast<unsigned>(r)});
                            }
                        }
                    }
                    ++itr;
                }
            }

            // Merge this batch: counts, and the read behind each hit, named once.
            // A target that is counted here gets a read here: writeSignatureLog
            // passes over the references without reads on the strength of that.
            if (!mine.empty()) {
                nameId.assign(seqBatch.size(), UINT32_MAX);
                std::lock_guard<std::mutex> lk(mergeMu);
                unsigned prevTarget = UINT32_MAX, prevRead = UINT32_MAX;
                for (const Hit& h : mine) {
                    ++tally.count[h.target];
                    if (h.slot != NO_SLOT) ++tally.slotCount[h.slot];
                    if (h.target != prevTarget || h.read != prevRead) {
                        if (nameId[h.read] == UINT32_MAX) {
                            nameId[h.read] = static_cast<uint32_t>(hitNames.size());
                            hitNames.push_back(std::move(b->name[h.read]));
                        }
                        if (readIds[h.target].empty()) hitTargets.push_back(h.target);
                        readIds[h.target].push_back(nameId[h.read]);
                        prevTarget = h.target;
                        prevRead = h.read;
                    }
                }
            }

            {
                std::lock_guard<std::mutex> lk(mu);
                spare.push_back(std::move(b));
            }
            cvEmpty.notify_one();
        }
    }
    for (std::thread& t : readers) t.join();
    if (!readErrors.empty()) {
        for (const std::string& e : readErrors)
            std::cerr << "Error: " << e << " (unreadable, truncated or corrupt file?)\n";
        exit(EXIT_FAILURE);
    }
    // A sample without a k-mer is not a sample without the references, and the table
    // is the same: its header and no row, with exit status 0. That is what an empty
    // file gave, a text file given for the reads, reads of N and reads shorter than k
    // (80 bases on an index of k = 81), without a line to tell them from a negative
    // sample. The table and the exit status stay; this line is added.
    if (!tally.sampleHasKmer)
        std::cerr << "Warning: the sample has no k-mer of length " << cfg.kmerLen << ": " << tally.sampleReads
                  << " read(s) read, none of them holds one (reads shorter than k, an empty input, or a file "
                     "that is not FASTA or FASTQ?); the table has no rows\n";

    // Distinct read names per target. Two reads with the same name (mates named
    // alike, say) are one read here, as they were when names went straight into
    // the set.
    // Over the targets that have reads only: a tree index has a target per within-group
    // and carried signature (7.8 M on 5 493 genomes), nearly all of them untouched, and
    // handing those out one by one kept every thread of the team busy for nothing.
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t x = 0; x < hitTargets.size(); x++) {
        const size_t t = hitTargets[x];
        std::vector<uint32_t>& ids = readIds[t];
        if (ids.empty()) continue;
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        tally.reads[t].reserve(ids.size());
        for (uint32_t id : ids) tally.reads[t].insert(hitNames[id]);
        ids = std::vector<uint32_t>();
    }
}

/**
 * A detection made at an internal (coarse) tree level: a cluster representative
 * whose signatures cleared the reporting thresholds. Used to report a family-level
 * call when the evidence identifies a group of near-identical references but no
 * single leaf in that group can be resolved.
 */
struct FamilyCall {
    std::string name;                                   // internal node name, e.g. cluster_L1_AWS_Ec377
    unsigned level;                                     // tree level the detection was made at
    unsigned count;                                     // signature hits at that level
    size_t reads;                                       // distinct reads carrying those hits
    size_t sigsHit;                                     // distinct signatures observed at least once
    size_t sigsTotal;                                   // signatures the representative carries at that level
    std::unordered_set<std::string> coveredLeaves;      // leaves descended from this node
    // Per member, how many of this node's signatures at this level its genome
    // carries (ancestor_signatures.tsv, written by the build since 3a5b600).
    // Empty for an index without the table.
    std::unordered_map<std::string, size_t> memberCarried;
};

/**
 * Count how many of a reference's signatures were observed at least once.
 *
 * @param sigCount  Signature -> hit count map for one reference (all signatures
 *                  present, unobserved ones at zero).
 * @return Number of entries with a non-zero count.
 */
inline size_t countSigsHit(const SketchHash& sigCount) {
    size_t n = 0;
    for (const auto& [sig, c] : sigCount) {
        if (c) ++n;
    }
    return n;
}

/**
 * Signature hits per signature: the quantity abundance is computed from.
 *
 * A reference's total hit count grows with the number of signatures it carries
 * as well as with its coverage. When every reference has the same number of
 * signatures the two are interchangeable and a share of raw counts is a share of
 * coverage. They stop being interchangeable as soon as the counts differ: a
 * close relative whose whole candidate pool is smaller than -c gets fewer
 * signatures than a distant reference, and a tree index built with a large -c
 * makes that the normal case. On the 8-phage benchmark with -c500 (119-500
 * signatures per reference) a 10% contaminant was reported anywhere between
 * 2.6% and 32% from raw counts, and between 9.3% and 11.3% from hits per
 * signature.
 * Dividing by the signature count removes the dependence; with equal counts it
 * cancels out and the result is unchanged.
 */
inline double hitsPerSignature(size_t count, size_t sigsTotal) {
    return sigsTotal ? static_cast<double>(count) / static_cast<double>(sigsTotal) : 0.0;
}

/**
 * Breadth of the evidence behind a call: the number of distinct signatures hit,
 * relative to what the hit count would spread over if the whole genome were
 * present.
 *
 * Reads of a present genome land all over it, so with lambda = count / sigs_total
 * hits per signature about sigs_total * (1 - exp(-lambda)) distinct signatures
 * are hit. Reads of one locus of it, a mobile element the sample carries in some
 * other organism, pile their hits onto the few signatures in that locus. The
 * ratio observed / expected is near 1 in the first case and far below it in the
 * second, and the count alone cannot tell them apart: 717 reads of a human gut
 * metagenome with no Escherichia in it covered a 785-bp insertion of one E. coli
 * genome at 137x, hit its 80 signatures there 2 732 times, and would have been
 * reported as that strain at abundance 1. Over the 1 978 true strain rows of the
 * four validation sweeps the ratio was never below 0.73 (1 % quantile 0.88 or
 * better); that call scored 0.035, the family-level erm(B) call that began the
 * repeat investigation would have scored 0.02. A read-limited call is safe: at
 * lambda << 1 the expectation is the count itself, and distinct reads hit
 * distinct signatures, so the ratio is about 1 however few reads there are.
 *
 * @return observed / expected distinct signatures hit, or 1 when nothing was hit
 *         (the caller's count threshold decides that case).
 */
inline double breadthRatio(size_t count, size_t sigsHit, size_t sigsTotal) {
    if (count == 0 || sigsHit == 0 || sigsTotal == 0) return 1.0;
    const double lambda = static_cast<double>(count) / static_cast<double>(sigsTotal);
    const double expected = static_cast<double>(sigsTotal) * (1.0 - std::exp(-lambda));
    return expected > 0.0 ? static_cast<double>(sigsHit) / expected : 1.0;
}

struct FamilyBreadth { double ratio; size_t carried; };

/**
 * What a carrier's own lineage says about it, apart from the ancestors it shares
 * with the node whose carried signatures are being settled (runTreeQuery):
 * ATTESTED when a representative covering it, and not the node, clears the
 * reporting threshold on two or more reads (or the carrier itself was seen); TRACE
 * when one has any hit at the pruning floor; SILENT when it has such
 * representatives and none was hit; NONE when every representative covering it
 * also covers the node, so nothing in the index can speak for it alone.
 */
enum class CarrierLineage : char { NONE, SILENT, TRACE, ATTESTED };
enum class CarrierStatus : char { ABSENT, PRESENT, POSSIBLE };

/**
 * The own-loci exclusion of the carried-signature settlement: could this carrier
 * be the source of the hits on the node signatures it carries? At the coverage
 * those hits imply for it (hits per carried signature it carries) its own
 * signature loci would have collected `expected` reads; it is excluded when that
 * is `excludeReads` or more and none was seen. The number of loci, not of
 * signatures: a strain a few substitutions from its relatives has all its
 * signatures at those sites.
 */
inline bool carrierExcludedOnLoci(unsigned hits, unsigned carried, unsigned ownLoci, double excludeReads) {
    if (carried == 0) return false;
    const double perSig = static_cast<double>(hits) / static_cast<double>(carried);
    return perSig * static_cast<double>(ownLoci) >= excludeReads;
}

/**
 * Status of one carrier of a node's carried signatures, from what the tallies
 * hold before any admission.
 *
 * The lineage is asked first: a carrier that was seen, or whose own lineage is
 * attested, is present, and only an unattested one is put to the loci test
 * (`excludedOnLoci` is false for an attested carrier).
 *
 * @param nodeHit         any of the node's carried signatures was hit
 * @param hasSignatures   the carrier has signatures of its own, leaf or within-group
 * @param excludedOnLoci  carrierExcludedOnLoci, for a carrier that has signatures,
 *                        is not attested, and whose node was hit; false otherwise
 * @param lineage         ATTESTED for a carrier that was seen
 */
inline CarrierStatus carrierStatus(bool nodeHit, bool hasSignatures, bool excludedOnLoci, CarrierLineage lineage) {
    if (lineage == CarrierLineage::ATTESTED) return CarrierStatus::PRESENT;
    if (excludedOnLoci) return CarrierStatus::ABSENT;
    if (!nodeHit) return CarrierStatus::ABSENT;        // nothing to explain; the node's signatures are idle
    // No signature of any kind: it cannot be seen or excluded. Absent when a lineage
    // of its own was silent; possibly present on a trace, or with no lineage apart
    // from the node's.
    if (!hasSignatures) return lineage == CarrierLineage::SILENT ? CarrierStatus::ABSENT : CarrierStatus::POSSIBLE;
    return CarrierStatus::POSSIBLE;
}

/**
 * The breadth of a family call, judged against the signatures a member carries.
 *
 * A present member can hit only the node signatures its genome contains, which the
 * build counts per (member, node, level) in ancestor_signatures.tsv (FamilyCall::
 * memberCarried). The signature set the call was scored on is the one in use for
 * this sample (carried signatures set aside for a possible carrier have left it), and
 * which of them a member carries is not known, so the member's count is capped at
 * the set's size. The call's ratio is breadthRatio against that cap, for the member
 * it fits best, which is the member carrying the fewest signatures: the expectation
 * grows with the signatures the reads could have hit, so fewer signatures make the
 * same hits look broader. A node none of whose members carries any of its signatures
 * (or whose members are missing from the table) is judged against its own total.
 *
 * @return the ratio and the signature count it was computed against.
 */
inline FamilyBreadth familyBreadthRatio(const FamilyCall& f) {
    size_t fewest = 0;
    for (const auto& [leaf, carried] : f.memberCarried) {
        if (carried == 0) continue;
        const size_t c = std::min(carried, f.sigsTotal);
        if (fewest == 0 || c < fewest) fewest = c;
    }
    if (fewest == 0) fewest = f.sigsTotal;
    return {breadthRatio(f.count, f.sigsHit, fewest), fewest};
}

/**
 * Write the per-signature hit log (`log_<out>`): one row per signature that was
 * seen at least once, with the number of distinct reads supporting its reference.
 * Shared by the flat and tree writers so both produce the same evidence trail.
 */
inline void writeSignatureLog(const QuerySketchConfig& cfg,
                              const std::vector<std::string>& sketchRef,
                              const std::vector<SketchHash>& refSigCount,
                              const std::vector<std::unordered_set<std::string>>& refRead) {
    std::ofstream logSig(prefixBasename(cfg.out, "log_"));
    logSig << "ref\ttotal_reads\tsignature\tcount\n";
    for (unsigned i = 0; i < refSigCount.size(); i++) {
        // A signature with a count has a read behind it (queryReads leaves the read
        // of every hit it counts with the hit's target), so a reference without
        // reads has no line, and its map is not walked: 7.6 M signatures over the
        // 5 493 leaves of that index, of which 0 to 9 have reads in a mixture of its
        // validation sweep.
        if (i < refRead.size() && refRead[i].empty()) continue;
        for (const auto& [sig, count] : refSigCount[i]) {
            if (count) {
                logSig << sketchRef[i] << "\t" << refRead[i].size()
                       << "\t" << sig << "\t" << count << "\n";
            }
        }
    }
}

/**
 * Write the read-level log (`logread_<out>`): for every reference with at least
 * one matching read, the ids of those reads. This is the only place the tool
 * exposes which reads carried a call, so a reference supported by a single read
 * is listed too -- at low abundance that one read is the whole case for or
 * against the call, and hiding it would leave the log unable to explain the
 * `reads` column of the result table.
 */
inline void writeReadLog(const QuerySketchConfig& cfg,
                         const std::vector<std::string>& sketchRef,
                         const std::vector<std::unordered_set<std::string>>& refRead) {
    std::ofstream logRead(prefixBasename(cfg.out, "logread_"));
    logRead << "ref\tnum_reads\treads\n";
    for (unsigned i = 0; i < refRead.size(); i++) {
        if (refRead[i].empty()) continue;
        logRead << sketchRef[i] << "\t" << refRead[i].size() << "\t";
        for (const auto& rd : refRead[i]) {
            logRead << rd << "\t";
        }
        logRead << "\n";
    }
}

/**
 * Write the query result for a tree index.
 *
 * Leaf references are reported exactly as in the flat case. In addition, a
 * family-level row is emitted for any coarse-level detection that cleared the
 * reporting thresholds but whose descendant leaves were all left unreported.
 *
 * The motivation is sensitivity. A cluster representative is chosen among distant
 * references, so its signatures are drawn from a far larger pool of candidates than
 * any of its near-identical members can offer, and it stays detectable at
 * abundances where no individual member is separable. Reporting only leaves throws
 * that evidence away and returns nothing; reporting the family instead degrades
 * gracefully, naming the group when the member cannot be pinned down. Family rows
 * carry the internal node name from the index's tree_index.tsv, which lists the
 * members they stand for.
 *
 * @param sketchCount  Per-leaf signature hit counts.
 * @param sketchRef  Leaf reference names.
 * @param sigsHit  Per leaf, the signatures it is scored with that were hit.
 * @param sigsTotal  Per leaf, the signatures it is scored with.
 * @param refRead  Per-leaf sets of matching read ids.
 * @param families  Coarse-level detections, ordered coarsest first.
 * @param fPath  Unused; retained to mirror generateQueryResult's signature.
 *
 * The signature and read logs are the caller's to write (writeSignatureLog in
 * SketchIndexUtil.hpp, writeReadLog).
 */
void generateTreeQueryResult(const QuerySketchConfig& cfg, std::vector<unsigned>& sketchCount,
                             const std::vector<std::string>& sketchRef,
                             const std::vector<size_t>& sigsHit,
                             const std::vector<size_t>& sigsTotal,
                             const std::vector<std::unordered_set<std::string>>& refRead,
                             const std::vector<FamilyCall>& families,
                             const std::string& fPath) {
    (void) fPath;

    // Which leaves clear the reporting thresholds: hits, reads, and the breadth
    // of the hits over the signatures (breadthRatio). A row that clears the first
    // two and fails the third is a single locus of the genome, not the genome;
    // it is withheld and named on stderr.
    std::vector<size_t> leafSigsHit(sketchCount.size(), 0);
    std::vector<char> leafReported(sketchCount.size(), 0);
    struct Withheld { std::string name; unsigned count; size_t reads, sigsHit, sigsTotal; double ratio; };
    std::vector<Withheld> withheld;
    for (unsigned i = 0; i < sketchCount.size(); i++) {
        if (refRead[i].size() <= static_cast<size_t>(cfg.readCutoff) ||
            sketchCount[i] < static_cast<unsigned>(cfg.sketchHit)) continue;
        leafSigsHit[i] = sigsHit[i];
        const double ratio = breadthRatio(sketchCount[i], leafSigsHit[i], sigsTotal[i]);
        if (ratio < cfg.treeBreadth) {
            withheld.push_back({sketchRef[i], sketchCount[i], refRead[i].size(), leafSigsHit[i], sigsTotal[i], ratio});
            continue;
        }
        leafReported[i] = 1;
    }
    std::unordered_set<std::string> reportedLeaves;
    for (unsigned i = 0; i < sketchCount.size(); i++) {
        if (leafReported[i]) reportedLeaves.insert(sketchRef[i]);
    }

    // A family is only worth reporting when it is itself confident and none of the
    // leaves it covers was resolved; otherwise the leaf rows already say more.
    //
    // The breadth floor applies to a family row against the signatures a member
    // carries, not the node's total (familyBreadthRatio): a node's signatures are
    // its representative's, a member carries part of them, and a present member
    // hits only that part. While the representative was the largest member a
    // member carried a median 61 % of its node's signatures on 5 493 E. coli, and
    // less than 10 % in one (member, node) pair of six, so no floor could be
    // stated: 11 of the 5 493-genome sweep's 152 true family rows fell below 0.5,
    // down to 0.059, against the node's total and against the signatures the
    // best-placed member carries alike (one node, Esc13 present with no signature
    // of its own and 400 of the node's 2 000 signatures in use, 24 of them hit).
    // With the representative the other members carry
    // (chooseNodeRepresentative, build_params.tsv node_representative central)
    // every true family row of the four sweeps and the five acceptance samples is
    // at 0.638 or above by this measure (115 rows on 5 493 genomes; pure MG1655's
    // 345-member level-1 row at 1.107, where the ratio against the node's 3 029
    // signatures is 0.378 because MG1655 carries 985 of them), and every row that
    // chromosome reads of ten genomes outside the species make, 148 rows over
    // three indexes, is at 0.264 or below: shared mobile or conserved sequence
    // hitting 2 to 40 of a node's 2 000 to 4 000 signatures, 11 to 2 625 reads,
    // the pattern the floor withholds for strain rows. An index built with the
    // largest member as representative keeps its family rows unjudged
    // (familyBreadth is false), since there the floor would cut true rows. The
    // repeat exclusion in the group scan guards against mobile sequence inside
    // the species either way.
    //
    // One exception to "a resolved member suppresses the family". A member can
    // hit only the node signatures its genome carries, and the build records
    // that number per (member, node, level) in ancestor_signatures.tsv. When the
    // node's distinct signatures hit exceed what its resolved members carry, put
    // together, by more than familyExcess of the node's signatures (and by at
    // least familyExcessMin), something in the sample beyond the resolved members
    // hit the node, and the family row says so. The case: a 928-genome E. coli
    // mock community with 7A (a K-12 derivative with no signatures of its own at
    // margin 2) at 10x beside MC4100, resolved as a strain on 69 signatures of
    // its own; MC4100 carries 216 of the 1 498 signatures of their 87-leaf node
    // and 7A's reads hit most of the rest, yet the row was suppressed and 7A was
    // reported nowhere. The margins keep the rule away from two sources of
    // excess that are not a hidden member: a few node signatures hit through
    // sequencing errors (a read of a 90 % main with two coincident errors
    // reproduces runs of 10 to 38 consecutive signature k-mers now and then), and
    // an unresolved sibling at the detection floor (at 0.1x it hits about 7 % of
    // the signatures it carries), which stays reported as it is today, not at
    // all. At 0.5x and above a hidden member hits 30 % or more. A member with no
    // row in the table (an index built before 3a5b600, or a name mismatch) keeps
    // the old rule: resolved means suppressed.
    std::vector<const FamilyCall*> reportedFamilies;
    struct BesideResolved { std::string name; size_t sigsHit, sigsTotal, explained; };
    std::vector<BesideResolved> besideResolved;
    struct WithheldFamily { std::string name; unsigned count; size_t reads, sigsHit, sigsTotal, carried; double ratio; };
    std::vector<WithheldFamily> withheldFamilies;
    // The breadth floor, on the calls the rules above would report: withheld means
    // the floor alone kept the row out.
    auto admit = [&](const FamilyCall& f) {
        if (cfg.familyBreadth && cfg.treeBreadth > 0.0) {
            const FamilyBreadth fb = familyBreadthRatio(f);
            if (fb.ratio < cfg.treeBreadth) {
                withheldFamilies.push_back({f.name, f.count, f.reads, f.sigsHit, f.sigsTotal, fb.carried, fb.ratio});
                return false;
            }
        }
        reportedFamilies.push_back(&f);
        return true;
    };
    for (const FamilyCall& f : families) {
        if (f.count < static_cast<unsigned>(cfg.sketchHit) ||
            f.reads <= static_cast<size_t>(cfg.readCutoff)) {
            continue;
        }
        bool anyLeafResolved = false, carriedKnown = true;
        size_t explained = 0;
        for (const std::string& leaf : f.coveredLeaves) {
            if (!reportedLeaves.count(leaf)) continue;
            anyLeafResolved = true;
            auto it = f.memberCarried.find(leaf);
            if (it == f.memberCarried.end()) { carriedKnown = false; break; }
            explained += it->second;
        }
        if (!anyLeafResolved) { admit(f); continue; }
        if (!carriedKnown) continue;
        const size_t margin = std::max<size_t>(cfg.familyExcessMin,
            static_cast<size_t>(std::ceil(cfg.familyExcess * static_cast<double>(f.sigsTotal))));
        if (f.sigsHit > explained + margin && admit(f))
            besideResolved.push_back({f.name, f.sigsHit, f.sigsTotal, explained});
    }

    // One row per group. A node spanning several levels is scored at each of
    // them with a different signature draw and yields one call per level; keep
    // the finest. And when a group and one of its sub-groups are both called,
    // the sub-group already says more, so the enclosing group is dropped.
    struct Nested { std::string name, sub; unsigned count; size_t reads, sigsHit, sigsTotal, explained, extraMembers; };
    std::vector<Nested> nested;
    {
        std::unordered_map<std::string, const FamilyCall*> finest;
        for (const FamilyCall* f : reportedFamilies) {
            auto it = finest.find(f->name);
            if (it == finest.end() || f->level > it->second->level) finest[f->name] = f;
        }
        std::vector<const FamilyCall*> kept;
        for (const auto& [name, f] : finest) {
            const FamilyCall* sub = nullptr;
            for (const auto& [otherName, g] : finest) {
                if (g == f || g->coveredLeaves.size() >= f->coveredLeaves.size()) continue;
                bool subset = true;
                for (const std::string& leaf : g->coveredLeaves)
                    if (!f->coveredLeaves.count(leaf)) { subset = false; break; }
                if (subset && (!sub || g->coveredLeaves.size() > sub->coveredLeaves.size())) sub = g;
            }
            if (!sub) { kept.push_back(f); continue; }
            // The enclosing row is dropped without a look at its evidence. What
            // that evidence is: the most of the enclosing node's signatures a member
            // of the reported sub-group carries (the sub-group present could hit at
            // most that many), against the distinct ones hit. Reported on stderr,
            // for the rule that would keep an enclosing row whose hits the
            // sub-group's members cannot account for (a 928-genome mock community:
            // MC4100, a direct child of an 87-member node and not in its 37-member
            // K-12 sub-node, had only the enclosing row to be covered by, and that
            // row was dropped at 0.1x, 0.5x and 1x in favour of the K-12 one).
            size_t explained = 0;
            bool known = !f->memberCarried.empty();
            for (const std::string& leaf : sub->coveredLeaves) {
                auto it = f->memberCarried.find(leaf);
                if (it == f->memberCarried.end()) { known = false; break; }
                explained = std::max(explained, it->second);
            }
            nested.push_back({f->name, sub->name, f->count, f->reads, f->sigsHit, f->sigsTotal, known ? explained : SIZE_MAX,
                              f->coveredLeaves.size() - sub->coveredLeaves.size()});
        }
        std::sort(kept.begin(), kept.end(),
                  [](const FamilyCall* a, const FamilyCall* b) { return a->count > b->count; });
        reportedFamilies.swap(kept);
    }

    // Merge leaf and family rows, then order by descending count.
    struct Row {
        std::string name;
        unsigned count;
        size_t reads;
        size_t sigsHit;
        size_t sigsTotal;
        bool isFamily;
        std::string members;   // family rows: the leaves the node covers
    };
    std::vector<Row> rows;
    for (unsigned i = 0; i < sketchCount.size(); i++) {
        if (leafReported[i]) {
            rows.push_back({sketchRef[i], sketchCount[i], refRead[i].size(),
                            leafSigsHit[i], sigsTotal[i], false, "-"});
        }
    }
    // A family row is named after the node, which is named after its cluster
    // representative, so a sample holding only some other member of the group is
    // reported under a name it does not contain. The members are known here;
    // listing them saves a lookup in tree_index.tsv at exactly the moment the
    // reader is trying to work out what was found. The list is complete: it was
    // first capped at eight names with an overflow count, and on a 928-genome
    // E. coli set 34 of 55 family rows were truncated (families of 11 to 94),
    // which defeated the one thing the column is for, deciding from the output
    // alone whether a given strain is covered by the call. It is the last column,
    // so a long list disturbs nothing before it; the largest node on 5 493
    // E. coli has 557 leaves, about 15 kB.
    for (const FamilyCall* f : reportedFamilies) {
        std::vector<std::string> mem(f->coveredLeaves.begin(), f->coveredLeaves.end());
        std::sort(mem.begin(), mem.end());
        std::string list;
        for (size_t j = 0; j < mem.size(); j++) {
            if (j) list += "|";
            list += mem[j];
        }
        rows.push_back({f->name, f->count, f->reads, f->sigsHit, f->sigsTotal, true, list});
    }
    std::sort(rows.begin(), rows.end(),
              [](const Row& a, const Row& b) { return a.count > b.count; });

    // Abundance is each row's hits per signature, relative to everything reported,
    // families included, so the column still sums to 1 over the rows in the file.
    // See hitsPerSignature for why the count is normalised.
    double densitySum = 0.0;
    for (const Row& r : rows) densitySum += hitsPerSignature(r.count, r.sigsTotal);

    // Same schema as the flat writer; `resolution` distinguishes individually
    // resolved references (`strain`) from group calls (`family`), so a family
    // row can never be mistaken for a strain call downstream.
    std::ofstream outFile(cfg.out);
    outFile << "ref\tabundance\tcount\treads\tsigs_hit\tsigs_total\tresolution\tmembers\n";
    if (densitySum > 0.0) {
        for (const Row& r : rows) {
            double abundance = hitsPerSignature(r.count, r.sigsTotal) / densitySum;
            if (abundance > cfg.abundanceCutoff) {
                outFile << r.name << "\t" << abundance << "\t" << r.count
                        << "\t" << r.reads << "\t" << r.sigsHit
                        << "\t" << r.sigsTotal
                        << "\t" << (r.isFamily ? "family" : "strain")
                        << "\t" << r.members << "\n";
            }
        }
    }
    outFile.close();
    if (!outFile) {
        std::cerr << "Error: could not write the result table " << cfg.out << "\n";
        exit(EXIT_FAILURE);
    }

    if (reportedFamilies.size() > besideResolved.size()) {
        std::cerr << "Tree query: " << reportedFamilies.size() - besideResolved.size()
                  << " family-level call(s) reported where no leaf could be resolved:";
        for (const FamilyCall* f : reportedFamilies) {
            bool beside = false;
            for (const BesideResolved& b : besideResolved) if (b.name == f->name) beside = true;
            if (!beside) std::cerr << " " << f->name << "(" << f->coveredLeaves.size() << " members)";
        }
        std::cerr << "\n";
    }
    if (!besideResolved.empty()) {
        std::cerr << "Tree query: " << besideResolved.size()
                  << " family-level call(s) reported beside a resolved member, whose carried signatures "
                     "do not account for the node's hits:\n";
        for (const BesideResolved& b : besideResolved) {
            std::cerr << "  " << b.name << "\tsigs_hit " << b.sigsHit << "/" << b.sigsTotal
                      << "\tresolved members carry at most " << b.explained << "\n";
        }
    }
    if (!withheld.empty()) {
        std::cerr << "Tree query: " << withheld.size() << " strain call(s) withheld, hits confined to a few signatures "
                     "(breadth below " << cfg.treeBreadth << "; --tree-breadth=0 to report them):\n";
        for (const Withheld& w : withheld) {
            std::cerr << "  " << w.name << "\tcount " << w.count << "\treads " << w.reads
                      << "\tsigs_hit " << w.sigsHit << "/" << w.sigsTotal
                      << "\tbreadth " << std::setprecision(3) << w.ratio << "\n";
        }
    }
    if (!nested.empty()) {
        std::cerr << "Tree query: " << nested.size() << " family-level call(s) dropped for a reported sub-group "
                     "(the finest nested call is kept):\n";
        for (const Nested& n : nested) {
            std::cerr << "  " << n.name << "\tfor " << n.sub << "\tcount " << n.count << "\treads " << n.reads
                      << "\tsigs_hit " << n.sigsHit << "/" << n.sigsTotal << "\tsub-group members carry at most ";
            if (n.explained == SIZE_MAX) std::cerr << "?"; else std::cerr << n.explained;
            std::cerr << "\tmembers outside the sub-group " << n.extraMembers << "\n";
        }
    }
    if (!withheldFamilies.empty()) {
        std::cerr << "Tree query: " << withheldFamilies.size() << " family-level call(s) withheld, hits confined to a few "
                     "signatures (breadth below " << cfg.treeBreadth << " against the signatures the best-placed member "
                     "carries; --tree-breadth=0 to report them):\n";
        for (const WithheldFamily& w : withheldFamilies) {
            std::cerr << "  " << w.name << "\tcount " << w.count << "\treads " << w.reads
                      << "\tsigs_hit " << w.sigsHit << "/" << w.sigsTotal
                      << "\tmember carries " << w.carried
                      << "\tbreadth " << std::setprecision(3) << w.ratio << "\n";
        }
    }
}

/**
 * Generate the result of a flat query and write it to the output TSV file.
 *
 * @param sketchCount  Per-reference unique k-mer hit counts.
 * @param sketchRef  Vector mapping refId to refName.
 * @param sigsHit  Per reference, its signatures that were hit.
 * @param sigsTotal  Per reference, its signatures.
 * @param refRead  Per-reference distinct read id sets.
 * @param fPath  Path to the output result TSV file.
 *
 * The signature and read logs are the caller's to write, as for the tree writer.
 */
void generateQueryResult(const QuerySketchConfig& cfg, std::vector<unsigned>& sketchCount,
                         const std::vector<std::string>& sketchRef,
                         const std::vector<size_t>& sigsHit,
                         const std::vector<size_t>& sigsTotal,
                         const std::vector<std::unordered_set<std::string>>& refRead,
                         const std::string& fPath) {
    // Sort index by descending count
    std::vector<unsigned> sketchIndex(sketchCount.size());
    std::iota(sketchIndex.begin(), sketchIndex.end(), 0);
    std::sort(sketchIndex.begin(), sketchIndex.end(),
              [&](unsigned i, unsigned j) { return sketchCount[i] > sketchCount[j]; });

    auto clearsThresholds = [&](unsigned i) {
        return refRead[i].size() > static_cast<size_t>(cfg.readCutoff) &&
               sketchCount[i] >= static_cast<unsigned>(cfg.sketchHit);
    };

    // A reference that clears the hit and read thresholds is still only a call if
    // its hits are spread over its signatures. When they sit on a handful of them
    // the evidence is one locus of the genome, not the genome: a window the
    // reference alone appears to carry because another reference is linearized at
    // a different origin, a divergent assembly window, a mobile element. Such a
    // locus can collect hundreds of thousands of hits from a sample that does not
    // hold the genome at all, and neither the count nor the read total shows it.
    // breadthRatio compares the distinct signatures hit against the number the
    // count would have spread over were the genome present, so a call carried by
    // few reads is not penalised for covering few signatures: at low counts the
    // expectation is the count itself and the ratio stays near 1 however little
    // evidence there is. Withheld references are named on stderr.
    // The default is the tree query's 0.5, measured on the flat sweeps before it
    // moved off 0: on the 120-genome and 8-phage 280-mixture sets a 0.5 floor
    // withheld no row at all (560 outputs byte-identical), and on the SRR061226
    // gut metagenome, which holds no Escherichia, it withholds the one false strain
    // row the flat query reported (119 of 2613 signatures hit, breadth 0.061, the
    // 785-bp insertion the tree query already withholds). A sample whose coverage
    // is confined to one locus by design (an amplicon) needs --breadth=0.
    struct Withheld { std::string name; unsigned count; size_t reads, sigsHit, sigsTotal; double ratio; };
    std::vector<Withheld> withheld;
    std::vector<char> reportedRef(sketchCount.size(), 0);
    std::vector<size_t> refSigsHit(sketchCount.size(), 0);
    for (unsigned i = 0; i < sketchCount.size(); i++) {
        if (!clearsThresholds(i)) continue;
        refSigsHit[i] = sigsHit[i];
        if (cfg.breadth > 0.0) {
            const double ratio = breadthRatio(sketchCount[i], refSigsHit[i], sigsTotal[i]);
            if (ratio < cfg.breadth) {
                withheld.push_back({sketchRef[i], sketchCount[i], refRead[i].size(),
                                    refSigsHit[i], sigsTotal[i], ratio});
                continue;
            }
        }
        reportedRef[i] = 1;
    }
    auto reported = [&](unsigned i) { return reportedRef[i] != 0; };

    // Abundance is each reference's hits per signature relative to all reported
    // references; see hitsPerSignature. A withheld reference is left out, as the
    // tree writer leaves out a withheld leaf, so the column still sums to 1 over
    // the rows that reach the file.
    double densitySum = 0.0;
    for (unsigned i = 0; i < sketchCount.size(); i++) {
        if (reported(i)) densitySum += hitsPerSignature(sketchCount[i], sigsTotal[i]);
    }

    // Primary output: reference abundance table. Columns beyond the third expose
    // the evidence behind each call: `reads` is the number of distinct reads
    // supporting it (two references can share an abundance while one rests on
    // thousands of reads and the other on three), and `sigs_hit`/`sigs_total`
    // show how many of the reference's signatures were seen at least once -- a
    // call carried by a handful of its signatures suggests a repeat or
    // cross-mapping, one supported across most of them does not. `resolution` is
    // `strain` for individually resolved references; the tree query may also
    // emit `family` rows (see generateTreeQueryResult). Columns are appended so
    // parsers of the original three are unaffected.
    std::ofstream outFile(cfg.out);
    outFile << "ref\tabundance\tcount\treads\tsigs_hit\tsigs_total\tresolution\tmembers\n";
    if (densitySum > 0.0) {
        for (unsigned i = 0; i < sketchCount.size(); i++) {
            unsigned idx = sketchIndex[i];
            if (reported(idx)) {
                double abundance =
                    hitsPerSignature(sketchCount[idx], sigsTotal[idx]) / densitySum;
                if (abundance > cfg.abundanceCutoff) {
                    outFile << sketchRef[idx] << "\t" << abundance
                            << "\t" << sketchCount[idx]
                            << "\t" << refRead[idx].size()
                            << "\t" << refSigsHit[idx]
                            << "\t" << sigsTotal[idx]
                            << "\tstrain\t-\n";
                }
            }
        }
    }
    outFile.close();
    if (!outFile) {
        std::cerr << "Error: could not write the result table " << cfg.out << "\n";
        exit(EXIT_FAILURE);
    }

    if (!withheld.empty()) {
        std::cerr << withheld.size() << " call(s) withheld, hits confined to a few signatures "
                     "(breadth below " << cfg.breadth << "; --breadth=0 to report them):\n";
        for (const Withheld& w : withheld) {
            std::cerr << "  " << w.name << "\tcount " << w.count << "\treads " << w.reads
                      << "\tsigs_hit " << w.sigsHit << "/" << w.sigsTotal
                      << "\tbreadth " << std::setprecision(3) << w.ratio << "\n";
        }
    }
}

#endif // QUERYSKETCHUTIL_HPP_