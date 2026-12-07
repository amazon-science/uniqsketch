// The suites check with assert(); with NDEBUG defined (CMake's RelWithDebInfo and
// MinSizeRel, a packager's CPPFLAGS) every check compiled away, calls made inside
// an assert were not made at all, and the suite still printed PASSED and exited 0.
#undef NDEBUG
#include <fstream>
#include <iterator>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <cassert>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <sys/types.h>
#include <unistd.h>
#include <atomic>
#include <cerrno>

// The read every load of this suite makes of an open sketch (UNIQSKETCH_SKETCH_PREAD
// of SketchIndexUtil.hpp): pread, and, while partReads is set, pread as a slow file
// gives it: a part of what was asked for, one byte to 4 097, and every third call a
// signal's EINTR in its place. testSketchIndexRefusals holds a load to both.
static std::atomic<bool> partReads{false};
static std::atomic<unsigned> partReadCalls{0};
static ssize_t suiteRead(int fd, void* buf, size_t n, off_t offset) {
    if (!partReads) return pread(fd, buf, n, offset);
    const unsigned call = partReadCalls++;
    if (call % 3 == 2) {
        errno = EINTR;
        return -1;
    }
    return pread(fd, buf, n < 1 + call % 4097 ? n : 1 + call % 4097, offset);
}
#define UNIQSKETCH_SKETCH_PREAD suiteRead

#include "SequenceUtil.hpp"
#include "TestUtil.hpp"
#include "QuerySketchUtil.hpp"
#include "SketchIndexUtil.hpp"
#include "GroupSketchUtil.hpp"

// kmerMatches: a read k-mer equals a signature in either orientation and in
// either case. Lower-case reads used to match in one orientation only.
void testKmerMatchesCase() {
    std::cerr << "START: Test kmerMatches case... \t";
    const std::string sig = "ACGGTTCA";                 // reverse complement: TGAACCGT
    assert(kmerMatches("ACGGTTCA", sig));
    assert(kmerMatches("TGAACCGT", sig));
    assert(kmerMatches("acggttca", sig));              // forward, lower case: the one that failed
    assert(kmerMatches("tgaaccgt", sig));
    assert(kmerMatches("AcGgTtCa", sig));
    assert(!kmerMatches("ACGGTTCC", sig));
    assert(!kmerMatches("acggttcc", sig));
    assert(!kmerMatches("ACGGNTCA", sig));
    const std::string masked = "ACGGttca";              // as an older index stored a soft-masked k-mer
    assert(kmerMatches("ACGGTTCA", masked));
    assert(kmerMatches("TGAACCGT", masked));
    assert(!kmerMatches("TGAACCGA", masked));
    std::cerr << "PASSED: Test kmerMatches case\n";
}

void testQuerySampleBatch(QuerySketchConfig cfg, const std::vector<std::string>& sampleFiles) {
    std::cerr << "START: Test querySample... \t";

    /*
    Sketch has 4 unique kmers from 2 references (ids 0, 1):
      ref 0 (expected_ref_test_1): AGGCTACAAA, AGACTGAACT
      ref 1 (expected_ref_test_2): CTCAGCTAAG, AGGCTACAAC

    r.fq has 3 reads of 11bp: AGACTGAACTC, AGACTGAACTG, AGACTGAACTT
    Querying 10bp kmers: AGACTGAACT hits ref 0 three times.
    Expected sketchCount: {3, 0}
    */
    {
        std::ofstream out("qsb_sketch.tsv");
        out << "AGGCTACAAA\t0\texpected_ref_test_1\t2\t0\t1\n" << "AGACTGAACT\t0\texpected_ref_test_1\t2\t1\t0\n"
            << "CTCAGCTAAG\t1\texpected_ref_test_2\t2\t3\t0\n" << "AGGCTACAAC\t1\texpected_ref_test_2\t2\t4\t1\n";
    }
    SketchIndex ix;
    ix.open({{0u, "qsb_sketch.tsv"}}, "");
    assert(ix.levels[0].kmerLen == 10);
    cfg.kmerLen = ix.levels[0].kmerLen;                 // the query takes k from the sketch
    ix.load(cfg.kmerLen, 1);
    assert(ix.levels[0].ref == std::vector<std::string>({"expected_ref_test_1", "expected_ref_test_2"}));
    std::vector<unsigned> sketchCount(2);
    std::vector<std::unordered_set<std::string>> refRead(2);
    querySampleBatch(cfg, sampleFiles, ix, sketchCount, refRead);

    std::vector<unsigned> expected{3, 0};
    assert(std::equal(sketchCount.begin(), sketchCount.end(), expected.begin()) == true);
    std::remove("qsb_sketch.tsv");

    // The sketch the build's suite expects (cfg.ref) loads as well: its two references and four signatures.
    SketchIndex built;
    built.open({{0u, cfg.ref}}, "");
    built.load(built.levels[0].kmerLen, 1);
    assert(built.levels[0].kmerLen == 10 && built.levels[0].ref == ix.levels[0].ref && built.levels[0].distinct == 4);

    std::cerr << "PASSED: Test querySample\n";
}

void testGenerateQueryResult(const QuerySketchConfig& cfg) {
    std::cerr << "START: Test generateQueryResult... \t";

    /*
    After querying r.fq:
      expected_ref_test_1: count=3 (2 of its 2 signatures hit, 1 supporting read)
      expected_ref_test_2: count=0 -> not reported
    Output row: expected_ref_test_1  abundance=1  count=3  reads=1
                sigs_hit=2  sigs_total=2  resolution=strain
    */
    std::vector<unsigned> sketchCount = {3, 0};
    std::vector<std::string> sketchRef = {"expected_ref_test_1", "expected_ref_test_2"};
    const std::vector<size_t> sigsHit = {2, 0}, sigsTotal = {2, 2};
    // One entry per reference (the second has no supporting reads). Previously
    // sized 1 for 2 references -- an out-of-bounds access that happened not to
    // crash.
    std::vector<std::unordered_set<std::string>> refRead{{"1"}, {}};

    generateQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, cfg.out);
    assert(compareFiles(cfg.out, "expected_out_querysketch.tsv") == true);

    std::cerr << "PASSED: Test generateQueryResult\n";
}

// Parse the primary output into ref -> abundance.
static std::unordered_map<std::string, double> readAbundances(const std::string& path) {
    std::unordered_map<std::string, double> ab;
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        std::string ref;
        double abundance;
        ls >> ref >> abundance;
        ab[ref] = abundance;
    }
    return ab;
}

void testAbundanceIsHitsPerSignature(QuerySketchConfig cfg) {
    std::cerr << "START: Test abundance is hits per signature... \t";

    /*
    Two references at equal coverage, one carrying 4 signatures and the other 1
    (its whole candidate pool was smaller than -c). Equal coverage means equal hits
    per signature: 2 each. Raw counts (8 vs 2) would report an 80/20 split; hits
    per signature must report 50/50.
    */
    cfg.out = "out_querysketch_norm.tsv";
    std::vector<unsigned> sketchCount = {8, 2};
    std::vector<std::string> sketchRef = {"big_pool", "small_pool"};
    const std::vector<size_t> sigsHit = {4, 1}, sigsTotal = {4, 1};
    std::vector<std::unordered_set<std::string>> refRead{{"r1", "r2", "r3"}, {"r4", "r5", "r6"}};

    generateQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, cfg.out);
    auto ab = readAbundances(cfg.out);
    assert(ab.size() == 2);
    assert(std::abs(ab["big_pool"] - 0.5) < 1e-9);
    assert(std::abs(ab["small_pool"] - 0.5) < 1e-9);

    // The tree writer applies the same normalisation, families included: a family
    // row with 10 signatures and 20 hits sits at the same coverage as the leaves.
    cfg.out = "out_querysketch_norm_tree.tsv";
    FamilyCall fam;
    fam.name = "family_x"; fam.level = 1; fam.count = 20; fam.reads = 20;
    fam.sigsHit = 10; fam.sigsTotal = 10; fam.coveredLeaves = {"absent_leaf"};
    std::vector<FamilyCall> families{fam};
    generateTreeQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, families, cfg.out);
    ab = readAbundances(cfg.out);
    assert(ab.size() == 3);
    // The file carries six significant digits, hence the tolerance.
    assert(std::abs(ab["big_pool"] - 1.0 / 3) < 1e-5);
    assert(std::abs(ab["small_pool"] - 1.0 / 3) < 1e-5);
    assert(std::abs(ab["family_x"] - 1.0 / 3) < 1e-5);

    std::cerr << "PASSED: Test abundance is hits per signature\n";
}

void testFamilyBreadth(QuerySketchConfig cfg) {
    std::cerr << "START: Test family breadth floor... \t";

    /*
    A node of 2 000 signatures hit 2 000 times on 20 distinct ones: one locus. Against
    the node's total the ratio is 20 / (2000 (1 - e^-1)) = 0.016. Its members carry
    1 800 and 1 500 of the signatures; against the fewest, 1 500, the ratio is
    20 / (1500 (1 - e^-1.33)) = 0.018. A present member at 2 000 hits on 1 000 distinct
    signatures of the 1 500 it carries scores 1 000 / 1 105 = 0.90, where against the
    node's total it would be 0.79. The floor withholds the first and keeps the second;
    with familyBreadth off (an index built with the largest member) both are reported;
    --tree-breadth=0 reports both as well.
    */
    FamilyCall locus;
    locus.name = "family_locus"; locus.level = 1; locus.count = 2000; locus.reads = 300;
    locus.sigsHit = 20; locus.sigsTotal = 2000; locus.coveredLeaves = {"m1", "m2"};
    locus.memberCarried = {{"m1", 1800}, {"m2", 1500}};
    FamilyCall present = locus;
    present.name = "family_present"; present.sigsHit = 1000; present.coveredLeaves = {"m3", "m4"};
    present.memberCarried = {{"m3", 1800}, {"m4", 1500}};
    FamilyBreadth fl = familyBreadthRatio(locus), fp = familyBreadthRatio(present);
    assert(fl.carried == 1500 && fl.ratio > 0.017 && fl.ratio < 0.019);
    assert(fp.carried == 1500 && fp.ratio > 0.89 && fp.ratio < 0.91);
    assert(breadthRatio(present.count, present.sigsHit, present.sigsTotal) < 0.80);
    // A member's count is capped at the signatures in use; with no member carrying
    // anything the node's own total is the reference.
    FamilyCall bare = locus;
    bare.memberCarried = {{"m1", 0}, {"m2", 5000}};
    assert(familyBreadthRatio(bare).carried == 2000);
    bare.memberCarried.clear();
    assert(familyBreadthRatio(bare).carried == 2000);

    std::vector<unsigned> sketchCount = {0};
    std::vector<std::string> sketchRef = {"unrelated"};
    const std::vector<size_t> sigsHit = {0}, sigsTotal = {1};
    std::vector<std::unordered_set<std::string>> refRead{{}};
    std::vector<FamilyCall> families{locus, present};
    auto names = [&](const std::string& path) {
        std::set<std::string> n;
        std::ifstream in(path);
        std::string line;
        std::getline(in, line);
        while (std::getline(in, line)) n.insert(line.substr(0, line.find('\t')));
        return n;
    };
    cfg.out = "out_querysketch_fam_breadth.tsv";
    cfg.familyBreadth = true;
    generateTreeQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, families, cfg.out);
    assert(names(cfg.out) == std::set<std::string>{"family_present"});
    cfg.familyBreadth = false;
    generateTreeQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, families, cfg.out);
    assert(names(cfg.out) == std::set<std::string>({"family_locus", "family_present"}));
    cfg.familyBreadth = true;
    cfg.treeBreadth = 0.0;
    generateTreeQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, families, cfg.out);
    assert(names(cfg.out) == std::set<std::string>({"family_locus", "family_present"}));
    std::remove(cfg.out.c_str());
    std::remove("log_out_querysketch_fam_breadth.tsv");
    std::remove("logread_out_querysketch_fam_breadth.tsv");

    std::cerr << "PASSED: Test family breadth floor\n";
}

static std::string randDNA(size_t n, uint64_t seed) {
    std::string s(n, 'A');
    uint64_t x = seed * 6364136223846793005ull + 1442695040888963407ull;
    for (size_t i = 0; i < n; i++) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        s[i] = "ACGT"[x & 3];
    }
    return s;
}

void testParallelSort() {
    std::cerr << "START: Test the sort of the index's lines... \t";

    // The index's sort: distinct (hash, position) keys come out as std::sort orders
    // them, buckets or not.
    std::vector<std::pair<uint64_t, uint32_t>> keys(400000);
    uint64_t x = 88172645463325252ull;
    for (uint32_t i = 0; i < keys.size(); i++) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        keys[i] = {x >> (i % 5 == 0 ? 40 : 0), i};   // a few hashes repeat (small values), positions break ties
    }
    std::vector<std::pair<uint64_t, uint32_t>> expected = keys;
    std::sort(expected.begin(), expected.end());
    parallelSort(keys);
    assert(keys == expected);

    std::cerr << "PASSED: Test the sort of the index's lines\n";
}

// This suite is to be compiled with OpenMP: without it parallelSort's bucketed path
// is not run, and the suite passed on std::sort alone for as long as its two build
// rules lacked the flag. A build that leaves OpenMP out on purpose (make OPENMP=,
// CMake when it finds none) says so with UNIQSKETCH_TEST_WITHOUT_OPENMP.
#if !defined(_OPENMP) && !defined(UNIQSKETCH_TEST_WITHOUT_OPENMP)
#error "querysketchtest.cpp is compiled without OpenMP, so the buckets of parallelSort would not be run: give the OpenMP flag, or define UNIQSKETCH_TEST_WITHOUT_OPENMP (make OPENMP= does) to leave OpenMP out on purpose"
#endif

// parallelSort scatters the keys into buckets when OpenMP has two or more threads
// and there are 262 144 keys or more, and is std::sort otherwise. The check of
// testParallelSort takes whichever of the two the machine gives: std::sort
// on one CPU, with OMP_NUM_THREADS=1 and in a build without OpenMP. Here the
// thread count is set, and the test fails unless the path it asked for is the one
// that ran: the bucketed path sorts into a second vector and swaps, so the keys
// come back in other storage, and std::sort leaves them where they were.
void testParallelSortBuckets() {
    std::cerr << "START: Test parallelSort in buckets... \t";
    using Keys = std::vector<std::pair<uint64_t, uint32_t>>;
    struct Case { Keys keys, sorted; };
    const size_t scatterFrom = size_t(1) << 18;
    uint64_t x = 0x9E3779B97F4A7C15ull;
    auto next = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    auto makeCase = [](const Keys& keys) {
        Case c{keys, keys};
        std::sort(c.sorted.begin(), c.sorted.end());
        return c;
    };
    // Three layouts of hashes, a bucket being a hash's top ten bits. Uniform, but for one
    // key in five below 2^20: those share the first bucket and some of them repeat, the
    // position breaking the tie. Every key in one bucket, at the smallest size that is
    // scattered. Every other key in the last bucket.
    Keys uniform(300001), oneBucket(scatterFrom), lastBucket(300000);
    for (uint32_t i = 0; i < uniform.size(); i++) uniform[i] = {next() >> (i % 5 == 0 ? 44 : 0), i};
    for (uint32_t i = 0; i < oneBucket.size(); i++) oneBucket[i] = {(uint64_t(517) << 54) | (next() >> 10), i};
    for (uint32_t i = 0; i < lastBucket.size(); i++)
        lastBucket[i] = {i % 2 ? next() | (uint64_t(1023) << 54) : next(), i};
    const std::vector<Case> scattered = {makeCase(uniform), makeCase(oneBucket), makeCase(lastBucket)};
    const Keys& u = scattered[0].sorted;
    assert(std::adjacent_find(u.begin(), u.end(), [](const auto& a, const auto& b) { return a.first == b.first; }) != u.end());
    // One key short of the buckets: std::sort on any thread count.
    const Case tooFew = makeCase(Keys(uniform.begin(), uniform.begin() + (scatterFrom - 1)));
    // Sorts a copy, checks the order, and says whether the keys came back in other storage.
    auto movedBySort = [](const Case& c) {
        Keys v = c.keys;
        const std::pair<uint64_t, uint32_t>* before = v.data();
        parallelSort(v);
        assert(v == c.sorted);
        return v.data() != before;
    };
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    for (int threads : {2, 3, 8}) {
        omp_set_num_threads(threads);
        assert(omp_get_max_threads() == threads);
        for (const Case& c : scattered) assert(movedBySort(c));
        assert(!movedBySort(tooFew));
    }
    omp_set_num_threads(1);
    for (const Case& c : scattered) assert(!movedBySort(c));
    omp_set_num_threads(savedThreads);
    std::cerr << "PASSED: Test parallelSort in buckets\n";
#else
    for (const Case& c : scattered) assert(!movedBySort(c));
    assert(!movedBySort(tooFew));
    std::cerr << "PASSED: Test parallelSort (built without OpenMP: std::sort only, the buckets were not run)\n";
#endif
}

static std::string revComp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}

void testReadPass(QuerySketchConfig cfg) {
    std::cerr << "START: Test read pass hash loop and blocks... \t";

    /*
    The read pass takes its hashes from forEachCanonicalHash, not from ntHashIterator:
    the positions and values must be the iterator's, k-mers holding a non-ACGT
    character skipped the same way, for k below and above the 32- and 64-base word
    sizes and for sequences shorter than k.
    */
    uint64_t x = 0x9E3779B97F4A7C15ull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    const char alpha[] = "ACGTacgtNnRX-";
    size_t kmers = 0;
    for (unsigned k : {1u, 2u, 15u, 31u, 32u, 33u, 64u, 81u, 127u}) {
        for (int rep = 0; rep < 600; rep++) {
            const size_t len = next() % 400;
            std::string s(len, 'A');
            for (size_t i = 0; i < len; i++) {
                const uint64_t r = next();
                if (rep % 3 == 0) s[i] = alpha[r % 4];                                              // clean
                else if (rep % 3 == 1) s[i] = (r % 97 == 0) ? alpha[8 + (r >> 8) % 5] : alpha[r % 8];   // a stray N
                else s[i] = alpha[r % 13];                                                          // dense junk
            }
            std::vector<std::pair<size_t, uint64_t>> a, b;
            if (s.length() >= k) {                          // queryReads' guard
                ntHashIterator itr(s, 3, k);
                while (itr != itr.end()) { a.emplace_back(itr.get_pos(), (*itr)[0]); ++itr; }
            }
            forEachCanonicalHash(s.data(), s.size(), k, [&](size_t pos, uint64_t h) { b.emplace_back(pos, h); });
            assert(a == b);
            kmers += a.size();
        }
    }
    assert(kmers > 200000);

    /*
    A read is hashed and probed 256 positions at a time. Signatures on both sides of
    the forward read's first block boundary (255, 256, 257), at the read's first and
    last position and next to an N, the read given in both orientations: each is hit
    once by the read and once by its reverse complement, and nothing else is. The N
    takes 21 positions out of the read, so the later boundaries fall between 532 and
    533 and between 788 and 789: the signatures at 511 to 513, 767 and 768 sit inside
    blocks, and the reverse complement has none at a boundary.
    */
    const unsigned k = 21;
    std::string read = randDNA(1000, 4242);
    read[300] = 'N';
    const std::vector<size_t> at = {0, 100, 255, 256, 257, 279, 301, 511, 512, 513, 767, 768, 979};
    {
        std::ofstream sketch("readpass_sketch.tsv");
        for (size_t i = 0; i < at.size(); i++) {
            std::string sig = read.substr(at[i], k);
            if (i % 2) sig = revComp(sig);
            sketch << sig << "\t" << i % 2 << "\tref" << i % 2 << "\t2\tread\t" << at[i] << "\n";
        }
        sketch << randDNA(k, 99) << "\t0\tref0\t2\tread\t0\n";      // a signature the sample does not hold
    }
    SketchIndex ix;
    ix.open({{0u, "readpass_sketch.tsv"}}, "");
    ix.load(k, 1);
    const SketchLevel& sketch = ix.levels[0];
    {
        std::ofstream out("readpass.fq");
        const std::string rc = revComp(read);
        out << "@fwd\n" << read << "\n+\n" << std::string(read.size(), 'I') << "\n"
            << "@rev\n" << rc << "\n+\n" << std::string(rc.size(), 'I') << "\n"
            << "@short\nACGTACGT\n+\nIIIIIIII\n";
    }
    cfg.kmerLen = k;
    cfg.solid = 0;
    std::vector<unsigned> sketchCount(2);
    std::vector<std::unordered_set<std::string>> refRead(2);
    querySampleBatch(cfg, {"readpass.fq"}, ix, sketchCount, refRead);
    assert(sketchCount[0] == 2 * 7 && sketchCount[1] == 2 * 6);
    assert(sketch.memberBegin == std::vector<uint32_t>({0, 8, 14}));
    for (unsigned r = 0; r < 2; r++) {
        for (uint32_t m = sketch.memberBegin[r]; m < sketch.memberBegin[r + 1]; m++)
            assert(sketch.cnt[m] == (ix.signature(sketch.memberLine[m]) == randDNA(k, 99) ? 0u : 2u));
        assert(refRead[r] == std::unordered_set<std::string>({"fwd", "rev"}));
    }
    std::remove("readpass.fq");
    std::remove("readpass_sketch.tsv");

    std::cerr << "PASSED: Test read pass hash loop and blocks\n";
}

/*
A read that has a single-base run one base too long or too short, the commonest error of a
short read at such a run. The read pass takes the k-mers of a read as they are: a k-mer
that holds the changed run is another k-mer, a hit where a reference has it as a signature
and nothing elsewhere. Two references that are one sequence but for the length of one run,
six T and seven, have as signatures here every k-mer of theirs that holds the run and a
base on either side of it, 74 and 73 at k = 81: k-mers that the other does not have. (Which
of them a build selects is the build's matter; this is what the query does with them.)
Reads of 150 bases, each given on both strands:
  as the genome has it      hits the first reference, at every k-mer of the read;
  the run with seven T      hits the second reference and not the first: across the run
                            it is a read of the second;
  the run with five T       hits nothing, and neither does the run with eight T in a read
                            of the second reference: that run is no reference's;
  a base put in, or taken   hits the first reference at the k-mers that end before the
  out, behind the run       change, and nothing after it.
A third target has every k-mer that the two references share, as their node has them in a
tree index, so that a read with the run one base off has something left to hit: the error
costs a read the k-mers that hold it, and no other. Reads of 250 bases, which hold the run
and 50 k-mers on one side and 46 on the other of the 74 that hold it:
  as the genome has it      hits the shared target at those 96 k-mers, beside the first
                            reference at the 74;
  the run with seven T      the shared target at 95 and the second reference at 73;
  the run with five T       the shared target at 95, and at 94 with eight T in a read of
                            the second reference; neither reference. A read pass that
                            dropped a read for a run of eight would count none.
The shared sequence also has a run of ten A, and a read that holds it as the genome has it
hits the shared target at each of its 70 k-mers, 63 of which hold eight A or more: a k-mer
that holds a long run is a k-mer like any other.
What is expected is counted here as well, by looking every signature up in the read.
*/
void testReadPassRunLength(QuerySketchConfig cfg) {
    std::cerr << "START: Test read pass on a run one base off... \t";
    const unsigned k = 81;
    const size_t runAt = 200, run = 6, readAt = 126, readLen = 150;
    const size_t longAt = 330, longRun = 10;                    // the run of ten A, behind every read that holds the run of T
    const size_t wideAt = 76, wideLen = 250;
    std::string six = randDNA(400, 6060);
    six.replace(runAt - 1, run + 2, "G" + std::string(run, 'T') + "C");
    six.replace(longAt - 1, longRun + 2, "C" + std::string(longRun, 'A') + "G");
    const std::string seven = six.substr(0, runAt) + "T" + six.substr(runAt);
    // A base behind the run that stands between two other bases, which differ: with the
    // fourth base put in before it, or with it taken out, no run is longer or shorter.
    size_t lone = runAt + run + 4;
    auto distinct = [&](size_t p) { return six[p - 1] != six[p] && six[p] != six[p + 1] && six[p - 1] != six[p + 1]; };
    while (!distinct(lone)) ++lone;
    assert(lone < runAt + run + 20);
    char fourth = 'A';
    while (fourth == six[lone - 1] || fourth == six[lone] || fourth == six[lone + 1]) fourth = fourth == 'A' ? 'C' : fourth == 'C' ? 'G' : 'T';

    // The signatures: of reference 0 the k-mers of `six` that hold the run and its two
    // neighbours, of reference 1 those of `seven`, and of the third target, 2, every k-mer
    // of `six` that `seven` has as well.
    std::vector<std::vector<std::string>> sigs(3);
    {
        std::ofstream sketch("runlength_sketch.tsv");
        for (unsigned ref = 0; ref < 2; ref++) {
            const std::string& g = ref ? seven : six;
            for (size_t p = runAt + run + ref + 1 - k; p < runAt; p++) {
                sigs[ref].push_back(g.substr(p, k));
                sketch << sigs[ref].back() << "\t" << ref << "\tref" << ref << "\t3\tcontig\t" << p << "\n";
            }
        }
        for (size_t p = 0; p + k <= six.size(); p++) {
            if (seven.find(six.substr(p, k)) == std::string::npos) continue;
            sigs[2].push_back(six.substr(p, k));
            sketch << sigs[2].back() << "\t2\tshared\t3\tcontig\t" << p << "\n";
        }
    }
    assert(sigs[0].size() == k - run - 1 && sigs[1].size() == k - run - 2);
    // Every k-mer of `six` is a signature: the first reference's own, or shared.
    assert(sigs[0].size() + sigs[2].size() == six.size() - k + 1);
    SketchIndex ix;
    ix.open({{0u, "runlength_sketch.tsv"}}, "");
    ix.load(k, 1);
    cfg.kmerLen = k;
    cfg.solid = 0;

    // The hits of a read on the three targets: as the read pass counts them, which has
    // to be what looking for every signature at every place of the read finds.
    typedef std::vector<unsigned> Counts;
    auto hits = [&](const std::string& read) {
        { std::ofstream out("runlength.fq"); out << "@read\n" << read << "\n+\n" << std::string(read.size(), 'I') << "\n"; }
        Counts counted(3), found(3);
        std::vector<std::unordered_set<std::string>> refRead(3);
        querySampleBatch(cfg, {"runlength.fq"}, ix, counted, refRead);
        for (unsigned ref = 0; ref < 3; ref++) {
            for (const std::string& sig : sigs[ref])
                for (const std::string& form : {sig, revComp(sig)})
                    for (size_t at = read.find(form); at != std::string::npos; at = read.find(form, at + 1)) ++found[ref];
            assert(refRead[ref].size() == (counted[ref] ? 1u : 0u));
        }
        assert(counted == found);
        return counted;
    };
    auto on = [](unsigned first, unsigned second, unsigned shared) { return Counts({first, second, shared}); };
    const unsigned kmers = readLen - k + 1;                 // the k-mers of a read: every one holds the run
    auto readOf = [&](const std::string& genome) { return genome.substr(readAt, readLen); };
    const std::string fiveT = six.substr(0, runAt) + six.substr(runAt + 1);         // `six` with the run one base short
    const std::string eightT = seven.substr(0, runAt) + "T" + seven.substr(runAt);  // `seven` with it one base long
    const std::string asIs = readOf(six);
    const std::string longer = readOf(six.substr(0, runAt) + "T" + six.substr(runAt));
    const std::string shorter = readOf(fiveT);
    const std::string eight = readOf(eightT);
    const std::string putIn = readOf(six.substr(0, lone) + fourth + six.substr(lone));
    const std::string takenOut = readOf(six.substr(0, lone) + six.substr(lone + 1));
    const unsigned before = static_cast<unsigned>(lone - k + 1 - readAt);     // the k-mers of the read that end before `lone`
    assert(longer == readOf(seven) && before > 0 && before < kmers);

    // The reads of 250 bases. Their k-mers are of three kinds: the ones that end with the run
    // or before it, the ones that hold the run and a base on either side of it, and the ones
    // that begin with the run or behind it. The reads end before the run of ten A.
    auto wideOf = [&](const std::string& genome) { return genome.substr(wideAt, wideLen); };
    const unsigned wide = wideLen - k + 1;                                              // 170
    const unsigned own6 = static_cast<unsigned>(sigs[0].size()), own7 = static_cast<unsigned>(sigs[1].size());     // 74, 73
    const unsigned beside = wide - own6;                    // 96: the k-mers of the read of `six` that do not hold the run whole
    assert(wide == 170 && beside == 96 && wideAt + wideLen < longAt - 1);
    // The read that holds the run of ten A: the last 150 bases of `six`, from the k-mer that
    // ends with the first A on.
    const std::string longRead = six.substr(longAt + 1 - k, readLen);
    unsigned eightA = 0;                                    // its k-mers that hold eight A or more
    for (size_t p = 0; p + k <= longRead.size(); p++)
        if (longRead.substr(p, k).find(std::string(8, 'A')) != std::string::npos) ++eightA;
    assert(longAt + 1 - k + readLen == six.size() && eightA == 63);

    for (int strand = 0; strand < 2; strand++) {
        auto given = [&](const std::string& read) { return strand ? revComp(read) : read; };
        assert(hits(given(asIs)) == on(kmers, 0, 0));
        // The first k-mer of this read ends with the seventh T: it holds the run without
        // the base behind it, and is no signature here.
        assert(hits(given(longer)) == on(0, kmers - 1, 0));
        assert(hits(given(shorter)) == on(0, 0, 0));
        assert(hits(given(eight)) == on(0, 0, 0));
        assert(hits(given(putIn)) == on(before, 0, 0));
        assert(hits(given(takenOut)) == on(before, 0, 0));
        assert(hits(given(wideOf(six))) == on(own6, 0, beside));
        // With seven T two k-mers are no signature: the one that ends with the seventh T,
        // as above, and the one that begins with the first of the seven.
        assert(hits(given(wideOf(seven))) == on(0, own7, wide - own7 - 2));              // 73 and 95
        // With five T the k-mers that hold the run and a base on either side of it are one
        // more than with six, 75, and no reference has them.
        assert(hits(given(wideOf(fiveT))) == on(0, 0, wide - own6 - 1));                 // 95
        // With eight T they are 72, and four more hold seven T or more at one of their ends,
        // which `six` does not have.
        assert(hits(given(wideOf(eightT))) == on(0, 0, wide - (own7 - 1) - 4));          // 94
        assert(hits(given(longRead)) == on(0, 0, kmers));
    }
    std::remove("runlength.fq");
    std::remove("runlength_sketch.tsv");
    std::cerr << "PASSED: Test read pass on a run one base off\n";
}

#include <fcntl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include <utime.h>
#include <cerrno>
#include <cstring>
#include <functional>

// exitStatusOf (TestUtil.hpp) runs a check that ends the process in a child. The tests that ask it have
// to run before any test that starts an OpenMP team, and to keep this process on one thread themselves.

// A FASTQ read file that stops inside a record is refused wherever the cut falls,
// with the message the cut after the '+' line always had; kseq reports that cut
// alone, a record cut before its '+' line comes back as a FASTA record. A file that
// ends with a record, with or without its last newline, is read, and so is a FASTA
// file, cut or not.
void testIncompleteFastq(QuerySketchConfig cfg) {
    std::cerr << "START: Test incomplete FASTQ record... \t";
    const unsigned k = 21;
    cfg.kmerLen = k;
    cfg.solid = 0;
#ifdef _OPENMP
    // The samples that are taken are read by this process, between the children
    // that refuse the others: on one thread, so that it has no team when it forks.
    const int savedThreads = omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    const std::string plain = "cut_reads.fq", other = "cut_reads_2.fq", gzip = "cut_reads.fq.gz", err = "cut_reads.err";
    auto put = [](const std::string& path, const std::string& bytes) {
        if (path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0) {
            gzFile g = gzopen(path.c_str(), "wb");
            assert(g);
            const int n = gzwrite(g, bytes.data(), static_cast<unsigned>(bytes.size()));
            assert(n == static_cast<int>(bytes.size()));
            gzclose(g);
        } else {
            std::ofstream o(path, std::ios::binary);
            o << bytes;
        }
    };

    // Three reads of unequal length; the first k-mer of each is a signature, so a
    // sample has one hit for every read it holds from that k-mer on.
    const std::vector<std::string> names = {"r1 first read", "r2", "r3/1"};
    const std::vector<std::string> seqs = {randDNA(30, 71), randDNA(k, 72), randDNA(40, 73)};
    const std::string sketch = "cut_reads_sketch.tsv";
    {
        std::ofstream out(sketch);
        for (const std::string& s : seqs) out << s.substr(0, k) << "\t0\tref\t1\tread\t0\n";
    }
    SketchIndex ix;
    ix.open({{0u, sketch}}, "");
    ix.load(k, 1);
    // The reads as FASTQ with the line ending `eol`; per record its first byte, its
    // '+' and the byte after its last line ending.
    struct Fastq { std::string text; std::vector<size_t> start, plus, end; };
    auto fastq = [&](const std::string& eol, size_t records) {
        Fastq f;
        for (size_t i = 0; i < records; i++) {
            f.start.push_back(f.text.size());
            f.text += "@" + names[i] + eol + seqs[i] + eol;
            f.plus.push_back(f.text.size());
            f.text += "+" + eol + std::string(seqs[i].size(), 'I') + eol;
            f.end.push_back(f.text.size());
        }
        return f;
    };
    // The hits of a sample that is read, and whether a sample is refused: exit status
    // 1 and one line for each file of `named`, in the words of the cut after '+'.
    auto hits = [&](const std::vector<std::string>& files) {
        std::vector<unsigned> sketchCount(1);
        std::vector<std::unordered_set<std::string>> refRead(1);
        querySampleBatch(cfg, files, ix, sketchCount, refRead);
        return sketchCount[0];
    };
    auto refused = [&](const std::vector<std::string>& files, const std::vector<std::string>& named) {
        const int status = exitStatusOf([&] { hits(files); }, err);
        std::string want;
        for (const std::string& f : named)
            want += "Error: " + f + ": incomplete or malformed FASTQ record (unreadable, truncated or corrupt file?)\n";
        std::ifstream in(err, std::ios::binary);
        const std::string said((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        return status == 1 && said == want;
    };

    // Every length of the plain file. It is read when it ends where a record ends or
    // one byte earlier, the record's last newline missing, and refused anywhere else
    // from its first quality line on. Before that line no record says that the file is
    // FASTQ: a cut inside the first record is read as it was, as a FASTA record.
    const Fastq f = fastq("\n", 3);
    size_t cuts = 0;
    for (size_t len = 0; len <= f.text.size(); len++) {
        put(plain, f.text.substr(0, len));
        size_t rec = 0;                                     // the record the file ends in, or at the start of
        while (rec + 1 < f.start.size() && len >= f.start[rec + 1]) rec++;
        if (len == f.start[rec] || len + 1 >= f.end[rec]) {
            assert(hits({plain}) == (len == f.start[rec] ? rec : rec + 1));
        } else if (rec == 0 && len <= f.plus[0]) {
            assert(hits({plain}) == (len >= f.start[0] + 1 + names[0].size() + 1 + k ? 1u : 0u));
        } else {
            assert(refused({plain}, {plain}));
            ++cuts;
        }
    }
    assert(cuts == f.text.size() - f.plus[0] - 2 * f.end.size());   // all but the records' ends, with their newline and without

    // The same for a gzip file that holds the cut text, at each place of the last record.
    const size_t at = f.start[2], seq = at + 1 + names[2].size() + 1, plus = f.plus[2];
    for (size_t len : {at + 1, at + 3, seq, seq + 25, plus - 1, plus, plus + 1, plus + 2, plus + 12}) {
        put(gzip, f.text.substr(0, len));                   // '@', name, name line, sequence, its end, its line, '+', its line, quality
        assert(refused({gzip}, {gzip}));
    }
    put(gzip, f.text.substr(0, at));
    assert(hits({gzip}) == 2);                              // after a complete record
    put(gzip, f.text.substr(0, f.text.size() - 1));
    assert(hits({gzip}) == 3);                              // the last newline missing
    put(gzip, f.text);
    assert(hits({gzip}) == 3);

    // Two files: the one that is cut is named, the other is not.
    put(plain, f.text);
    put(gzip, f.text.substr(0, seq + 25));
    assert(refused({plain, gzip}, {gzip}));
    put(other, f.text.substr(0, plus));
    assert(refused({other, plain}, {other}));

    // A file with one record.
    const Fastq one = fastq("\n", 1);
    put(plain, one.text);
    assert(hits({plain}) == 1);
    put(plain, one.text.substr(0, one.text.size() - 1));
    assert(hits({plain}) == 1);

    // CRLF line endings: read whole and with the last line feed missing, refused when
    // cut inside the sequence of the last record, after its line, and between the
    // carriage return and the line feed of that line.
    const Fastq crlf = fastq("\r\n", 3);
    put(plain, crlf.text);
    assert(hits({plain}) == 3);
    put(plain, crlf.text.substr(0, crlf.text.size() - 1));
    assert(hits({plain}) == 3);
    for (size_t len : {crlf.plus[2] - 12, crlf.plus[2], crlf.plus[2] - 1}) {
        put(plain, crlf.text.substr(0, len));
        assert(refused({plain}, {plain}));
    }

    // A read without bases is a record: '@' line, empty line, '+' line, empty line.
    put(plain, f.text + "@r4\n\n+\n\n");
    assert(hits({plain}) == 3);
    put(plain, f.text + "@r4\n\n");                         // cut before its '+' line
    assert(refused({plain}, {plain}));

    // A FASTA read file: read whole, and cut inside its last sequence or its last name,
    // which nothing in the file can show.
    std::string fasta;
    for (size_t i = 0; i < seqs.size(); i++) fasta += ">" + names[i] + "\n" + seqs[i] + "\n";
    put(plain, fasta);
    assert(hits({plain}) == 3);
    put(plain, fasta.substr(0, fasta.size() - 10));
    assert(hits({plain}) == 3);
    put(plain, fasta.substr(0, fasta.size() - seqs[2].size() - 3));
    assert(hits({plain}) == 2);

#ifdef _OPENMP
    omp_set_num_threads(savedThreads);
#endif
    for (const std::string& p : {plain, other, gzip, err, sketch}) std::remove(p.c_str());
    std::cerr << "PASSED: Test incomplete FASTQ record\n";
}

void testCarrierStatus() {
    std::cerr << "START: Test carrierStatus... \t";
    using L = CarrierLineage;
    using S = CarrierStatus;
    // The loci test: hits per carried signature times own loci against the read floor.
    assert(!carrierExcludedOnLoci(12, 2000, 1000, 8.0));        // 0.006 x 1000 = 6
    assert(carrierExcludedOnLoci(12, 2000, 1500, 8.0));         // 0.006 x 1500 = 9
    assert(!carrierExcludedOnLoci(0, 2000, 1500, 8.0));
    assert(!carrierExcludedOnLoci(5, 0, 1500, 8.0));            // carries nothing of the node
    // A seen carrier is handed in as ATTESTED and never as excluded: present.
    assert(carrierStatus(true, true, false, L::ATTESTED) == S::PRESENT);
    assert(carrierStatus(false, true, false, L::ATTESTED) == S::PRESENT);
    // An unseen carrier, node hit, own loci silent where they would have been lit:
    // absent whatever its lineage shows (unless its lineage is attested: the attestation is asked first).
    assert(carrierStatus(true, true, true, L::ATTESTED) == S::PRESENT);
    assert(carrierStatus(true, true, true, L::TRACE) == S::ABSENT);
    assert(carrierStatus(true, true, true, L::NONE) == S::ABSENT);
    // Not excluded: the lineage decides between present and possible.
    assert(carrierStatus(true, true, false, L::TRACE) == S::POSSIBLE);
    assert(carrierStatus(true, true, false, L::SILENT) == S::POSSIBLE);
    assert(carrierStatus(true, true, false, L::NONE) == S::POSSIBLE);
    // Nothing of the node hit: nothing to explain.
    assert(carrierStatus(false, true, false, L::TRACE) == S::ABSENT);
    assert(carrierStatus(false, false, false, L::NONE) == S::ABSENT);
    // No signature of any kind: absent only when a lineage of its own was silent.
    assert(carrierStatus(true, false, false, L::SILENT) == S::ABSENT);
    assert(carrierStatus(true, false, false, L::TRACE) == S::POSSIBLE);
    assert(carrierStatus(true, false, false, L::NONE) == S::POSSIBLE);
    std::cerr << "PASSED\n";
}

// A sample that holds no k-mer of the index's length: the pass counts its reads,
// says that none of them holds a k-mer, in one line on stderr, and finds nothing.
// Before, an empty file, a file that is not reads and reads shorter than k ended
// like a sample without the references, without a word.
void testSampleWithoutKmers(QuerySketchConfig cfg) {
    std::cerr << "START: Test a sample without k-mers is named... \t";

    // holdsKmer is true exactly when the hash loop of the pass yields a k-mer.
    assert(holdsKmer("ACGTACGTAC", 10, 10) && !holdsKmer("ACGTACGTA", 9, 10));
    assert(holdsKmer("acgtacgtac", 10, 10) && holdsKmer("NNACGTACGTACNN", 14, 10));
    assert(!holdsKmer("ACGTANGTACACGTANGTAC", 20, 10) && !holdsKmer("", 0, 10) && !holdsKmer("ACGT", 4, 0));
    uint64_t x = 0x2545F4914F6CDD1Dull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    const char alpha[] = "ACGTacgtNnRX-";
    size_t with = 0, without = 0;
    for (unsigned k : {1u, 2u, 15u, 31u, 32u, 33u, 64u, 81u}) {
        for (int rep = 0; rep < 400; rep++) {
            const size_t len = next() % (3 * k + 2);
            std::string s(len, 'A');
            for (size_t i = 0; i < len; i++) {
                const uint64_t r = next();
                s[i] = (r % (k + 1) == 0) ? alpha[8 + (r >> 8) % 5] : alpha[r % 8];     // a stray non-base about every k
            }
            bool hashed = false;
            forEachCanonicalHash(s.data(), s.size(), k, [&](size_t, uint64_t) { hashed = true; });
            assert(holdsKmer(s.data(), s.size(), k) == hashed);
            (hashed ? with : without)++;
        }
    }
    assert(with > 500 && without > 500);

    // One signature, 21 bases; reads that hold it, reads of 20 bases, reads of N, a
    // text file and an empty one.
    const unsigned k = 21;
    const std::string genome = randDNA(300, 777);
    const std::string sig = genome.substr(100, k);
    auto fastq = [](const std::string& path, const std::vector<std::string>& reads) {
        std::ofstream out(path);
        for (size_t i = 0; i < reads.size(); i++)
            out << "@r" << i << "\n" << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << "\n";
    };
    fastq("nokmer_good.fq", {genome.substr(90, 60), genome.substr(0, 50), genome.substr(95, 40)});
    fastq("nokmer_short.fq", {genome.substr(100, 20), genome.substr(101, 20), "ACGT", genome.substr(110, 20), genome.substr(0, 20)});
    fastq("nokmer_n.fq", {std::string(60, 'N'), genome.substr(100, 10) + "N" + genome.substr(111, 10)});
    fastq("nokmer_late.fq", {genome.substr(100, 20), std::string(60, 'N'), genome.substr(95, 40), "ACGT"});
    { std::ofstream out("nokmer_text.txt"); out << "not a read file\nat all\n"; }
    { std::ofstream out("nokmer_empty.fq"); }
    cfg.kmerLen = k;
    cfg.solid = 0;
    { std::ofstream out("nokmer_sketch.tsv"); out << sig << "\t0\tref\t1\tgenome\t100\n"; }
    SketchIndex ix;
    ix.open({{0u, "nokmer_sketch.tsv"}}, "");
    ix.load(k, 1);
    const QueryIndex& index = ix.index;
    struct Sample { std::vector<std::string> files; size_t reads; bool kmer; unsigned hits; };
    const Sample samples[] = {
        {{"nokmer_good.fq"}, 3, true, 2},
        {{"nokmer_late.fq"}, 4, true, 1},                           // its third read is the first to hold a k-mer
        {{"nokmer_short.fq"}, 5, false, 0},
        {{"nokmer_n.fq"}, 2, false, 0},
        {{"nokmer_text.txt"}, 0, false, 0},
        {{"nokmer_empty.fq"}, 0, false, 0},
        {{"nokmer_short.fq", "nokmer_n.fq"}, 7, false, 0},
        {{"nokmer_short.fq", "nokmer_good.fq"}, 8, true, 2},       // one file of the two holds k-mers: a sample
        {{"nokmer_empty.fq", "nokmer_good.fq"}, 3, true, 2},
    };
    for (const Sample& sample : samples) {
        QueryTally tally(index);
        std::ostringstream captured;
        std::streambuf* keep = std::cerr.rdbuf(captured.rdbuf());
        queryReads(cfg, sample.files, index, tally);
        std::cerr.rdbuf(keep);
        const std::string said = captured.str();
        assert(tally.sampleReads == sample.reads && tally.sampleHasKmer == sample.kmer && tally.count[0] == sample.hits);
        const std::string warning = "Warning: the sample has no k-mer of length 21: " + std::to_string(sample.reads) +
                                    " read(s) read, none of them holds one";
        if (sample.kmer) {
            assert(said.empty());
        } else {
            assert(said.find(warning) == 0);
            assert(std::count(said.begin(), said.end(), '\n') == 1 && said.back() == '\n');     // one line
        }
    }
    for (const char* f : {"nokmer_good.fq", "nokmer_short.fq", "nokmer_n.fq", "nokmer_late.fq", "nokmer_text.txt", "nokmer_empty.fq",
                          "nokmer_sketch.tsv"})
        std::remove(f);
    std::cerr << "PASSED: Test a sample without k-mers is named\n";
}

#include <sys/wait.h>
#include <unistd.h>

// A gzip read file cut where zlib's buffer becomes full, at each 2 MB of text behind
// the gzbuffer of the read pass, ended the pass like a complete file that is
// shorter: zlib had not gone back to the stream, and gzerror said nothing
// (gzErrorAtEnd). FASTA reads, which nothing else shows to be cut: 4.6 MB of them,
// cut where the buffer is full for the first and for the second time, at the 8 bytes
// on either side of each, and at each of the file's last 8 bytes. The pass ends the
// process on such a file, so each one is read in a child process, forked while this
// process has one thread (see exitStatusOf): main() runs the test before any that
// starts an OpenMP team, and the test keeps this process on one thread itself.
void testReadFileCutAtFullBuffer(QuerySketchConfig cfg) {
    std::cerr << "START: Test a gzip read file cut where a read buffer fills is refused... \t";
    const unsigned k = 150, others = 31000;
    cfg.kmerLen = k;
    cfg.solid = 0;
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    omp_set_num_threads(1);                                     // no team in this process before the children are forked
#endif
    // The index: one signature, which no read holds. Loaded on one thread, as the process has to stay.
    {
        std::ofstream out("cutreads_sketch.tsv");
        out << randDNA(k, 5) << "\t0\tref\t1\tcontig\t0\n";
    }
    SketchIndex ix;
    ix.open({{0u, "cutreads_sketch.tsv"}}, "");
    ix.load(k, 1);
    const QueryIndex& index = ix.index;
    // One read that holds a k-mer, and reads of 140 bases, which the pass counts and
    // does not hash.
    {
        std::string reads = ">first\n" + randDNA(k, 6) + "\n";
        for (unsigned i = 0; i < others; i++) reads += ">r" + std::to_string(i) + "\n" + randDNA(140, 1000 + i) + "\n";
        gzFile g = gzopen("cutreads.fa.gz", "wb1");
        assert(g);
        assert(gzwrite(g, reads.data(), static_cast<unsigned>(reads.size())) == static_cast<int>(reads.size()));
        gzclose(g);
    }
    // How the pass over the file ends: 0 when it read every read, 1 when it ended the
    // process with one line that names the file, anything else otherwise.
    const auto pass = [&](const std::string& path) {
        const int status = exitStatusOf([&] {
            QueryTally tally(index);
            queryReads(cfg, {path}, index, tally);
            if (!(tally.sampleReads == others + 1 && tally.sampleHasKmer)) _exit(98);
        }, "cutreads.err");
        if (status != 1) return status < 0 ? 97 : status;
        std::ifstream in("cutreads.err", std::ios::binary);
        const std::string said((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const std::string head = "Error: " + path + ": ", tail = " (unreadable, truncated or corrupt file?)\n";
        return said.find(head) == 0 && said.size() > head.size() + tail.size() && said.find(tail) == said.size() - tail.size() ? 1 : 96;
    };
    assert(pass("cutreads.fa.gz") == 0);

    size_t bytes = 0;
    {
        std::ifstream in("cutreads.fa.gz", std::ios::binary);
        std::ofstream part("cutreads_part.fa.gz", std::ios::binary);
        part << in.rdbuf();
        bytes = static_cast<size_t>(part.tellp());
    }
    const bool tells = zlibTellsCutAtFullBuffer("cutreads.fa.gz");
    const std::vector<size_t> cuts = cutsAtFullBuffers("cutreads.fa.gz", bytes, 1 << 20, 2 << 20, 2, 8);
    assert(cuts.size() == 8 + 2 * 17);
    for (size_t n : cuts) {                                             // from the longest to the shortest
        assert(truncate("cutreads_part.fa.gz", static_cast<off_t>(n)) == 0);
        const int ended = pass("cutreads_part.fa.gz");
        assert(ended == 1 || !tells);
    }

#ifdef _OPENMP
    omp_set_num_threads(savedThreads);
#endif
    for (const char* f : {"cutreads.fa.gz", "cutreads_part.fa.gz", "cutreads.err", "cutreads_sketch.tsv"}) std::remove(f);
    std::cerr << "PASSED: Test a gzip read file cut where a read buffer fills is refused\n";
}

void testIndexDirectory() {
    std::cerr << "START: Test index directory against a search of all entries... \t";

    /*
    QueryIndex::find against a search of every signature entered: for any hash, the
    entries entered with it, in the order they have in the index, or nothing. The
    entries are given to the index sorted by hash, as the loader gives them, those of
    one hash in the order of the list they are taken from. The index answers from a
    directory over the hashes' top bits, so the cases put what that could get wrong
    beside random sets: no entry, one, two and three; sizes on either side of a power
    of two, where the number of buckets doubles; one k-mer entered three times and
    its reverse complement, another sequence with the same hash, which is all the
    index holds; 600 k-mers of which some are entered two to four times and some
    beside their reverse complement, shuffled; and 256 entries of which 60 have the
    top eight bits 0x00, 60 the bits 0xFF and 60 the bits 0x80, so that the first, the
    last and a middle bucket of the 256 are crowded where a bucket holds one entry on
    average, with the smallest and the largest hash entered twice. Asked for in each
    case: every hash entered; beside each, the hashes that differ from it in bit 0 or
    in bit 20, which pass the prefilter with it and fall into its bucket, the two
    hashes next to it, and the one that differs in the top bit; 0 and 2^64 - 1, the
    ends of the first and of the last bucket; and random hashes.
    */
    const unsigned k = 21;
    uint64_t x = 0x2545F4914F6CDD1Dull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    auto kmer = [&] {
        std::string s(k, 'A');
        const uint64_t r = next();
        for (unsigned i = 0; i < k; i++) s[i] = "ACGT"[(r >> (2 * i)) & 3];
        return s;
    };
    auto hashOf = [&](const std::string& s) { return NTC64(s.c_str(), k); };
    auto kmerIn = [&](unsigned bits, uint64_t top) {        // a k-mer whose hash has `top` in its `bits` highest bits
        for (;;) {
            std::string s = kmer();
            if (hashOf(s) >> (64 - bits) == top) return s;
        }
    };
    auto shuffle = [&](std::vector<std::string>& s) {
        for (size_t i = s.size(); i > 1; i--) std::swap(s[i - 1], s[next() % i]);
    };

    std::vector<std::vector<std::string>> cases;
    cases.push_back({});
    for (size_t n : {1, 2, 3, 255, 256, 257, 1000}) {
        std::vector<std::string> s;
        for (size_t i = 0; i < n; i++) s.push_back(kmer());
        cases.push_back(s);
    }
    {
        const std::string a = kmer();
        cases.push_back({a, revComp(a), a, a});
    }
    {
        std::vector<std::string> s;
        for (unsigned i = 0; i < 600; i++) {
            const std::string a = kmer();
            s.push_back(a);
            if (i % 8 == 0) for (unsigned c = 0; c < 1 + i % 3; c++) s.push_back(a);
            if (i % 5 == 0) s.push_back(revComp(a));
        }
        shuffle(s);
        cases.push_back(s);
    }
    {
        std::vector<std::string> s;
        for (uint64_t top : {0x00, 0xFF, 0x80})
            for (unsigned i = 0; i < 60; i++) s.push_back(kmerIn(8, top));
        s.push_back(kmerIn(12, 0x000));                     // sets the prefilter bit of hash 0
        s.push_back(kmerIn(12, 0xFFF));                     // and that of 2^64 - 1
        while (s.size() < 254) s.push_back(kmer());
        auto byHash = [&](const std::string& a, const std::string& b) { return hashOf(a) < hashOf(b); };
        s.push_back(*std::min_element(s.begin(), s.end(), byHash));
        s.push_back(*std::max_element(s.begin(), s.end(), byHash));
        shuffle(s);
        cases.push_back(s);
    }
    const size_t crowded = cases.size() - 1;

    size_t found = 0, turnedAway = 0;       // lookups answered with entries; absent hashes the prefilter let through
    for (size_t c = 0; c < cases.size(); c++) {
        const std::vector<std::string>& seqs = cases[c];
        const size_t n = seqs.size();
        QueryIndex index;
        std::vector<uint64_t> entered(n);
        auto slotOf = [](unsigned i) { return i % 3 ? i + 1000 : NO_SLOT; };
        std::vector<unsigned> order(n);
        for (unsigned i = 0; i < n; i++) {
            order[i] = i;
            entered[i] = hashOf(seqs[i]);
        }
        std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) { return entered[a] < entered[b]; });
        for (unsigned i : order) {
            index.entries.push_back({i, i, slotOf(i)});
            index.hashes.push_back(entered[i]);
        }
        index.finish();

        // The layout: the entries by hash and, within a hash, in the order given; a
        // bucket per entry, rounded up to a power of two; every entry in the
        // bucket of its hash.
        size_t buckets = 2;
        while (buckets < n) buckets <<= 1;
        assert(index.entries.size() == n && index.hashes.size() == n);
        assert(index.dir.size() == buckets + 1 && index.dir.front() == 0 && index.dir.back() == n);
        assert(uint64_t(1) << (64 - index.dirShift) == buckets);
        for (size_t b = 0; b < buckets; b++) assert(index.dir[b] <= index.dir[b + 1]);
        for (size_t i = 0; i < n; i++) {
            const QueryEntry& e = index.entries[i];
            assert(index.hashes[i] == entered[e.target]);
            if (i > 0) {
                const QueryEntry& before = index.entries[i - 1];
                assert(index.hashes[i - 1] < index.hashes[i] ||
                       (index.hashes[i - 1] == index.hashes[i] && before.target < e.target));
            }
            const size_t b = index.hashes[i] >> index.dirShift;
            assert(index.dir[b] <= i && i < index.dir[b + 1]);
        }
        if (c == crowded) {
            assert(n == 256 && buckets == 256);
            assert(index.dir[0x01] - index.dir[0x00] >= 62 && index.dir[0x81] - index.dir[0x80] >= 60 &&
                   index.dir[0x100] - index.dir[0xFF] >= 62);
            assert(index.hashes[0] == index.hashes[1] && index.hashes[n - 2] == index.hashes[n - 1]);
        }

        auto ask = [&](uint64_t h) {
            std::vector<unsigned> wanted;                   // the entries entered with this hash, in the list's order
            for (unsigned i = 0; i < n; i++) if (entered[i] == h) wanted.push_back(i);
            uint32_t count = 0;
            const QueryEntry* e = index.find(h, count);
            if (wanted.empty()) {
                assert(e == nullptr);
                const uint64_t b = h >> index.prefilterShift;
                if (index.prefilter[b >> 6] & (uint64_t(1) << (b & 63))) ++turnedAway;
                return;
            }
            assert(e != nullptr && count == wanted.size());
            assert(e >= index.entries.data() && e + count <= index.entries.data() + n);
            for (uint32_t j = 0; j < count; j++)
                assert(e[j].target == wanted[j] && e[j].slot == slotOf(wanted[j]) && e[j].seq == wanted[j]);
            ++found;
        };
        for (size_t i = 0; i < n; i++) {
            const uint64_t h = entered[i];
            for (uint64_t q : {h, h ^ 1, h ^ (uint64_t(1) << 20), h + 1, h - 1, h ^ (uint64_t(1) << 63)}) ask(q);
        }
        ask(0);
        ask(~uint64_t(0));
        for (unsigned i = 0; i < 5000; i++) ask(next());
    }
    // Every hash entered was found, and the directory turned away at least the two
    // hashes that share the prefilter bit of each.
    size_t entries = 0;
    for (const auto& seqs : cases) entries += seqs.size();
    assert(found >= entries && turnedAway >= 2 * entries);

    std::cerr << "PASSED: Test index directory against a search of all entries\n";
}

void testSignatureLog(QuerySketchConfig cfg) {
    std::cerr << "START: Test signature log and the reads behind its counts... \t";

    /*
    The log has a line per signature with a count, each with the number of reads of
    its reference. A reference without reads is passed over, its signatures not
    walked. First the writer alone, on a reference of each kind; a count without a
    read, which had a line with 0 reads, has none now. Then the rule that makes this
    the same log: a read pass leaves no count without a read. One read holds a
    signature of two references, so the second is counted after the first within the
    read; its name is empty, which is a read all the same; two reads have one name.
    Every read that holds a signature is in the sample twice, the nameless one as it
    is and the named one as its reverse complement: --solid counts a k-mer from its
    second sighting on, and a read seen once would leave it nothing to hold the rule
    on.
    */
    cfg.out = "out_querysketch_siglog.tsv";
    auto logLines = [&] {
        std::vector<std::string> lines;
        std::ifstream in("log_out_querysketch_siglog.tsv");
        std::string line;
        while (std::getline(in, line)) lines.push_back(line);
        if (lines.size() > 1) std::sort(lines.begin() + 1, lines.end());     // a map's order is not defined
        return lines;
    };
    {
        const std::vector<std::string> sketchRef = {"two_hit", "silent", "one_hit", "reads_only", "count_only", "beyond"};
        const std::vector<std::vector<std::pair<std::string, unsigned>>> refSigCount{
            {{"AAAC", 3}, {"AAAG", 0}, {"AAAT", 1}},        // two of its three signatures hit, on two reads
            {{"GGGA", 0}, {"GGGC", 0}},                     // nothing hit, no read
            {{"CCCA", 7}},                                  // after a reference that is passed over
            {{"TTTA", 0}},                                  // reads (of signatures without a counter) and no count
            {{"ACGT", 5}},                                  // a count and no read, which no read pass leaves
            {{"TGCA", 0}}};                                 // past the end of the read sets, no count
        const std::vector<std::unordered_set<std::string>> refRead{{"r1", "r2"}, {}, {"r3"}, {"r4"}, {}};
        {
            std::ofstream out("siglog_sketch.tsv");
            for (unsigned r = 0; r < sketchRef.size(); r++)
                for (const auto& sc : refSigCount[r]) out << sc.first << "\t" << r << "\t" << sketchRef[r] << "\t6\tc\t0\n";
        }
        SketchIndex ix;
        ix.open({{0u, "siglog_sketch.tsv"}}, "");
        ix.load(4, 1);
        SketchLevel& sketch = ix.levels[0];
        for (unsigned r = 0; r < sketchRef.size(); r++)
            for (uint32_t m = sketch.memberBegin[r]; m < sketch.memberBegin[r + 1]; m++)
                sketch.cnt[m] = refSigCount[r][m - sketch.memberBegin[r]].second;
        writeSignatureLog(cfg, ix, {}, refRead);
        std::remove("siglog_sketch.tsv");
        assert(logLines() == std::vector<std::string>({"ref\ttotal_reads\tsignature\tcount",
                                                        "one_hit\t1\tCCCA\t7", "two_hit\t2\tAAAC\t3", "two_hit\t2\tAAAT\t1"}));
    }

    const unsigned k = 21;
    const std::string a = randDNA(60, 7001), b = randDNA(60, 7002), c = randDNA(60, 7003);
    const std::vector<std::string> sketchRef = {"first_in_read", "second_in_read", "same_name", "unhit"};
    const std::vector<std::string> sig = {a.substr(5, k), a.substr(30, k), b.substr(10, k), randDNA(k, 7004)};
    {
        const std::string qual(60, 'I');
        std::ofstream out("siglog.fq");
        out << "@\n" << a << "\n+\n" << qual << "\n@\n" << a << "\n+\n" << qual << "\n"
            << "@same\n" << b << "\n+\n" << qual << "\n@same\n" << revComp(b) << "\n+\n" << qual << "\n"
            << "@other\n" << c << "\n+\n" << qual << "\n";
    }
    cfg.kmerLen = k;
    {
        std::ofstream out("siglog_sketch.tsv");
        for (unsigned r = 0; r < sig.size(); r++) out << sig[r] << "\t" << r << "\t" << sketchRef[r] << "\t4\tc\t0\n";
    }
    for (int solid : {0, 1}) {
        cfg.solid = solid;
        SketchIndex ix;
        ix.open({{0u, "siglog_sketch.tsv"}}, "");
        ix.load(k, 1);
        const SketchLevel& sketch = ix.levels[0];
        std::vector<unsigned> sketchCount(sig.size());
        std::vector<std::unordered_set<std::string>> refRead(sig.size());
        querySampleBatch(cfg, {"siglog.fq"}, ix, sketchCount, refRead);
        std::vector<unsigned> counted(sig.size());
        for (unsigned r = 0; r < sig.size(); r++) {
            counted[r] = sketch.cnt[sketch.memberBegin[r]];
            assert((counted[r] > 0) == !refRead[r].empty() && (sketchCount[r] > 0) == !refRead[r].empty());
        }
        // Without --solid both sightings of a signature are counted. With it the read
        // filter takes the first, or neither where it mistakes the first for a
        // repeat, which is not this test's: one at least is counted.
        for (unsigned r = 0; r < 3; r++) assert(solid ? counted[r] >= 1 : counted[r] == 2);
        assert(counted[3] == 0);
        if (!solid) assert(sketchCount == std::vector<unsigned>({2, 2, 2, 0}));
        assert(refRead[0] == std::unordered_set<std::string>({""}) && refRead[1] == refRead[0]);
        assert(refRead[2] == std::unordered_set<std::string>({"same"}) && refRead[3].empty());
        std::vector<size_t> sigsHit(sig.size()), sigsTotal(sig.size(), 1);
        for (unsigned r = 0; r < sig.size(); r++) sigsHit[r] = sketch.sigsHit(r);
        generateQueryResult(cfg, sketchCount, sketchRef, sigsHit, sigsTotal, refRead, cfg.out);
        writeSignatureLog(cfg, ix, {}, refRead);
        assert(logLines() == std::vector<std::string>({"ref\ttotal_reads\tsignature\tcount",
                                                        "first_in_read\t1\t" + sig[0] + "\t" + std::to_string(counted[0]),
                                                        "same_name\t1\t" + sig[2] + "\t" + std::to_string(counted[2]),
                                                        "second_in_read\t1\t" + sig[1] + "\t" + std::to_string(counted[1])}));
    }
    std::remove("siglog.fq");
    std::remove("siglog_sketch.tsv");
    std::remove(cfg.out.c_str());
    std::remove("log_out_querysketch_siglog.tsv");
    std::remove("logread_out_querysketch_siglog.tsv");

    std::cerr << "PASSED: Test signature log and the reads behind its counts\n";
}

// The read pass with --solid (queryReads with cfg.solid set, and the adjustment
// querySampleBatch makes after it). What it does is recorded here as it is: every
// k-mer of a read goes through the read filter first and is looked up in the index
// only when the filter already holds it, so a k-mer counts from its second
// sighting on; afterwards a reference with any hit gets one hit more, for the
// first sighting the filter took. A signature seen once counts nothing and its
// reference gets nothing back. A signature seen three times counts two, its
// reference three, and the read of the first sighting is not among the reference's
// reads. One hit is taken from every signature and one is given back to the
// reference, however many of its signatures were hit.
//
// The sample is one file of five reads, each holding one signature, or none,
// between sequence of its own; the second sighting of the signature seen three
// times is on the other strand. One file of five reads is one batch, which one
// thread of the team takes, so the tallies are the same on any number of threads.
// Over several batches the threads share the filter, the sighting that comes first
// follows the schedule, and the reads of a --solid query differ from run to run;
// nothing here holds that.
void testSolidReadPass(QuerySketchConfig cfg) {
    std::cerr << "START: Test read pass with --solid... \t";
    const unsigned k = 21;
    const std::string once = get_canonical(randDNA(k, 7001)), thrice = get_canonical(randDNA(k, 7002)),
                      never = get_canonical(randDNA(k, 7003));
    {
        std::ofstream sketch("solidpass_sketch.tsv");
        sketch << once << "\t0\tref0\t2\tc\t0\n" << thrice << "\t1\tref1\t2\tc\t0\n" << never << "\t1\tref1\t2\tc\t1\n";
        std::ofstream out("solidpass.fq");
        auto put = [&](const char* name, const std::string& sig, uint64_t seed, bool otherStrand) {
            std::string seq = randDNA(45, seed) + sig + randDNA(45, seed + 50);
            if (otherStrand) seq = revComp(seq);
            out << "@" << name << "\n" << seq << "\n+\n" << std::string(seq.size(), 'I') << "\n";
        };
        put("thrice_1", thrice, 7101, false);
        put("once_1", once, 7102, false);
        put("thrice_2", thrice, 7103, true);
        put("none_1", "", 7104, false);
        put("thrice_3", thrice, 7105, false);
    }
    cfg.kmerLen = k;
    cfg.dbfSize = 1 << 16;              // the read filter: 4 M bits for the 434 k-mers of the five reads, no false positive
    // The pass over the sample with the sketch loaded anew; `sigCount` gets the hits of once, thrice and never.
    auto pass = [&](int solid, std::vector<unsigned>& count, std::vector<uint32_t>& sigCount,
                    std::vector<std::unordered_set<std::string>>& reads) {
        QuerySketchConfig c = cfg;
        c.solid = solid;
        count.assign(2, 0);
        reads.assign(2, {});
        SketchIndex ix;
        ix.open({{0u, "solidpass_sketch.tsv"}}, "");
        ix.load(k, 1);
        querySampleBatch(c, {"solidpass.fq"}, ix, count, reads);
        const SketchLevel& sketch = ix.levels[0];
        assert(sketch.memberBegin == std::vector<uint32_t>({0, 1, 3}) && ix.signature(sketch.memberLine[1]) == thrice);
        sigCount = sketch.cnt;
    };
    auto check = [&]() {
        std::vector<unsigned> count;
        std::vector<uint32_t> sigCount;
        std::vector<std::unordered_set<std::string>> reads;
        pass(0, count, sigCount, reads);                    // without --solid every sighting counts
        assert(count == std::vector<unsigned>({1, 3}));
        assert(sigCount == std::vector<uint32_t>({1, 3, 0}));
        assert(reads[0] == std::unordered_set<std::string>({"once_1"}));
        assert(reads[1] == std::unordered_set<std::string>({"thrice_1", "thrice_2", "thrice_3"}));
        pass(1, count, sigCount, reads);
        assert(count == std::vector<unsigned>({0, 3}));     // nothing; two sightings and the one given back
        assert(sigCount == std::vector<uint32_t>({0, 2, 0}));
        assert(reads[0].empty());
        assert(reads[1] == std::unordered_set<std::string>({"thrice_2", "thrice_3"}));
    };
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    for (int threads : {1, 4}) {
        omp_set_num_threads(threads);
        check();
    }
    omp_set_num_threads(savedThreads);
#else
    check();
#endif
    std::remove("solidpass.fq");
    std::remove("solidpass_sketch.tsv");
    std::cerr << "PASSED: Test read pass with --solid\n";
}

// The flat query's breadth floor (generateQueryResult, --breadth): a reference that
// clears the hit and read thresholds is a call only when its hits are spread over
// its signatures as they would be were the genome present. Four references of
// 2 000 signatures each:
//   locus    2 000 hits on 20 signatures, 300 reads: one locus at depth. Breadth
//            20 / (2 000 (1 - e^-1)) = 0.016: withheld, named on stderr, and not
//            counted in the abundances of the rows that are reported.
//   present  2 000 hits on 1 000 signatures: 1 000 / 1 264 = 0.79, reported.
//   few      12 hits on 12 signatures, 5 reads: 12 / 11.96, reported. A call
//            carried by few reads is not held against the floor.
//   below    9 hits: under the hit threshold, no call and not named as withheld.
// With --breadth=0 `locus` is reported beside the others. The line on stderr names
// the floor that was applied. The floor is exclusive: a call exactly at it is
// reported.
void testFlatBreadthFloor(QuerySketchConfig cfg) {
    std::cerr << "START: Test flat breadth floor... \t";
    const std::vector<std::string> sketchRef = {"locus", "present", "few", "below"};
    const std::vector<unsigned> sketchCount = {2000, 2000, 12, 9};
    // hit[r] signatures of reference r with each[r] hits, the rest of its 2 000 without.
    const std::vector<unsigned> hit = {20, 1000, 12, 9}, each = {100, 2, 1, 1}, readsOf = {300, 400, 5, 9};
    const std::vector<size_t> sigsHit(hit.begin(), hit.end()), sigsTotal(4, 2000);
    std::vector<std::unordered_set<std::string>> refRead(4);
    for (unsigned r = 0; r < 4; r++) {
        for (unsigned i = 0; i < readsOf[r]; i++)
            refRead[r].insert("read_" + std::to_string(r) + "_" + std::to_string(i));
        assert(hit[r] * each[r] == sketchCount[r]);
    }
    cfg.sketchHit = 10;
    cfg.readCutoff = 2;
    cfg.abundanceCutoff = 0.0;
    cfg.out = "out_querysketch_flat_breadth.tsv";
    // The table as {reference: abundance}, and what the writer said on stderr, which
    // is given back to std::cerr so that the log of the suite keeps it.
    auto run = [&](double breadth, std::string& said) {
        QuerySketchConfig c = cfg;
        c.breadth = breadth;
        std::vector<unsigned> count = sketchCount;
        std::ostringstream captured;
        std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
        generateQueryResult(c, count, sketchRef, sigsHit, sigsTotal, refRead, c.out);
        std::cerr.rdbuf(was);
        said = captured.str();
        std::cerr << said;
        return readAbundances(c.out);
    };
    std::string said;
    QuerySketchConfig defaults;
    assert(defaults.breadth == 0.5);                        // the floor of a query that names none

    auto ab = run(defaults.breadth, said);
    assert(ab.size() == 2 && ab.count("present") && ab.count("few"));
    // 2 000 and 12 hits on 2 000 signatures each: 1 and 0.006 hits a signature.
    assert(std::abs(ab["present"] - 1.0 / 1.006) < 1e-5 && std::abs(ab["few"] - 0.006 / 1.006) < 1e-5);
    assert(said.find("1 call(s) withheld, hits confined to a few signatures "
                     "(breadth below 0.5; --breadth=0 to report them)") != std::string::npos);
    assert(said.find("  locus\tcount 2000\treads 300\tsigs_hit 20/2000\tbreadth 0.0158\n") != std::string::npos);
    for (const char* notWithheld : {"  present\t", "  few\t", "  below\t"})
        assert(said.find(notWithheld) == std::string::npos);

    // The floor named is the one applied: at 0.25 the same call is withheld, and the
    // line says 0.25, where the default and the tree query's floor are 0.5.
    assert(cfg.treeBreadth == 0.5);
    ab = run(0.25, said);
    assert(ab.size() == 2 && ab.count("present") && ab.count("few"));
    assert(said.find("1 call(s) withheld, hits confined to a few signatures "
                     "(breadth below 0.25; --breadth=0 to report them)") != std::string::npos);

    ab = run(0.0, said);
    assert(ab.size() == 3 && ab.count("locus") && ab.count("present") && ab.count("few"));
    assert(std::abs(ab["locus"] - 1.0 / 2.006) < 1e-5 && std::abs(ab["present"] - 1.0 / 2.006) < 1e-5);
    assert(said.empty());

    // At the floor and just above it: `present` with the floor set to its own ratio,
    // and to the next number after it.
    const double ratio = breadthRatio(2000, 1000, 2000);
    assert(ratio > 0.79 && ratio < 0.80);
    ab = run(ratio, said);
    assert(ab.size() == 2 && ab.count("present") && ab.count("few"));
    ab = run(std::nextafter(ratio, 1.0), said);
    assert(ab.size() == 1 && ab.count("few") && std::abs(ab["few"] - 1.0) < 1e-9);
    assert(said.find("2 call(s) withheld") != std::string::npos);
    assert(said.find("  present\tcount 2000\treads 400\tsigs_hit 1000/2000\tbreadth 0.791\n") != std::string::npos);

    std::remove(cfg.out.c_str());
    std::cerr << "PASSED: Test flat breadth floor\n";
}

// parallelSort, the sort of the index's lines (SketchIndex::load), gives what
// std::sort gives whatever the thread count: distinct (hash, position) keys have
// one sorted order. On two threads or more, from 262 144 keys up, it scatters the
// keys into 1 024 buckets by the top ten bits of the hash, every thread writing
// its share of the input into ranges of its own, and sorts the buckets side by
// side; otherwise it calls std::sort. 300 000 keys on 4 threads, of three kinds:
//   uniform   random hashes, as the signatures of an index have them;
//   repeats   one hash in four drawn from 1 000 values, so each of these stands
//             at about 75 positions: equal hashes come out in position order,
//             the order the load gives the lines of a k-mer that is a signature
//             at several levels of a tree;
//   lopsided  half the hashes in the first bucket, a quarter in the first four,
//             the rest in the lower half of the range: buckets of very unequal
//             sizes, half of them empty.
// And the first 299 999 uniform keys, which four threads do not share evenly. On
// one thread the uniform keys alone: there the function is std::sort.
// The buckets are reached only in a suite built with OpenMP. Without it this
// test compares std::sort with itself, on the uniform keys, and its last line
// says which of the two it was. Which path a call took is asserted, by where the
// sorted keys are: the buckets are filled in a second vector, which the function
// hands back in place of the caller's, and std::sort leaves the keys where they
// were. A threshold moved above 300 000 keys, or a suite that no longer reaches
// the buckets on four threads, fails here.
void testParallelSortPaths() {
    std::cerr << "START: Test parallelSort against std::sort... \t";
    using Keys = std::vector<std::pair<uint64_t, uint32_t>>;
    uint64_t x = 0x2545F4914F6CDD1Dull;
    auto next = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    const uint32_t n = 300000;
    std::vector<Keys> cases(3, Keys(n));
    for (uint32_t i = 0; i < n; i++) {
        const uint64_t u = next(), r = next(), l = next();
        cases[0][i] = {u, i};
        cases[1][i] = {i % 4 == 0 ? (r % 1000) * 0x9E3779B97F4A7C15ull : r, i};
        cases[2][i] = {i % 2 == 0 ? l >> 10 : i % 4 == 1 ? l >> 8 : l >> 1, i};
    }
    Keys uneven(cases[0].begin(), cases[0].end() - 1);
    cases.push_back(std::move(uneven));
    // The first `upTo` key sets, each against std::sort; `buckets` is the path the
    // calls have to take.
    auto check = [&](size_t upTo, bool buckets) {
        for (size_t c = 0; c < upTo; c++) {
            Keys expected = cases[c], sorted = cases[c];
            std::sort(expected.begin(), expected.end());
            const std::pair<uint64_t, uint32_t>* const before = sorted.data();
            parallelSort(sorted);
            assert(sorted == expected);
            assert((sorted.data() != before) == buckets);
        }
    };
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    omp_set_num_threads(1);
    check(1, false);
    omp_set_num_threads(4);
    assert(omp_get_max_threads() == 4);                     // the count parallelSort reads
    check(cases.size(), true);
    omp_set_num_threads(savedThreads);
    std::cerr << "PASSED: Test parallelSort against std::sort (buckets, 4 threads)\n";
#else
    check(1, false);
    std::cerr << "PASSED: Test parallelSort against std::sort (std::sort only: the suite is built without OpenMP)\n";
#endif
}

void testSketchLineSplit() {
    std::cerr << "START: Test the split of a sketch line... \t";

    /*
    splitSketchLine is where the query's readers of a sketch find the fields of a line
    (the build's own passes over the sketches it writes split by hand, GroupSketchUtil.hpp).
    A line as uniqsketch writes it gives its fields; the readers ask for six, seven or
    eight of them and judge a shorter line themselves, so the number found is what a
    malformed line is told by: a line cut inside a field or after one, an empty line,
    a line of blanks, a line with one field. A run of blanks separates as one tab
    does, blanks before the first field and after the last are passed over, and any
    other byte (a carriage return, a NUL, a byte above 127) is part of its field.
    Nothing at the line's end or after it is read: the lines here lie in a buffer
    that goes on with a field of another line.
    */
    auto split = [](const std::string& text, size_t want) {
        const std::string buffer = text + "\tNEXT\tLINE";            // what follows the line in its buffer
        SketchField field[SKETCH_COLUMNS];
        const size_t n = splitSketchLine(buffer.data(), buffer.data() + text.size(), want, field);
        assert(n <= want);
        std::vector<std::string> got;
        for (size_t i = 0; i < n; i++) {
            assert(field[i].begin >= buffer.data() && field[i].end <= buffer.data() + text.size());
            assert(field[i].size() == static_cast<size_t>(field[i].end - field[i].begin) && field[i].size() > 0);
            got.emplace_back(field[i].begin, field[i].end);
        }
        return got;
    };
    typedef std::vector<std::string> Fields;
    const std::string leaf = "ACGTACGTAC\t3\tref_three\t8\tcontig_1\t157342";
    const Fields six = {"ACGTACGTAC", "3", "ref_three", "8", "contig_1", "157342"};
    Fields seven = six, eight = six;
    seven.push_back("0,4,7");
    eight.push_back("-");
    eight.push_back("cluster_L1_ref");
    assert(SKETCH_SEQ == 0 && SKETCH_REF_ID == 1 && SKETCH_REF_NAME == 2 && SKETCH_NUM_REF == 3 && SKETCH_CONTIG == 4 &&
           SKETCH_POS == 5 && SKETCH_CARRIERS == 6 && SKETCH_NODE == 7 && SKETCH_COLUMNS == 8);

    // The three kinds of line, each asked for its fields, for fewer and for more.
    assert(split(leaf, 6) == six && split(leaf, 7) == six && split(leaf, 8) == six);
    assert(split(leaf + "\t0,4,7", 7) == seven && split(leaf + "\t0,4,7", 6) == six && split(leaf + "\t0,4,7", 8) == seven);
    assert(split(leaf + "\t-\tcluster_L1_ref", 8) == eight && split(leaf + "\t-\tcluster_L1_ref", 6) == six);
    assert(split(leaf, 2) == Fields({"ACGTACGTAC", "3"}) && split(leaf, 0).empty());

    // Lines that are cut or empty: the number of fields says so.
    assert(split("", 6).empty() && split("\t", 6).empty() && split(" \t \t", 6).empty());
    assert(split("ACGTACGTAC", 6) == Fields({"ACGTACGTAC"}));
    assert(split("ACGTACGTAC\t3\tref_three\t8\tcontig_1", 6).size() == 5);
    assert(split("ACGTACGTAC\t3\tref_three\t8\tcontig_1\t", 6).size() == 5);
    assert(split("ACGTAC", 6) == Fields({"ACGTAC"}) && split(leaf.substr(0, 12), 6) == Fields({"ACGTACGTAC", "3"}));
    assert(split(leaf + "\t-", 8).size() == 7);                       // a within-group line without its node

    // Blanks: runs, spaces, before the first field and after the last.
    assert(split("ACGTACGTAC\t\t3 ref_three \t 8\tcontig_1  157342", 6) == six);
    assert(split(" \t" + leaf, 6) == six && split(leaf + "\t", 6) == six && split(leaf + " \t ", 7) == six);
    assert(split(leaf + "\t\t0,4,7\t", 7) == seven);

    // Any other byte belongs to its field.
    assert(split(leaf + "\r", 6).back() == "157342\r" && split(leaf + "\t-\r", 7).back() == "-\r");
    assert(split(std::string("AC\0GT\t3", 7), 6) == Fields({std::string("AC\0GT", 5), "3"}));
    assert(split("\xef\xbb\xbf" + leaf, 6).front() == "\xef\xbb\xbf" "ACGTACGTAC");
    assert(split("ACGT\vAC\t3\n4", 6) == Fields({"ACGT\vAC", "3\n4"}));

    // A field of more than sixteen bytes is ended by a search for the next tab and for a
    // space before it: any text of tabs, spaces and letters, of any length, gives the
    // fields a byte-by-byte split gives.
    uint64_t x = 0x243F6A8885A308D3ull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    size_t longFields = 0;
    for (int rep = 0; rep < 20000; rep++) {
        std::string text(next() % 160, 'A');
        const unsigned blanks = 2 + next() % 60;                       // one byte in `blanks` is a tab or a space
        for (char& c : text) {
            const uint64_t r = next();
            c = r % blanks == 0 ? '\t' : r % blanks == 1 ? ' ' : "ACGT0123456789,-"[(r >> 8) % 16];
        }
        Fields byByte;
        for (size_t i = 0; i < text.size();) {
            while (i < text.size() && (text[i] == '\t' || text[i] == ' ')) ++i;
            size_t b = i;
            while (i < text.size() && text[i] != '\t' && text[i] != ' ') ++i;
            if (i > b) byByte.push_back(text.substr(b, i - b));
        }
        for (const std::string& f : byByte) longFields += f.size() > 16;
        for (size_t want : {size_t(1), size_t(6), size_t(7), size_t(8)}) {
            Fields expect(byByte.begin(), byByte.begin() + std::min(want, byByte.size()));
            assert(split(text, want) == expect);
        }
    }
    assert(longFields > 5000);

    std::cerr << "PASSED: Test the split of a sketch line\n";
}

void testSketchLineNumbers() {
    std::cerr << "START: Test the numbers and the carriers of a sketch line... \t";

    /*
    The loader of the index takes a number of a line (reference id, number of
    references, position) from sketchNumber and a carrier list from
    forEachSketchCarrier, and takes nothing that uniqsketch does not write: digits
    alone, of a value that fits 32 bits; `-` alone for no carrier, or such numbers
    separated by single commas. What strtoul took and these refuse: a sign, white
    space before the digits, a value too large (which became the largest), and for a
    list everything after its first byte that is no digit.
    */
    auto number = [](const std::string& text, uint32_t& out) {
        const std::string buffer = text + "9,9";                        // what follows the field is not read
        return sketchNumber({buffer.data(), buffer.data() + text.size()}, out);
    };
    uint32_t v = 77;
    assert(number("0", v) && v == 0);
    assert(number("7", v) && v == 7);
    assert(number("157342", v) && v == 157342);
    assert(number("4294967295", v) && v == 4294967295u);
    assert(number("007", v) && v == 7);
    assert(number("0000000001", v) && v == 1);                          // ten digits, the most a number has
    v = 77;
    for (const char* bad : {"", "4294967296", "99999999999", "18446744073709551616", "-1", "+1", "1x", "x7", "1.0", "1e3", "1\r",
                            "\r1", "1,2", "-", "0x10", "\xef\xbb\xbf" "1", "00000000001", "00000000000"})   // eleven digits, whatever their value
        assert(!number(bad, v) && v == 77);

    auto carriers = [](const std::string& text, std::vector<uint32_t>& ids) {
        const std::string buffer = text + ",9";
        ids.clear();
        return forEachSketchCarrier({buffer.data(), buffer.data() + text.size()}, [&](uint32_t id) { ids.push_back(id); });
    };
    typedef std::vector<uint32_t> Ids;
    Ids ids;
    assert(carriers("-", ids) && ids.empty());
    assert(carriers("5", ids) && ids == Ids({5}));
    assert(carriers("0,4,7", ids) && ids == Ids({0, 4, 7}));
    assert(carriers("7,2,2,4294967295,0", ids) && ids == Ids({7, 2, 2, 4294967295u, 0}));      // any order, repeats
    assert(carriers("0012", ids) && ids == Ids({12}));
    assert(carriers("0000000003,5", ids) && ids == Ids({3, 5}));        // ten digits
    // Lists that are not: the ids before the first byte that does not fit are handed over, and no more.
    assert(!carriers("3,x,5", ids) && ids == Ids({3}));
    assert(!carriers("3,,5", ids) && ids == Ids({3}));
    assert(!carriers("3,5,", ids) && ids == Ids({3, 5}));
    assert(!carriers(",3", ids) && ids.empty());
    assert(!carriers("", ids) && ids.empty());
    assert(!carriers("--", ids) && ids.empty());
    assert(!carriers("-3", ids) && ids.empty());
    assert(!carriers("-,3", ids) && ids.empty());
    assert(!carriers("3,-", ids) && ids == Ids({3}));
    assert(!carriers("3,5\r", ids) && ids == Ids({3}));
    assert(!carriers("-\r", ids) && ids.empty());
    assert(!carriers("3,4294967296", ids) && ids == Ids({3}));
    assert(!carriers("00000000003", ids) && ids.empty());               // eleven digits, whatever their value
    assert(!carriers("5,00000000003,7", ids) && ids == Ids({5}));
    assert(!carriers("3;5", ids) && ids.empty());

    // A list as the index holds it (appendCarrier, forEachCarrier): any ids come back, in their order.
    uint64_t x = 0x9E3779B97F4A7C15ull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    std::vector<uint8_t> bytes;
    std::vector<Ids> lists;
    std::vector<size_t> begin;
    for (int rep = 0; rep < 2000; rep++) {
        Ids list(next() % 40);
        uint32_t id = 0;
        for (uint32_t& c : list) {
            const uint64_t r = next();
            id = r % 5 == 0 ? static_cast<uint32_t>(r >> 16) : r % 5 == 1 ? id : id + static_cast<uint32_t>((r >> 8) % 300);
            c = id;
        }
        if (rep == 7) list = {4294967295u, 0, 4294967295u, 1, 2147483648u, 2147483647u};
        begin.push_back(bytes.size());
        uint32_t before = 0;
        for (uint32_t c : list) appendCarrier(bytes, c, before);
        lists.push_back(list);
    }
    begin.push_back(bytes.size());
    size_t ascendingBytes = 0, ascendingIds = 0;
    for (size_t i = 0; i < lists.size(); i++) {
        Ids back;
        forEachCarrier(bytes.data() + begin[i], bytes.data() + begin[i + 1], [&](uint32_t id) { back.push_back(id); return true; });
        assert(back == lists[i]);
        Ids firstTwo;
        forEachCarrier(bytes.data() + begin[i], bytes.data() + begin[i + 1], [&](uint32_t id) { firstTwo.push_back(id); return firstTwo.size() < 2; });
        assert(firstTwo == Ids(lists[i].begin(), lists[i].begin() + std::min<size_t>(2, lists[i].size())));
        if (std::is_sorted(lists[i].begin(), lists[i].end()) && !lists[i].empty() && lists[i].back() < 20000) {
            ascendingBytes += begin[i + 1] - begin[i];
            ascendingIds += lists[i].size();
        }
    }
    // An ascending list of leaf ids takes a byte or two an id.
    assert(ascendingIds > 100 && ascendingBytes <= 2 * ascendingIds);

    std::cerr << "PASSED: Test the numbers and the carriers of a sketch line\n";
}

void testPackedKmers() {
    std::cerr << "START: Test packed k-mers against kmerMatches... \t";

    /*
    The index holds a signature two bits a base, and a hash hit is confirmed against
    that form (packedKmerMatches) where it was confirmed against the signature's
    string (kmerMatches). The two must agree for every read k-mer: the signature, its
    reverse complement, either in lower or mixed case, one base changed at any
    position, a character that is no base. A packed k-mer gives its text back in
    upper case, says when a letter was in lower case, and is not one when a
    character is none of the four bases; equal k-mers pack to equal words whatever
    the case, so that two lines are compared by their words.
    */
    uint64_t x = 0x2545F4914F6CDD1Dull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    size_t agreed = 0;
    for (unsigned k : {1u, 2u, 21u, 31u, 32u, 33u, 63u, 64u, 65u, 81u, 96u, 97u, 127u}) {
        assert(packedKmerWords(k) == (k + 31) / 32);
        const unsigned words = packedKmerWords(k);
        for (int rep = 0; rep < 60; rep++) {
            std::string sig(k, 'A');
            for (char& c : sig) c = "ACGT"[next() & 3];
            std::vector<uint64_t> packed(words + 1, ~uint64_t(0));
            assert(packKmer(sig.data(), k, packed.data()) == 0 && packed[words] == ~uint64_t(0));
            assert(unpackKmer(packed.data(), k) == sig);
            if (k % 32) assert(packed[words - 1] >> (2 * (k % 32)) == 0);       // the bits past the k-mer are zero
            std::string lower = sig, mixed = sig;
            for (char& c : lower) c = static_cast<char>(c | 0x20);
            for (size_t i = 0; i < k; i += 2) mixed[i] = static_cast<char>(mixed[i] | 0x20);
            std::vector<uint64_t> again(words);
            assert(packKmer(lower.data(), k, again.data()) == 1 && std::equal(again.begin(), again.end(), packed.begin()));
            assert(packKmer(mixed.data(), k, again.data()) == 1 && std::equal(again.begin(), again.end(), packed.begin()));
            for (char other : {'N', 'n', 'U', '-', '\t', '\0', '\x04', '\xff'}) {
                std::string bad = sig;
                bad[next() % k] = other;
                assert(packKmer(bad.data(), k, again.data()) == -1);
            }

            std::string lowerRc = revComp(sig);
            for (char& c : lowerRc) c = static_cast<char>(c | 0x20);
            std::vector<std::string> reads = {sig, revComp(sig), lower, mixed, lowerRc};
            for (int m = 0; m < 12; m++) {                                      // one base changed, in both orientations
                std::string r = m % 2 ? revComp(sig) : sig;
                const size_t at = m < 2 ? 0 : m < 4 ? k - 1 : next() % k;
                r[at] = "ACGTacgtN-"[next() % 10];
                reads.push_back(r);
            }
            for (int m = 0; m < 4; m++) {                                       // another k-mer altogether
                std::string r(k, 'A');
                for (char& c : r) c = "ACGTacgtNX\x04"[next() % 11];
                reads.push_back(r);
            }
            for (const std::string& r : reads) {
                const std::string read = "GG" + r + "TT";                       // the k-mer lies inside a read
                assert(packedKmerMatches(read.data() + 2, packed.data(), k) == kmerMatches(read.data() + 2, sig));
                ++agreed;
            }
            assert(packedKmerMatches(sig.data(), packed.data(), k) && packedKmerMatches(lowerRc.data(), packed.data(), k));
        }
    }
    assert(agreed > 15000);

    std::cerr << "PASSED: Test packed k-mers against kmerMatches\n";
}

// The loaders the query's index replaced, as they stood in QuerySketchUtil.hpp and
// GroupSketchUtil.hpp when it did, and the log writer that walked their maps: the
// reference testSketchIndex holds the index to. No tool calls them.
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
 * Load sketch_group.tsv. Returns an empty vector when the file is absent. Lines
 * with fewer than the eight fields (splitSketchLine) are skipped, as the
 * stream-based parser this replaced skipped them (an istringstream per line cost
 * 0.4 s on 200 k lines).
 */
inline std::vector<GroupSignature> loadGroupSketch(const std::string& path, unsigned threads = 1,
                                                   uint64_t minChunk = 64u << 20) {
    std::vector<GroupSignature> out;
    std::ifstream probe(path, std::ios::binary | std::ios::ate);
    if (!probe) return out;
    const uint64_t size = static_cast<uint64_t>(probe.tellg());
    probe.close();
    if (size == 0) return out;
    // Parsed in byte ranges side by side, each range taking the lines that start in
    // it, and the pieces joined in file order, so the result is the one a single
    // pass gives (the order numbers the signatures' targets). On the 5 493-genome
    // index the file is 2.7 GB and 5.6 M lines, 11 s in one pass. `minChunk` is the
    // smallest range worth a thread (tests lower it).
    const unsigned chunks = static_cast<unsigned>(std::max<uint64_t>(1, std::min<uint64_t>(std::max(threads, 1u), size / minChunk + 1)));
    std::vector<std::vector<GroupSignature>> part(chunks);
    #pragma omp parallel for schedule(dynamic) num_threads(static_cast<int>(chunks))
    for (unsigned c = 0; c < chunks; c++) {
        const uint64_t begin = size * c / chunks, end = size * (c + 1) / chunks;
        std::ifstream in(path, std::ios::binary);
        uint64_t pos = begin;
        if (begin > 0) {
            // A line that starts before the range belongs to the previous one.
            in.seekg(static_cast<std::streamoff>(begin - 1));
            if (in.get() != '\n') {
                std::string skip;
                std::getline(in, skip);
                pos += skip.size() + 1;
            }
        }
        std::string line;
        SketchField f[SKETCH_COLUMNS];
        while (pos < end && std::getline(in, line)) {
            pos += line.size() + 1;
            // The fields point into the line, whose terminator ends the last of
            // them for strtoul.
            if (splitSketchLine(line.c_str(), line.c_str() + line.size(), SKETCH_COLUMNS, f) < SKETCH_COLUMNS) continue;
            GroupSignature g;
            g.seq.assign(f[SKETCH_SEQ].begin, f[SKETCH_SEQ].end);
            g.refId = static_cast<unsigned>(std::strtoul(f[SKETCH_REF_ID].begin, nullptr, 10));
            g.refName.assign(f[SKETCH_REF_NAME].begin, f[SKETCH_REF_NAME].end);
            g.contig.assign(f[SKETCH_CONTIG].begin, f[SKETCH_CONTIG].end);
            g.pos = static_cast<unsigned>(std::strtoul(f[SKETCH_POS].begin, nullptr, 10));
            if (*f[SKETCH_CARRIERS].begin != '-') {
                const char* p = f[SKETCH_CARRIERS].begin;
                const char* e = f[SKETCH_CARRIERS].end;
                while (p < e) {
                    char* q = nullptr;
                    unsigned long v = std::strtoul(p, &q, 10);
                    if (q == p) break;
                    g.carriers.push_back(static_cast<unsigned>(v));
                    p = (q < e && *q == ',') ? q + 1 : q;
                }
            }
            g.node.assign(f[SKETCH_NODE].begin, f[SKETCH_NODE].end);
            part[c].push_back(std::move(g));
        }
    }
    size_t total = 0;
    for (const auto& v : part) total += v.size();
    out.reserve(total);
    for (auto& v : part) {
        for (auto& g : v) out.push_back(std::move(g));
        v = {};
    }
    return out;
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

void testSketchIndex(QuerySketchConfig cfg) {
    std::cerr << "START: Test the index as arrays against the map loaders... \t";

    /*
    The query holds its index as arrays (SketchIndex) where it held the maps of
    loadSketch and the structs of loadGroupSketch. Everything the query reads of the
    index is held to those loaders here, on an index of two coarse levels, a leaf
    sketch and a within-group sketch that holds each case the maps resolve by "the
    first line wins", and the lines a build does not write and the loaders take.
    In one thing the index is not held to the maps: above the last level a k-mer
    that two nodes list is a signature of the first alone, where the second's map
    kept it as one that no read could hit (SketchLevel).
      level 0: a k-mer listed by two nodes, the carriers on the second line only (the
               first node owns it and has it as a signature, the second has not, it
               is carried), and listed again by the second node; the same k-mer
               with the carriers on the first line only, and with another list on
               each line (the first list is the one); a k-mer one node lists twice;
               carriers on every third line, in any order, with repeats and the
               largest id; a k-mer again in lower case and again in mixed case (three
               signatures, as three keys of a map are) and one that occurs in lower
               case only, carried; a k-mer and its reverse complement, which have one
               hash and are two signatures;
      level 1: lines of six columns among lines of seven; a carried level-0 k-mer
               again, once carried and once not; a k-mer listed by two nodes;
      leaves:  a leaf without a line (it has a number and no name); a leaf whose
               last line has another name than its other lines (the last is its
               name); a k-mer that is also a level-0 signature; a k-mer two leaves
               list; a k-mer in lower case; a line that begins with a blank, one
               with two tabs in a row and one after its last field; ninety lines
               of the first leaf among the last of the sketch, a third of them
               lines it has already (in a later byte range of the map loader,
               whose map of that range they were put into all the same, and whose
               order they are part of);
      group:   a first line that names 40 000 carriers, longer than the block the
               first line of a sketch is read in; a k-mer that is a leaf signature
               (dropped); a leaf signature in lower case (not dropped); a k-mer
               listed twice (the first can be admitted); a k-mer and its reverse
               complement (two k-mers of one hash: neither answers to the other); a
               k-mer that is a carried level-0 and a plain level-1 signature; a leaf
               with a line of another name after other leaves' lines (the name on
               its first line is the one).
    The index is loaded on one thread with one range a file and with ranges of a few
    lines, of half and of a quarter of the leaf sketch, at thread counts for which
    the map loader read the leaf sketch in one to twelve byte ranges. The leaf sketch is made so that its middle byte is the first of a line:
    the second of two ranges of the map loader then begins with a line, and with it
    read in two halves or four quarters a range of the map loader begins where a
    range of this loader does. It must give: the names; each reference's signatures
    and their number (those the seq -> ref map gives it above the last level, those
    of its own map in the last); the owner of every k-mer; the carried signatures with their
    carriers; above the last level the leaves that hold the k-mer of a line that is no
    signature of its node; the within-group signatures with theirs, which are dropped and which
    is the first of its k-mer; the targets; what a k-mer finds in the query index;
    the signature loci; the order of a leaf's signatures in the log_ file, and that
    file. Then the leaf sketch and a level sketch as the one sketch of a flat query.
    */
    const unsigned k = 21;
    const unsigned nLeaves = 8;
    std::vector<std::string> s;
    for (unsigned i = 0; i < 6000; i++) s.push_back(randDNA(k, 70000 + i));
    auto lowerCase = [](std::string t) { for (char& c : t) c = static_cast<char>(c | 0x20); return t; };
    auto mixedCase = [](std::string t) { for (size_t i = 0; i < t.size(); i += 2) t[i] = static_cast<char>(t[i] | 0x20); return t; };
    auto carriersOf = [](unsigned i) {
        if (i == 300) return std::string("7,2,2,4294967295,0,5,5,1,6,3,4,4,0,7,1,3,6,2,5,0");
        if (i == 5000) {
            std::string list;
            for (unsigned j = 0; j < 40000; j++) list += (j ? "," : "") + std::to_string(j * 5 % 8);
            return list;
        }
        return std::to_string((i + 1) % 8) + "," + std::to_string((i + 3) % 8);
    };
    {
        std::ofstream out("flat_level_0.tsv");
        for (unsigned i = 0; i < 1500; i++) {
            const unsigned ref = i / 300;
            const std::string seq = i == 1200 || i == 1201 ? s[10] : i == 1499 ? s[9] : i == 1203 ? s[12] : i == 20 ? s[5] :
                                    i == 700 ? lowerCase(s[30]) : i == 701 ? mixedCase(s[30]) : i == 702 ? lowerCase(s[702]) :
                                    i == 41 ? revComp(s[40]) : s[i];
            out << seq << "\t" << ref << "\tnode" << ref << "\t5\tcontig" << (i % 3) << "\t" << i * 7
                << "\t" << (i % 3 == 0 ? carriersOf(i) : std::string("-")) << "\n";
        }
    }
    {
        std::ofstream out("flat_level_1.tsv");
        for (unsigned i = 1500; i < 3000; i++) {
            const unsigned ref = (i - 1500) / 250;
            const std::string& seq = i == 1600 ? s[30] : i == 1601 ? s[33] : i == 2900 ? s[1510] : s[i];
            out << seq << "\t" << ref << "\tclade" << ref << "\t6\tctg\t" << i;
            if (i % 5 == 0) out << "\t" << carriersOf(i);
            out << "\n";
        }
    }
    // The leaf sketch, its last contig name lengthened until the file's middle byte is the first of a line, at an
    // even offset: half of the file and each quarter of it are then whole numbers of bytes.
    uint64_t leafBytes = 0;
    {
        auto leafText = [&](size_t pad, std::vector<size_t>* starts) {
            std::string text;
            for (unsigned i = 3000; i < 5000; i++) {
                const bool late = i >= 4900 && i < 4990;                // lines of leaf 0 among the last of the sketch
                const unsigned ref = i == 3300 || late ? 0 : (i - 3000) / 250;
                if ((i - 3000) / 250 == 5) continue;
                const std::string seq = i == 3100 ? s[40] : i == 3300 ? s[3260] : i == 3301 ? lowerCase(s[3301]) :
                                        late && i % 3 == 0 ? s[3000 + (i - 4900)] : s[i];
                if (starts) starts->push_back(text.size());
                text += (i == 3400 ? " " : "") + seq + (i == 3401 ? "\t\t" : "\t") + std::to_string(ref) + "\tleaf" + std::to_string(ref) +
                        (i == 3999 ? "_last" : "") + "\t" + std::to_string(nLeaves) + "\tcontig" + std::to_string(i % 4) +
                        (i == 4999 ? std::string(pad, 'x') : std::string()) + "\t" + std::to_string((i * 131) % 50000) +
                        (i == 3402 ? "\t" : "") + "\n";
            }
            return text;
        };
        std::vector<size_t> starts;
        const size_t bytes = leafText(0, &starts).size();
        size_t middle = 0;
        for (size_t start : starts)
            if (start % 2 == 0 && 2 * start >= bytes) { middle = start; break; }
        assert(middle > 0 && middle < starts.back());
        const std::string text = leafText(2 * middle - bytes, nullptr);
        assert(text.size() == 2 * middle && text.size() % 4 == 0 && text[middle - 1] == '\n');
        std::ofstream out("flat_leaf.tsv", std::ios::binary);
        out << text;
        leafBytes = text.size();
    }
    // The within-group sketch; `numRef` is the number of references its lines name, and `more` a line after the others.
    auto writeGroup = [&](const std::string& path, unsigned numRef, const std::string& more) {
        std::ofstream out(path);
        for (unsigned i = 5000; i < 6000; i++) {
            const unsigned ref = i == 5900 ? 1 : (i - 5000) / 125;
            const std::string seq = i == 5100 ? s[3200] : i == 5200 ? s[5010] : i == 5400 ? s[33] : i == 5500 ? lowerCase(s[3210]) :
                                    i == 5021 ? revComp(s[5020]) : s[i];
            out << seq << "\t" << ref << "\tleaf" << ref << (i == 5900 ? "_again" : "") << "\t" << numRef
                << "\tcontig" << (i % 2) << "\t" << (i * 17) % 50000
                << "\t" << (i % 4 == 0 && i != 5000 ? std::string("-") : carriersOf(i)) << "\tgroup" << ref / 2 << "\n";
        }
        out << more;
    };
    writeGroup("flat_group.tsv", nLeaves, "");
    const std::vector<std::pair<unsigned, std::string>> paths = {
        {0, "flat_level_0.tsv"}, {1, "flat_level_1.tsv"}, {2, "flat_leaf.tsv"}};
    const size_t nLevels = paths.size();
    struct Maps {
        SketchHash hash;
        std::vector<std::string> ref;
        std::vector<SketchHash> sig;
        std::unordered_map<std::string, std::vector<unsigned>> carriers;
        SignaturePositions pos;
    };
    // The map loader on a sketch, as the query called it: on `threads` threads of its own, in ranges of `minChunk` bytes or more.
    auto mapLoad = [&](size_t li, bool leaf, unsigned threads, uint64_t minChunk, Maps& L) {
        QuerySketchConfig c = cfg;
        loadSketch(c, paths[li].second, L.hash, L.ref, L.sig, leaf ? nullptr : &L.carriers, threads, leaf ? &L.pos : nullptr, minChunk);
        assert(c.kmerLen == k);
    };
    std::vector<Maps> maps(nLevels);
    for (size_t li = 0; li < nLevels; li++) mapLoad(li, li + 1 == nLevels, 1, uint64_t(32) << 20, maps[li]);
    const SketchHash& leafHash = maps.back().hash;
    const std::vector<GroupSignature> groups = loadGroupSketch("flat_group.tsv");
    assert(groups.size() == 1000 && maps[0].hash.size() == 1495 && maps[2].ref[5].empty() && maps[2].sig[0].size() == 251 + 60);
    assert(maps[2].ref[3] == "leaf3_last" && groups[900].refName == "leaf1_again" && groups[900].refId == 1);
    assert(maps[0].carriers.at(s[12]) == std::vector<unsigned>({5, 7}) && maps[0].carriers.count(s[10]) == 1);
    assert(maps[0].hash.at(lowerCase(s[30])) == 2 && maps[0].hash.at(mixedCase(s[30])) == 2 && maps[0].hash.at(s[30]) == 0);
    assert(maps[0].carriers.count(lowerCase(s[702])) == 1 && maps[0].sig[4].count(s[10]) == 1 && maps[0].sig[4].size() == 299);
    assert(maps[0].hash.at(revComp(s[40])) == 0 && NTC64(s[40].c_str(), k) == NTC64(revComp(s[40]).c_str(), k));
    assert(groups[0].carriers.size() == 40000 && groups[21].seq == revComp(s[5020]));
    std::unordered_map<std::string, std::vector<unsigned>> groupsOf;
    std::set<std::string> everySeq;
    for (unsigned g = 0; g < groups.size(); g++) { groupsOf[groups[g].seq].push_back(g); everySeq.insert(groups[g].seq); }
    for (const Maps& L : maps) for (const auto& kv : L.hash) everySeq.insert(kv.first);
    auto fileBytes = [](const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    };

    // The four sketches once more, every line of them ended with CR LF.
    std::vector<std::pair<unsigned, std::string>> crlfPaths = paths;
    for (auto& path : crlfPaths) path.second.insert(5, "crlf_");
    for (size_t f = 0; f <= nLevels; f++) {
        std::string text = fileBytes(f < nLevels ? paths[f].second : "flat_group.tsv");
        for (size_t at = 0; (at = text.find('\n', at)) != std::string::npos; at += 2) text.insert(at, 1, '\r');
        std::ofstream out(f < nLevels ? crlfPaths[f].second : "flat_crlf_group.tsv", std::ios::binary);
        out << text;
    }
    // Do two loads hold one index? Everything a query reads of it, but what follows the bytes of the files:
    // their sizes, and the lines at which the map loader's byte ranges of the leaf sketch began.
    auto sameIndex = [](const SketchIndex& a, const SketchIndex& b) {
        bool same = a.kmerLen == b.kmerLen && a.levels.size() == b.levels.size();
        for (size_t li = 0; same && li < a.levels.size(); li++) {
            const SketchLevel& x = a.levels[li];
            const SketchLevel& y = b.levels[li];
            same = x.level == y.level && x.kmerLen == y.kmerLen && x.numRef == y.numRef && x.ref == y.ref &&
                   x.memberBegin == y.memberBegin && x.memberLine == y.memberLine && x.cnt == y.cnt && x.dead == y.dead &&
                   x.live == y.live && x.distinct == y.distinct && x.targetBase == y.targetBase && x.slotBase == y.slotBase &&
                   x.lineBase == y.lineBase && x.lines == y.lines && x.cededBegin == y.cededBegin && x.cededLeaf == y.cededLeaf &&
                   x.cededLines == y.cededLines;
        }
        same = same && a.kmers == b.kmers && a.lineFlag == b.lineFlag && a.rawLine == b.rawLine && a.rawText == b.rawText &&
               a.refLineBegin == b.refLineBegin && a.refLine == b.refLine && a.leafContig == b.leafContig && a.leafPos == b.leafPos;
        same = same && a.groupFound == b.groupFound && a.groupNumRef == b.groupNumRef && a.groupLineBase == b.groupLineBase &&
               a.groups == b.groups && a.groupRef == b.groupRef && a.groupPos == b.groupPos && a.groupContig == b.groupContig &&
               a.groupFirst == b.groupFirst && a.groupListBegin == b.groupListBegin && a.groupLists == b.groupLists &&
               a.groupRefName == b.groupRefName && a.groupBase == b.groupBase;
        same = same && a.levelLists == b.levelLists && a.carriedBase == b.carriedBase && a.carried.size() == b.carried.size();
        for (size_t j = 0; same && j < a.carried.size(); j++) {
            const SketchIndex::Carried& x = a.carried[j];
            const SketchIndex::Carried& y = b.carried[j];
            same = x.level == y.level && x.ref == y.ref && x.member == y.member && x.listBegin == y.listBegin && x.listEnd == y.listEnd;
        }
        const QueryIndex& p = a.index;
        const QueryIndex& q = b.index;
        same = same && p.hashes == q.hashes && p.dir == q.dir && p.dirShift == q.dirShift && p.prefilter == q.prefilter &&
               p.prefilterShift == q.prefilterShift && p.numTargets == q.numTargets && p.numSlots == q.numSlots &&
               p.kmerLen == q.kmerLen && p.kmerWords == q.kmerWords && p.entries.size() == q.entries.size();
        for (size_t i = 0; same && i < p.entries.size(); i++)
            same = p.entries[i].seq == q.entries[i].seq && p.entries[i].target == q.entries[i].target && p.entries[i].slot == q.entries[i].slot;
        return same;
    };

    struct Run { unsigned threads; uint64_t rangeBytes; uint64_t mapRangeBytes; };
    std::set<unsigned> treeRangesSeen, flatRangesSeen;
    for (const Run& run : {Run{1, uint64_t(8) << 20, uint64_t(32) << 20}, Run{8, 777, 1}, Run{8, leafBytes / 2, 1},
                           Run{4, leafBytes / 4, 1}, Run{3, 100000, 1}, Run{12, 5000, 1}}) {
        // What the query before this loader did at this thread count: a thread a sketch, and each sketch read on
        // the threads that were left for it; a flat query read its one sketch on all of them.
        const unsigned treeThreads = std::max(1u, run.threads / std::min<unsigned>(static_cast<unsigned>(nLevels), run.threads));
        const unsigned treeRanges = static_cast<unsigned>(std::min<uint64_t>(treeThreads, leafBytes / run.mapRangeBytes + 1));
        const unsigned flatRanges = static_cast<unsigned>(std::min<uint64_t>(run.threads, leafBytes / run.mapRangeBytes + 1));
        treeRangesSeen.insert(treeRanges);
        flatRangesSeen.insert(flatRanges);
        auto limited = [&](SketchIndex& index) {
            index.limits.rangeBytes = run.rangeBytes;
            index.limits.mapRangeBytes = run.mapRangeBytes;
        };

        SketchIndex ix;
        limited(ix);
        ix.open(paths, "flat_group.tsv");
        assert(ix.levels.size() == nLevels && ix.groupFound && ix.groupBytes == fileBytes("flat_group.tsv").size() && ix.groupNumRef == nLeaves);
        for (size_t li = 0; li < nLevels; li++)
            assert(ix.levels[li].kmerLen == k && ix.levels[li].level == li && ix.levels[li].bytes == fileBytes(paths[li].second).size() &&
                   ix.levels[li].numRef == (li == 0 ? 5u : li == 1 ? 6u : nLeaves));
        ix.load(k, run.threads, true);
        const QueryIndex& qi = ix.index;
        assert(ix.kmerLen == k && qi.kmerLen == k && qi.kmerWords == 1);

        // The same sketches with CR LF line ends load to the index of the sketches with LF, array for array: a
        // carriage return before a line end is part of the line end, in every kind of sketch.
        {
            SketchIndex crlf;
            limited(crlf);
            crlf.open(crlfPaths, "flat_crlf_group.tsv");
            for (size_t li = 0; li < nLevels; li++) assert(crlf.levels[li].bytes == ix.levels[li].bytes + ix.levels[li].lines);
            assert(crlf.groupBytes == ix.groupBytes + groups.size());
            crlf.load(k, run.threads, true);
            assert(sameIndex(ix, crlf));
        }

        // Names, signatures and owners, level by level.
        unsigned targets = 0, slots = 0;
        for (size_t li = 0; li < nLevels; li++) {
            const SketchLevel& L = ix.levels[li];
            const Maps& M = maps[li];
            assert(L.ref == M.ref && L.targetBase == targets && L.slotBase == slots);
            targets += static_cast<unsigned>(L.ref.size());
            slots += static_cast<unsigned>(L.memberLine.size());
            size_t owners = 0;
            for (uint32_t line = L.lineBase; line < L.lineBase + L.lines; line++) {
                if (!(ix.lineFlag[line] & SketchIndex::OWNER)) continue;
                ++owners;
                bool listed = false;                        // the owner's reference lists it
                const unsigned r = M.hash.at(ix.signature(line));
                for (uint32_t m = L.memberBegin[r]; m < L.memberBegin[r + 1]; m++) listed |= L.memberLine[m] == line;
                assert(listed);
            }
            assert(owners == M.hash.size() && L.distinct == M.hash.size());
            // A reference's signatures. In the last level: the k-mers on its lines, which are its map. Above it:
            // those of them that the seq -> ref map gives to the reference. One that an earlier line gives to
            // another node counts for that node and can never be hit for this one: it is not in this one's set.
            const bool last = li + 1 == nLevels;
            size_t anothers = 0;                            // k-mers on a node's lines that are another node's
            for (unsigned r = 0; r < L.ref.size(); r++) {
                std::set<std::string> members, want;
                for (uint32_t m = L.memberBegin[r]; m < L.memberBegin[r + 1]; m++) members.insert(ix.signature(L.memberLine[m]));
                assert(members.size() == L.memberBegin[r + 1] - L.memberBegin[r]);      // each once
                for (const auto& kv : M.sig[r]) {
                    if (last || M.hash.at(kv.first) == r) want.insert(kv.first);
                    else ++anothers;
                }
                assert(members == want && L.live[r] == want.size() && L.sigsHit(r) == 0);
            }
            // Level 0: the three k-mers of node 0 that node 4 lists as well. Level 1: the one of clade 0 that
            // clade 5 lists. The leaves: none is left out, and the k-mer of leaf 1 that leaf 0 lists after it is
            // one of the signatures of both.
            assert(anothers == (li == 0 ? 3u : li == 1 ? 1u : 0u));
            if (li == 0) assert(L.live[0] == 299 && L.live[4] == 296 && M.sig[4].size() == 299 && M.hash.at(s[12]) == 0);
            if (li == 1) assert(L.live[0] == 250 && L.live[5] == 249 && M.sig[5].count(s[1510]) == 1 && M.hash.at(s[1510]) == 0);
            if (last) assert(M.hash.at(s[3260]) == 1 && M.sig[0].count(s[3260]) == 1 && M.sig[1].count(s[3260]) == 1);
        }
        assert(ix.groupBase == targets && ix.carriedBase == ix.groupBase + groups.size());
        assert(qi.numTargets == ix.carriedBase + ix.carried.size() && qi.numSlots == slots);

        // Within-group signatures: file order, the fields the query reads, which are dropped, the first of each k-mer.
        assert(ix.groups == groups.size());
        std::unordered_map<std::string, uint32_t> firstWith;
        std::vector<std::string> nameOf(nLeaves);
        for (uint32_t g = 0; g < groups.size(); g++) {
            assert(ix.signature(ix.groupLineBase + g) == groups[g].seq && ix.groupRef[g] == groups[g].refId && ix.groupPos[g] == groups[g].pos);
            assert(ix.groupContig[g] == std::hash<std::string>()(groups[g].contig));
            std::vector<unsigned> car;
            ix.groupCarriers(g, [&](unsigned c) { car.push_back(c); return true; });
            assert(car == groups[g].carriers && ix.groupHasCarriers(g) == !groups[g].carriers.empty());
            assert(ix.groupDropped(g) == (leafHash.count(groups[g].seq) > 0));
            assert(ix.groupFirst[g] == firstWith.emplace(groups[g].seq, g).first->second);
            if (nameOf[groups[g].refId].empty()) nameOf[groups[g].refId] = groups[g].refName;
        }
        assert(ix.groupDropped(100) && !ix.groupDropped(500) && ix.groupFirst[200] == 10 && ix.groupFirst[21] == 21 && ix.groupRefName == nameOf);
        assert(nameOf[1] == "leaf1" && ix.levels.back().ref[3] == "leaf3_last");

        // Carried signatures: the k-mers of a coarse level that a line names carriers for, under their owner,
        // with the first list in the file.
        size_t expectCarried = 0;
        for (size_t li = 0; li + 1 < nLevels; li++) expectCarried += maps[li].carriers.size();
        assert(ix.carried.size() == expectCarried);
        std::map<std::pair<size_t, std::string>, uint32_t> carriedAt;
        for (uint32_t j = 0; j < ix.carried.size(); j++) {
            const SketchIndex::Carried& c = ix.carried[j];
            const SketchLevel& L = ix.levels[c.level];
            const std::string seq = ix.signature(L.memberLine[c.member]);
            assert(c.level + 1 < nLevels && c.member >= L.memberBegin[c.ref] && c.member < L.memberBegin[c.ref + 1]);
            assert(maps[c.level].hash.at(seq) == c.ref);
            std::vector<unsigned> car;
            ix.carriedCarriers(j, [&](unsigned id) { car.push_back(id); return true; });
            assert(car == maps[c.level].carriers.at(seq));
            assert(carriedAt.emplace(std::make_pair(static_cast<size_t>(c.level), seq), j).second);
        }
        assert(carriedAt.count({0, s[10]}) == 1 && carriedAt.count({0, s[9]}) == 1 && carriedAt.count({0, lowerCase(s[702])}) == 1);
        assert(carriedAt.count({0, lowerCase(s[30])}) == 0 && carriedAt.count({0, mixedCase(s[30])}) == 0 && carriedAt.count({0, s[30]}) == 1);

        // The lines above the last level that are no signature of their node, by the leaves that hold their k-mer:
        // every line of the sketch whose k-mer the seq -> ref map gives to another node, under each carrier the
        // carriers map names for the k-mer (the first list in the file) that is a leaf. Level 0, node 4: the two
        // lines with the k-mer whose list is on the first of them (leaves 1 and 3, two lines each), the line whose
        // list is on node 0's (2 and 4) and the line with a list of its own, 4 and 6, that is not the first (5 and
        // 7). Level 1, clade 5: one line, leaves 1 and 7. None in the last level.
        for (size_t li = 0; li < nLevels; li++) {
            const SketchLevel& L = ix.levels[li];
            std::map<std::pair<unsigned, uint32_t>, uint32_t> want, got;        // (reference, leaf) -> lines
            if (li + 1 < nLevels) {
                std::ifstream in(paths[li].second);
                for (std::string line; std::getline(in, line);) {
                    const size_t tab = line.find('\t');
                    const std::string seq = line.substr(0, tab);
                    const unsigned ref = static_cast<unsigned>(std::strtoul(line.c_str() + tab + 1, nullptr, 10));
                    const auto listed = maps[li].carriers.find(seq);
                    if (maps[li].hash.at(seq) == ref || listed == maps[li].carriers.end()) continue;
                    for (unsigned leaf : std::set<unsigned>(listed->second.begin(), listed->second.end()))
                        if (leaf < nLeaves) ++want[{ref, leaf}];
                }
            }
            assert(want.empty() ? L.cededBegin.empty() : L.cededBegin.size() == L.ref.size() + 1);
            assert(L.cededLeaf.size() == L.cededLines.size() && (L.cededBegin.empty() || L.cededBegin.back() == L.cededLeaf.size()));
            for (unsigned r = 0; r + 1 < L.cededBegin.size(); r++)
                for (uint32_t x = L.cededBegin[r]; x < L.cededBegin[r + 1]; x++) {
                    assert(x == L.cededBegin[r] || L.cededLeaf[x - 1] < L.cededLeaf[x]);        // ascending, each leaf once
                    got[{r, L.cededLeaf[x]}] = L.cededLines[x];
                }
            assert(got == want);
            for (unsigned r = 0; r < L.ref.size() + 2; r++)
                for (uint32_t leaf = 0; leaf < nLeaves + 2; leaf++) {
                    const auto at = want.find({r, leaf});
                    assert(L.cededCarried(r, leaf) == (at == want.end() ? 0u : at->second));
                }
            typedef std::map<std::pair<unsigned, uint32_t>, uint32_t> Ceded;
            if (li == 0) assert(want == Ceded({{{4, 1}, 2}, {{4, 2}, 1}, {{4, 3}, 2}, {{4, 4}, 1}, {{4, 5}, 1}, {{4, 7}, 1}}));
            if (li == 1) assert(want == Ceded({{{5, 1}, 1}, {{5, 7}, 1}}));
        }

        // The query index: what each k-mer finds (its level signatures without carriers, coarsest first; its
        // within-group signatures; its carried ones). The entries of one hash that are other signatures, the
        // k-mer in another case or its reverse complement, are looked for under their own text.
        size_t entries = 0;
        for (const std::string& seq : everySeq) {
            std::vector<std::pair<unsigned, bool>> expect;          // (target, has a counter of its own)
            for (size_t li = 0; li < nLevels; li++) {
                auto it = maps[li].hash.find(seq);
                if (it == maps[li].hash.end() || maps[li].carriers.count(seq)) continue;
                expect.emplace_back(ix.levels[li].targetBase + it->second, true);
            }
            auto gi = groupsOf.find(seq);
            if (gi != groupsOf.end() && !leafHash.count(seq))
                for (unsigned g : gi->second) expect.emplace_back(ix.groupBase + g, false);
            for (size_t li = 0; li + 1 < nLevels; li++)
                if (maps[li].hash.count(seq) && maps[li].carriers.count(seq))
                    expect.emplace_back(ix.carriedBase + carriedAt.at({li, seq}), false);
            std::vector<std::pair<unsigned, bool>> got;
            uint32_t n = 0;
            const QueryEntry* e = qi.find(NTC64(seq.c_str(), k), n);
            for (uint32_t i = 0; e && i < n; i++) {
                if (ix.signature(e[i].seq) != seq) continue;
                assert(qi.matches(seq.data(), e[i]));
                got.emplace_back(e[i].target, e[i].slot != NO_SLOT);
                if (e[i].slot == NO_SLOT) continue;
                size_t li = 0;                                      // the slot is the k-mer's counter under that reference
                while (li + 1 < nLevels && e[i].slot >= ix.levels[li + 1].slotBase) ++li;
                const SketchLevel& L = ix.levels[li];
                const uint32_t m = e[i].slot - L.slotBase;
                const unsigned r = e[i].target - L.targetBase;
                assert(r < L.ref.size() && m >= L.memberBegin[r] && m < L.memberBegin[r + 1]);
                assert(ix.signature(L.memberLine[m]) == seq);
            }
            assert(got == expect);
            entries += got.size();
        }
        assert(entries == qi.entries.size() && qi.hashes.size() == entries);
        for (size_t i = 1; i < entries; i++) assert(qi.hashes[i - 1] <= qi.hashes[i]);

        // Signature loci, as countSignatureLoci has them from loadSketch's positions and the within-group ones.
        std::vector<std::tuple<unsigned, std::string, unsigned>> groupPos;
        for (const GroupSignature& g : groups)
            if (!leafHash.count(g.seq) && g.refId < nLeaves) groupPos.emplace_back(g.refId, g.contig, g.pos);
        for (unsigned gap : {0u, 500u, 5000u})
            assert(countSignatureLoci(ix.signaturePositions(), nLeaves, {}, gap) == countSignatureLoci(maps.back().pos, nLeaves, groupPos, gap));

        // The log_ file: per leaf the order of the map the map loader built in its byte ranges at this thread
        // count, with the counters set and the leaf's admitted within-group signatures added after; then the file.
        SketchLevel& leaves = ix.levels.back();
        for (uint32_t m = 0; m < leaves.memberLine.size(); m++)        // one signature in seven, and the one in lower case
            leaves.cnt[m] = m % 7 == 0 || (ix.lineFlag[leaves.memberLine[m]] & SketchIndex::LOWER_CASE) ? m + 1 : 0;
        Maps leaf;
        mapLoad(nLevels - 1, true, treeThreads, run.mapRangeBytes, leaf);
        std::vector<std::vector<std::pair<uint32_t, unsigned>>> extra(nLeaves);
        size_t moved = 0;
        for (unsigned r = 0; r < nLeaves; r++) {
            SketchHash& want = leaf.sig[r];
            for (uint32_t m = leaves.memberBegin[r]; m < leaves.memberBegin[r + 1]; m++)
                if (leaves.cnt[m]) want.at(ix.signature(leaves.memberLine[m])) = leaves.cnt[m];
            for (uint32_t g = 0; g < groups.size(); g++)
                if (groups[g].refId == r && g % 9 == 0 && !leafHash.count(groups[g].seq)) extra[r].emplace_back(g, g % 2);
            for (const auto& x : extra[r]) want.emplace(groups[x.first].seq, x.second);
            const std::unordered_map<std::string, unsigned> got = ix.mapOrder(r, extra[r]);
            assert(got.size() == want.size() && std::equal(got.begin(), got.end(), want.begin()));
            const SketchHash& oneRange = maps.back().sig[r];        // the order of the lines differs with the ranges
            auto a = got.begin();
            for (auto b = oneRange.begin(); b != oneRange.end() && a != got.end(); ++a, ++b) moved += a->first != b->first;
        }
        if (treeRanges > 1) assert(moved > 0);
        std::vector<std::unordered_set<std::string>> refRead(nLeaves);
        for (unsigned r = 0; r < nLeaves; r++)
            if (r != 2) for (unsigned i = 0; i <= r; i++) refRead[r].insert("read" + std::to_string(i));
        QuerySketchConfig a = cfg, b = cfg;
        a.out = "flat_out_arrays.tsv";
        b.out = "flat_out_maps.tsv";
        writeSignatureLog(a, ix, extra, refRead);
        writeSignatureLog(b, leaf.ref, leaf.sig, refRead);
        const std::string logged = fileBytes("log_flat_out_arrays.tsv");
        assert(logged == fileBytes("log_flat_out_maps.tsv") && std::count(logged.begin(), logged.end(), '\n') > 250);
        assert(logged.find("leaf1\t2\t" + lowerCase(s[3301]) + "\t") != std::string::npos);      // as the file has it
        assert(logged.find("leaf2\t") == std::string::npos);                                     // no read, no line

        // A carried signature set aside leaves its node's set, once (the map's erase).
        SketchLevel& top = ix.levels.front();
        const uint32_t m = top.memberBegin[1];
        const uint32_t before = top.live[1];
        top.cnt[m] = 3;
        assert(top.sigsHit(1) == 1);
        top.erase(1, m);
        top.erase(1, m);
        assert(top.live[1] == before - 1 && top.sigsHit(1) == 0);

        // Without the within-group sketch: asked not to load it, and not there.
        for (const std::string& group : {std::string(), std::string("flat_group_missing.tsv")}) {
            SketchIndex bare;
            limited(bare);
            bare.open(paths, group);
            bare.load(k, run.threads, true);
            assert(!bare.groupFound && bare.groups == 0 && bare.groupBase == targets && bare.carried.size() == expectCarried);
            assert(bare.carriedBase == targets && bare.index.numTargets == targets + expectCarried);
            assert(countSignatureLoci(bare.signaturePositions(), nLeaves, {}, 500) == countSignatureLoci(maps.back().pos, nLeaves, {}, 500));
        }

        // A within-group sketch that numbers one reference more than the leaf sketch, with a line of that
        // reference: the line is a within-group signature like the others, and no locus of a leaf.
        {
            writeGroup("flat_group_wider.tsv", nLeaves + 1, randDNA(k, 80001) + "\t8\tleaf8\t9\tcontig0\t77\t-\tgroup4\n");
            SketchIndex wider;
            limited(wider);
            wider.open(paths, "flat_group_wider.tsv");
            wider.load(k, run.threads, true);
            assert(wider.groups == groups.size() + 1 && wider.groupRef[groups.size()] == nLeaves && wider.groupNumRef == nLeaves + 1);
            const SignaturePositions positions = wider.signaturePositions();
            assert(positions.size() == nLeaves);
            assert(countSignatureLoci(positions, nLeaves, {}, 500) == countSignatureLoci(maps.back().pos, nLeaves, groupPos, 500));
        }

        // A flat query's index: one sketch, every k-mer a signature of its first line's reference with a counter,
        // a seventh column or not; the map loader read it on all of the query's threads. The one sketch is a last
        // level, a level sketch in its place too: a k-mer that two references list is a signature of both there
        // (node 4 of the level-0 sketch has its 299).
        for (size_t li : {nLevels - 1, size_t(0)}) {
            SketchIndex one;
            limited(one);
            one.open({{0u, paths[li].second}}, "");
            one.load(k, run.threads);
            const SketchLevel& L = one.levels[0];
            const Maps& M = maps[li];
            assert(L.ref == M.ref && L.distinct == M.hash.size() && one.carried.empty() && one.groups == 0);
            assert(one.index.numTargets == M.ref.size() && one.index.entries.size() == M.hash.size());
            for (unsigned r = 0; r < L.ref.size(); r++) assert(L.live[r] == M.sig[r].size());
            assert(L.cededBegin.empty() && L.cededLeaf.empty() && L.cededLines.empty() && L.cededCarried(4, 1) == 0);
            for (const auto& [seq, ref] : M.hash) {
                uint32_t n = 0;
                const QueryEntry* e = one.index.find(NTC64(seq.c_str(), k), n);
                size_t found = 0;
                for (uint32_t i = 0; e && i < n; i++) {
                    if (one.signature(e[i].seq) != seq) continue;
                    assert(e[i].target == ref && e[i].slot != NO_SLOT && one.signature(L.memberLine[e[i].slot]) == seq);
                    ++found;
                }
                assert(found == 1);
            }
            if (li + 1 == nLevels) {
                Maps flat;
                mapLoad(li, true, run.threads, run.mapRangeBytes, flat);
                size_t flatMoved = 0;
                for (unsigned r = 0; r < nLeaves; r++) {
                    const std::unordered_map<std::string, unsigned> got = one.mapOrder(r, {});
                    assert(got.size() == flat.sig[r].size() && std::equal(got.begin(), got.end(), flat.sig[r].begin()));
                    auto x = got.begin();
                    for (auto y = maps.back().sig[r].begin(); y != maps.back().sig[r].end() && x != got.end(); ++x, ++y) flatMoved += x->first != y->first;
                }
                if (flatRanges > 1) assert(flatMoved > 0);
            }
        }
    }
    assert(treeRangesSeen == std::set<unsigned>({1, 2, 4}) && flatRangesSeen == std::set<unsigned>({1, 3, 4, 8, 12}));
    for (const auto& p : paths) std::remove(p.second.c_str());
    for (const auto& p : crlfPaths) std::remove(p.second.c_str());
    for (const char* f : {"flat_group.tsv", "flat_crlf_group.tsv", "flat_group_wider.tsv", "log_flat_out_arrays.tsv", "log_flat_out_maps.tsv"})
        std::remove(f);

    // mapLoaderRanges: one thread a file, each file in as many ranges of 32 MB or more as the other threads allow.
    const uint64_t mb = uint64_t(1) << 20;
    assert(mapLoaderRanges(4, 5, 1500 * mb) == 1 && mapLoaderRanges(8, 5, 1500 * mb) == 1 && mapLoaderRanges(16, 5, 1500 * mb) == 3);
    assert(mapLoaderRanges(32, 5, 1500 * mb) == 6 && mapLoaderRanges(32, 5, 77 * mb) == 3 && mapLoaderRanges(32, 5, 31 * mb) == 1);
    assert(mapLoaderRanges(4, 2, 77 * mb) == 2 && mapLoaderRanges(4, 1, 77 * mb) == 3 && mapLoaderRanges(2, 1, 77 * mb) == 2);
    assert(mapLoaderRanges(0, 5, 77 * mb) == 1 && mapLoaderRanges(1, 1, 77 * mb) == 1 && mapLoaderRanges(64, 1, 0) == 1);
    assert(mapLoaderRanges(8, 3, 1000, 1) == 2 && mapLoaderRanges(8, 1, 1000, 1) == 8 && mapLoaderRanges(8, 1, 5, 2) == 3);
    assert(mapLoaderRanges(8, 1, 64 * mb - 1) == 2 && mapLoaderRanges(8, 1, 64 * mb) == 3 && mapLoaderRanges(2, 4, 77 * mb) == 1);

    std::cerr << "PASSED: Test the index as arrays against the map loaders\n";
}

void testCededLines() {
    std::cerr << "START: Test the lines of a node that are another node's signature, by the leaves that hold them... \t";

    /*
    Above the last level a k-mer that two nodes list is a signature of the first alone, and the build's count of
    what a member carries of its node (ancestor_signatures.tsv) is of the node's lines, the other node's k-mers
    among them. The index says which lines those are and which leaves hold their k-mer (SketchLevel::cededBegin,
    cededCarried), and the query takes them from the member's count. Held here on a level sketch of six nodes
    (and a seventh that has no line) over six leaves, written line by line (numbered as below), with a second
    level that has no such line and a leaf sketch that has a k-mer under two leaves. A node's lines stand
    together and the nodes in no order of their numbers, as a build writes them: node 5's come before node 3's.
       1  K1 node0  2,3     the first line and the first list: K1 is node 0's, leaves 2 and 3 hold it
       2  K2 node0  2       node 0 lists K2 again (line 7): a line of the same node is not ceded to another
       3  K3 node0  -       node 1 lists K3 too and no line names carriers: nothing says who holds it
       4  K4 node0  -       node 1's line names the carriers: that list is the k-mer's
       5  K5 node0  5,4,4,9,4294967295   nodes 1 and 2 both list K5; leaf 4 is named twice and holds one k-mer;
                            9 and 4294967295 are no leaves
       6  K6 node0  3       node 1 lists K6 on two lines
       7  K2 node0  1
       8  K1 node1  0,1     ceded: leaves 2 and 3, by the first list, not by this one
       9  K3 node1  -       ceded, and counted for no leaf
      10  K4 node1  0       ceded: leaf 0
      11  K5 node1  -       ceded: leaves 4 and 5
      12  K6 node1  -       ceded: leaf 3
      13  K6 node1  2       ceded: leaf 3 again
      14  K7 node1  -       node 1's own
      15  K5 node2  0       ceded: leaves 4 and 5
      16  K8 node2  1       node 2's own
      17  K16 node5 1       node 5's own: the first line of K16, under the larger number of the two nodes that list it
      18  K8 node5  -       ceded: leaf 1, by the list of line 16
      19  K16 node3 4       ceded to node 5, which is numbered after node 3: leaf 1, by the list of line 17
      20  K17 node4 -       node 4's own: a node without such a line between two that have one
    Node 6 has no line, so the level ends on a node without such a line as well. Loaded on one thread with one
    range a file, and on four with ranges of a line or two. The index is opened three times: as that level sketch
    and the leaf sketch alone, with the second level between them, and with a third level after the second, which
    has no such line either. Which lines are another node's is the same each time: it does not follow from the
    number of sketches, and lines 17 to 19 hold it to the order of the lines, not of the nodes' numbers, in each.
    */
    const unsigned k = 21;
    std::vector<std::string> K;
    for (unsigned i = 0; i < 20; i++) K.push_back(randDNA(k, 91000 + i));
    {
        std::ofstream out("ceded_level_0.tsv");
        const std::vector<std::tuple<unsigned, unsigned, std::string>> lines = {
            {1, 0, "2,3"}, {2, 0, "2"}, {3, 0, "-"}, {4, 0, "-"}, {5, 0, "5,4,4,9,4294967295"}, {6, 0, "3"}, {2, 0, "1"},
            {1, 1, "0,1"}, {3, 1, "-"}, {4, 1, "0"}, {5, 1, "-"}, {6, 1, "-"}, {6, 1, "2"}, {7, 1, "-"},
            {5, 2, "0"}, {8, 2, "1"},
            {16, 5, "1"}, {8, 5, "-"}, {16, 3, "4"}, {17, 4, "-"}};
        unsigned pos = 0;
        for (const auto& [kmer, node, carriers] : lines)
            out << K[kmer] << "\t" << node << "\tnode" << node << "\t7\tcontig\t" << 100 * pos++ << "\t" << carriers << "\n";
    }
    {
        // The second level: K1 again, which is another level's business, and no k-mer under two nodes.
        std::ofstream out("ceded_level_1.tsv");
        out << K[9] << "\t0\tclade0\t2\tcontig\t5\t-\n" << K[1] << "\t1\tclade1\t2\tcontig\t7\t0\n";
    }
    {
        // The leaves: K12 under leaves 1 and 2, a signature of both, as the last level has it.
        std::ofstream out("ceded_leaf.tsv");
        const std::vector<std::pair<unsigned, unsigned>> lines = {{11, 0}, {12, 1}, {12, 2}, {13, 3}, {14, 4}, {15, 5}};
        for (const auto& [kmer, leaf] : lines) out << K[kmer] << "\t" << leaf << "\tleaf" << leaf << "\t6\tcontig\t" << 10 * leaf << "\n";
    }
    {
        // The third level, of the index opened as four files: a line of each of two nodes, and no k-mer under two.
        std::ofstream out("ceded_level_2.tsv");
        out << K[10] << "\t0\tgroup0\t2\tcontig\t3\t-\n" << K[18] << "\t1\tgroup1\t2\tcontig\t9\t-\n";
    }
    // One level sketch, two and three before the leaf sketch: the lines above are those of the first each time.
    const std::vector<std::vector<std::pair<unsigned, std::string>>> forms = {
        {{0u, "ceded_level_0.tsv"}, {1u, "ceded_leaf.tsv"}},
        {{0u, "ceded_level_0.tsv"}, {1u, "ceded_level_1.tsv"}, {2u, "ceded_leaf.tsv"}},
        {{0u, "ceded_level_0.tsv"}, {1u, "ceded_level_1.tsv"}, {2u, "ceded_level_2.tsv"}, {3u, "ceded_leaf.tsv"}}};
    for (const auto& sketches : forms) {
        for (const auto& [threads, rangeBytes] : std::vector<std::pair<unsigned, uint64_t>>{{1, uint64_t(8) << 20}, {4, 64}, {3, 150}}) {
            SketchIndex ix;
            ix.limits.rangeBytes = rangeBytes;
            ix.open(sketches, "");
            ix.load(k, threads, true);
            const SketchLevel& L = ix.levels[0];
            // The signatures: K1 to K6 are node 0's alone, node 1 has K7, node 2 K8, node 4 K17 and node 5 K16, node 3 none;
            // seven of them are carried, and K1 once more below, where the index has the second level.
            assert(L.live == std::vector<uint32_t>({6, 1, 1, 0, 1, 1, 0}) && L.distinct == 10);
            assert(ix.carried.size() == (sketches.size() == 2 ? 7u : 8u));
            // Node 4, which has no such line, begins and ends where node 3 ends, and so does node 6 after node 5.
            assert(L.cededBegin == std::vector<uint32_t>({0, 0, 5, 7, 8, 8, 9, 9}));
            assert(L.cededLeaf == std::vector<uint32_t>({0, 2, 3, 4, 5, 4, 5, 1, 1}));
            assert(L.cededLines == std::vector<uint32_t>({1, 1, 3, 1, 1, 1, 1, 1, 1}));
            assert(L.cededCarried(1, 0) == 1 && L.cededCarried(1, 1) == 0 && L.cededCarried(1, 2) == 1 && L.cededCarried(1, 3) == 3);
            assert(L.cededCarried(1, 4) == 1 && L.cededCarried(1, 5) == 1 && L.cededCarried(1, 6) == 0 && L.cededCarried(1, 9) == 0);
            assert(L.cededCarried(2, 4) == 1 && L.cededCarried(2, 5) == 1 && L.cededCarried(2, 0) == 0 && L.cededCarried(2, 3) == 0);
            // Node 3's line of K16 is ceded to a node with a larger number, node 5's line of K8 to one with a smaller; the
            // leaf is the one the k-mer's first list names (leaf 1 both times), not the one node 3's own line names (4).
            assert(L.cededCarried(3, 1) == 1 && L.cededCarried(3, 4) == 0 && L.cededCarried(3, 0) == 0);
            assert(L.cededCarried(5, 1) == 1 && L.cededCarried(5, 0) == 0 && L.cededCarried(5, 4) == 0);
            for (uint32_t leaf = 0; leaf < 8; leaf++)
                assert(L.cededCarried(0, leaf) == 0 && L.cededCarried(4, leaf) == 0 && L.cededCarried(6, leaf) == 0 && L.cededCarried(7, leaf) == 0);
            // No such line in a level after the first, and none is looked for in the last.
            for (size_t li = 1; li + 1 < ix.levels.size(); li++)
                assert(ix.levels[li].live == std::vector<uint32_t>({1, 1}) && ix.levels[li].cededBegin.empty() && ix.levels[li].cededCarried(1, 0) == 0);
            const SketchLevel& leaves = ix.levels.back();
            assert(ix.levels.size() == sketches.size() && leaves.live == std::vector<uint32_t>({1, 1, 1, 1, 1, 1}));
            assert(leaves.cededBegin.empty() && leaves.cededLeaf.empty() && leaves.cededCarried(2, 1) == 0);
        }
    }
    for (const char* f : {"ceded_level_0.tsv", "ceded_level_1.tsv", "ceded_level_2.tsv", "ceded_leaf.tsv"}) std::remove(f);

    std::cerr << "PASSED: Test the lines of a node that are another node's signature, by the leaves that hold them\n";
}

// Is the suite built with AddressSanitizer? Its allocator ends the process on a request it
// cannot meet, where the tool's own gets std::bad_alloc.
#if defined(__SANITIZE_ADDRESS__)
#define UNDER_ADDRESS_SANITIZER 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define UNDER_ADDRESS_SANITIZER 1
#endif
#endif
#ifndef UNDER_ADDRESS_SANITIZER
#define UNDER_ADDRESS_SANITIZER 0
#endif

// What a load in a child process has read of its sketches (SketchIndex::bytesRead) when open() came back, when
// count() did, and when the child ends, however it ends: three numbers in the file refused.cost, which the child
// writes as it leaves (testSketchIndexRefusals). A stage the load did not come back from has the number of the end.
static const SketchIndex* readCostOf = nullptr;
static uint64_t readCostOpened = UINT64_MAX, readCostCounted = UINT64_MAX;
static void writeReadCost() {
    const uint64_t all = readCostOf->bytesRead;
    std::ofstream out("refused.cost");
    out << std::min(readCostOpened, all) << " " << std::min(readCostCounted, all) << " " << all << "\n";
}

void testSketchIndexRefusals() {
    std::cerr << "START: Test the sketches the index refuses... \t";

    /*
    A line that is not a sketch line ends the load with exit status 1 and one line on
    stderr that names the file, the number of the line in it and what is wrong with
    it, whichever range of the file a thread reads it in; the first line of a file is
    refused when the file is opened, before anything is sized by it. The index here
    has a level sketch, a leaf sketch and a within-group sketch of 400 lines each; a
    case puts one line in place of line 250 of one of them, or of its first line, or
    adds it after the last. The lines the map loader took and this one refuses are
    among them: a signature of another length or with another character, a reference
    id with a sign or beyond the references, a within-group line with too few fields,
    a carrier list that is not one, a carriage return that is not part of a line end,
    a last line without its line end. Then what a load does when a file changes under
    it and when it has no memory, and how many bytes of its sketches it reads.

    Every load here is made in a child process (exitStatusOf), forked while this
    process has one thread: main() runs the test before any that starts a team. The
    child makes the team of its load itself.
    */
    const unsigned k = 21;
    const size_t lines = 400;
    const std::string err = "refused.err";
    std::vector<std::string> s;
    for (unsigned i = 0; i < 3 * lines + 20; i++) s.push_back(randDNA(k, 910000 + i));
    const std::vector<std::string> names = {"refused_level.tsv", "refused_leaf.tsv", "refused_group.tsv"};
    // A line of file `file` with signature `seq` and position `pos`, its contig name `pad` bytes longer.
    auto lineOf = [&](size_t file, const std::string& seq, size_t i, size_t pad) {
        const std::string head = seq + "\t" + std::to_string(i / 100) + "\tref" + std::to_string(i / 100) + "\t4\tcontig" +
                                 std::string(pad, 'x') + "\t" + std::to_string(i * 3);
        return file == 0 ? head + (i % 2 ? "\t1,3" : "\t-") : file == 1 ? head : head + (i % 2 ? "\t0,2" : "\t-") + "\tnode";
    };
    auto line = [&](size_t file, size_t i) { return lineOf(file, s[file * lines + i], i, 0); };
    // The index with `text` as line `at` (from 1) of file `file`, or after its last line (at = lines + 1).
    auto write = [&](size_t file, size_t at, const std::string& text) {
        for (size_t f = 0; f < names.size(); f++) {
            std::ofstream out(names[f], std::ios::binary);
            for (size_t i = 0; i < lines; i++) out << (f == file && i + 1 == at ? text : line(f, i)) << "\n";
            if (f == file && at == lines + 1) out << text;
        }
    };
    auto fileBytes = [](const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    };
    auto put = [](const std::string& path, const std::string& bytes) {
        std::ofstream out(path, std::ios::binary);
        out << bytes;
    };
    // The load of the index in ranges of `rangeBytes`: one range a file on one thread, ranges of a few lines and
    // of less than a line on a team of four, so that the lines of a sketch are parsed by several threads.
    auto threadsFor = [](uint64_t rangeBytes) { return rangeBytes < 100000 ? 4u : 1u; };
    auto load = [&](uint64_t rangeBytes) {
        SketchIndex ix;
        ix.limits.rangeBytes = rangeBytes;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.load(k, threadsFor(rangeBytes), true);
    };
    auto said = [&] { return fileBytes(err); };
    auto lineRefused = [&](size_t file, size_t at, const std::string& what) {
        return "Error: " + names[file] + ": line " + std::to_string(at) + ": " + what + " (damaged index?)\n";
    };
    // The index as written loads, and so does one whose lines hold what a build does not write and the query takes.
    write(1, 0, "");
    assert(exitStatusOf([&] { load(uint64_t(8) << 20); }, err) == 0 && said().empty());
    write(1, 250, " " + line(1, 249) + "\textra\tfields\t");
    assert(exitStatusOf([&] { load(500); }, err) == 0 && said().empty());
    // A level sketch of no byte is a level without a line, and no line of it is asked for.
    put(names[0], "");
    assert(exitStatusOf([&] {
        SketchIndex ix;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        assert(ix.levels[0].bytes == 0 && ix.levels[0].kmerLen == 0 && ix.levels[0].numRef == 0 && ix.levels[1].kmerLen == k);
        ix.load(k, 1, true);
        assert(ix.levels[0].lines == 0 && ix.levels[0].ref.empty() && ix.levels[1].lines == lines && ix.groups == lines);
    }, err) == 0 && said().empty());

    const std::string sig = s[lines + 249], rest = "\t2\tref2\t4\tcontig\t747";
    const std::string carriage = "it holds a carriage return that is not part of its line end";
    struct Case { size_t file; std::string text; std::string what; };
    const std::vector<Case> cases = {
        {1, sig + "\t2\tref2\t4\tcontig", "it has 5 field(s), a line of a sketch has six or more"},
        {1, sig, "it has 1 field(s), a line of a sketch has six or more"},
        {1, "", "it has 0 field(s), a line of a sketch has six or more"},
        {0, "", "it has 0 field(s), a line of a sketch has six or more"},
        {2, "", "it has 0 field(s), a line of the within-group sketch has eight"},
        {2, line(2, 249).substr(0, line(2, 249).rfind('\t')), "it has 7 field(s), a line of the within-group sketch has eight"},
        {1, sig.substr(1) + rest, "its signature has 20 bases, the index's signatures 21"},
        {0, "A" + line(0, 249), "its signature has 22 bases, the index's signatures 21"},
        {2, line(2, 249).substr(1), "its signature has 20 bases, the index's signatures 21"},
        {1, "N" + sig.substr(1) + rest, "its signature holds a character other than A, C, G and T"},
        {2, "-" + line(2, 249).substr(1), "its signature holds a character other than A, C, G and T"},
        {1, sig + "\tx7\tref2\t4\tcontig\t747", "its reference id is `x7', a number below the 4 references of the file is expected"},
        {1, sig + "\t-1\tref2\t4\tcontig\t747", "its reference id is `-1', a number below the 4 references of the file is expected"},
        {0, s[249] + "\t4\tref2\t4\tcontig\t747\t-", "its reference id is `4', a number below the 4 references of the file is expected"},
        {2, s[2 * lines + 249] + "\t99999999999\tref2\t4\tcontig\t747\t-\tnode",
         "its reference id is `99999999999', a number below the 4 references of the file is expected"},
        {1, sig + "\t00000000002\tref2\t4\tcontig\t747", "its reference id is `00000000002', a number below the 4 references of the file is expected"},
        {1, sig + "\t2\tref2\tfour\tcontig\t747", "its number of references is `four', a number is expected"},
        {1, sig + "\t2\tref2\t4\tcontig\t-5", "its position is `-5', a number below 4294967296 is expected"},
        {1, sig + "\t2\tref2\t4\tcontig\t4294967296", "its position is `4294967296', a number below 4294967296 is expected"},
        {1, sig + "\t2\tref2\t4\tcontig\t" + std::string(60, '7'),
         "its position is `" + std::string(40, '7') + "...', a number below 4294967296 is expected"},
        {0, s[249] + rest + "\t3,x,5", "its carriers are `3,x,5', `-' or numbers separated by commas are expected"},
        {0, s[249] + rest + "\t00000000003", "its carriers are `00000000003', `-' or numbers separated by commas are expected"},
        {2, s[2 * lines + 249] + rest + "\t3,,5\tnode", "its carriers are `3,,5', `-' or numbers separated by commas are expected"},
        {2, s[2 * lines + 249] + rest + "\t-1\tnode", "its carriers are `-1', `-' or numbers separated by commas are expected"},
        // A carriage return that is not part of the line end (CR LF is one, see below): in a name, after a number,
        // before the one that ends the line, after a field nobody reads, and where it stands for a line end.
        {1, sig + "\t2\tref\r2\t4\tcontig\t747", carriage},
        {1, sig + "\t2\r\tref2\t4\tcontig\t747", carriage},
        {0, s[249] + rest + "\t-\r\r", carriage},
        {1, sig + rest + "\tmore\r\tfields", carriage},
        {2, line(2, 249) + "\tmore\r" + line(2, 250), carriage},
        // A byte that is no character to print is shown as `?` in the field the message quotes.
        {1, sig + "\t2" + std::string(1, '\0') + "\x01\x7f" + "\tref2\t4\tcontig\t747",
         "its reference id is `2?" "?" "?', a number below the 4 references of the file is expected"},
    };
    for (const Case& c : cases) {
        for (size_t at : {size_t(250), size_t(1), lines + 1}) {
            if (at == lines + 1 && c.text.empty()) continue;                                        // nothing after the last line
            write(c.file, at, c.text);
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000), uint64_t(37)}) {         // one range a file, ranges of a few lines, of less than one
                if (at != 250 && rangeBytes == 37) continue;
                assert(exitStatusOf([&] { load(rangeBytes); }, err) == 1);
                assert(said() == lineRefused(c.file, at, c.what));
            }
        }
    }
    // CR LF is a line end, as LF is: a sketch all of whose lines end so loads, and so does one with one such line,
    // the first, one in the middle or the last, read in one range, in ranges of a few lines and of less than
    // one, where the carriage return and its line feed lie in two ranges. (What such a sketch loads to is held
    // in testSketchIndex, against the same sketch with LF.) A carriage return that ends the last line of a
    // sketch without a line feed is no part of a line end.
    auto withCrLf = [](std::string text) {
        for (size_t at = 0; (at = text.find('\n', at)) != std::string::npos; at += 2) text.insert(at, 1, '\r');
        return text;
    };
    write(1, 0, "");
    for (const std::string& name : names) put(name, withCrLf(fileBytes(name)));
    for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000), uint64_t(37)})
        assert(exitStatusOf([&] { load(rangeBytes); }, err) == 0 && said().empty());
    for (size_t file = 0; file < names.size(); file++) {
        for (size_t at : {size_t(1), size_t(250), lines}) {
            write(file, at, line(file, at - 1) + "\r");
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000), uint64_t(37)})
                assert(exitStatusOf([&] { load(rangeBytes); }, err) == 0 && said().empty());
        }
        const std::string whole = fileBytes(names[file]);               // its last line ends with CR LF
        put(names[file], whole.substr(0, whole.size() - 1));
        for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(37)}) {
            assert(exitStatusOf([&] { load(rangeBytes); }, err) == 1);
            assert(said() == lineRefused(file, lines, carriage));
        }
    }

    // A number of references is every line's: the file's first line says it, and the first line that names another is refused.
    write(1, 250, sig + "\t2\tref2\t5\tcontig\t747");
    assert(exitStatusOf([&] { load(1000); }, err) == 1);
    assert(said() == lineRefused(1, 250, "its number of references is 5, that of the file's first line 4: every line of a sketch names the same"));
    write(1, 1, s[lines] + "\t2\tref2\t5\tcontig\t747");
    assert(exitStatusOf([&] { load(1000); }, err) == 1);
    assert(said() == lineRefused(1, 2, "its number of references is 4, that of the file's first line 5: every line of a sketch names the same"));
    // Of two lines that are not sketch lines the first is named: the earlier file, then the earlier line.
    write(1, 250, sig + "\t2\tref2\t4\tcontig");
    { std::ofstream out(names[1], std::ios::app); out << "ACGT\n"; }
    assert(exitStatusOf([&] { load(300); }, err) == 1);
    assert(said() == lineRefused(1, 250, "it has 5 field(s), a line of a sketch has six or more"));
    { std::ofstream out(names[0], std::ios::app); out << "ACGT\n"; }
    assert(exitStatusOf([&] { load(300); }, err) == 1);
    assert(said() == lineRefused(0, 401, "it has 1 field(s), a line of a sketch has six or more"));

    // A sketch that ends inside a line. Every line uniqsketch writes has its line end, so a last line without
    // one is a line that was cut, also where what is left of it reads as a line: inside its last field, or
    // just before its line end. The map loader read such a sketch to there.
    const std::string noEnd = "no line end follows it: the sketch ends inside its last line";
    for (size_t file = 0; file < names.size(); file++) {
        const std::string last = line(file, lines - 1);
        for (size_t cut : {size_t(0), size_t(1), size_t(2)}) {                  // before the line end, and inside the last field
            write(file, lines, last.substr(0, last.size() - cut));
            const std::string whole = fileBytes(names[file]);
            put(names[file], whole.substr(0, whole.size() - 1));
            // What is left of the level sketch's carriers, `1,3`, is a list without its last comma only.
            const std::string what = file == 0 && cut == 1 ? "its carriers are `1,', `-' or numbers separated by commas are expected" : noEnd;
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000), uint64_t(37)}) {
                assert(exitStatusOf([&] { load(rangeBytes); }, err) == 1);
                assert(said() == lineRefused(file, lines, what));
            }
        }
    }
    write(1, 0, "");
    put(names[1], line(1, 0));                                                  // one line, without its end
    assert(exitStatusOf([&] { load(uint64_t(8) << 20); }, err) == 1 && said() == lineRefused(1, 1, noEnd));

    // The first line of a sketch is read a block at a time and held to what a line is when the file is opened,
    // before anything is sized by it. A megabyte of zeros where the first signature was (a lost first block
    // reads so) used to be taken for the index's k.
    const std::string megabyte(size_t(1) << 20, 'A');
    auto flat = [&](const std::string& path) {
        SketchIndex ix;
        ix.open({{0u, path}}, "");
        ix.load(ix.levels[0].kmerLen, 1);
    };
    put(names[1], std::string(size_t(1) << 20, '\0') + sig.substr(5) + rest + "\n" + line(1, 1) + "\n");
    assert(exitStatusOf([&] { flat(names[1]); }, err) == 1);
    assert(said() == lineRefused(1, 1, "its signature holds a character other than A, C, G and T"));
    put(names[1], std::string(size_t(3) << 16, '\0'));                          // zeros and no line end: three blocks
    assert(exitStatusOf([&] { flat(names[1]); }, err) == 1);
    assert(said() == lineRefused(1, 1, "it has 1 field(s), a line of a sketch has six or more"));
    // A megabyte of bases is a signature: the lines after it are held to its length.
    put(names[1], megabyte + rest + "\n" + line(1, 1) + "\n");
    assert(exitStatusOf([&] { flat(names[1]); }, err) == 1);
    assert(said() == lineRefused(1, 2, "its signature has 21 bases, the index's signatures 1048576"));
    // A first line of several blocks that is a line is taken: its sixth field and its line end lie in the fourth block.
    put(names[1], sig + "\t2\t" + std::string(200000, 'r') + "\t4\tcontig\t747\n" + line(1, 1) + "\n");
    assert(exitStatusOf([&] { flat(names[1]); }, err) == 0 && said().empty());

    // A line longer than the longest a sketch can have is refused, at the first line and after it, and what
    // follows the bound is not read; a line longer than the ranges it is read in is a line all the same.
    auto limited = [&](uint64_t rangeBytes, uint64_t lineBytes) {
        SketchIndex ix;
        ix.limits.rangeBytes = rangeBytes;
        ix.limits.lineBytes = lineBytes;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.load(k, 1, true);
    };
    const std::string tooLong = "it is longer than 300 bytes, the longest line a sketch can have";
    for (size_t file = 0; file < names.size(); file++) {
        for (size_t at : {size_t(250), size_t(1), lines}) {
            write(file, at, lineOf(file, s[file * lines + at - 1], at - 1, 2000));
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000), uint64_t(37)}) {
                assert(exitStatusOf([&] { limited(rangeBytes, 300); }, err) == 1 && said() == lineRefused(file, at, tooLong));
                assert(exitStatusOf([&] { limited(rangeBytes, 4000); }, err) == 0 && said().empty());
            }
        }
    }
    // A first line that is longer than the block it is read in, and than the longest: refused as that, not for the
    // fields that the part of it that was read has.
    for (size_t file = 0; file < names.size(); file++) {
        write(file, 1, lineOf(file, s[file * lines], 0, 100000));
        assert(exitStatusOf([&] { limited(uint64_t(8) << 20, 300); }, err) == 1 && said() == lineRefused(file, 1, tooLong));
        assert(exitStatusOf([&] { limited(uint64_t(8) << 20, 200000); }, err) == 0 && said().empty());
    }
    // Zeros after the last line, as a sketch whose last blocks were never written reads: one line, too long.
    write(2, 0, "");
    put(names[2], fileBytes(names[2]) + std::string(100000, '\0'));
    for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000)}) {
        assert(exitStatusOf([&] { limited(rangeBytes, 3000); }, err) == 1);
        assert(said() == lineRefused(2, lines + 1, "it is longer than 3000 bytes, the longest line a sketch can have"));
    }

    // More than a query can number: the lines of the index, 1 200, and the references its level sketches number,
    // four each (the within-group sketch numbers leaves, which the leaf sketch has numbered).
    auto numbered = [&](uint64_t most) {
        SketchIndex ix;
        ix.limits.lines = most;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.load(k, 1, true);
    };
    write(1, 0, "");
    assert(exitStatusOf([&] { numbered(3 * lines + 8); }, err) == 0 && said().empty());
    assert(exitStatusOf([&] { numbered(3 * lines + 7); }, err) == 1);
    assert(said() == "Error: " + names[1] + ": the index holds 1200 signature lines and its level sketches number 8 references, "
                     "more than the 1207 a query can number together\n");

    // What a load reads, in bytes of its sketches (SketchIndex::bytesRead), held to what it has to read. The
    // messages above say that a file without line ends is refused; they do not say at what price. Read to the
    // end of its line by every thread whose range lies in it, a sketch with zeros behind it cost a buffer of the
    // file's size a thread and a time that grew with the square of it, and a first line without an end was read
    // whole (both measured in review, 12 GB and 144 s), with the same line on stderr at the end.
    struct Cost { int status; uint64_t open, count, parse; };
    auto cost = [&](uint64_t rangeBytes, uint64_t lineBytes) {
        const int status = exitStatusOf([&] {
            SketchIndex ix;
            ix.limits.rangeBytes = rangeBytes;
            ix.limits.lineBytes = lineBytes;
            readCostOf = &ix;
            std::atexit(writeReadCost);
            ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
            readCostOpened = ix.bytesRead;
            ix.count(threadsFor(rangeBytes));
            readCostCounted = ix.bytesRead;
            ix.parse(k, threadsFor(rangeBytes), true);
            writeReadCost();                    // not refused: the child ends without its exit handlers (exitStatusOf)
        }, err);
        std::istringstream in(fileBytes("refused.cost"));
        uint64_t opened = 0, counted = 0, all = 0;
        in >> opened >> counted >> all;
        std::remove("refused.cost");
        return Cost{status, opened, counted - opened, all - counted};
    };
    // What a sketch of the bytes `text` costs to read, by the rule alone.
    //   Opened: its first line, 64 kB at a time, up to the block that holds its line end, to the file's end, or
    //   to one byte beyond the longest line.
    //   Counted: every byte but the last.
    //   Parsed, range by range (the ranges of SketchIndex::count): a range in which a line begins is read with
    //   the byte before it and, where it does not end with a line end, the rest of its last line, as the first
    //   line is; a range in which none begins is counted again: every byte but its last, and the byte before it.
    auto restOfLine = [](const std::string& text, uint64_t from, uint64_t lineBytes) {
        uint64_t read = 0;
        for (bool ended = false; !ended && from + read < text.size() && read <= lineBytes;) {
            const uint64_t n = std::min<uint64_t>({uint64_t(1) << 16, text.size() - from - read, lineBytes - read + 1});
            ended = text.find('\n', from + read) < from + read + n;
            read += n;
        }
        return read;
    };
    size_t rangesEndingALine = 0, rangesWithoutALine = 0;
    auto expected = [&](const std::string& text, uint64_t rangeBytes, uint64_t lineBytes) {
        Cost c{0, 0, 0, 0};
        const uint64_t bytes = text.size();
        if (!bytes) return c;
        c.open = restOfLine(text, 0, lineBytes);
        c.count = bytes - 1;
        const uint64_t ranges = (bytes + rangeBytes - 1) / rangeBytes;
        for (uint64_t r = 0; r < ranges; r++) {
            const uint64_t begin = bytes / ranges * r + std::min<uint64_t>(r, bytes % ranges);
            const uint64_t end = bytes / ranges * (r + 1) + std::min<uint64_t>(r + 1, bytes % ranges);
            const uint64_t from = begin ? begin - 1 : 0;
            const size_t lineEnd = text.find('\n', from);
            if (begin > 0 && (lineEnd == std::string::npos || lineEnd + 1 >= end)) {    // no line begins in it
                c.parse += end - 1 - from;
                ++rangesWithoutALine;
                continue;
            }
            c.parse += end - from;
            if (text[end - 1] == '\n') ++rangesEndingALine;
            else c.parse += restOfLine(text, end, lineBytes);
        }
        return c;
    };
    auto expectedOfIndex = [&](uint64_t rangeBytes, uint64_t lineBytes) {
        Cost all{0, 0, 0, 0};
        for (const std::string& name : names) {
            const Cost c = expected(fileBytes(name), rangeBytes, lineBytes);
            all.open += c.open;
            all.count += c.count;
            all.parse += c.parse;
        }
        return all;
    };
    auto sameCost = [](const Cost& got, const Cost& want) {
        return got.open == want.open && got.count == want.count && got.parse == want.parse;
    };
    const uint64_t mb = uint64_t(1) << 20;
    // The index as written, under the query's limits and under lowered ones.
    write(1, 0, "");
    for (const auto& [rangeBytes, lineBytes] : std::vector<std::pair<uint64_t, uint64_t>>{{8 * mb, 64 * mb}, {1000, 64 * mb}, {1000, 300}, {37, 300}}) {
        const Cost got = cost(rangeBytes, lineBytes);
        assert(got.status == 0 && said().empty() && sameCost(got, expectedOfIndex(rangeBytes, lineBytes)));
    }
    // Every line of 100 bytes and its line end, read in ranges of 50 lines: each range ends with a line end, and
    // nothing is read beyond a range: every byte once, and the byte before each range but a file's first.
    {
        size_t bytes = 0;
        for (size_t f = 0; f < names.size(); f++) {
            std::string text;
            for (size_t i = 0; i < lines; i++) text += lineOf(f, s[f * lines + i], i, 100 - line(f, i).size()) + "\n";
            assert(text.size() == 101 * lines);
            put(names[f], text);
            bytes += text.size();
        }
        rangesEndingALine = 0;
        const Cost want = expectedOfIndex(50 * 101, 300), got = cost(50 * 101, 300);
        assert(rangesEndingALine == 3 * 8 && want.parse == bytes + 3 * 7);
        assert(got.status == 0 && said().empty() && sameCost(got, want));
    }
    // A megabyte of zeros behind the last line of the level sketch, and of the within-group sketch: one line, too
    // long. The range it begins in reads one byte more of it than the longest line has, the ranges that lie
    // inside it are counted again and read no further, and a file that is one range is read as that range.
    for (size_t file : {size_t(0), size_t(2)}) {
        write(1, 0, "");
        put(names[file], fileBytes(names[file]) + std::string(mb, '\0'));
        for (const auto& [rangeBytes, lineBytes] : std::vector<std::pair<uint64_t, uint64_t>>{{1000, 3000}, {8 * mb, 3000}, {20000, 200000}}) {
            rangesWithoutALine = 0;
            const Cost want = expectedOfIndex(rangeBytes, lineBytes), got = cost(rangeBytes, lineBytes);
            assert(got.status == 1 && said() == lineRefused(file, lines + 1, "it is longer than " + std::to_string(lineBytes) +
                                                                                  " bytes, the longest line a sketch can have"));
            assert(sameCost(got, want) && (rangeBytes > mb || rangesWithoutALine >= mb / rangeBytes - 1));
            // No more than the file and, for each range in which a line begins, the byte before it and one line of the longest.
            assert(got.parse <= want.count + 3 + ((want.count + 3) / rangeBytes + 3 - rangesWithoutALine) * (lineBytes + 2));
        }
    }
    // A megabyte of zeros where the first line was: refused when the file is opened, one byte beyond the longest
    // line into it, and nothing of a sketch that is opened after it is read.
    for (size_t file : {size_t(0), size_t(2)}) {
        write(1, 0, "");
        uint64_t before = 0;
        for (size_t f = 0; f < file; f++) before += expected(fileBytes(names[f]), 1000, 3000).open;
        put(names[file], std::string(mb, '\0') + fileBytes(names[file]));
        const Cost got = cost(1000, 3000);
        assert(got.status == 1 && said() == lineRefused(file, 1, "it is longer than 3000 bytes, the longest line a sketch can have"));
        assert(got.open == before + 3001 && got.count == 0 && got.parse == 0);
    }

    // Reads that bring a part of what they were asked for, and reads that a signal interrupts: the load asks for the
    // rest, and asks again. No file system here does either to a read of a file, so the load is given such reads
    // (suiteRead). The index loads whole, every line as it is in the files, and the bytes read are those of a load
    // whose reads bring all: what a part read brought is not read again. A load that took either for the end of
    // the file ends with the line of a sketch cut short.
    write(1, 0, "");
    for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(1000)}) {
        assert(exitStatusOf([&] {
            SketchIndex whole, parts;
            for (SketchIndex* ix : {&whole, &parts}) {
                partReads = ix == &parts;
                ix->limits.rangeBytes = rangeBytes;
                ix->open({{0u, names[0]}, {1u, names[1]}}, names[2]);
                ix->load(k, threadsFor(rangeBytes), true);
            }
            bool same = parts.bytesRead == whole.bytesRead && partReadCalls >= 30 && parts.levels[0].lines == lines &&
                        parts.levels[1].lines == lines && parts.groups == lines;
            for (size_t i = 0; same && i < lines; i++)
                same = parts.signature(parts.levels[0].lineBase + i) == s[i] && parts.signature(parts.levels[1].lineBase + i) == s[lines + i] &&
                       parts.signature(parts.groupLineBase + i) == s[2 * lines + i];
            if (!same) _exit(90);
        }, err) == 0 && said().empty());
    }

    // A sketch that is not a file that can be read: a directory, a name without a file, a link to nothing, a pipe
    // (which is not opened: nothing writes to it), a file without read permission.
    const std::string cannot = ": cannot be read (not a file, or not readable?)\n";
    auto opened = [&](const std::string& level, const std::string& group) {
        return exitStatusOf([&] {
            alarm(30);                                                          // an open that waits is a failure, not a suite that hangs
            SketchIndex ix;
            ix.open({{0u, level}, {1u, names[1]}}, group);
        }, err);
    };
    assert(opened(".", names[2]) == 1 && said() == "Error: ." + cannot);
    assert(opened("refused_none.tsv", names[2]) == 1 && said() == "Error: refused_none.tsv" + cannot);
    assert(opened(names[0], "refused_none.tsv") == 0 && said().empty());        // a within-group sketch that is not there: an index without one
    std::remove("refused_link.tsv");
    assert(symlink("refused_none.tsv", "refused_link.tsv") == 0);
    assert(opened("refused_link.tsv", names[2]) == 1 && said() == "Error: refused_link.tsv" + cannot);
    assert(opened(names[0], "refused_link.tsv") == 1 && said() == "Error: refused_link.tsv" + cannot);
    std::remove("refused_link.tsv");
    std::remove("refused_pipe.tsv");
    assert(mkfifo("refused_pipe.tsv", 0600) == 0);
    assert(opened("refused_pipe.tsv", names[2]) == 1 && said() == "Error: refused_pipe.tsv" + cannot);
    assert(opened(names[0], "refused_pipe.tsv") == 1 && said() == "Error: refused_pipe.tsv" + cannot);
    std::remove("refused_pipe.tsv");
    if (geteuid() != 0) {                                                       // permissions do not stop the superuser
        for (size_t file : {size_t(0), size_t(2)}) {
            assert(chmod(names[file].c_str(), 0) == 0);
            const int status = opened(names[0], names[2]);
            assert(chmod(names[file].c_str(), 0644) == 0);
            assert(status == 1 && said() == "Error: " + names[file] + cannot);
        }
    }

    // A sketch that is no longer what it was when the query opened it. The two passes over the files are called
    // apart here, and a file is changed before the first or between them. A sketch is read through the descriptor
    // it was opened with, and that open file is asked for its size and its time of modification before its first
    // byte is read and after its last: what is written into the file is seen, what is done to its name is not.
    const std::string again = "; run the query again when the index is complete\n";
    const std::string cutShort = ": could not be read to the end it had when the query opened it (cut or rewritten meanwhile, "
                                 "or a read error)" + again;
    const std::string recounted = ": changed while the query was reading it (it has another number of lines than when they were counted)" + again;
    const std::string retimed = ": changed while the query was reading it (its time of modification is another than when the query "
                                "opened it)" + again;
    auto resized = [&](size_t now, size_t was) {
        return ": changed while the query was reading it (it has " + std::to_string(now) + " bytes and had " + std::to_string(was) +
               " when the query opened it)" + again;
    };
    // `first` before the lines are counted and `second` before they are parsed; with `group` false the index has no
    // within-group sketch. A load that is not refused has to hold every line the three sketches had when they
    // were opened (status 0; 90 otherwise).
    auto passes = [&](uint64_t rangeBytes, bool group, const std::function<void()>& first, const std::function<void()>& second, bool parse) {
        return exitStatusOf([&] {
            SketchIndex ix;
            ix.limits.rangeBytes = rangeBytes;
            ix.open({{0u, names[0]}, {1u, names[1]}}, group ? names[2] : std::string());
            first();
            ix.count(threadsFor(rangeBytes));
            if (!parse) return;
            second();
            ix.parse(k, threadsFor(rangeBytes), true);
            bool whole = ix.levels[0].lines == lines && ix.levels[1].lines == lines && ix.groups == (group ? lines : 0);
            for (size_t i = 0; whole && i < lines; i++)
                whole = ix.signature(ix.levels[0].lineBase + i) == s[i] && ix.signature(ix.levels[1].lineBase + i) == s[lines + i] &&
                        (!group || ix.signature(ix.groupLineBase + i) == s[2 * lines + i]);
            if (!whole) _exit(90);
        }, err);
    };
    // `bytes` written into the file that is there (put), and as another file that takes its name.
    auto putOther = [&](const std::string& path, const std::string& bytes, const struct stat* timesOf) {
        put("refused_other.tsv", bytes);
        if (timesOf) {
            const struct utimbuf times = {timesOf->st_atime, timesOf->st_mtime};
            utime("refused_other.tsv", &times);
        }
        std::rename("refused_other.tsv", path.c_str());
    };
    const std::function<void()> nothing = [] {};
    for (size_t file = 0; file < names.size(); file++) {
        write(1, 0, "");
        const std::string whole = fileBytes(names[file]);
        const std::string half = whole.substr(0, whole.size() / 2);
        const std::function<void()> cut = [&] { put(names[file], half); };
        // Shorter when its lines are counted: the count says so itself.
        assert(passes(5000, true, cut, nothing, false) == 1 && said() == "Error: " + names[file] + cutShort);
        write(1, 0, "");
        // Shorter when it is parsed.
        assert(passes(5000, true, nothing, cut, true) == 1 && said() == "Error: " + names[file] + cutShort);
        // Longer when all of it has been read, by a line that is one: nothing in its ranges shows it.
        write(1, 0, "");
        const std::string longer = whole + lineOf(file, s[3 * lines + file], 0, 0) + "\n";
        const std::function<void()> grown = [&] { put(names[file], longer); };
        assert(passes(5000, true, grown, nothing, true) == 1 && said() == "Error: " + names[file] + resized(longer.size(), whole.size()));
        write(1, 0, "");
        assert(passes(5000, true, nothing, grown, true) == 1 && said() == "Error: " + names[file] + resized(longer.size(), whole.size()));
        // Of the same bytes, written at another time.
        write(1, 0, "");
        struct stat was;
        assert(stat(names[file].c_str(), &was) == 0);
        const std::function<void()> later = [&] {
            const struct utimbuf times = {was.st_atime, was.st_mtime + 100};
            utime(names[file].c_str(), &times);
        };
        assert(passes(5000, true, nothing, later, true) == 1 && said() == "Error: " + names[file] + retimed);
        // Its first byte a line end when its lines are counted and parsed, at the size and the time it had: the parse
        // meets an empty line where the text it has read begins. The byte before that text is no byte of the sketch
        // and is not asked whether it is a carriage return (lineEndOf): line 1 is refused as a line of no field. A
        // parse that asks it reads before its buffer, which a build with the sanitizers sees and no other.
        {
            write(1, 0, "");
            assert(stat(names[file].c_str(), &was) == 0);
            std::string emptied = fileBytes(names[file]);
            emptied[0] = '\n';
            const std::function<void()> emptyFirst = [&] {
                put(names[file], emptied);
                const struct utimbuf times = {was.st_atime, was.st_mtime};
                utime(names[file].c_str(), &times);
            };
            const std::string noField = file == 2 ? "it has 0 field(s), a line of the within-group sketch has eight"
                                                  : "it has 0 field(s), a line of a sketch has six or more";
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(5000)})
                assert(passes(rangeBytes, true, emptyFirst, nothing, true) == 1 && said() == lineRefused(file, 1, noField));
        }
        // What becomes of its name while it is read is nothing to the load, which reads the file it opened to
        // its end: another file of the same bytes and the same time under the name, a shorter one, a longer
        // one, and no file at all. The sketch is loaded as it was, whole, and nothing is said.
        for (int what = 0; what < 4; what++) {
            for (bool early : {true, false}) {
                write(1, 0, "");
                assert(stat(names[file].c_str(), &was) == 0);
                const std::function<void()> renamed = [&] {
                    if (what == 3) std::remove(names[file].c_str());
                    else putOther(names[file], what == 0 ? whole : what == 1 ? half : longer, what == 0 ? &was : nullptr);
                };
                assert(passes(5000, true, early ? renamed : nothing, early ? nothing : renamed, true) == 0 && said().empty());
            }
        }
        // Of the same size with a line more: lines 250 and 251 are, when the lines are counted, one line with a long
        // contig name. The line that was not counted has no place in the arrays and is not written there; the
        // sketch is the last of the index, so it would be written past them, which a build with the sanitizers
        // sees and no other: the load ends with the same line either way.
        const std::string one = lineOf(file, s[file * lines + 249], 249, line(file, 250).size() + 1);
        assert(one.size() == line(file, 249).size() + 1 + line(file, 250).size());
        for (bool group : {true, false}) {
            if (group != (file == 2) || file == 0) continue;                    // the last file of the index: the within-group sketch, or the leaf sketch
            for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(5000), uint64_t(37)}) {
                write(file, 0, "");
                const std::string two = fileBytes(names[file]);
                const size_t at = two.find(line(file, 249) + "\n" + line(file, 250) + "\n");
                assert(at != std::string::npos);
                put(names[file], two.substr(0, at) + one + two.substr(at + one.size()));
                assert(fileBytes(names[file]).size() == two.size());
                const std::function<void()> split = [&] { put(names[file], two); };
                assert(passes(rangeBytes, group, nothing, split, true) == 1 && said() == "Error: " + names[file] + recounted);
            }
        }
        // Of the same size with a line fewer: the two lines are one when the file is parsed. Its range had a line
        // and has none now, and the lines after it would be left as the arrays were made.
        for (uint64_t rangeBytes : {uint64_t(8) << 20, uint64_t(5000), uint64_t(37)}) {
            write(file, 0, "");
            const std::string two = fileBytes(names[file]);
            const size_t at = two.find(line(file, 249) + "\n" + line(file, 250) + "\n");
            const std::function<void()> joined = [&] { put(names[file], two.substr(0, at) + one + two.substr(at + one.size())); };
            assert(passes(rangeBytes, true, nothing, joined, true) == 1 && said() == "Error: " + names[file] + recounted);
        }
        // The last two lines one line without a line end when the file is parsed: the range in which the last line
        // began holds no line end now, and nothing of it is parsed as a line.
        {
            write(file, 0, "");
            std::string two = fileBytes(names[file]);
            const std::function<void()> unended = [&] {
                two[two.size() - 1] = 'x';
                two[two.size() - 2 - line(file, lines - 1).size()] = 'x';
                put(names[file], two);
            };
            assert(passes(37, true, nothing, unended, true) == 1 && said() == "Error: " + names[file] + recounted);
        }
        // A last line longer than the ranges, without its last byte when it is parsed: the ranges inside the line
        // are counted again up to the byte before their last, which is there, and the one read that comes back
        // short is of the rest of the line, by the range the line begins in.
        {
            write(file, lines, lineOf(file, s[file * lines + lines - 1], lines - 1, 5000));
            const std::string longLast = fileBytes(names[file]);
            const std::function<void()> inside = [&] { put(names[file], longLast.substr(0, longLast.size() - 1)); };
            assert(passes(1000, true, nothing, inside, true) == 1 && said() == "Error: " + names[file] + cutShort);
        }
    }

    // Ten bytes shorter when it is parsed, in a sketch of two ranges of 110 kB: the one read that comes back short
    // is of the second range itself. (Of a smaller sketch the read of the rest of an earlier range's last line,
    // which asks for a block of 64 kB or all that the file had left, comes back short as well.)
    {
        std::string wide;
        for (size_t i = 0; i < lines; i++) wide += lineOf(1, s[lines + i], i, 500) + "\n";
        assert(wide.size() > 200000);
        put(names[1], wide);
        assert(exitStatusOf([&] {
            SketchIndex ix;
            ix.limits.rangeBytes = wide.size() / 2 + 1;
            ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
            ix.count(1);
            put(names[1], wide.substr(0, wide.size() - 10));
            ix.parse(k, 1, true);
        }, err) == 1 && said() == "Error: " + names[1] + cutShort);
    }

    // A last line too long to be read to its end, and the file cut inside it when it is parsed, beyond what the
    // range the line begins in reads of it (one byte more than the longest line): the ranges inside the line,
    // which are counted again, are the ones that find the file shorter.
    write(1, lines, lineOf(1, s[lines + lines - 1], lines - 1, 200000));
    {
        const std::string longLast = fileBytes(names[1]);
        assert(exitStatusOf([&] {
            SketchIndex ix;
            ix.limits.rangeBytes = 1000;
            ix.limits.lineBytes = 300;
            ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
            ix.count(1);
            put(names[1], longLast.substr(0, longLast.size() - 50000));
            ix.parse(k, 1, true);
        }, err) == 1 && said() == "Error: " + names[1] + cutShort);
    }

    // An open sketch that cannot be asked, when it has been read, what it was asked when it was opened. A level
    // sketch of no byte is opened and nothing of it is read, so with its descriptor closed behind the load (the
    // number the next file opened gets is the lowest that is free) that question is the first thing to fail.
    write(1, 0, "");
    put(names[0], "");
    assert(exitStatusOf([&] {
        const int next = ::open(names[1].c_str(), O_RDONLY);
        close(next);
        SketchIndex ix;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.count(1);
        close(next);
        ix.parse(k, 1, true);
    }, err) == 1);
    assert(said() == "Error: " + names[0] + ": its size and its time of modification cannot be asked for now that it has been read (" +
                     std::strerror(EBADF) + ")\n");
    // A sketch of no byte that has bytes when the others have been read: a level that the query would have gone
    // without.
    assert(exitStatusOf([&] {
        SketchIndex ix;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.count(1);
        put(names[0], line(0, 0) + "\n");
        ix.parse(k, 1, true);
    }, err) == 1 && said() == "Error: " + names[0] + resized(line(0, 0).size() + 1, 0));

#ifdef __linux__
    // A file that gives fewer bytes than its size, at the first read a load makes of it: a read that failed, not a
    // first line that is damaged. Linux has such files: an attribute under /sys is a file of one page that holds
    // a line. The first of these that is one is asked for as a flat query's sketch; none, and nothing is asked.
    for (const char* attribute : {"/sys/devices/system/cpu/online", "/sys/kernel/mm/transparent_hugepage/enabled"}) {
        struct stat st;
        if (stat(attribute, &st) != 0 || !S_ISREG(st.st_mode) || fileBytes(attribute).empty() ||
            fileBytes(attribute).size() >= static_cast<size_t>(st.st_size)) continue;
        assert(exitStatusOf([&] {
            SketchIndex ix;
            ix.open({{0u, attribute}}, "");
        }, err) == 1 && said() == std::string("Error: ") + attribute + cutShort);
        break;
    }
#endif

    // Arrays the machine has no memory for: one line, not an abort. The first signature is 200 000 bases and 20 000
    // lines follow, 1 GB of packed k-mers, asked for in a process that may have 768 MB. With 200 000 zeros in the
    // place of those bases the first line is refused when the file is opened, as it is without a limit, because
    // nothing is sized by a first line that is not one. Where the limit is not kept (it is Linux's to keep), and
    // under the sanitizer, the request is met and the first line that is not a sketch line is the one refused.
    auto inLittleMemory = [&](const std::string& first) {
        put(names[1], first + rest + "\n");
        { std::ofstream out(names[1], std::ios::app); for (int i = 0; i < 20000; i++) out << "A\n"; }
        return exitStatusOf([&] {
#if defined(__linux__) && !UNDER_ADDRESS_SANITIZER
            struct rlimit most;
            if (getrlimit(RLIMIT_AS, &most) == 0) {
                most.rlim_cur = rlim_t(768) << 20;
                setrlimit(RLIMIT_AS, &most);
            }
#endif
            flat(names[1]);
        }, err);
    };
    assert(inLittleMemory(std::string(200000, '\0')) == 1);
    assert(said() == lineRefused(1, 1, "its signature holds a character other than A, C, G and T"));
    assert(inLittleMemory(std::string(200000, 'A')) == 1);
#if defined(__linux__) && !UNDER_ADDRESS_SANITIZER
    assert(said() == "Error: " + names[1] + ": not enough memory to load the index (20001 signature lines of 200000 bases)\n");
#else
    assert(said() == lineRefused(1, 2, "it has 1 field(s), a line of a sketch has six or more"));
#endif

    // A request for memory that fails in the work of the team, where the two above fail on the thread that calls
    // the load. The leaf sketch is one line with 96 MB of nothing behind it (a hole in the file, which takes no
    // room on the disk), read as one range by a team of four threads in a process that may have 48 MB more than
    // it has when the team stands: the buffer for the range is the request that fails, on the thread of the team
    // that takes the range. The load ends with its line about the memory, after the lines were counted; an
    // exception that left the thread ended the process with an abort, and a failure that nothing reported let
    // the load go on over lines that were never parsed.
#if defined(__linux__) && !UNDER_ADDRESS_SANITIZER
    write(1, 0, "");
    {
        std::ofstream out(names[1], std::ios::binary);
        out << line(1, 0) << "\n";
        out.seekp(std::streamoff(96 * mb));
        out << '\0';
    }
    // The status is taken outside the assert: a #pragma among the arguments of a macro is undefined in the
    // standard, GCC takes it (a warning under -pedantic) and Clang refuses it ("embedding a #pragma directive
    // within macro arguments is not supported"), with or without -fopenmp.
    const int teamStatus = exitStatusOf([&] {
        std::atomic<unsigned> started{0};           // counted, so that no compiler drops a region that does nothing
        #pragma omp parallel num_threads(4)
        { ++started; }                              // the team's threads, made before the limit is set
        long pages = 0;
        { std::ifstream statm("/proc/self/statm"); statm >> pages; }
        struct rlimit most;
        if (pages > 0 && getrlimit(RLIMIT_AS, &most) == 0) {
            most.rlim_cur = std::min<rlim_t>(most.rlim_cur, rlim_t(pages) * static_cast<rlim_t>(sysconf(_SC_PAGESIZE)) + 48 * mb);
            setrlimit(RLIMIT_AS, &most);
        }
        SketchIndex ix;
        ix.limits.rangeBytes = uint64_t(1) << 40;
        ix.open({{0u, names[0]}, {1u, names[1]}}, names[2]);
        ix.load(k, 4, true);
    }, err);
    assert(teamStatus == 1);
    assert(said() == "Error: " + names[1] + ": not enough memory to load the index (802 signature lines of 21 bases)\n");
#endif

    for (const std::string& f : names) std::remove(f.c_str());
    std::remove(err.c_str());
    std::cerr << "PASSED: Test the sketches the index refuses\n";
}

int main() {
    QuerySketchConfig cfg;
    cfg.ref = "expected_out_uniqsketch.txt";
    cfg.bits = 64;
    cfg.dbfSize = 32;
    cfg.sbfSize = 16;
    cfg.nhash = 3;
    cfg.kmerLen = 10;
    cfg.sketchHit = 1;
    cfg.readCutoff = 0;
    cfg.out = "out_querysketch.tsv";

    std::vector<std::string> sampleFiles = {"r.fq"};

    testIncompleteFastq(cfg);        // first: it forks (exitStatusOf), and has to while the process has one thread
    testReadFileCutAtFullBuffer(cfg);   // then this one, which forks as well
    testSketchIndexRefusals();          // and this one: every load it makes is made in a child process

    // testQuerySampleBatch takes cfg by value: it sets kmerLen from the sketch,
    // and that must not leak into the second test.
    testKmerMatchesCase();
    testQuerySampleBatch(cfg, sampleFiles);
    testGenerateQueryResult(cfg);
    testAbundanceIsHitsPerSignature(cfg);
    testFamilyBreadth(cfg);
    testParallelSort();
    testParallelSortBuckets();
    testReadPass(cfg);
    testReadPassRunLength(cfg);
    testCarrierStatus();
    testSampleWithoutKmers(cfg);
    testIndexDirectory();
    testSignatureLog(cfg);
    testSolidReadPass(cfg);
    testFlatBreadthFloor(cfg);
    testParallelSortPaths();
    testSketchLineSplit();
    testSketchLineNumbers();
    testPackedKmers();
    testSketchIndex(cfg);
    testCededLines();

    std::cerr << "QuerySketch: All tests PASSED!\n\n";
    return 0;
}