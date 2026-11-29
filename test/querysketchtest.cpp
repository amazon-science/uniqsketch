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
#include <set>
#include <unordered_map>
#include <vector>
#include <cassert>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "SequenceUtil.hpp"
#include "TestUtil.hpp"
#include "QuerySketchUtil.hpp"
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
    SketchHash sketchHash{
        {"CTCAGCTAAG", 1}, {"AGGCTACAAC", 1},
        {"AGGCTACAAA", 0}, {"AGACTGAACT", 0}
    };
    std::vector<SketchHash> refSigCount{
        {{"AGGCTACAAA", 0}, {"AGACTGAACT", 0}},
        {{"CTCAGCTAAG", 0}, {"AGGCTACAAC", 0}}
    };
    std::vector<std::string> sketchRef{"expected_ref_test_1", "expected_ref_test_2"};
    std::vector<unsigned> sketchCount(sketchRef.size());
    std::vector<std::unordered_set<std::string>> refRead(sketchRef.size());

    loadSketch(cfg, cfg.ref, sketchHash, sketchRef, refSigCount);
    querySampleBatch(cfg, sampleFiles, sketchHash, sketchCount, refSigCount, refRead);

    std::vector<unsigned> expected{3, 0};
    assert(std::equal(sketchCount.begin(), sketchCount.end(), expected.begin()) == true);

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
    std::vector<SketchHash> refSigCount{
        {{"AGGCTACAAA", 2}, {"AGACTGAACT", 1}},
        {{"CTCAGCTAAG", 0}, {"AGGCTACAAC", 0}}
    };
    // One entry per reference (the second has no supporting reads). Previously
    // sized 1 for 2 references -- an out-of-bounds access that happened not to
    // crash.
    std::vector<std::unordered_set<std::string>> refRead{{"1"}, {}};

    generateQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, cfg.out);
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
    std::vector<SketchHash> refSigCount{
        {{"A", 2}, {"B", 2}, {"C", 2}, {"D", 2}},
        {{"E", 2}}
    };
    std::vector<std::unordered_set<std::string>> refRead{{"r1", "r2", "r3"}, {"r4", "r5", "r6"}};

    generateQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, cfg.out);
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
    generateTreeQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, families, cfg.out);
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
    std::vector<SketchHash> refSigCount{{{"A", 0}}};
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
    generateTreeQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, families, cfg.out);
    assert(names(cfg.out) == std::set<std::string>{"family_present"});
    cfg.familyBreadth = false;
    generateTreeQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, families, cfg.out);
    assert(names(cfg.out) == std::set<std::string>({"family_locus", "family_present"}));
    cfg.familyBreadth = true;
    cfg.treeBreadth = 0.0;
    generateTreeQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, families, cfg.out);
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

void testChunkedLoad(QuerySketchConfig cfg) {
    std::cerr << "START: Test chunked sketch load... \t";

    /*
    A sketch of 7 references and 3 000 lines, written one reference after another
    as uniqsketch writes it, with a carriers column on every third line and two
    sequences that occur twice (the second line under another reference, as a
    carried k-mer that filled two sibling nodes does), loaded in one pass and in
    seven byte ranges on four threads: the maps, names, carriers and positions
    must come out the same, the duplicates resolved to their first line. Then the
    same for the within-group sketch loader.
    */
    const unsigned k = 21;
    std::vector<std::string> seqs;
    for (unsigned i = 0; i < 3000; i++) seqs.push_back(randDNA(k, 1000 + i));
    seqs[2500] = seqs[10];                 // duplicates: ref 5 repeats ref 0's k-mer, ref 6 ref 1's
    seqs[2900] = seqs[500];
    {
        std::ofstream out("chunked_sketch.tsv");
        for (unsigned i = 0; i < 3000; i++) {
            const unsigned ref = i / 430;      // refs 0..6
            out << seqs[i] << "\t" << ref << "\tref" << ref << "\t7\tcontig" << (i % 3) << "\t" << (i * 37 % 100000);
            if (i % 3 == 0) out << "\t" << (ref + 1) % 7 << "," << (ref + 2) % 7; else out << "\t-";
            out << "\n";
        }
    }
    auto load = [&](unsigned threads, uint64_t minChunk, SketchHash& hash, std::vector<std::string>& ref,
                    std::vector<SketchHash>& sig, std::unordered_map<std::string, std::vector<unsigned>>& car,
                    SignaturePositions& pos) {
        QuerySketchConfig c = cfg;
        loadSketch(c, "chunked_sketch.tsv", hash, ref, sig, &car, threads, &pos, minChunk);
        assert(c.kmerLen == k);
    };
    SketchHash h1, h7;
    std::vector<std::string> r1, r7;
    std::vector<SketchHash> s1, s7;
    std::unordered_map<std::string, std::vector<unsigned>> c1, c7;
    SignaturePositions p1, p7;
    load(1, 32u << 20, h1, r1, s1, c1, p1);
    load(4, 1, h7, r7, s7, c7, p7);          // every range at least one byte: as many as threads
    assert(h1.size() == 2998 && h1 == h7);
    assert(h1.at(seqs[10]) == 0 && h1.at(seqs[500]) == 1);   // first line wins
    assert(r1.size() == 7 && r1 == r7 && r1[6] == "ref6");
    assert(s1.size() == 7 && s1 == s7);
    size_t mapped = 0;
    for (const SketchHash& m : s1) mapped += m.size();
    assert(mapped == 3000);                  // each reference's map holds its own lines
    assert(c1.size() == 1000 && c1 == c7 && c1.at(seqs[3]) == std::vector<unsigned>({1, 2}));
    assert(p1.size() == 7 && p7.size() == 7);
    for (size_t r = 0; r < 7; r++) {
        auto a = p1[r], b = p7[r];
        std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
        assert(a.size() == (r < 6 ? 430 : 420) && a == b);
    }
    std::remove("chunked_sketch.tsv");

    {
        std::ofstream out("chunked_group.tsv");
        for (unsigned i = 0; i < 2000; i++)
            out << seqs[i] << "\t" << i / 300 << "\tref" << i / 300 << "\t7\tcontig" << (i % 2) << "\t" << i * 11
                << "\t" << (i % 4 == 0 ? "-" : std::to_string(i % 7)) << "\tnode" << i / 600 << "\n";
    }
    std::vector<GroupSignature> g1 = loadGroupSketch("chunked_group.tsv"), g5 = loadGroupSketch("chunked_group.tsv", 5, 1);
    assert(g1.size() == 2000 && g5.size() == 2000);
    for (size_t i = 0; i < g1.size(); i++) {
        assert(g1[i].seq == g5[i].seq && g1[i].refId == g5[i].refId && g1[i].refName == g5[i].refName &&
               g1[i].contig == g5[i].contig && g1[i].pos == g5[i].pos && g1[i].carriers == g5[i].carriers &&
               g1[i].node == g5[i].node);
        assert(g1[i].seq == seqs[i] && g1[i].pos == i * 11);
    }
    std::remove("chunked_group.tsv");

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

    std::cerr << "PASSED: Test chunked sketch load\n";
}

// This suite is to be compiled with OpenMP: without it parallelSort's bucketed path
// is not run, and the suite passed on std::sort alone for as long as its two build
// rules lacked the flag. A build that leaves OpenMP out on purpose (make OPENMP=,
// CMake when it finds none) says so with UNIQSKETCH_TEST_WITHOUT_OPENMP.
#if !defined(_OPENMP) && !defined(UNIQSKETCH_TEST_WITHOUT_OPENMP)
#error "querysketchtest.cpp is compiled without OpenMP, so the buckets of parallelSort would not be run: give the OpenMP flag, or define UNIQSKETCH_TEST_WITHOUT_OPENMP (make OPENMP= does) to leave OpenMP out on purpose"
#endif

// parallelSort scatters the keys into buckets when OpenMP has two or more threads
// and there are 262 144 keys or more, and is std::sort otherwise. The check at the
// end of testChunkedLoad takes whichever of the two the machine gives: std::sort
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
    SketchHash sketchHash;
    std::vector<SketchHash> refSigCount(2);
    for (size_t i = 0; i < at.size(); i++) {
        std::string sig = read.substr(at[i], k);
        if (i % 2) sig = revComp(sig);
        sketchHash.emplace(sig, static_cast<unsigned>(i % 2));
        refSigCount[i % 2].emplace(sig, 0);
    }
    refSigCount[0].emplace(randDNA(k, 99), 0);      // a signature the sample does not hold
    sketchHash.emplace(randDNA(k, 99), 0);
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
    querySampleBatch(cfg, {"readpass.fq"}, sketchHash, sketchCount, refSigCount, refRead);
    assert(sketchCount[0] == 2 * 7 && sketchCount[1] == 2 * 6);
    for (unsigned r = 0; r < 2; r++) {
        for (const auto& [sig, count] : refSigCount[r]) assert(count == (sig == randDNA(k, 99) ? 0u : 2u));
        assert(refRead[r] == std::unordered_set<std::string>({"fwd", "rev"}));
    }
    std::remove("readpass.fq");

    std::cerr << "PASSED: Test read pass hash loop and blocks\n";
}

#include <sys/wait.h>
#include <unistd.h>

// The exit status of `call` run in a child process, what it writes to stderr going
// to the file `errPath`: for a check that ends the process, as queryReads does on a
// read file it refuses. Nothing the child does reaches this process. It runs on one
// thread: the threads of an OpenMP team of this process would not exist in it.
//
// The test that asks this has to run before any test that starts an OpenMP team,
// and to keep this process on one thread itself, so that the process has one
// thread when it forks. The child of a process with a team ends without the team's
// threads, and a leak checker that looks at the child then (-fsanitize=address with
// detect_leaks=1, the CI's sanitizer job) cannot stop them: the runtime of GCC 11.2
// writes "Running thread N was not suspended. False leaks are possible." to the
// child's stderr, which is then not the lines it is compared with (that of g++
// 7.3.1 writes nothing), and what only those threads held may be counted as
// leaked, which changes the exit status.
template <typename Call>
static int exitStatusOf(Call call, const std::string& errPath) {
    std::cout.flush();
    std::fflush(nullptr);
    const pid_t child = fork();
    assert(child >= 0);
    if (child == 0) {
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
        if (!std::freopen(errPath.c_str(), "w", stderr)) _exit(99);
        call();
        _exit(0);
    }
    int status = 0;
    const pid_t waited = waitpid(child, &status, 0);
    assert(waited == child);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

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
    SketchHash sketchHash;
    for (const std::string& s : seqs) sketchHash.emplace(s.substr(0, k), 0);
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
        std::vector<SketchHash> refSigCount(1);
        std::vector<std::unordered_set<std::string>> refRead(1);
        querySampleBatch(cfg, files, sketchHash, sketchCount, refSigCount, refRead);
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
    for (const std::string& p : {plain, other, gzip, err}) std::remove(p.c_str());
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
    QueryIndex index;
    index.numTargets = 1;
    index.add(sig, 0, NO_SLOT);
    index.finalize();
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
    for (const char* f : {"nokmer_good.fq", "nokmer_short.fq", "nokmer_n.fq", "nokmer_late.fq", "nokmer_text.txt", "nokmer_empty.fq"})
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
    const std::string signature = randDNA(k, 5);                // the index points to it
    QueryIndex index;
    index.numTargets = 1;
    index.add(signature, 0, NO_SLOT);
    index.finalize();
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
        std::cout.flush();
        std::fflush(nullptr);
        const pid_t child = fork();
        assert(child >= 0);
        if (child == 0) {
#ifdef _OPENMP
            omp_set_num_threads(1);                             // the team of this process does not exist in the child
#endif
            if (!std::freopen("cutreads.err", "w", stderr)) _exit(99);
            QueryTally tally(index);
            queryReads(cfg, {path}, index, tally);
            _exit(tally.sampleReads == others + 1 && tally.sampleHasKmer ? 0 : 98);
        }
        int status = 0;
        assert(waitpid(child, &status, 0) == child);
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 1) return WIFEXITED(status) ? WEXITSTATUS(status) : 97;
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
    for (const char* f : {"cutreads.fa.gz", "cutreads_part.fa.gz", "cutreads.err"}) std::remove(f);
    std::cerr << "PASSED: Test a gzip read file cut where a read buffer fills is refused\n";
}

void testIndexDirectory() {
    std::cerr << "START: Test index directory against a search of all entries... \t";

    /*
    QueryIndex::find against a search of every signature entered: for any hash, the
    entries entered with it, in add() order, or nothing. The index answers from a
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
        for (unsigned i = 0; i < n; i++) {
            index.add(seqs[i], i, slotOf(i));
            entered[i] = hashOf(seqs[i]);
        }
        index.finalize();

        // The layout: the entries by hash and, within a hash, in add() order; a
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
            std::vector<unsigned> wanted;                   // the entries entered with this hash, in add() order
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
                assert(e[j].target == wanted[j] && e[j].slot == slotOf(wanted[j]) && e[j].seq == &seqs[wanted[j]]);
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
        const std::vector<SketchHash> refSigCount{
            {{"AAAC", 3}, {"AAAG", 0}, {"AAAT", 1}},        // two of its three signatures hit, on two reads
            {{"GGGA", 0}, {"GGGC", 0}},                     // nothing hit, no read
            {{"CCCA", 7}},                                  // after a reference that is passed over
            {{"TTTA", 0}},                                  // reads (of signatures without a counter) and no count
            {{"ACGT", 5}},                                  // a count and no read, which no read pass leaves
            {{"TGCA", 0}}};                                 // past the end of the read sets, no count
        const std::vector<std::unordered_set<std::string>> refRead{{"r1", "r2"}, {}, {"r3"}, {"r4"}, {}};
        writeSignatureLog(cfg, sketchRef, refSigCount, refRead);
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
    for (int solid : {0, 1}) {
        cfg.solid = solid;
        SketchHash sketchHash;
        std::vector<SketchHash> refSigCount(sig.size());
        for (unsigned r = 0; r < sig.size(); r++) {
            sketchHash.emplace(sig[r], r);
            refSigCount[r].emplace(sig[r], 0);
        }
        std::vector<unsigned> sketchCount(sig.size());
        std::vector<std::unordered_set<std::string>> refRead(sig.size());
        querySampleBatch(cfg, {"siglog.fq"}, sketchHash, sketchCount, refSigCount, refRead);
        std::vector<unsigned> counted(sig.size());
        for (unsigned r = 0; r < sig.size(); r++) {
            counted[r] = refSigCount[r].at(sig[r]);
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
        generateQueryResult(cfg, sketchCount, sketchRef, refSigCount, refRead, cfg.out);
        assert(logLines() == std::vector<std::string>({"ref\ttotal_reads\tsignature\tcount",
                                                        "first_in_read\t1\t" + sig[0] + "\t" + std::to_string(counted[0]),
                                                        "same_name\t1\t" + sig[2] + "\t" + std::to_string(counted[2]),
                                                        "second_in_read\t1\t" + sig[1] + "\t" + std::to_string(counted[1])}));
    }
    std::remove("siglog.fq");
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
    const SketchHash sketchHash{{once, 0}, {thrice, 1}, {never, 1}};
    {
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
    auto pass = [&](int solid, std::vector<unsigned>& count, std::vector<SketchHash>& sigCount,
                    std::vector<std::unordered_set<std::string>>& reads) {
        QuerySketchConfig c = cfg;
        c.solid = solid;
        count.assign(2, 0);
        sigCount = {{{once, 0}}, {{thrice, 0}, {never, 0}}};
        reads.assign(2, {});
        querySampleBatch(c, {"solidpass.fq"}, sketchHash, count, sigCount, reads);
    };
    auto check = [&]() {
        std::vector<unsigned> count;
        std::vector<SketchHash> sigCount;
        std::vector<std::unordered_set<std::string>> reads;
        pass(0, count, sigCount, reads);                    // without --solid every sighting counts
        assert(count == std::vector<unsigned>({1, 3}));
        assert(sigCount[0].at(once) == 1 && sigCount[1].at(thrice) == 3 && sigCount[1].at(never) == 0);
        assert(reads[0] == std::unordered_set<std::string>({"once_1"}));
        assert(reads[1] == std::unordered_set<std::string>({"thrice_1", "thrice_2", "thrice_3"}));
        pass(1, count, sigCount, reads);
        assert(count == std::vector<unsigned>({0, 3}));     // nothing; two sightings and the one given back
        assert(sigCount[0].at(once) == 0 && sigCount[1].at(thrice) == 2 && sigCount[1].at(never) == 0);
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
    std::vector<SketchHash> refSigCount(4);
    std::vector<std::unordered_set<std::string>> refRead(4);
    for (unsigned r = 0; r < 4; r++) {
        for (unsigned i = 0; i < 2000; i++)
            refSigCount[r].emplace("sig_" + std::to_string(r) + "_" + std::to_string(i), i < hit[r] ? each[r] : 0);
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
        generateQueryResult(c, count, sketchRef, refSigCount, refRead, c.out);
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
    std::remove("log_out_querysketch_flat_breadth.tsv");
    std::remove("logread_out_querysketch_flat_breadth.tsv");
    std::cerr << "PASSED: Test flat breadth floor\n";
}

// parallelSort, the sort of the query index (QueryIndex::finalize), gives what
// std::sort gives whatever the thread count: distinct (hash, position) keys have
// one sorted order. On two threads or more, from 262 144 keys up, it scatters the
// keys into 1 024 buckets by the top ten bits of the hash, every thread writing
// its share of the input into ranges of its own, and sorts the buckets side by
// side; otherwise it calls std::sort. 300 000 keys on 4 threads, of three kinds:
//   uniform   random hashes, as the signatures of an index have them;
//   repeats   one hash in four drawn from 1 000 values, so each of these stands
//             at about 75 positions: equal hashes come out in position order,
//             the order finalize() gives a k-mer that is a signature at several
//             levels of a tree;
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

    std::cerr << "PASSED: Test the split of a sketch line\n";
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

    // testQuerySampleBatch takes cfg by value: loadSketch sets kmerLen from the
    // index, and that must not leak into the second test.
    testKmerMatchesCase();
    testQuerySampleBatch(cfg, sampleFiles);
    testGenerateQueryResult(cfg);
    testAbundanceIsHitsPerSignature(cfg);
    testFamilyBreadth(cfg);
    testChunkedLoad(cfg);
    testParallelSortBuckets();
    testReadPass(cfg);
    testCarrierStatus();
    testSampleWithoutKmers(cfg);
    testIndexDirectory();
    testSignatureLog(cfg);
    testSolidReadPass(cfg);
    testFlatBreadthFloor(cfg);
    testParallelSortPaths();
    testSketchLineSplit();

    std::cerr << "QuerySketch: All tests PASSED!\n\n";
    return 0;
}