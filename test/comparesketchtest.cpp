// The suites check with assert(); with NDEBUG defined (CMake's RelWithDebInfo and
// MinSizeRel, a packager's CPPFLAGS) every check compiled away, calls made inside
// an assert were not made at all, and the suite still printed PASSED and exited 0.
#undef NDEBUG
// Before any header: the readers of this suite end a run when they are refused
// memory, as those of comparesketch do (MemoryUtil.hpp); testNoMemoryForReference
// asks them.
#define UNIQSKETCH_READERS_END_FOR_MEMORY
#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#include "CompareSketchUtil.hpp"
#include "BlockedBloomFilter.hpp"   // explicit, so both layouts are tested under -DUNIQSKETCH_STANDARD_BF too

#ifdef _OPENMP
#include <omp.h>
#endif

// Test that loadBloomFilter populates the filter so known k-mers are found
void testLoadBloomFilter(const CompareSketchConfig& cfg) {
    std::cerr << "START: Test loadBloomFilter... \t";

    /*
    ref_test_1.fa has sequences CAGGCTACAAA and GAGACTGAACT (11bp each).
    With k=10, the 4 k-mers are: CAGGCTACAA, AGGCTACAAA, GAGACTGAAC, AGACTGAACT.
    After loading into a BF, querying these k-mers by hash should return true.
    */
    BloomFilter dbFilter(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
    loadBloomFilter(cfg, "ref_test_1.fa", dbFilter);

    // Verify a known k-mer is present by hashing it
    std::string kmer("CAGGCTACAA");
    assert(dbFilter.contains(kmer.c_str()) == true);

    // Verify a k-mer NOT in ref_test_1 is absent
    std::string absent("TTTTTTTTTT");
    assert(dbFilter.contains(absent.c_str()) == false);

    std::cerr << "PASSED: Test loadBloomFilter\n";
}

// Test checkBloomFilter computes correct similarity between identical references
void testCheckBloomFilterIdentical(const CompareSketchConfig& cfg) {
    std::cerr << "START: Test checkBloomFilter (identical)... \t";

    /*
    Load ref_test_1 into BF, then check ref_test_1 against itself.
    All k-mers should be found -> similarity = 1.0, countUnique = 0.
    */
    BloomFilter dbFilter(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
    loadBloomFilter(cfg, "ref_test_1.fa", dbFilter);

    size_t countAll = 0, countUnique = 0;
    double similarity = checkBloomFilter(cfg, "ref_test_1.fa", dbFilter, countAll, countUnique);

    assert(countAll == 4);      // 4 k-mers of length 10 from two 11bp sequences
    assert(countUnique == 0);   // all found in BF
    assert(std::abs(similarity - 1.0) < 1e-9);

    std::cerr << "PASSED: Test checkBloomFilter (identical)\n";
}

// Test checkBloomFilter between different references
void testCheckBloomFilterDifferent(const CompareSketchConfig& cfg) {
    std::cerr << "START: Test checkBloomFilter (different)... \t";

    /*
    Load ref_test_1 into BF, check ref_test_2 against it.
    ref_test_1 k-mers: {CAGGCTACAA, AGGCTACAAA, GAGACTGAAC, AGACTGAACT}
    ref_test_2 k-mers: {CTTAGCTGAG, TTAGCTGAGG, CAGGCTACAA, AGGCTACAAC}

    Only CAGGCTACAA is shared (by hash). So 1 out of 4 k-mers found.
    Note: BF uses ntHash (canonical), so we check by hash not exact string.
    countAll = 4, similarity should be ~0.25 (1 shared / 4 total).
    */
    BloomFilter dbFilter(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
    loadBloomFilter(cfg, "ref_test_1.fa", dbFilter);

    size_t countAll = 0, countUnique = 0;
    double similarity = checkBloomFilter(cfg, "ref_test_2.fa", dbFilter, countAll, countUnique);

    assert(countAll == 4);
    // At least some k-mers should be unique to ref_test_2
    assert(countUnique > 0);
    assert(similarity > 0.0 && similarity < 1.0);

    std::cerr << "PASSED: Test checkBloomFilter (different)\n";
}

// unusableOptions names a k-mer length, a number of bits or a hash number of 0,
// which main() then refuses with exit status 1, and nothing else: the defaults
// and the smallest values a comparison can run with are accepted.
void testUnusableOptions() {
    std::cerr << "START: Test unusable option values are named... \t";
    CompareSketchConfig cfg;
    assert(unusableOptions(cfg).empty());
    cfg.kmerLen = 1;
    cfg.bits = 1;
    cfg.nhash = 1;
    assert(unusableOptions(cfg).empty());
    for (unsigned which = 0; which < 3; which++) {
        CompareSketchConfig zero;
        (which == 0 ? zero.kmerLen : which == 1 ? zero.bits : zero.nhash) = 0;
        assert(unusableOptions(zero) == "-k, -b and -d must be at least 1");
    }
    std::cerr << "PASSED: Test unusable option values are named\n";
}

// Deterministic sequence generator for the tests below.
static uint64_t rngState = 0x9E3779B97F4A7C15ull;
static uint64_t rnd() {
    rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
    return rngState;
}
static std::string dna(size_t n) {
    std::string d(n, 'A');
    for (char& c : d) c = "ACGT"[rnd() & 3];
    return d;
}
// A copy of `d` with one base redrawn every `every` positions.
static std::string mutate(std::string d, size_t every) {
    for (size_t i = every / 2; i < d.size(); i += every) d[i] = "ACGT"[rnd() & 3];
    return d;
}

// The comparison keeps one hash per k-mer position, hVal[0] of ntHashIterator, and
// the filters derive the other values from it with NTE64 (BloomFilter::countAbsent).
// The counts are today's only if those derived values are, bit for bit, the ones
// the iterator hands to insert() and contains(). Checked at every position of
// random sequences with non-ACGT characters and lower case, for k on both sides of
// 32 and 64 and for one to eight hash functions; the positions themselves do not
// depend on the number of hash functions either.
void testDerivedHashes() {
    std::cerr << "START: Test hashes derived from the leading hash equal ntHashIterator's... \t";
    const char* alphabet = "ACGTACGTACGTACGTACGTacgt";
    size_t positions = 0, values = 0;
    for (unsigned k : {1u, 11u, 31u, 32u, 33u, 63u, 64u, 65u, 81u, 127u}) {
        for (int rep = 0; rep < 6; rep++) {
            std::string seq(k + rnd() % 700, 'A');
            for (char& c : seq) c = alphabet[rnd() % 24];
            for (unsigned n = rep % 4; n > 0; n--) seq[rnd() % seq.size()] = "NnX-"[rnd() & 3];
            for (unsigned nhash : {1u, 2u, 3u, 4u, 5u, 8u}) {
                ntHashIterator one(seq, 1, k);
                ntHashIterator all(seq, nhash, k);
                for (; all != all.end(); ++all, ++one) {
                    assert(one != one.end() && one.get_pos() == all.get_pos());
                    const uint64_t h0 = (*one)[0];
                    assert(h0 == (*all)[0]);
                    for (unsigned h = 1; h < nhash; h++) {
                        assert(NTE64(h0, k, h) == (*all)[h]);
                        ++values;
                    }
                    ++positions;
                }
                assert(!(one != one.end()));
            }
        }
    }
    assert(positions > 60000 && values > 150000);
    std::cerr << "PASSED: Test hashes derived from the leading hash equal ntHashIterator's ("
              << positions << " positions, " << values << " derived values)\n";
}

// sortHashes against std::sort: empty and one-element vectors, values that differ
// in one byte only (every pass has to be stable), repeats, the extremes.
void testSortHashes() {
    std::cerr << "START: Test sortHashes... \t";
    std::vector<uint64_t> scratch;
    std::vector<std::vector<uint64_t>> inputs = {{}, {42}, {2, 1}, {0, ~uint64_t(0), 0, 1, ~uint64_t(0)}};
    for (unsigned byte = 0; byte < 8; byte++) {
        std::vector<uint64_t> v;
        for (unsigned i = 0; i < 600; i++) v.push_back((rnd() & 255) << (8 * byte) | (byte ? 0 : 0x5A00));
        inputs.push_back(v);
    }
    for (size_t n : {3u, 255u, 256u, 257u, 5000u, 70000u}) {
        std::vector<uint64_t> v(n);
        for (uint64_t& x : v) x = rnd();
        for (size_t i = 0; i + 7 < n; i += 7) v[i + 3] = v[i];       // repeats
        inputs.push_back(v);
    }
    for (std::vector<uint64_t> v : inputs) {
        std::vector<uint64_t> expect = v;
        std::sort(expect.begin(), expect.end());
        sortHashes(v, scratch);
        assert(v == expect);
    }
    std::cerr << "PASSED: Test sortHashes\n";
}

// Test references for the comparison tests: `a` has a repeat inside one record, a
// run of N, a lower-case stretch and a record shorter than k; `b` is `a`'s first
// record with one base in 300 redrawn, plus sequence of its own; `c` is unrelated
// and gzipped; `d` is a part of `a`; `e` holds no k-mer.
static const std::vector<std::string> cmpRefs = {"cmp_a.fa", "cmp_b.fa", "cmp_c.fa.gz", "cmp_d.fa", "cmp_e.fa"};
static void writeCmpRefs() {
    const std::string core = dna(40000);
    const std::string repeat = dna(600);
    std::string lower = dna(1500);
    for (char& c : lower) c = static_cast<char>(std::tolower(c));
    { std::ofstream o(cmpRefs[0]);
      o << ">a_core\n" << core << "\n>a_repeat\n" << dna(2500) << repeat << dna(1500) << repeat << "\n"
        << ">a_n\n" << dna(1200) << std::string(40, 'N') << lower << "\n>a_short\nACGTACGT\n"; }
    { std::ofstream o(cmpRefs[1]);
      o << ">b_core\n" << mutate(core, 300) << "\n>b_own\n" << dna(8000) << "\n"; }
    { std::ostringstream c;
      c << ">c\n" << dna(20000) << "\n";
      const std::string cs = c.str();
      gzFile g = gzopen(cmpRefs[2].c_str(), "wb");
      assert(g);
      assert(gzwrite(g, cs.data(), static_cast<unsigned>(cs.size())) == static_cast<int>(cs.size()));
      gzclose(g); }
    { std::ofstream o(cmpRefs[3]); o << ">d\n" << core.substr(12000, 9000) << "\n"; }
    { std::ofstream o(cmpRefs[4]); o << ">e\nACGTAC\n"; }
}
static void removeCmpRefs() {
    for (const std::string& f : cmpRefs) std::remove(f.c_str());
}

// countAbsent must return, for either filter layout and any number of hash
// functions, the number of k-mers for which contains() is false: the count the
// comparison reported before. The reference is built as before, from all nhash
// values of every position through insert() and contains(); the thin filters make
// false positives common, and the first setting is checked to have some, since a
// test in which every absent k-mer is reported absent could not tell a wrong bit
// from a right one. Three hash functions take the constant path of either
// filter, the other numbers its general one; the order of the leading hashes
// must not matter to the count.
template <class Filter>
static size_t checkCountAbsent(unsigned bits, size_t elements, unsigned nhash, unsigned k) {
    std::vector<uint64_t> scratch;
    std::vector<std::vector<uint64_t>> all(cmpRefs.size()), leading(cmpRefs.size());
    for (size_t r = 0; r < cmpRefs.size(); r++) {
        all[r] = loadKmerHashes(cmpRefs[r], nhash, k);
        std::string defect, warning;        // `e` holds no k-mer: a warning and an empty set of hashes
        leading[r] = loadLeadingHashes(cmpRefs[r], k, defect, warning);
        assert(defect.empty() && warning.empty() == (r != 4));
        // The leading hashes are hVal[0] of every position, in file order.
        std::vector<uint64_t> first;
        for (size_t x = 0; x < all[r].size(); x += nhash) first.push_back(all[r][x]);
        assert(leading[r] == first);
    }
    size_t falsePositives = 0;
    for (size_t i = 0; i < cmpRefs.size(); i++) {
        Filter filter(bits * elements, nhash, k);
        for (size_t x = 0; x < all[i].size(); x += nhash) filter.insert(&all[i][x]);
        const std::unordered_set<uint64_t> held(leading[i].begin(), leading[i].end());
        for (size_t b = 0; b < cmpRefs.size(); b++) {
            size_t expect = 0, absent = 0;
            for (size_t x = 0; x < all[b].size(); x += nhash) {
                if (!filter.contains(&all[b][x])) ++expect;
                if (!held.count(all[b][x])) ++absent;
            }
            assert(filter.countAbsent(leading[b].data(), leading[b].size()) == expect);
            std::vector<uint64_t> sorted = leading[b];
            sortHashes(sorted, scratch);
            assert(filter.countAbsent(sorted.data(), sorted.size()) == expect);
            assert(expect <= absent);
            falsePositives += absent - expect;
        }
    }
    return falsePositives;
}
void testCountAbsent() {
    std::cerr << "START: Test countAbsent equals the count of contains() == false, both layouts... \t";
    struct Setting { unsigned bits; size_t elements; unsigned nhash, k; };
    const Setting settings[] = {
        {8, 50000, 3, 31}, {16, 50000, 3, 31}, {16, 5000000, 3, 81}, {8, 50000, 1, 31},
        {6, 50000, 2, 21}, {4, 50000, 4, 31}, {12, 50000, 5, 81}, {16, 20000, 8, 64},
    };
    for (const Setting& s : settings) {
        const size_t fpBlocked = checkCountAbsent<BlockedBloomFilter>(s.bits, s.elements, s.nhash, s.k);
        const size_t fpStandard = checkCountAbsent<StandardBloomFilter>(s.bits, s.elements, s.nhash, s.k);
        if (&s == settings) assert(fpBlocked > 100 && fpStandard > 100);
    }
    // No hash function: contains() holds for every k-mer.
    const uint64_t any[] = {0, 1, ~uint64_t(0)};
    assert(BlockedBloomFilter(1000, 0, 31).countAbsent(any, 3) == 0);
    assert(StandardBloomFilter(1000, 0, 31).countAbsent(any, 3) == 0);
    assert(BlockedBloomFilter(1000, 3, 31).countAbsent(any, 3) == 3);
    assert(StandardBloomFilter(1000, 3, 31).countAbsent(any, 3) == 3);
    assert(BlockedBloomFilter(1000, 3, 31).countAbsent(any, 0) == 0);
    std::cerr << "PASSED: Test countAbsent equals the count of contains() == false, both layouts\n";
}

// The -m budget counts a refSet2 genome as 8 bytes per byte of the largest refSet2
// file, whatever the hash number: the figures of the README (1 717 genomes of
// 5 000 000 bytes at the default 64 GB) and of the 120 E. coli at -m 1 (largest
// file 5 797 390 bytes: 23 a batch, 6 batches). The comparison tests below run at
// budgets 64 and 0, all of refSet2 or one genome, and cannot tell one accounting
// from another: with 8 bytes for each hash function, as a genome counted while
// all hash values were kept, or with one byte, they pass.
void testBatchSize() {
    std::cerr << "START: Test the budget counts 8 bytes per byte of the largest refSet2 file... \t";
    assert(refSet2BatchSize(64, 5000000, 100000) == 1717);
    assert(refSet2BatchSize(64, 5000000, 1717) == 1717);
    assert(refSet2BatchSize(64, 5000000, 1000) == 1000);       // all of refSet2
    assert(refSet2BatchSize(64, 6328931, 5493) == 1357);       // 5 493 E. coli, largest file 6 328 931 bytes
    assert(refSet2BatchSize(1, 5797390, 120) == 23);           // 120 E. coli at -m 1
    assert(refSet2BatchSize(1, 134217728, 120) == 1);          // one genome fills the budget
    assert(refSet2BatchSize(1, 134217729, 120) == 1);          // a genome above the budget: one a batch
    assert(refSet2BatchSize(1, 67108864, 120) == 2);
    assert(refSet2BatchSize(0, 5000000, 120) == 1);            // -m 0, --low-mem
    assert(refSet2BatchSize(64, 0, 7) == 7);                   // no file size: all of refSet2
    std::cerr << "PASSED: Test the budget counts 8 bytes per byte of the largest refSet2 file\n";
}

// One row of the similarity table as identifyDifference writes it.
static std::string similarityRow(const std::string& name2, const std::string& name1,
                                 size_t countUnique, size_t countAll, double score) {
    std::ostringstream row;
    row << name2 << "\t" << name1 << "\t" << countUnique << "\t" << countAll << "\t" << score;
    return row.str();
}

// The table's rows as the functions the comparison used before give them
// (loadBloomFilter, checkBloomFilter: all nhash values of every position, insert()
// and contains()), refSet1 outer, refSet2 inner.
static std::vector<std::string> expectedRows(const CompareSketchConfig& cfg,
                                             const std::vector<std::string>& refSet1,
                                             const std::vector<std::string>& refSet2) {
    std::vector<std::string> rows;
    for (const std::string& ref1 : refSet1) {
        BloomFilter dbFilter(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
        loadBloomFilter(cfg, ref1, dbFilter);
        for (const std::string& ref2 : refSet2) {
            size_t countAll = 0, countUnique = 0;
            const double score = checkBloomFilter(cfg, ref2, dbFilter, countAll, countUnique);
            rows.push_back(similarityRow(getBaseId(ref2), getBaseId(ref1), countUnique, countAll, score));
        }
    }
    return rows;
}

// Run identifyDifference and return the lines of its table; `log` gets what it
// wrote to stderr.
static std::vector<std::string> runIdentifyDifference(const CompareSketchConfig& cfg,
                                                      const std::vector<std::string>& refSet1,
                                                      const std::vector<std::string>& refSet2,
                                                      std::string& log) {
    std::ostringstream captured;
    std::streambuf* keep = std::cerr.rdbuf(captured.rdbuf());
    identifyDifference(cfg, refSet1, refSet2);
    std::cerr.rdbuf(keep);
    log = captured.str();
    std::vector<std::string> lines;
    std::ifstream in(cfg.outfile);
    for (std::string line; std::getline(in, line);) lines.push_back(line);
    return lines;
}

// The comparison's path (insertReference, checkBloomFilterFromLeading,
// identifyDifference) against the functions it used before, on the filter layout
// this suite is built with: the filter of a reference bit for bit, the three
// numbers of every pair, and the table, at the default sizing, with thin filters
// (false positives in most rows) and with other numbers of hash functions and
// other k. A budget of 0 takes refSet2 one genome a batch; the table is the same
// file. refSet2 names two references twice. With one refSet1 genome
// identifyDifference leaves the leading hashes in file order, with four and with
// nine it sorts them (the blocked filter); the settings take the three in turn.
// The reference that holds no k-mer is compared in testNoKmerReference, with the
// warning it gets.
void testComparisonPath() {
    std::cerr << "START: Test the comparison gives the numbers of loadBloomFilter and checkBloomFilter... \t";
    const std::vector<std::string> four = {cmpRefs[0], cmpRefs[1], cmpRefs[2], cmpRefs[3]};
    const std::vector<std::string> nine = {cmpRefs[0], cmpRefs[1], cmpRefs[2], cmpRefs[1], cmpRefs[3],
                                           cmpRefs[3], cmpRefs[2], cmpRefs[0], cmpRefs[3]};
    const std::vector<std::string> one = {cmpRefs[1]};
    const std::vector<std::string> refSet2 = {cmpRefs[1], cmpRefs[0], cmpRefs[3], cmpRefs[0], cmpRefs[2], cmpRefs[3]};
    struct Setting { unsigned bits; size_t elements; unsigned nhash, k; };
    const Setting settings[] = {{16, 5000000, 3, 81}, {8, 50000, 3, 31}, {6, 40000, 2, 21}, {10, 50000, 5, 64}, {16, 50000, 1, 31}};
    std::vector<uint64_t> scratch;
    size_t lowRows = 0;
    for (const Setting& s : settings) {
        const size_t turn = (&s - settings) % 3;
        const std::vector<std::string>& refSet1 = turn == 0 ? four : turn == 1 ? nine : one;
        CompareSketchConfig cfg;
        cfg.bits = s.bits;
        cfg.dbfSize = s.elements;
        cfg.nhash = s.nhash;
        cfg.kmerLen = s.k;
        cfg.outfile = "cmp_out.tsv";
        for (const std::string& ref1 : four) {
            BloomFilter before(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
            BloomFilter now(cfg.bits * cfg.dbfSize, cfg.nhash, cfg.kmerLen);
            loadBloomFilter(cfg, ref1, before);
            std::string defect = "unset", warning = "unset";    // what a reader has to say of a genome with k-mers: nothing
            insertReference(ref1, now, defect, warning);
            assert(defect.empty() && warning.empty());
            assert(before.sizeBytes() == now.sizeBytes());
            assert(std::equal(before.getFilter(), before.getFilter() + before.sizeBytes(), now.getFilter()));
            for (const std::string& ref2 : refSet2) {
                size_t allBefore = 0, uniqueBefore = 0, allNow = 0, uniqueNow = 0;
                const double scoreBefore = checkBloomFilter(cfg, ref2, before, allBefore, uniqueBefore);
                defect = warning = "unset";
                std::vector<uint64_t> leading = loadLeadingHashes(ref2, cfg.kmerLen, defect, warning);
                assert(defect.empty() && warning.empty());
                const double scoreNow = checkBloomFilterFromLeading(leading, now, allNow, uniqueNow);
                assert(allNow == allBefore && uniqueNow == uniqueBefore && scoreNow == scoreBefore);
                sortHashes(leading, scratch);
                assert(checkBloomFilterFromLeading(leading, now, allNow, uniqueNow) == scoreBefore);
                assert(allNow == allBefore && uniqueNow == uniqueBefore);
            }
        }
        const std::vector<std::string> expect = expectedRows(cfg, refSet1, refSet2);
        // Thin filters: a row that is neither "nothing found" nor "all found".
        for (const std::string& row : expect) {
            std::istringstream fields(row);
            std::string name2, name1;
            size_t countUnique = 0, countAll = 0;
            fields >> name2 >> name1 >> countUnique >> countAll;
            if (countUnique > 0 && countUnique < countAll) ++lowRows;
        }
        for (size_t budget : {64u, 0u}) {
            cfg.memBudgetGB = budget;
            std::string log;
            const std::vector<std::string> lines = runIdentifyDifference(cfg, refSet1, refSet2, log);
            assert(log.find(budget ? "refSet2 batch=6/6" : "refSet2 batch=1/6") != std::string::npos);
            assert(lines.size() == 1 + expect.size());
            assert(lines[0] == "ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity");
            assert(std::equal(expect.begin(), expect.end(), lines.begin() + 1));
        }
    }
    assert(lowRows > 20);
    std::remove("cmp_out.tsv");
    std::cerr << "PASSED: Test the comparison gives the numbers of loadBloomFilter and checkBloomFilter\n";
}

// A reference that holds no k-mer of length k is compared as the genome of no
// k-mer positions it is, as every such reference was, and is named once on stderr
// with the reason, where nothing was said: as a refSet2 genome it has 0 positions
// and similarity 0 in its rows, as a refSet1 genome every position of the other
// genome is absent from its filter and the similarity is 0. The rows are those of
// the functions the comparison used before (expectedRows). With one refSet2 genome
// a batch a refSet1 genome is read once a batch and is still named once; no error
// is raised and the run goes on to its table.
void testNoKmerReference() {
    std::cerr << "START: Test a reference without a k-mer is compared and warned of... \t";
    CompareSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 16;
    cfg.nhash = 3;
    cfg.dbfSize = 50000;
    cfg.outfile = "cmp_out.tsv";
    const std::vector<std::string> refSet1 = {cmpRefs[0], cmpRefs[4]};
    const std::vector<std::string> refSet2 = {cmpRefs[4], cmpRefs[3]};
    const std::vector<std::string> expect = expectedRows(cfg, refSet1, refSet2);
    const size_t dPositions = 9000 - cfg.kmerLen + 1;                   // `d`: 9000 bases of `a`, every one a k-mer position
    assert(expect.size() == 4);
    assert(expect[0] == similarityRow("cmp_e", "cmp_a", 0, 0, 0.0));
    assert(expect[1] == similarityRow("cmp_d", "cmp_a", 0, dPositions, 1.0));      // `d` is a part of `a`
    assert(expect[2] == similarityRow("cmp_e", "cmp_e", 0, 0, 0.0));
    assert(expect[3] == similarityRow("cmp_d", "cmp_e", dPositions, dPositions, 0.0));
    const std::string warning = "Warning: " + cmpRefs[4] + ": no k-mer of length 31 (1 sequence(s), the longest of 6 bases); "
                                "its rows have similarity 0\n";
    for (size_t budget : {64u, 0u}) {
        cfg.memBudgetGB = budget;
        std::string log;
        const std::vector<std::string> lines = runIdentifyDifference(cfg, refSet1, refSet2, log);
        assert(lines.size() == 1 + expect.size());
        assert(lines[0] == "ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity");
        assert(std::equal(expect.begin(), expect.end(), lines.begin() + 1));
        size_t named = 0;
        for (size_t at = log.find(warning); at != std::string::npos; at = log.find(warning, at + 1)) ++named;
        assert(named == 2);                                              // once in each list, whatever the batches
        assert(log.find("Error: ") == std::string::npos);
        assert(log.find(budget ? "refSet2 batch=2/2" : "refSet2 batch=1/2") != std::string::npos);
    }
    std::remove("cmp_out.tsv");
    std::cerr << "PASSED: Test a reference without a k-mer is compared and warned of\n";
}

// The table is in list order, refSet1 outer and refSet2 inner, whatever the number
// of threads and the budget. Before, the rows were written as they were computed:
// with one refSet2 genome a batch (a budget of 0) refSet2 became the outer loop,
// and with several threads a refSet1 genome's rows came when its thread finished.
// The first refSet1 genome here has 300 000 bases and the ones after it 9 000 to
// 48 000, so that with several threads they are complete, and have to wait, while
// it is still being read. Either of the old orders fails this test, the first of
// them on one thread.
void testRowOrder() {
    std::cerr << "START: Test rows are in list order on any thread count and budget... \t";
    const std::string big = "cmp_big.fa";
    { std::ofstream o(big); o << ">big\n" << dna(300000) << "\n"; }
    const std::vector<std::string> refSet1 = {big, cmpRefs[3], cmpRefs[2], cmpRefs[0], cmpRefs[3], cmpRefs[2], cmpRefs[3], cmpRefs[1]};
    const std::vector<std::string> refSet2 = {cmpRefs[1], cmpRefs[3], cmpRefs[3], cmpRefs[2], cmpRefs[0]};
    CompareSketchConfig cfg;
    cfg.bits = 8;
    cfg.dbfSize = 300000;
    cfg.kmerLen = 31;
    cfg.outfile = "cmp_order.tsv";
    const std::vector<std::string> expect = expectedRows(cfg, refSet1, refSet2);
    assert(expect.size() == refSet1.size() * refSet2.size());
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    const std::vector<int> threadCounts = {1, 4, 8};
#else
    const std::vector<int> threadCounts = {1};      // built without OpenMP: the budget's order only
#endif
    for (int threads : threadCounts) {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        for (size_t budget : {64u, 0u}) {
            cfg.memBudgetGB = budget;
            for (int run = 0; run < (threads > 1 ? 3 : 1); run++) {
                std::string log;
                const std::vector<std::string> lines = runIdentifyDifference(cfg, refSet1, refSet2, log);
                assert(log.find(budget ? "refSet2 batch=5/5" : "refSet2 batch=1/5") != std::string::npos);
                assert(lines.size() == 1 + expect.size());
                assert(std::equal(expect.begin(), expect.end(), lines.begin() + 1));
            }
        }
    }
#ifdef _OPENMP
    omp_set_num_threads(savedThreads);
#endif
    std::remove(big.c_str());
    std::remove(cfg.outfile.c_str());
    std::cerr << "PASSED: Test rows are in list order on any thread count and budget\n";
}

#include "TestUtil.hpp"

// unusableOptions also names the sizes no filter can have. --fpr sets the bits per
// element (fprBits): a rate too small for the field gave 0 bits (--fpr 1e-60 printed
// "0 bits/element"), the table of the -b 0 that is refused, with exit status 0, and
// so did a rate too close to 1. A filter has that many bits for each of -g
// elements: a product beyond a size_t wrapped, to no bits at all for -g 2^60 at 16
// bits, and one within 511 of it wrapped where the filter rounds up to its blocks.
void testUnusableSizes() {
    std::cerr << "START: Test filter sizes no comparison can use are named... \t";
    assert(fprBits(0.001, 3) == 29.0);                      // "target FPR 0.001 -> 29 bits/element", as before
    assert(fprBits(0.01, 3) == 13.0 && fprBits(0.5, 1) == 2.0);
    CompareSketchConfig cfg;
    cfg.targetFpr = 0.001;
    assert(unusableOptions(cfg).empty());
    cfg.targetFpr = 3.5e-28;                                 // 4 256 950 496 bits: about the smallest rate the field holds
    assert(fprBits(cfg.targetFpr, cfg.nhash) == 4256950496.0 && unusableOptions(cfg).empty());
    for (double rate : {3.4e-28, 1e-30, 1e-48, 1e-60, 1e-300}) {       // 4 298 282 150 bits, and up to an infinite number
        cfg.targetFpr = rate;
        const std::string said = unusableOptions(cfg);
        assert(said.find("--fpr ") == 0 && said.find("asks for more than 4294967295 bits per element with -d 3") != std::string::npos);
    }
    cfg.nhash = 1;                                           // one hash function: 1 / rate bits
    cfg.targetFpr = 1e-9;
    assert(unusableOptions(cfg).empty());
    cfg.targetFpr = 1e-10;
    assert(unusableOptions(cfg).find("--fpr 1e-10 asks for more than 4294967295 bits per element with -d 1") == 0);
    // The double below 1: its cube root is 1 in a double, so the formula gives no bit.
    // It is named with the digits that tell it from 1. (A pow that rounded the root
    // down would give one bit, which can be used.)
    cfg.nhash = 3;
    cfg.targetFpr = 0.9999999999999999;
    if (fprBits(cfg.targetFpr, cfg.nhash) == 0.0) {
        assert(unusableOptions(cfg) == "--fpr 0.9999999999999999 gives 0 bits per element with -d 3: the rate is too close to 1");
    } else {
        assert(fprBits(cfg.targetFpr, cfg.nhash) == 1.0 && unusableOptions(cfg).empty());
    }
    cfg.targetFpr = 0.999999;                                // one bit: 1 - 3.3e-7 is told from 1
    assert(fprBits(cfg.targetFpr, cfg.nhash) == 1.0 && unusableOptions(cfg).empty());
    // Outside (0, 1) the rate is not read (main() refuses it by name): the bits are -b's.
    cfg.targetFpr = 0.0;
    assert(unusableOptions(cfg).empty());

    // -g 0 is a filter of no bit as -b 0 is, and gave its table.
    CompareSketchConfig none;
    none.dbfSize = 0;
    assert(unusableOptions(none) == "-g must be at least 1");
    none.autoSize = true;                                    // refused beside the options that would replace it
    assert(unusableOptions(none) == "-g must be at least 1");
    none.dbfSize = 1;
    assert(unusableOptions(none).empty());

    // The filter rounds its bits up to blocks of 512: the product has to leave room
    // for that, or the blocks wrap to none (the smallest filter, and its table).
    const size_t most = std::numeric_limits<size_t>::max() - 511;
    CompareSketchConfig big;                                 // 16 bits per element
    big.dbfSize = most / 16;                                 // 2^60 - 32
    assert(big.dbfSize == 1152921504606846944u && unusableOptions(big).empty());
    big.dbfSize = most / 16 + 1;                             // 16 times that is 2^64 - 496: 0 blocks of 512
    assert(unusableOptions(big) == "-g 1152921504606846945 at 16 bits per element is more bits than a filter can have");
    big.dbfSize = most / 16 + 32;                            // 2^60: 16 times that is 2^64, which wrapped to 0
    assert(unusableOptions(big) == "-g 1152921504606846976 at 16 bits per element is more bits than a filter can have");
    big.dbfSize = std::numeric_limits<size_t>::max();
    assert(unusableOptions(big).find("-g 18446744073709551615 at 16 bits") == 0);
    big.bits = 1;
    assert(unusableOptions(big) == "-g 18446744073709551615 at 1 bit per element is more bits than a filter can have");
    big.dbfSize = most + 1;
    assert(unusableOptions(big).find("-g 18446744073709551105 at 1 bit per element") == 0);
    big.dbfSize = most;
    assert(unusableOptions(big).empty());
    big.bits = 16;
    big.targetFpr = 0.001;                                   // the bits --fpr asks for are the ones multiplied
    big.dbfSize = most / 29;
    assert(unusableOptions(big).empty());
    big.dbfSize = most / 29 + 1;
    assert(unusableOptions(big).find(" at 29 bits per element is more bits than a filter can have") != std::string::npos);
    std::cerr << "PASSED: Test filter sizes no comparison can use are named\n";
}

// A reference the comparison cannot use is named by the function that read it
// (ReferenceFile::defect, through loadLeadingHashes for a refSet2 genome and
// insertReference for a refSet1 genome), and a reference it can use is read as
// before. Each defective file here was compared, with exit status 0: a gzip
// stream cut short as a shorter genome, a file without a header line as a genome
// of no k-mer positions, sequence before the first header line as if it were not
// there. A reference without a k-mer of length k is compared as such a genome, as
// it was, and is warned of (ReferenceFile::noKmer), where nothing was said.
void testReferenceDefects() {
    std::cerr << "START: Test a reference that cannot be compared is named... \t";
    const unsigned k = 31;
    const std::string body = dna(30000);
    auto write = [](const std::string& path, const std::string& content) {
        std::ofstream o(path, std::ios::binary);
        o << content;
    };
    auto gzip = [](const std::string& path, const std::string& content) {
        gzFile g = gzopen(path.c_str(), "wb");
        assert(g);
        assert(gzwrite(g, content.data(), static_cast<unsigned>(content.size())) == static_cast<int>(content.size()));
        gzclose(g);
    };
    std::string folded;                                      // 70 bases a line, as a FASTA file has them
    for (size_t i = 0; i < body.size(); i += 70) folded += body.substr(i, 70) + "\n";
    const std::string fasta = ">whole a comment\n" + folded;

    // Read both ways; `defect` is what either reader says, which has to be the same,
    // and `warned` what either says of a file without a k-mer, never beside a defect.
    BloomFilter filter(16 * 50000, 3, k);
    std::string warned;
    auto read = [&](const std::string& path, std::vector<uint64_t>* hashes = nullptr) {
        std::string defect2 = "unset", defect1 = "unset", warning2 = "unset", warning1 = "unset";
        const std::vector<uint64_t> leading = loadLeadingHashes(path, k, defect2, warning2);
        std::memset(filter.getFilter(), 0, filter.sizeBytes());
        insertReference(path, filter, defect1, warning1);
        assert(defect1 == defect2 && warning1 == warning2);
        assert(defect2.empty() || warning2.empty());
        if (hashes) *hashes = leading;
        warned = warning2;
        return defect2;
    };

    // What can be compared: plain, gzip, CRLF line endings, no final newline, the
    // genome as a FASTQ record, and what holds no sequence before the header line:
    // blank lines, blanks, a byte order mark, comment lines that begin with ';' or
    // '#', one of them with a '>' and an '@' in it. The same positions, which are
    // also what kseq alone reads of each (loadKmerHashes), as before.
    write("cmp_ok.fa", fasta);
    gzip("cmp_ok.fa.gz", fasta);
    std::string crlf;
    for (char c : fasta) crlf += c == '\n' ? std::string("\r\n") : std::string(1, c);
    write("cmp_ok_crlf.fa", crlf);
    write("cmp_ok_blank.fa", "\n \n" + fasta);
    write("cmp_ok_bom.fa", "\xEF\xBB\xBF" + fasta);
    write("cmp_ok_nonl.fa", fasta.substr(0, fasta.size() - 1));
    write("cmp_ok.fq", "@whole\n" + body + "\n+\n" + std::string(body.size(), 'I') + "\n");
    write("cmp_ok_semi.fa", ";a comment line of an old FASTA file, with a > and an @ in it\n" + fasta);
    write("cmp_ok_hash.fa", "# written by a pipeline\n#\n" + fasta);
    write("cmp_ok_mixed.fa", "\n\xEF\xBB\xBF\r\n  ; a comment behind blanks\n\t#another\n\n  " + fasta);
    std::vector<uint64_t> plain;
    assert(read("cmp_ok.fa", &plain).empty() && warned.empty() && plain.size() == body.size() - k + 1);
    for (const char* ok : {"cmp_ok.fa.gz", "cmp_ok_crlf.fa", "cmp_ok_blank.fa", "cmp_ok_bom.fa", "cmp_ok_nonl.fa", "cmp_ok.fq",
                           "cmp_ok_semi.fa", "cmp_ok_hash.fa", "cmp_ok_mixed.fa"}) {
        std::vector<uint64_t> same;
        assert(read(ok, &same).empty() && warned.empty() && same == plain);
        assert(loadKmerHashes(ok, 1, k) == plain);
    }

    // A gzip stream cut short: the file is named with zlib's reason, and what is
    // handed over is not the genome. It is cut at the first byte from half the stream
    // on where the last four bytes state more than 16 times the bytes, as nearly any
    // four of a stream do: gigabytes, which the vector of its hashes was reserved for
    // (uncompressedSize).
    size_t cutAt = 0;
    {
        std::ifstream in("cmp_ok.fa.gz", std::ios::binary);
        const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const auto stated = [&](size_t n) {
            size_t size = 0;
            for (size_t i = 0; i < 4; i++) size |= static_cast<size_t>(static_cast<unsigned char>(bytes[n - 4 + i])) << (8 * i);
            return size;
        };
        for (cutAt = bytes.size() / 2; stated(cutAt) <= 16 * cutAt;) ++cutAt;
        assert(cutAt < bytes.size() - 8);
        write("cmp_cut.fa.gz", bytes.substr(0, cutAt));
    }
    std::vector<uint64_t> part;
    const std::string cut = read("cmp_cut.fa.gz", &part);
    assert(part.size() < plain.size());
    // A zlib that has forgotten the error of a cut stream when it is asked (1.3.2)
    // leaves nothing to name the file for: it is compared as it was before.
    assert((cut.find("cmp_cut.fa.gz: ") == 0 && cut.find(" (truncated or corrupt file?)") != std::string::npos) ||
           !zlibTellsCutAtFullBuffer("cmp_ok.fa.gz"));
    assert(cut.find("cmp_cut.fa.gz", 1) == std::string::npos);                  // named once
    assert(warned.empty());                                                     // it holds k-mers, cut or not
    {
        std::string defect, warning;
        const std::vector<uint64_t> held = loadLeadingHashes("cmp_cut.fa.gz", k, defect, warning);
        assert(held == part && held.capacity() <= 16 * cutAt);
    }

    // The same wherever the cut falls. kseq reads 16 384 bytes at a time, and a stream
    // cut where that buffer becomes full ended like a complete one: zlib had not gone
    // back to it (gzErrorAtEnd). A genome of 61 kb, cut where the buffer is full for
    // the first, the second and the third time, at the 12 bytes on either side of
    // each, and at each of the file's last 12 bytes. No k-mer is hashed: a k beyond
    // the genome, which a file that is read to its end is then warned of, not named.
    {
        const unsigned beyond = 100000;
        std::string longer = ">longer\n";
        const std::string bases = dna(60000);
        for (size_t i = 0; i < bases.size(); i += 70) longer += bases.substr(i, 70) + "\n";
        gzip("cmp_long.fa.gz", longer);
        BloomFilter none(16 * 1000, 3, beyond);
        const auto readAsCut = [&](const std::string& path) {
            std::string defect2, defect1, warning2, warning1;
            loadLeadingHashes(path, beyond, defect2, warning2);
            insertReference(path, none, defect1, warning1);
            assert(defect1 == defect2 && warning1 == warning2);
            if (defect2.empty()) assert(warning2.find(path + ": no k-mer of length 100000 (1 sequence(s), the longest of ") == 0);
            else assert(defect2.find(path + ": ") == 0 && warning2.empty());
            return defect2.find(" (truncated or corrupt file?)") != std::string::npos;
        };
        assert(!readAsCut("cmp_long.fa.gz"));
        size_t bytes = 0;
        {
            std::ifstream in("cmp_long.fa.gz", std::ios::binary);
            std::ofstream copy("cmp_long_cut.fa.gz", std::ios::binary);
            copy << in.rdbuf();
            bytes = static_cast<size_t>(copy.tellp());
        }
        const bool tells = zlibTellsCutAtFullBuffer("cmp_long.fa.gz");
        const std::vector<size_t> cuts = cutsAtFullBuffers("cmp_long.fa.gz", bytes, 0, 16384, 3, 12);
        assert(cuts.size() >= 12);
        for (size_t n : cuts) {                                         // from the longest to the shortest
            assert(truncate("cmp_long_cut.fa.gz", static_cast<off_t>(n)) == 0);
            assert(readAsCut("cmp_long_cut.fa.gz") || !tells);
        }
    }

    // A FASTQ record without its quality line.
    write("cmp_cut.fq", "@whole\n" + body + "\n+\n" + std::string(100, 'I'));
    assert(read("cmp_cut.fq") == "cmp_cut.fq: incomplete or malformed FASTQ record (truncated or corrupt file?)");

    // Text before the first header line that is neither white space nor a comment:
    // sequence without a header line at all, or with one further down, behind blank
    // lines and behind comment lines (a file with its header in a ';' line and no
    // '>'), and what is no sequence. The line and its first character are named,
    // by its value when it cannot be seen.
    const auto before = [&](const std::string& path, size_t line, const std::string& shown) {
        return path + ": text before the first header line: line " + std::to_string(line) + " starts with " + shown +
               ", not '>' (sequence without its header line, or not a FASTA file?)";
    };
    const std::string base = std::string("'") + folded[0] + "'";
    write("cmp_nohdr.fa", folded);
    assert(read("cmp_nohdr.fa") == before("cmp_nohdr.fa", 1, base));
    write("cmp_late.fa", folded.substr(0, 4 * 71) + fasta);
    assert(read("cmp_late.fa", &part) == before("cmp_late.fa", 1, base) && part == plain);   // read without the four lines: the reason
    write("cmp_late3.fa", "\n\r\n" + folded.substr(0, 71) + fasta);
    assert(read("cmp_late3.fa") == before("cmp_late3.fa", 3, base));
    write("cmp_semi_hdr.fa", ";whole, the name of the sequence in a comment line\n;a comment\n" + folded);
    assert(read("cmp_semi_hdr.fa") == before("cmp_semi_hdr.fa", 3, base));
    write("cmp_text.fa", "!!NA_SEQUENCE 1.0\n" + fasta);
    assert(read("cmp_text.fa") == before("cmp_text.fa", 1, "'!'"));
    write("cmp_mark.fa", "\xEF\xBB" + fasta);                                      // two bytes of a byte order mark are no mark
    assert(read("cmp_mark.fa") == before("cmp_mark.fa", 1, "0xEF"));
    write("cmp_ctrl.fa", "\n\x01" + fasta);
    assert(read("cmp_ctrl.fa") == before("cmp_ctrl.fa", 2, "0x01"));
    write("cmp_del.fa", "\x7F" + fasta);
    assert(read("cmp_del.fa") == before("cmp_del.fa", 1, "0x7F"));

    // No k-mer of length k, which can be compared and is warned of: a sequence too
    // short (the suite's fixture e), none, a comment alone, only N, an N every 30
    // bases, k bases with an N among them. No position is read of any.
    const auto warnedOf = [&](const std::string& path, const std::string& reason) {
        std::vector<uint64_t> none;
        return read(path, &none).empty() && none.empty() && warned == path + ": no k-mer of length 31 " + reason;
    };
    assert(warnedOf(cmpRefs[4], "(1 sequence(s), the longest of 6 bases)"));
    write("cmp_empty.fa", "");
    assert(warnedOf("cmp_empty.fa", "(no sequence)"));
    write("cmp_semi_only.fa", ";a comment and nothing else");
    assert(warnedOf("cmp_semi_only.fa", "(no sequence)"));
    write("cmp_hdr.fa", ">only\n");
    assert(warnedOf("cmp_hdr.fa", "(1 sequence(s), the longest of 0 bases)"));
    std::string gapped = body.substr(0, 300);
    for (size_t i = 15; i < gapped.size(); i += 30) gapped[i] = 'N';
    write("cmp_n.fa", ">n1\n" + std::string(200, 'N') + "\n>n2\n" + gapped + "\n");
    assert(warnedOf("cmp_n.fa", "(2 sequence(s), the longest of 300 bases, none with 31 bases A, C, G or T in a row)"));
    write("cmp_kn.fa", ">exact\n" + body.substr(0, k - 1) + "N\n");
    assert(warnedOf("cmp_kn.fa", "(1 sequence(s), the longest of 31 bases, none with 31 bases A, C, G or T in a row)"));
    write("cmp_k.fa", ">exact\n" + body.substr(0, k) + "\n>short\n" + body.substr(100, k - 1) + "\n");
    assert(read("cmp_k.fa", &part).empty() && warned.empty() && part.size() == 1);     // one k-mer is a genome

    // A file that cannot be opened: named, and not warned of beside it.
    assert(read("cmp_missing.fa") == "cmp_missing.fa: cannot be opened" && warned.empty());

    for (const char* f : {"cmp_ok.fa", "cmp_ok.fa.gz", "cmp_ok_crlf.fa", "cmp_ok_blank.fa", "cmp_ok_bom.fa", "cmp_ok_nonl.fa",
                          "cmp_ok.fq", "cmp_ok_semi.fa", "cmp_ok_hash.fa", "cmp_ok_mixed.fa", "cmp_cut.fa.gz", "cmp_cut.fq",
                          "cmp_nohdr.fa", "cmp_late.fa", "cmp_late3.fa", "cmp_semi_hdr.fa", "cmp_text.fa", "cmp_mark.fa",
                          "cmp_ctrl.fa", "cmp_del.fa", "cmp_empty.fa", "cmp_semi_only.fa", "cmp_hdr.fa", "cmp_n.fa", "cmp_kn.fa",
                          "cmp_k.fa", "cmp_long.fa.gz", "cmp_long_cut.fa.gz"})
        std::remove(f);
    std::cerr << "PASSED: Test a reference that cannot be compared is named\n";
}

// A filter that the machine has no memory for ends the comparison with one line and
// exit status 1 (filterOrEnd, MemoryUtil.hpp). Every thread of the comparison asks
// for a filter of its own inside an OpenMP region, which an exception cannot leave:
// with -b 2147483647, 2147483647 bits for each of the 5000000 elements of the
// default, the run ended with "terminate called after throwing an instance of
// 'std::bad_alloc'" and exit status 134. The option is one the tool takes
// (unusableOptions has nothing to say of it); what refuses the filter is the
// machine. The comparison is run in a child process that may have 768 MB of
// address space, on one thread and on four, which all ask at once: one line, the
// same but for the number of threads it names. Where that limit cannot be had
// (addressSpaceCanBeLimited) the check is left out. main() runs this test first, while
// the process has one thread (exitStatusOf).
void testNoMemoryForFilter() {
    std::cerr << "START: Test a filter the machine has no memory for ends the comparison with one line... \t";
    const std::string ref = "cmp_mem.fa", err = "cmp_mem_stderr.txt";
    { std::ofstream o(ref); o << ">m\nACGTTGCAAGGCTTAACCGGATATCGCGTTAGCAGTCAGGATCCATGCAAGTTCGAGGCTAACGTTACGGATCCAAGGTTCAGTCAATGCGGCTAAT\n"; }
    CompareSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 2147483647;
    cfg.outfile = "cmp_mem.tsv";
    assert(unusableOptions(cfg).empty());
    bool leftOut = false;
    for (unsigned threads : {1u, 4u}) {
        cfg.threads = threads;
        const int status = exitStatusOf([&] {
            if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
#ifdef _OPENMP
            omp_set_num_threads(static_cast<int>(threads));
#endif
            identifyDifference(cfg, {ref}, {ref});
        }, err);
        if (!addressSpaceCanBeLimited()) {
            assert(status == CHECK_LEFT_OUT);
            leftOut = true;
            continue;
        }
        std::ifstream in(err);
        std::vector<std::string> errors;
        for (std::string line; std::getline(in, line);)
            if (line.compare(0, 6, "Error:") == 0) errors.push_back(line);
        assert(status == EXIT_FAILURE && errors.size() == 1);
        assert(errors[0] == "Error: not enough memory for the Bloom filter that each thread has (1280000000 MB: 2147483647 bits "
                            "per element, -b or --fpr, for 5000000 elements, -g, --auto or --auto-gsize; threads, -t: " +
                            std::to_string(threads) + "); fewer bits per element, fewer elements or fewer threads need less");
    }
    // The size it names is the one the comparison asks for: the bits of -b for each element, in whole MB.
    cfg.bits = 16;
    cfg.threads = 2;
    assert(filterOfComparison(cfg, cfg.bits * cfg.dbfSize) ==
           "the Bloom filter that each thread has (10 MB: 16 bits per element, -b or --fpr, for 5000000 elements, -g, --auto "
           "or --auto-gsize; threads, -t: 2); fewer bits per element, fewer elements or fewer threads need less");
    for (const std::string& f : {ref, err, cfg.outfile}) std::remove(f.c_str());
    std::cerr << "PASSED: Test a filter the machine has no memory for ends the comparison with one line"
              << (leftOut ? " (left out: no limit of address space here)" : "") << "\n";
}

// A request for memory that is not a filter's ends the comparison with its general
// line, and what it takes back is taken back. The record of a reference is read by
// kseq into one string, which doubles as it grows. A record of 140 MB, a header line
// and 140 MB without a line end (a hole in the file, which takes no room on the
// disk), in a process that may have 256 MB of address space: at 128 MB kseq asks
// realloc for 256 MB and is refused. kseq.h does not look at what realloc gives it
// and wrote the next bytes through a null pointer, a segmentation fault in the
// middle of a comparison (comparesketch -t 8 on eight phage genomes under 88 MB).
// With the suite's readers, which are the tool's (vendor/kseq_gz.h), the request is
// std::bad_alloc: exit status 1, the general line, and the table without the rows
// written so far. Where the limit cannot be had the check is left out.
//
// Then what the comparison takes back (emptyTable), in each state of the table:
// before the comparison has opened one nothing is touched; the rows of a regular
// file go and the file stays; what cannot be emptied (a directory) and what is
// empty by nature (/dev/null) stay as they are.
void testNoMemoryForReference() {
    std::cerr << "START: Test a reference there is no memory to read ends the comparison with its general line... \t";
    const std::string ref = "cmp_mem_long.fa", table = "cmp_mem_rows.tsv", err = "cmp_mem_stderr.txt";
    const std::string rows = "ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity\nA\tB\t1\t2\t0.5\n";
    auto sizeOf = [](const std::string& path) {
        struct stat st;
        return stat(path.c_str(), &st) == 0 ? static_cast<long>(st.st_size) : -1L;
    };
    { std::ofstream o(ref); o << ">long\n"; }
    const bool stretched = truncate(ref.c_str(), 140 << 20) == 0;
    assert(stretched);
    { std::ofstream o(table); o << rows; }
    const int status = exitStatusOf([&] {
        if (!addressSpaceLimited(256)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", emptyTable);
        comparisonTable() = table;
        BloomFilter filter(1 << 16, 3, 31);
        std::string defect, warning;
        insertReference(ref, filter, defect, warning);
        _exit(97);
    }, err);
    const bool limited = addressSpaceCanBeLimited();
    assert(status == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    if (limited) {
        std::ifstream in(err);
        const std::string said((std::istreambuf_iterator<char>(in)), {});
        assert(said == "Error: not enough memory for the test; nothing would need less\n");
        assert(sizeOf(table) == 0);
    }
    assert(comparisonTable().empty());                  // the child's table was the child's

    { std::ofstream o(table); o << rows; }
    emptyTable();                                       // no comparison has opened a table: nothing is touched
    assert(sizeOf(table) == static_cast<long>(rows.size()));
    comparisonTable() = table;
    emptyTable();                                       // the rows written are taken back; the file stays
    assert(sizeOf(table) == 0);
    const int madeDir = mkdir("cmp_mem_dir", 0777);
    assert(madeDir == 0);
    comparisonTable() = "cmp_mem_dir";
    emptyTable();                                       // what cannot be emptied stays as it is
    assert(sizeOf("cmp_mem_dir") >= 0);
    rmdir("cmp_mem_dir");
    comparisonTable() = "/dev/null";
    emptyTable();
    assert(sizeOf("/dev/null") == 0);
    comparisonTable().clear();

    for (const std::string& f : {ref, table, err}) std::remove(f.c_str());
    std::cerr << "PASSED: Test a reference there is no memory to read ends the comparison with its general line"
              << (limited ? "" : " (the request under a limit of address space was left out)") << "\n";
}

int main() {
#ifdef _OPENMP
    // One thread, unless a test asks for more: identifyDifference takes the number
    // OpenMP has, every core of the machine by default, and a filter for each.
    omp_set_num_threads(1);
#endif
    CompareSketchConfig cfg;
    cfg.kmerLen = 10;
    cfg.bits = 128;
    cfg.nhash = 3;
    cfg.dbfSize = 100;

    testNoMemoryForFilter();        // first: it forks, and has to while the process has one thread
    testNoMemoryForReference();     // and this one
    testLoadBloomFilter(cfg);
    testCheckBloomFilterIdentical(cfg);
    testCheckBloomFilterDifferent(cfg);
    testUnusableOptions();
    testDerivedHashes();
    testSortHashes();
    testBatchSize();
    writeCmpRefs();
    testCountAbsent();
    testComparisonPath();
    testNoKmerReference();
    testRowOrder();
    testUnusableSizes();
    testReferenceDefects();
    removeCmpRefs();

    std::cerr << "CompareSketch: All tests PASSED!\n\n";
    return 0;
}