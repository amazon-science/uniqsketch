// The suites check with assert(); with NDEBUG defined (CMake's RelWithDebInfo and
// MinSizeRel, a packager's CPPFLAGS) every check compiled away, calls made inside
// an assert were not made at all, and the suite still printed PASSED and exited 0.
#undef NDEBUG
#include <fstream>
#include <iterator>
#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <cassert>
#include <sys/mman.h>
#include <unistd.h>
#include <zlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "SequenceUtil.hpp"
#include "TestUtil.hpp"
#include "UniqSketchUtil.hpp"
#include "OptionUtil.hpp"

// The candidate fixtures (expected_ref_test_*.tsv) are in the text form the
// candidate files had before they went binary: one line per unique k-mer,
// `canonical k-mer <TAB> position <TAB> contig`, in scan order. They stay the
// ground truth; the helpers below translate between them and the binary files.

static std::vector<std::string> fileLines(const std::string& path) {
    std::vector<std::string> lines;
    std::ifstream in(path);
    for (std::string l; std::getline(in, l);) lines.push_back(l);
    return lines;
}

// Spell a candidate file out as the text fixture would: the canonical k-mer at
// each recorded position of the reference, with the position and contig.
static std::vector<std::string> candidateLines(const std::string& candPath) {
    CandidateSet cand;
    bool ok = readCandidates(candPath, cand);
    assert(ok);
    std::vector<std::string> contigs;
    scanFasta(cand.refPath, [&](const std::string&, std::string& seq, size_t) { contigs.push_back(std::move(seq)); });
    assert(contigs.size() == cand.runs.size());
    std::vector<std::string> lines;
    for (size_t r = 0; r < cand.runs.size(); r++) {
        assert(contigs[r].size() == cand.runs[r].seqLen);
        for (uint32_t p : cand.runs[r].pos)
            lines.push_back(get_canonical(contigs[r].substr(p, cand.k)) + "\t" + std::to_string(p) +
                            "\t" + cand.runs[r].name);
    }
    return lines;
}

// The reverse: a binary candidate file from a text fixture, for the reference
// the fixture describes.
static void candidatesFromText(const std::string& textPath, const std::string& refPath,
                               const std::string& candPath, unsigned k) {
    std::map<std::string, std::vector<uint32_t>> posByContig;
    for (const std::string& l : fileLines(textPath)) {
        std::istringstream ls(l);
        std::string seq, contig; uint32_t pos;
        ls >> seq >> pos >> contig;
        posByContig[contig].push_back(pos);
    }
    CandidateWriter w(candPath, k, refPath);
    scanFasta(refPath, [&](const std::string& header, const std::string& seq, size_t) {
        w.beginContig(header, seq.size());
        for (uint32_t p : posByContig[header]) w.add(p);
        w.endContig();
    });
    assert(w.good());
}

void testIdentifyUniqKmers(const UniqSketchConfig& cfg,
                           const std::vector<std::string>& refFiles) {
    std::cerr << "START: Test identifyUniqKmers... \t";

    /*
    ref_test_1: {CAGGCTACAAA, GAGACTGAACT} -> 4 kmers of 10bp
    ref_test_2: {CTTAGCTGAGG, CAGGCTACAAC} -> 4 kmers of 10bp

    CAGGCTACAA is shared, so canonical unique sets are:
    ref_test_1: {AGGCTACAAA, GAGACTGAAC, AGACTGAACT}
    ref_test_2: {CTCAGCTAAG, CCTCAGCTAA, AGGCTACAAC}
    */
    // A carried pool left beside a candidate file by an earlier build in the same
    // directory must not survive the scan: selection takes its existence as the
    // sign that one was made for this reference, and would draw from it.
    { std::ofstream stale("ref_test_1.carried"); stale << "left by an earlier build\n"; }
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    identifyUniqKmers(cfg, refFiles, dbFilter);
    assert(!std::ifstream("ref_test_1.carried").good());

    assert(candidateLines("ref_test_1.cand") == fileLines("expected_ref_test_1.tsv"));
    assert(candidateLines("ref_test_2.cand") == fileLines("expected_ref_test_2.tsv"));
    // The stat file names the candidate files with their counts.
    std::vector<std::string> stat = fileLines(cfg.refstat);
    assert(stat.size() == 2);
    assert(stat[0] == "./ref_test_1.cand\t3\t0" && stat[1] == "./ref_test_2.cand\t3\t1");

    std::cerr << "PASSED: Test identifyUniqKmers\n";
}

// A k-mer that occurs twice inside the representative is not a group signature.
//
// loadBFfa marks such a k-mer solid on its second sighting, so a leaf never gets
// one. loadBFfaGroup counts each k-mer once per group, which is what makes a
// k-mer shared by every member the best kind of group signature, but left at
// that the second copy inside a single genome never reaches the solid filter
// either. Multi-copy k-mers sit in mobile elements, so they are the sequence
// most likely to be present in organisms outside the index entirely: a two-copy
// erm(B) in one representative turned ~250 reads of a human gut metagenome,
// which held no Escherichia at all, into a family call.
//
// One k-mer per contig keeps the fixture unambiguous.
void testGroupRepeatExclusion(UniqSketchConfig cfg) {
    std::cerr << "START: Test group repeat exclusion... \t";
    const std::string dup     = "ACGTACGTAC";   // twice in the representative
    const std::string shared  = "TTGGTTGGTT";   // once in the representative, once in the member
    const std::string solo    = "AAACCCGGGT";   // once, representative only
    const std::string memOnly = "GGGTTTAAAC";   // once, member only
    {
        std::ofstream rep("group_rep.fa");
        rep << ">dup_a\n" << dup << "\n>dup_b\n" << dup << "\n"
            << ">shared\n" << shared << "\n>solo\n" << solo << "\n";
        std::ofstream mem("group_mem.fa");
        mem << ">shared\n" << shared << "\n>mem_only\n" << memOnly << "\n";
    }
    // Sized well clear of a solid-filter false positive, which would show up
    // here as a missing signature rather than a surviving repeat.
    cfg.dbfSize = 64;
    cfg.sbfSize = 64;
    cfg.refstat = "db_uniq_count_group.tsv";
    std::vector<std::vector<std::string>> groups = {{"group_rep.fa", "group_mem.fa"}};
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    identifyGroupUniqKmers(cfg, groups, dbFilter);

    std::vector<std::string> seqs;
    for (const std::string& l : candidateLines("group_rep.cand"))
        seqs.push_back(l.substr(0, l.find('\t')));
    auto has = [&](const std::string& kmer) {
        return std::find(seqs.begin(), seqs.end(), get_canonical(kmer)) != seqs.end();
    };
    assert(!has(dup));      // the regression: neither copy may become a candidate
    assert(has(shared));    // a k-mer the whole group carries is still a signature
    assert(has(solo));
    assert(seqs.size() == 2);
    // Only the representative is scanned for candidates.
    std::vector<std::string> stat = fileLines(cfg.refstat);
    assert(stat.size() == 1 && stat[0] == "./group_rep.cand\t2\t0");

    std::remove("group_rep.fa");
    std::remove("group_mem.fa");
    std::remove("group_rep.cand");
    std::remove(cfg.refstat.c_str());
    std::cerr << "PASSED: Test group repeat exclusion\n";
}

// loadBFfaGroups must leave the distinct and solid filters bit for bit as the
// serial scan does (loadBFfaGroup on each group in turn), on any thread count:
// the partitioned scan replays the serial order of operations on every block, so
// the filters' false positives, and through them the candidates, cannot depend
// on scheduling. The groups exercise every path: a five-genome group with a
// contig longer than one hashing piece, the representative's internal repeat, a
// k-mer shared by two members but not the representative, k-mers shared by the
// whole group, runs of N, a contig shorter than k and a gzip member; a group of
// one (loadBFfa's rule, no group-private filters); a group of two; a run of
// three singles, which the scanner feeds as one stream (flushed by size, not per
// genome), the middle one gzipped and the last repeating k-mers of the first.
// A small flush size forces several flushes within and across files.
//
// The filters are thin (16 bits per element) so that false positives are
// common, and the test first checks that it can see order dependence at all:
// the serial scan with the groups in reverse order must give different filters.
// Without that, a replay that silently fell back to some other order could pass.
void testGroupScanIdentical() {
    std::cerr << "START: Test group scan identical to serial on any thread count... \t";
    uint64_t s = 0x9E3779B97F4A7C15ull;
    auto rnd = [&s]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; };
    auto dna = [&](size_t n) {
        std::string d(n, 'A');
        for (char& c : d) c = "ACGT"[rnd() & 3];
        return d;
    };
    auto mutate = [&](std::string d, size_t every) {
        for (size_t i = every / 2; i < d.size(); i += every) d[i] = "ACGT"[(rnd() & 3)];
        return d;
    };
    const std::string core = dna(600000);                 // > 2^18 k-mers: several hashing pieces
    const std::string repeat = dna(5000);
    const std::string pairShared = dna(2000);             // in two members, not the representative
    const std::vector<std::vector<std::string>> groups = {
        {"pgroup_rep.fa", "pgroup_m1.fa", "pgroup_m2.fa", "pgroup_m3.fa", "pgroup_m4.fa.gz"},
        {"pgroup_s1.fa"},
        {"pgroup_p1.fa", "pgroup_p2.fa"},
        {"pgroup_s2.fa"},
        {"pgroup_s3.fa.gz"},
        {"pgroup_s4.fa"},
    };
    {
        std::ofstream rep(groups[0][0]);
        rep << ">core\n" << core << "\n"
            << ">rep_dup\n" << dna(20000) << repeat << dna(20000) << repeat << dna(3000) << "\n"
            << ">with_n\n" << dna(4000) << std::string(50, 'N') << dna(4000) << "\n"
            << ">short\nACGTACGT\n"
            << ">tail\n" << dna(30000) << "\n";
        std::ofstream m1(groups[0][1]);
        m1 << ">m1_core\n" << mutate(core, 997) << "\n>m1_own\n" << dna(100000) << pairShared << "\n";
        std::ofstream m2(groups[0][2]);
        m2 << ">m2_core\n" << mutate(core, 1009) << "\n>m2_own\n" << pairShared << dna(90000) << "\n";
        std::ofstream m3(groups[0][3]);
        m3 << ">m3_core\n" << mutate(core, 1013) << "\n>m3_own\n" << dna(110000) << "\n";
        std::ostringstream m4;
        m4 << ">m4_core\n" << mutate(core, 1019) << "\n>m4_own\n" << dna(70000) << "\n";
        gzFile g = gzopen(groups[0][4].c_str(), "wb");
        assert(g);
        const std::string m4s = m4.str();
        assert(gzwrite(g, m4s.data(), static_cast<unsigned>(m4s.size())) == static_cast<int>(m4s.size()));
        gzclose(g);
        // A single with its own internal repeat (solid for it, as loadBFfa rules),
        // a pair sharing most of their sequence, and a plain single.
        const std::string dup = dna(3000);
        std::ofstream s1(groups[1][0]);
        s1 << ">s1\n" << dna(150000) << dup << dna(50000) << dup << dna(20000) << "\n";
        const std::string pairCore = dna(200000);
        std::ofstream p1(groups[2][0]);
        p1 << ">p1\n" << pairCore << dna(30000) << "\n";
        std::ofstream p2(groups[2][1]);
        p2 << ">p2_a\n" << mutate(pairCore, 503) << "\n>p2_b\n" << dna(40000) << "\n";
        const std::string s2Seq = dna(180000);
        std::ofstream s2(groups[3][0]);
        s2 << ">s2\n" << s2Seq << "\n";
        std::ostringstream s3;
        s3 << ">s3_a\n" << dna(60000) << "\n>s3_b\n" << mutate(pairCore, 211) << "\n";
        gzFile g3 = gzopen(groups[4][0].c_str(), "wb");
        assert(g3);
        const std::string s3s = s3.str();
        assert(gzwrite(g3, s3s.data(), static_cast<unsigned>(s3s.size())) == static_cast<int>(s3s.size()));
        gzclose(g3);
        std::ofstream s4(groups[5][0]);
        s4 << ">s4_a\n" << mutate(s2Seq, 307) << "\n>s4_b\n" << dna(25000) << dup << "\n";
    }
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 16;                                         // thin filters: false positives are common
    cfg.dbfSize = 2200000;
    cfg.sbfSize = 1100000;
    auto bitsOf = [&](const BloomFilter& db, const BloomFilter& sb) {
        std::string bits(reinterpret_cast<const char*>(const_cast<BloomFilter&>(db).getFilter()), db.sizeBytes());
        bits.append(reinterpret_cast<const char*>(const_cast<BloomFilter&>(sb).getFilter()), sb.sizeBytes());
        return bits;
    };
    auto serial = [&](const std::vector<std::vector<std::string>>& gs) {
        BloomFilter db(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        BloomFilter sb(cfg.m2(), cfg.nhash2, cfg.kmerLen);
        for (const auto& g : gs) loadBFfaGroup(cfg, g, db, sb);
        assert(db.get_pop() > 0 && sb.get_pop() > 0);
        return bitsOf(db, sb);
    };
    auto scanned = [&](size_t flushBases) {
        BloomFilter db(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        BloomFilter sb(cfg.m2(), cfg.nhash2, cfg.kmerLen);
        loadBFfaGroups(cfg, groups, db, sb, flushBases);
        return bitsOf(db, sb);
    };
    const std::string reference = serial(groups);
    // The test has teeth: order dependence is visible in these filters. It shows
    // in the solid filter only; the distinct filter is a union of the k-mers each
    // group admits (a group-private decision), so it is the same in any order.
    std::vector<std::vector<std::string>> reversed(groups.rbegin(), groups.rend());
    const std::string reorderedRef = serial(reversed);
    const size_t dbBytes = BloomFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen).sizeBytes();
    assert(reorderedRef != reference);
    assert(reorderedRef.compare(0, dbBytes, reference, 0, dbBytes) == 0);
    auto check = [&](const std::string& got) {
        if (BloomFilter::kPartitioned) {
            assert(got == reference);
        } else {
            // Standard filter: no partitions, groups go one per thread, and the
            // solid filter depends on how they interleave. The distinct filter
            // must still come out the same.
            assert(got.compare(0, dbBytes, reference, 0, dbBytes) == 0);
        }
    };
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    for (int threads : {1, 8}) {
        omp_set_num_threads(threads);
        check(scanned(100000));                           // several flushes within and across files
        check(scanned(size_t(32) << 20));                 // the default: one flush per file side
    }
    omp_set_num_threads(savedThreads);
#else
    check(scanned(100000));
    check(scanned(size_t(32) << 20));
#endif
    for (const auto& g : groups)
        for (const std::string& f : g) std::remove(f.c_str());
    std::cerr << "PASSED: Test group scan identical to serial on any thread count\n";
}

// The scanner's pair of group-private filters, kept from group to group and from
// one load to the next (GroupScanner::loadGroup) where every group had a pair of
// its own: the distinct and solid filters must still be those of the serial scan,
// which constructs a pair per group (loadBFfaGroup).
//
// What a pair that kept bits of the group before it would do is made certain
// here, not left to a false positive. Groups A and B have files of the same
// sizes, so their filters have the same sizes and a k-mer falls on the same bits
// in both, and B's representative holds a stretch of A's. Through a seen filter
// with A's bits that stretch would not be B's to admit: it would miss the solid
// filter, where a k-mer of two groups belongs, and in a load of B that follows a
// load of A, into other filters, it would miss the distinct filter. Through a
// representative's filter with A's bits it would be a repeat inside B's
// representative, and that load would put all of it in the solid filter, where
// only the part D holds as well belongs. C is larger than both (the pair has to
// take more memory) and D smaller (the pair is emptied at a smaller size,
// another block count).
//
// That the pair is kept is checked on the memory the scanner holds: after the
// four groups it is that of C's pair, the largest, not that of D's, the last,
// and it is still C's after a second load of smaller groups. A scanner refers
// to its configuration, and a pair per group had the configuration's hash count
// and k-mer length at each group; the kept pair has to follow them, so a load
// after either has changed must give the serial scan's filters for the new
// value and leave the scanner with a pair made for it (B's memory, not C's).
//
// The filters of these groups are 1.6 MB at most, below the size from which a
// filter is cleared by several threads (eight chunks of 4 MB or more), so that
// clearing is checked on a filter of its own at the end: 40 MB of a filter that
// held 64 MB.
void testGroupScanFiltersReused() {
    std::cerr << "START: Test group scan with the group filters kept between groups... \t";
    uint64_t s = 0xD1B54A32D192ED03ull;
    auto rnd = [&s]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; };
    auto dna = [&](size_t n) {
        std::string d(n, 'A');
        for (char& c : d) c = "ACGT"[rnd() & 3];
        return d;
    };
    auto write = [](const std::string& path, const std::string& seq) {
        std::ofstream out(path);
        out << ">" << path << "\n" << seq << "\n";
    };
    const std::string stretch = dna(10000);
    const std::vector<std::string> A = {"rgroup_a_rep.fa", "rgroup_a_mem.fa"};
    const std::vector<std::string> B = {"rgroup_b_rep.fa", "rgroup_b_mem.fa"};
    const std::vector<std::string> C = {"rgroup_c_rep.fa", "rgroup_c_m1.fa", "rgroup_c_m2.fa"};
    const std::vector<std::string> D = {"rgroup_d_rep.fa", "rgroup_d_mem.fa"};
    write(A[0], stretch + dna(20000));
    write(A[1], dna(25000));
    write(B[0], dna(20000) + stretch);
    write(B[1], dna(25000));
    write(C[0], dna(65000) + stretch);
    write(C[1], dna(60000));
    write(C[2], stretch + dna(50000));
    write(D[0], dna(5000) + stretch.substr(0, 2500));
    write(D[1], dna(4000));
    assert(uncompressedSize(A[0]) == uncompressedSize(B[0]) && uncompressedSize(A[1]) == uncompressedSize(B[1]));

    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.dbfSize = 350000;
    cfg.sbfSize = 50000;
    const unsigned nh = std::max(cfg.nhash1, cfg.nhash2);
    const size_t dbBytes = BloomFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen).sizeBytes();
    auto bitsOf = [&](BloomFilter& db, BloomFilter& sb) {
        std::string bits(reinterpret_cast<const char*>(db.getFilter()), db.sizeBytes());
        bits.append(reinterpret_cast<const char*>(sb.getFilter()), sb.sizeBytes());
        return bits;
    };
    // The serial scan's filters, and whether they hold the whole stretch.
    struct Serial { std::string bits; bool stretchDistinct, stretchSolid; };
    auto serial = [&](const std::vector<std::vector<std::string>>& gs) {
        BloomFilter db(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        BloomFilter sb(cfg.m2(), cfg.nhash2, cfg.kmerLen);
        for (const auto& g : gs) loadBFfaGroup(cfg, g, db, sb);
        Serial r{bitsOf(db, sb), true, true};
        for (ntHashIterator itr(stretch, nh, cfg.kmerLen); itr != itr.end(); ++itr) {
            r.stretchDistinct = r.stretchDistinct && db.contains(*itr);
            r.stretchSolid = r.stretchSolid && sb.contains(*itr);
        }
        return r;
    };
    auto scanned = [&](GroupScanner& scanner, const std::vector<std::vector<std::string>>& gs) {
        BloomFilter db(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        BloomFilter sb(cfg.m2(), cfg.nhash2, cfg.kmerLen);
        scanner.load(gs, db, sb);
        return bitsOf(db, sb);
    };
    auto same = [&](const std::string& got, const std::string& want) {
        // Standard filter: the groups go one per thread, each with a pair of its
        // own, and only the distinct filter is the same in any order
        // (testGroupScanIdentical).
        return BloomFilter::kPartitioned ? got == want : got.compare(0, dbBytes, want, 0, dbBytes) == 0;
    };
    const std::vector<std::vector<std::string>> all = {A, B, C, D}, first = {C, A}, second = {B, D};
    const Serial wantAll = serial(all), wantFirst = serial(first), wantSecond = serial(second);
    // What a kept bit would change is there to change: the stretch is solid after
    // the four groups; B and D alone put all of it in the distinct filter and not
    // all of it in the solid one.
    assert(wantAll.stretchSolid && wantSecond.stretchDistinct && !wantSecond.stretchSolid);
    // The memory of a group's pair, as loadGroup sizes it; none is the scanner's
    // with the standard filter, whose groups have pairs of their own.
    auto pairBytes = [&](const std::vector<std::string>& g) {
        if (!BloomFilter::kPartitioned) return size_t(0);
        size_t bases = 0;
        for (const std::string& f : g) bases += uncompressedSize(f);
        return BloomFilter(seenFilterBits(cfg, bases), cfg.nhash1, cfg.kmerLen).sizeBytes() +
               BloomFilter(uncompressedSize(g[0]) * 64, cfg.nhash1, cfg.kmerLen).sizeBytes();
    };
    assert(!BloomFilter::kPartitioned || (pairBytes(C) > pairBytes(B) && pairBytes(B) > pairBytes(D)));
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    omp_set_num_threads(8);
#endif
    {
        GroupScanner one(cfg);
        assert(one.pairBytesHeld() == 0);
        assert(same(scanned(one, all), wantAll.bits));
        assert(one.pairBytesHeld() == pairBytes(C));          // the largest pair's, after D's group
        GroupScanner two(cfg, 15000);                         // several flushes within a group
        assert(same(scanned(two, first), wantFirst.bits));
        assert(same(scanned(two, second), wantSecond.bits));  // B after A, in a load of its own
        assert(two.pairBytesHeld() == pairBytes(C));          // kept from one load to the next
        // Two hashes where the loads before had five. With two, a group's filters
        // take some k-mers for seen already that they would not with five (64 bits
        // per k-mer: eight k-mers to a block of 512 bits, 16 of them set), and a
        // pair left with five hashes gives other filters than the serial scan's.
        const UniqSketchConfig was = cfg;
        cfg.nhash1 = 2;
        assert(same(scanned(two, second), serial(second).bits));
        assert(two.pairBytesHeld() == pairBytes(B));          // made for this configuration, at B's sizes
        // Then another k-mer length. No result depends on the one a group filter
        // was made with (the scanner hands the filters hash values), so that the
        // pair is made anew shows in its memory alone: B's again after C's.
        assert(same(scanned(two, first), serial(first).bits));
        assert(two.pairBytesHeld() == pairBytes(C));
        cfg.kmerLen = 25;
        assert(same(scanned(two, second), serial(second).bits));
        assert(two.pairBytesHeld() == pairBytes(B));
        cfg = was;
    }
    for (const auto& g : all)
        for (const std::string& f : g) std::remove(f.c_str());

    // A filter cleared by several threads (ten chunks of 4 MB, eight threads): 40 MB
    // of one that held 64 MB, with bits all over it, against a constructed one:
    // empty and in the memory it had, the same answers to the same inserts, and
    // bit for bit the same after them.
    {
        std::vector<uint64_t> h(cfg.nhash1);
        BloomFilter reused(size_t(64) << 23, cfg.nhash1, cfg.kmerLen);
        for (int i = 0; i < 100000; i++) {
            for (auto& v : h) v = rnd();
            reused.insert(h.data());
        }
        const unsigned char* const at = reused.getFilter();
        reused.reset(size_t(40) << 23);
        assert(reused.getFilter() == at && reused.heldBytes() == size_t(64) << 20);
        BloomFilter built(size_t(40) << 23, cfg.nhash1, cfg.kmerLen);
        assert(reused.sizeBytes() == built.sizeBytes() && reused.get_pop() == 0);
        for (int i = 0; i < 100000; i++) {
            for (auto& v : h) v = rnd();
            assert(reused.insert_make_change(h.data()) == built.insert_make_change(h.data()));
        }
        assert(std::equal(reused.getFilter(), reused.getFilter() + reused.sizeBytes(), built.getFilter()));
    }
#ifdef _OPENMP
    omp_set_num_threads(savedThreads);
#endif
    std::cerr << "PASSED: Test group scan with the group filters kept between groups\n";
}

// Write `content` to `path` gzip-compressed.
static void writeGzip(const std::string& path, const std::string& content) {
    gzFile g = gzopen(path.c_str(), "wb");
    assert(g);
    int n = gzwrite(g, content.data(), static_cast<unsigned>(content.size()));
    assert(n == static_cast<int>(content.size()));
    gzclose(g);
}

static std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

// canWriteFile / canWriteDir: what the tools ask of their outputs before they
// start. A probe must neither empty an existing file nor leave one behind.
void testOutputProbes() {
    std::cerr << "START: Test output probes... \t";
    { std::ofstream f("probe_existing.txt"); f << "kept\n"; }
    assert(canWriteFile("probe_existing.txt"));
    assert(fileLines("probe_existing.txt") == std::vector<std::string>({"kept"}));
    assert(canWriteFile("probe_new.txt"));
    assert(!fileExists("probe_new.txt"));                   // the probe's own file is gone again
    assert(!canWriteFile("probe_no_such_dir/out.tsv"));     // a missing directory
    assert(!canWriteFile("."));                             // a directory is not a file
    assert(canWriteDir("."));
    assert(!canWriteDir("probe_no_such_dir"));
    assert(!canWriteDir("probe_existing.txt"));             // a file is not a directory
    std::remove("probe_existing.txt");
    std::cerr << "PASSED: Test output probes\n";
}

// sketchFileDefect: what uniqsketch refuses an -o for before it writes anything.
// The sketch file is one the build reads, a reference, a list or the tree of
// --tree-file: under the name the build reads it by, under another spelling of the
// path, under a second name and through a symbolic link, the file being told by
// device and inode (isOneFile, which is asked as well about one inode number on
// two devices). The message names -o and the input as they were given and says
// which input it is; of a file that is two inputs it names the first, a reference
// before a list before the tree file. Nothing under -o, another file (an earlier
// sketch, a copy of a reference with its bytes), a link that names nothing and
// what is no regular file have no defect: such a build writes as it did. The
// function writes nothing.
void testSketchFileDefect() {
    std::cerr << "START: Test an -o that names a file the build reads... \t";
    auto put = [](const std::string& path, const std::string& text) {
        std::ofstream out(path);
        out << text;
    };
    auto made = [](int result) {
        assert(result == 0);
        (void)result;
    };
    const std::string ref = "sfd_ref.fa", other = "sfd_other.fa", list = "sfd_list.txt", tree = "sfd_tree.tsv";
    const std::string hard = "sfd_hard.tsv", linked = "sfd_link.tsv", dangling = "sfd_dangling.tsv", dir = "sfd_dir";
    const std::string sketch = "sfd_sketch.tsv", copy = "sfd_copy.fa", reference = ">a reference\nACGT\n";
    for (const std::string& f : {hard, linked, dangling, sketch, copy}) std::remove(f.c_str());
    rmdir(dir.c_str());
    put(ref, reference);
    put(other, ">another\nTTTT\n");
    put(list, other + "\n" + ref + "\n");
    put(tree, "node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n");
    const std::vector<std::string> refs = {other, ref}, lists = {list}, none;
    auto is = [](const std::string& under, const std::string& input) {
        return "the sketch file (-o) " + under + " is " + input + ", which this build reads; nothing was written";
    };

    // Each of the three inputs under the name the build reads it by, the second reference as the first.
    assert(sketchFileDefect(other, refs, lists, tree) == is(other, "the reference file " + other));
    assert(sketchFileDefect(ref, refs, lists, tree) == is(ref, "the reference file " + ref));
    assert(sketchFileDefect(list, refs, lists, tree) == is(list, "the list file " + list));
    assert(sketchFileDefect(tree, refs, lists, tree) == is(tree, "the tree file " + tree + " (--tree-file)"));
    // The second of two lists. And a file that this build does not read is another file: a build without that
    // reference, without a list, without --tree-file.
    assert(sketchFileDefect(list, refs, {tree, list}, "") == is(list, "the list file " + list));
    assert(sketchFileDefect(ref, {other}, lists, tree).empty());
    assert(sketchFileDefect(list, refs, none, tree).empty());
    assert(sketchFileDefect(tree, refs, lists, "").empty());

    // Told by device and inode. Another spelling of the path, of -o and of the input.
    made(mkdir(dir.c_str(), 0777));
    char here[4096];
    const bool known = getcwd(here, sizeof here) != nullptr;
    assert(known);
    (void)known;
    for (const std::string& spelled : {"./" + ref, dir + "/../" + ref, std::string(here) + "/" + ref}) {
        assert(sketchFileDefect(spelled, refs, lists, tree) == is(spelled, "the reference file " + ref));
        assert(sketchFileDefect(ref, {other, spelled}, lists, tree) == is(ref, "the reference file " + spelled));
    }
    // A second name of the file, and a symbolic link to it: as -o, and as the name the build reads it by.
    made(link(ref.c_str(), hard.c_str()));
    made(symlink(ref.c_str(), linked.c_str()));
    for (const std::string& name : {hard, linked}) {
        assert(sketchFileDefect(name, refs, lists, tree) == is(name, "the reference file " + ref));
        assert(sketchFileDefect(ref, {name}, none, "") == is(ref, "the reference file " + name));
        assert(sketchFileDefect(ref, {other}, {name}, "") == is(ref, "the list file " + name));
        assert(sketchFileDefect(ref, {other}, none, name) == is(ref, "the tree file " + name + " (--tree-file)"));
    }
    assert(sketchFileDefect(hard, {linked}, none, "") == is(hard, "the reference file " + linked));
    // The comparison itself (isOneFile), on what stat gives. The files of a test are on one device, where one
    // inode number is one file, so the device is changed by hand: one number on two devices is two files (a
    // comparison by the number alone takes them for one), as two numbers on one device are.
    struct stat one, two;
    made(stat(ref.c_str(), &one));
    made(stat(hard.c_str(), &two));
    assert(isOneFile(one, two) && isOneFile(two, one));
    two.st_dev = one.st_dev + 1;
    assert(two.st_ino == one.st_ino && !isOneFile(one, two) && !isOneFile(two, one));
    made(stat(other.c_str(), &two));
    assert(two.st_dev == one.st_dev && two.st_ino != one.st_ino && !isOneFile(one, two) && !isOneFile(two, one));

    // One line: a file that is two inputs is named as the first of them, reference, list, tree file.
    assert(sketchFileDefect(ref, refs, {ref}, ref) == is(ref, "the reference file " + ref));
    assert(sketchFileDefect(ref, {other}, {list, ref}, ref) == is(ref, "the list file " + ref));
    assert(sketchFileDefect(ref, {hard, ref}, none, "") == is(ref, "the reference file " + hard));

    // No defect. Nothing under -o yet, which is what a build is usually given.
    assert(sketchFileDefect(sketch, refs, lists, tree).empty());
    // Another file: an earlier sketch, and a copy of a reference, which has its bytes and is not that file.
    put(sketch, "earlier\n");
    put(copy, reference);
    assert(sketchFileDefect(sketch, refs, lists, tree).empty());
    assert(sketchFileDefect(copy, refs, lists, tree).empty());
    // A symbolic link that names nothing, and one to another file.
    made(symlink("sfd_no_such_file.tsv", dangling.c_str()));
    assert(sketchFileDefect(dangling, refs, lists, tree).empty());
    std::remove(dangling.c_str());
    made(symlink(sketch.c_str(), dangling.c_str()));
    assert(sketchFileDefect(dangling, refs, lists, tree).empty());
    // What is no regular file, though the build is given it as an input too: a device, a directory.
    assert(sketchFileDefect("/dev/null", {"/dev/null", ref}, {"/dev/null"}, "/dev/null").empty());
    assert(sketchFileDefect(dir, {dir}, {dir}, dir).empty());

    // Nothing was written: every file has the bytes it had, and the name that a link pointed at is still not there.
    assert(slurp(ref) == reference && slurp(hard) == reference && slurp(copy) == reference);
    assert(slurp(other) == ">another\nTTTT\n" && slurp(list) == other + "\n" + ref + "\n" && slurp(sketch) == "earlier\n");
    assert(!fileExists("sfd_no_such_file.tsv"));
    for (const std::string& f : {ref, other, list, tree, hard, linked, dangling, sketch, copy}) std::remove(f.c_str());
    rmdir(dir.c_str());
    std::cerr << "PASSED: Test an -o that names a file the build reads\n";
}

// scanFasta reads a FASTA with CRLF line endings as the same contigs: the
// carriage return is part of the line ending, not of the header or the sequence.
void testScanFastaLineEndings() {
    std::cerr << "START: Test scanFasta line endings... \t";
    const std::string lf = ">c1 first\nACGTAC\nGTTGCA\n>c2\nTTTTGG\n";
    std::string crlf;
    for (char c : lf) { if (c == '\n') crlf += '\r'; crlf += c; }
    { std::ofstream o("scan_lf.fa", std::ios::binary); o << lf; }
    { std::ofstream o("scan_crlf.fa", std::ios::binary); o << crlf; }
    auto contigs = [](const char* path) {
        std::vector<std::pair<std::string, std::string>> got;
        scanFasta(path, [&](const std::string& header, std::string& seq, size_t) { got.emplace_back(header, seq); });
        return got;
    };
    const std::vector<std::pair<std::string, std::string>> expect = {{"c1_first", "ACGTACGTTGCA"}, {"c2", "TTTTGG"}};
    assert(contigs("scan_lf.fa") == expect);
    assert(contigs("scan_crlf.fa") == expect);
    // Soft-masked sequence comes back upper-case; the header keeps its case.
    { std::ofstream o("scan_masked.fa", std::ios::binary); o << ">c1 first\nACGtac\ngttGCA\n>c2\nttttgg\n"; }
    assert(contigs("scan_masked.fa") == expect);
    std::remove("scan_masked.fa");
    std::remove("scan_lf.fa");
    std::remove("scan_crlf.fa");
    std::cerr << "PASSED: Test scanFasta line endings\n";
}

// exitStatusOf (TestUtil.hpp) runs a check that ends the process in a child. The test that asks it has
// to be the first one main() runs, so that the process has one thread when it forks.

// What a reference file can begin with. Sequence before the first header line is
// refused by headerLineDefect, which uniqsketch asks of every reference before it
// reads any, and by scanFasta, which ends the process on it, in the same words. A
// file whose first line that holds text is a header line, and one without such a
// line, is read as it was before the check.
void testScanFastaHeaderLine() {
    std::cerr << "START: Test scanFasta header line... \t";
    using Contigs = std::vector<std::pair<std::string, std::string>>;
    auto write = [](const std::string& path, const std::string& bytes, bool gz) {
        if (gz) writeGzip(path, bytes);
        else { std::ofstream o(path, std::ios::binary); o << bytes; }
    };
    auto contigs = [](const std::string& path) {
        Contigs got;
        scanFasta(path, [&](const std::string& header, std::string& seq, size_t) { got.emplace_back(header, seq); });
        return got;
    };
    const std::string plain = "hdr_probe.fa", gzip = "hdr_probe.fa.gz", err = "hdr_probe.err";

    struct Read { std::string bytes; Contigs contigs; };
    const std::vector<Read> read = {
        {">c1 first\nACGT\nAC\n>c2\nTTGG\n", {{"c1_first", "ACGTAC"}, {"c2", "TTGG"}}},
        {"", {}},                                                           // an empty file
        {"\n\n", {{"", ""}}},                                               // empty lines only
        {"\n\n>c1\nACGT\n", {{"", ""}, {"c1", "ACGT"}}},                    // empty lines, then the header
        {"\r\n\r\n>c1\r\nACGT\r\n", {{"", ""}, {"c1", "ACGT"}}},            // the same with CRLF line endings
        {">c1\n>c2\n", {{"c1", ""}, {"c2", ""}}},                           // header lines only
        {">\nACGT\n>c2\nTT\n", {{"", "ACGT"}, {"c2", "TT"}}},               // '>' alone is a header line
        // Passed over before the first header line, as comparesketch passes over them: a line of
        // blanks, comment lines, a byte-order mark and blanks before the '>'. The contig before the
        // first header is named after the first line, less its first byte, as it always was.
        {" \n>c1\nACGT\n", {{"", ""}, {"c1", "ACGT"}}},
        {"\t \n>c1\nACGT\n", {{"_", ""}, {"c1", "ACGT"}}},
        {"; a comment\n>c1\nACGT\n", {{"_a_comment", ""}, {"c1", "ACGT"}}},
        {"# a > comment ACGT\n  ; another\n\n>c1\nACGT\n", {{"_a_>_comment_ACGT", ""}, {"c1", "ACGT"}}},
        {"\xEF\xBB\xBF>c1\nACGT\n", {{"c1", "ACGT"}}},
        {"\xEF\xBB\xBF\n \t>c1\nACGT\n", {{"", ""}, {"c1", "ACGT"}}},
        {"  >c1\nACGT\n >c2\nTT\n", {{"c1", "ACGT >C2TT"}}},                // only before the first header
    };
    for (const Read& r : read) {
        for (const std::string& path : {plain, gzip}) {
            write(path, r.bytes, path == gzip);
            assert(headerLineDefect(path).empty());
            assert(contigs(path) == r.contigs);
        }
    }

    struct Refused { std::string bytes; int line; std::string first; };
    const std::vector<Refused> refused = {
        {"ACGT\nACGT\n>B\nGG\n", 1, "'A'"},                 // a FASTA that lost its first line
        {"ACGT", 1, "'A'"},                                 // one line of sequence, no newline
        {"\n\nACGT\n>B\nGG\n", 3, "'A'"},                   // empty lines, then sequence
        {"\r\n\r\nACGT\r\n>B\r\nGG\r\n", 3, "'A'"},         // the same with CRLF line endings
        {"@r1\nACGT\n+\nIIII\n", 1, "'@'"},                 // a FASTQ file
        {" ACGT\n>c1\nACGT\n", 1, "0x20"},                  // blanks before sequence are no header line
        {"\xEF\xBB\xBF" "ACGT\n>c1\nACGT\n", 1, "'A'"},      // nor is a byte-order mark before sequence
        {"; a comment\nACGT\n>c1\nACGT\n", 2, "'A'"},        // sequence behind a comment line
        {"!!NA_SEQUENCE 1.0\n>c1\nACGT\n", 1, "'!'"},        // a line of text that is no comment
    };
    for (const Refused& r : refused) {
        for (const std::string& path : {plain, gzip}) {
            write(path, r.bytes, path == gzip);
            const std::string said = headerLineDefect(path);
            assert(said == path + ": sequence precedes the first header line: line " + std::to_string(r.line) +
                           " starts with " + r.first + ", not '>' (not FASTA, or the first header line is missing?)");
            // scanFasta: exit status 1, that message and nothing else, no contig handed over.
            const int status = exitStatusOf([&] {
                scanFasta(path, [](const std::string&, std::string&, size_t) { std::cerr << "a contig\n"; });
            }, err);
            assert(status == 1);
            assert(slurp(err) == "Error: " + said + "\n");
        }
    }

    // A reference cut short ends the scan the same way: exit status 1 and one line
    // that names the file. Lines that do not compress away, as in testGzLineReader.
    {
        std::string body = ">c1\n";
        unsigned x = 2024;
        for (int i = 0; i < 4000; i++) {
            for (int j = 0; j < 60; j++) { x = x * 1103515245u + 12345u; body += "ACGT"[(x >> 16) & 3]; }
            body += '\n';
        }
        writeGzip(gzip, body);
        const std::string bytes = slurp(gzip);
        { std::ofstream o(gzip, std::ios::binary); o.write(bytes.data(), static_cast<std::streamsize>(bytes.size() / 2)); }
        assert(headerLineDefect(gzip).empty());             // it begins as a FASTA file does
        const int status = exitStatusOf([&] { scanFasta(gzip, [](const std::string&, std::string&, size_t) {}); }, err);
        const std::string said = slurp(err);
        const std::string tail = " (truncated or corrupt file?)\n";
        assert(status == 1);
        assert(said.find("Error: " + gzip + ": ") == 0 && std::count(said.begin(), said.end(), '\n') == 1);
        assert(said.size() > tail.size() && said.compare(said.size() - tail.size(), tail.size(), tail) == 0);
    }
    for (const std::string& f : {plain, gzip, err}) std::remove(f.c_str());
    std::cerr << "PASSED: Test scanFasta header line\n";
}

// GzLineReader has std::getline's contract on plain and gzip files alike:
// empty lines are lines, the last line needs no newline, a trailing newline
// does not make an extra empty line, and a line longer than the read buffer
// comes back whole.
void testGzLineReader() {
    std::cerr << "START: Test GzLineReader... \t";
    std::string longLine(200000, 'A');
    std::string content = "first\n\nthird\r\n" + longLine + "\nlast";
    { std::ofstream o("gzline_plain.txt", std::ios::binary); o << content; }
    writeGzip("gzline.txt.gz", content);
    std::vector<std::string> expect = {"first", "", "third\r", longLine, "last"};
    for (const char* p : {"gzline_plain.txt", "gzline.txt.gz"}) {
        GzLineReader r(p);
        assert(r);
        std::vector<std::string> got;
        for (std::string l; r.getline(l);) got.push_back(l);
        assert(got == expect);
        std::string scratch;
        assert(!r.getline(scratch));             // stays at end
    }
    { std::ofstream o("gzline_nl.txt"); o << "a\nb\n"; }
    {
        GzLineReader r("gzline_nl.txt");
        std::vector<std::string> got;
        for (std::string l; r.getline(l);) got.push_back(l);
        assert(got == std::vector<std::string>({"a", "b"}));
    }
    GzLineReader missing("gzline_missing.txt");
    assert(!missing);
    std::string l;
    assert(!missing.getline(l));

    // A gzip stream cut short reads like a shorter file; failed() is how a caller
    // tells the two apart (scanFasta stops the build on it). Lines that do not
    // compress away, so that half of the bytes is half of the stream.
    {
        std::string body;
        unsigned x = 12345;
        for (int i = 0; i < 4000; i++) {
            for (int j = 0; j < 60; j++) { x = x * 1103515245u + 12345u; body += "ACGT"[(x >> 16) & 3]; }
            body += '\n';
        }
        writeGzip("gzline_whole.gz", body);
        std::ifstream in("gzline_whole.gz", std::ios::binary);
        std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        { std::ofstream o("gzline_cut.gz", std::ios::binary); o.write(bytes.data(), static_cast<std::streamsize>(bytes.size() / 2)); }
        GzLineReader whole("gzline_whole.gz"), cut("gzline_cut.gz");
        size_t nWhole = 0, nCut = 0;
        while (whole.getline(l)) ++nWhole;
        while (cut.getline(l)) ++nCut;
        assert(nWhole == 4000 && !whole.failed());
        assert(nCut < 4000 && cut.failed() && !cut.error().empty());
        std::remove("gzline_whole.gz");
        std::remove("gzline_cut.gz");
    }
    // Formats zlib would pass through as text, by their first bytes.
    {
        auto magic = [](const std::string& bytes) {
            { std::ofstream o("magic_probe.bin", std::ios::binary); o << bytes; }
            const char* f = unsupportedCompression("magic_probe.bin");
            return std::string(f ? f : "");
        };
        assert(magic("BZh91AY&SY") == "bzip2");
        assert(magic(std::string("\xFD" "7zXZ\0", 6) + "more") == "xz");
        assert(magic(std::string("PK\x03\x04", 4) + "more") == "zip");
        assert(magic("@read1\nACGT\n+\nIIII\n").empty());
        assert(magic(">contig\nACGT\n").empty());
        assert(magic("").empty());
        assert(unsupportedCompression("gzline.txt.gz") == nullptr);      // gzip is read
        std::remove("magic_probe.bin");
    }

    // uncompressedSize: the plain size, or the gzip trailer's.
    assert(uncompressedSize("gzline_plain.txt") == content.size());
    assert(uncompressedSize("gzline.txt.gz") == content.size());
    assert(uncompressedSize("gzline_missing.txt") == 0);

    for (const char* f : {"gzline_plain.txt", "gzline.txt.gz", "gzline_nl.txt"}) std::remove(f);
    std::cerr << "PASSED: Test GzLineReader\n";
}

// A gzipped reference is scanned like the plain one: same candidates, same
// name, same count in the stat file. Before this was true the gzipped genome
// silently got no candidates and the others' pools were inflated by everything
// they shared with it.
void testGzipReference(UniqSketchConfig cfg) {
    std::cerr << "START: Test gzipped reference... \t";
    writeGzip("ref_test_2.fa.gz", slurp("ref_test_2.fa"));
    cfg.refstat = "db_uniq_count_gz.tsv";
    std::vector<std::string> refs = {"ref_test_1.fa", "ref_test_2.fa.gz"};
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    identifyUniqKmers(cfg, refs, dbFilter);
    assert(candidateLines("ref_test_1.cand") == fileLines("expected_ref_test_1.tsv"));
    assert(candidateLines("ref_test_2.cand") == fileLines("expected_ref_test_2.tsv"));   // named ref_test_2, not ref_test_2.fa
    std::vector<std::string> stat = fileLines(cfg.refstat);
    assert(stat.size() == 2 && stat[1] == "./ref_test_2.cand\t3\t1");
    std::remove("ref_test_2.fa.gz");
    std::remove(cfg.refstat.c_str());
    std::cerr << "PASSED: Test gzipped reference\n";
}

// Candidate files round-trip, including a contig with no candidates and one
// long enough to cross the writer's buffer boundary.
void testCandidateFile() {
    std::cerr << "START: Test candidate file round trip... \t";
    const std::string path = "cand_roundtrip.cand";
    {
        CandidateWriter w(path, 21, "some/ref.fa");
        w.beginContig("chr1_first_contig", 500000); for (uint32_t p = 0; p < 20000; p++) w.add(p * 7); w.endContig();
        w.beginContig("chr2", 12); w.endContig();
        w.beginContig("plasmid", 99999); w.add(5); w.add(6); w.endContig();
        assert(w.good());
    }
    CandidateSet c;
    bool ok = readCandidates(path, c);
    assert(ok);
    assert(c.k == 21 && c.refPath == "some/ref.fa" && c.total == 20002);
    assert(c.runs.size() == 3);
    assert(c.runs[0].name == "chr1_first_contig" && c.runs[0].seqLen == 500000 && c.runs[0].pos.size() == 20000);
    assert(c.runs[0].pos[19999] == 19999 * 7);
    assert(c.runs[1].name == "chr2" && c.runs[1].pos.empty());
    assert(c.runs[2].pos == std::vector<uint32_t>({5, 6}));
    // Not a candidate file: refused, not misread.
    { std::ofstream junk("cand_junk.cand"); junk << "AGGCTACAAA\t1\t0\n"; }
    CandidateSet j;
    bool junkOk = readCandidates("cand_junk.cand", j);
    assert(!junkOk);
    std::remove(path.c_str()); std::remove("cand_junk.cand");
    std::cerr << "PASSED: Test candidate file round trip\n";
}

// What is written to std::cerr while this stands in for the stream's buffer, and
// in how many pieces. The messages on which a build ends are written from
// parallel loops, where one that reaches the stream in several pieces comes out
// mixed with those of the other threads (readCandidates).
struct CapturedStderr : std::stringbuf {
    CapturedStderr() : was_(std::cerr.rdbuf(this)) {}
    ~CapturedStderr() { std::cerr.rdbuf(was_); }
    std::streamsize xsputn(const char* s, std::streamsize n) override {
        ++pieces;
        return std::stringbuf::xsputn(s, n);
    }
    size_t pieces = 0;
private:
    std::streambuf* was_;
};

// A candidate file that is not whole is refused wherever it ends, and nothing is
// allocated for a length it cannot hold; the writer says when a file is not whole.
//
// First a good file is cut at every byte. Cut at the end of its header or of a
// contig's record it is a candidate file with fewer contigs, which selection
// refuses when it holds the contigs against the reference (testLoadCandidates);
// cut anywhere else it is refused here.
//
// Then what a write that failed leaves: the contig the write failed in keeps the
// count 0 that beginContig wrote, followed by the positions that reached the
// disk. Read on as a contig record, the fourth and fifth of them are its count.
// In the first file that count is more than a vector can hold, so a reader that
// allocates for it throws on any machine; in the second, candidates at 0, 1, 2,
// ... as a genome has them, it is 3 + 4 * 2^32, the 64 GiB the reader allocated
// and zeroed.
void testCandidateFileCut() {
    std::cerr << "START: Test candidate file cut short... \t";
    const std::string path = "cand_cut.cand";
    auto store = [&](const std::string& bytes) {
        std::ofstream o(path, std::ios::binary | std::ios::trunc);
        o.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    };
    // readCandidates on the file, its message taken from std::cerr: one line, written once.
    auto load = [&](CandidateSet& c, std::string& said) {
        CapturedStderr captured;
        const bool ok = readCandidates(path, c);
        said = captured.str();
        assert(captured.pieces == (ok ? 0u : 1u));
        assert(ok || (std::count(said.begin(), said.end(), '\n') == 1 && said.back() == '\n'));
        return ok;
    };
    const std::string refPath = "some/ref.fa";
    {
        CandidateWriter w(path, 21, refPath);
        w.beginContig("chr1", 1000); w.add(3); w.add(5); w.add(8); w.endContig();
        w.beginContig("chr2", 12); w.endContig();
        w.beginContig("plasmid", 500); w.add(1); w.add(2); w.endContig();
        assert(w.close());
    }
    const std::string whole = slurp(path);
    // Where the header ends and where each contig's record does.
    const size_t header = 8 + 4 + 4 + 4 + refPath.size();
    const size_t record[3] = {4 + 4 + 8 + 8 + 3 * 4, 4 + 4 + 8 + 8, 4 + 7 + 8 + 8 + 2 * 4};
    assert(whole.size() == header + record[0] + record[1] + record[2]);
    size_t refused = 0;
    for (size_t cut = 0; cut <= whole.size(); cut++) {
        store(whole.substr(0, cut));
        CandidateSet c;
        std::string said;
        const bool ok = load(c, said);
        size_t contigs = 4;                                 // 4: not at the end of the header or of a record
        if (cut == header) contigs = 0;
        else if (cut == header + record[0]) contigs = 1;
        else if (cut == header + record[0] + record[1]) contigs = 2;
        else if (cut == whole.size()) contigs = 3;
        if (contigs == 4) {
            assert(!ok);
            assert(said.find("Error: " + path + ": ") == 0);
            ++refused;
        } else {
            assert(ok && said.empty());
            assert(c.runs.size() == contigs && c.refPath == refPath && c.k == 21);
            assert(c.total == (contigs == 0 ? 0u : contigs == 3 ? 5u : 3u));
        }
    }
    assert(refused == whole.size() - 3);

    // The file of a write that failed: `before`, then a contig whose count is
    // still 0, then `written` of its positions.
    auto put32 = [](std::string& s, uint32_t v) { s.append(reinterpret_cast<const char*>(&v), sizeof v); };
    auto put64 = [](std::string& s, uint64_t v) { s.append(reinterpret_cast<const char*>(&v), sizeof v); };
    auto failedWrite = [&](const std::string& before, const std::vector<uint32_t>& written) {
        std::string bytes = before;
        put32(bytes, 4); bytes += "chrX"; put64(bytes, 4100000000ull); put64(bytes, 0);
        for (uint32_t p : written) put32(bytes, p);
        store(bytes);
        CandidateSet c;
        std::string said;
        const bool ok = load(c, said);
        assert(said.empty() == ok);
        return ok ? std::string("read as a candidate file") : said;
    };
    const std::string truncated = "Error: " + path + ": truncated position list\n";
    // A count above 2^63 entries.
    assert(failedWrite(whole.substr(0, header), {0, 1, 2, 3, 4026531840u, 4026531841u}) == truncated);
    // 3 + 4 * 2^32 entries: a contig of 40000 candidates of which 20000 were written.
    std::vector<uint32_t> half(20000);
    for (uint32_t i = 0; i < half.size(); i++) half[i] = i;
    assert(failedWrite(whole.substr(0, header), half) == truncated);
    // The same after two contigs that were written whole.
    assert(failedWrite(whole.substr(0, header + record[0] + record[1]), half) == truncated);
    // Positions that do not start at 0: the first is read as the length of a name.
    assert(failedWrite(whole.substr(0, header), {7, 8, 9}) == "Error: " + path + ": truncated contig record\n");
    assert(failedWrite(whole.substr(0, header), {70000, 70001, 70002, 70003, 70004, 70005}) ==
           "Error: " + path + ": truncated contig record\n");
    // No position reached the disk: a candidate file with a contig that has no
    // candidate. Only the writer can tell that one (close(), below).
    assert(failedWrite(whole.substr(0, header), {}) == "read as a candidate file");
    // A length the file cannot hold is not allocated for: the path of a header cut
    // inside it stays empty (a contig's name is read the same way).
    {
        std::string bytes = whole.substr(0, 16);            // magic, version, k
        put32(bytes, 1000000);
        bytes += "som";
        store(bytes);
        CandidateSet c;
        std::string said;
        assert(!load(c, said) && said == "Error: " + path + ": truncated header\n");
        assert(c.refPath.empty());
    }

    // The writer: close() is false for a file that could not be opened and for one
    // whose writes failed, also when the first failure is in the close itself (the
    // few bytes of a file that is a header alone leave the stream's buffer there).
    // /dev/full, where there is one, takes no byte, as a full disk does.
    {
        CandidateWriter w(path, 21, refPath);
        w.beginContig("chr1", 1000); w.add(3); w.endContig();
        assert(w.good() && w.close());
        CandidateWriter missing("cand_no_such_dir/x.cand", 21, refPath);
        missing.beginContig("chr1", 1000); missing.add(3); missing.endContig();
        assert(!missing.close());
        struct stat st;
        if (stat("/dev/full", &st) == 0 && S_ISCHR(st.st_mode)) {
            CandidateWriter full("/dev/full", 21, refPath);
            full.beginContig("chr1", 1000000);
            for (uint32_t p = 0; p < 40000; p++) full.add(p);
            full.endContig();
            assert(!full.good() && !full.close());
            CandidateWriter headerOnly("/dev/full", 21, refPath);
            assert(!headerOnly.close());
        }
    }
    std::remove(path.c_str());
    std::cerr << "PASSED: Test candidate file cut short\n";
}

// loadCandidates is what selection reads a reference's candidates with. Besides
// a file that readCandidates refuses it refuses one written for another k and one
// whose contigs are not the reference's, by number, name or length. That is how a
// file cut at the end of a contig's record is caught: readCandidates reads it as
// a candidate file with fewer contigs. getUniqSet stops the build on any of the
// three; that exit is held by the rule-stack driver (a candidate file that reads
// back empty), which cannot give a build a file of another k or of other contigs.
void testLoadCandidates() {
    std::cerr << "START: Test candidates held against their reference... \t";
    const std::string path = "cand_load.cand", ref = "cand_load.fa";
    uint64_t x = 20261127;
    auto dna = [&x](size_t n) {
        std::string d(n, 'A');
        for (char& c : d) { x = x * 6364136223846793005ULL + 1442695040888963407ULL; c = "ACGT"[(x >> 33) % 4]; }
        return d;
    };
    typedef std::vector<std::pair<std::string, std::string>> Genome;      // contig name, sequence
    const Genome genome = {{"chr1", dna(1000)}, {"chr2", dna(12)}, {"plasmid", dna(500)}};
    auto writeRef = [&](const Genome& g) {
        std::ofstream o(ref);
        for (const auto& contig : g) o << ">" << contig.first << "\n" << contig.second << "\n";
    };
    auto store = [&](const std::string& bytes) {
        std::ofstream o(path, std::ios::binary | std::ios::trunc);
        o.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    };
    // loadCandidates on the file, its message taken from std::cerr: one line, written once.
    auto load = [&](const UniqSketchConfig& cfg, CandidateSet& c, std::vector<std::string>& contigs, std::string& said) {
        CapturedStderr captured;
        const bool ok = loadCandidates(cfg, path, c, contigs);
        said = captured.str();
        assert(captured.pieces == (ok ? 0u : 1u));
        return ok;
    };
    writeRef(genome);
    {
        CandidateWriter w(path, 21, ref);
        w.beginContig("chr1", 1000); w.add(3); w.add(5); w.add(8); w.endContig();
        w.beginContig("chr2", 12); w.endContig();
        w.beginContig("plasmid", 500); w.add(1); w.add(2); w.endContig();
        assert(w.close());
    }
    const std::string whole = slurp(path);
    const size_t header = 8 + 4 + 4 + 4 + ref.size();
    const size_t record[3] = {4 + 4 + 8 + 8 + 3 * 4, 4 + 4 + 8 + 8, 4 + 7 + 8 + 8 + 2 * 4};
    assert(whole.size() == header + record[0] + record[1] + record[2]);
    UniqSketchConfig cfg;
    cfg.kmerLen = 21;
    const std::string other = "Error: " + ref + " does not match the candidates in " + path +
                              " (changed since the build started?)\n";
    // The file as written, for the reference as it is: the candidates and the contigs.
    {
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(load(cfg, c, contigs, said) && said.empty());
        assert(c.total == 5 && c.runs.size() == 3 && contigs.size() == 3);
        for (size_t i = 0; i < 3; i++) assert(contigs[i] == genome[i].second && c.runs[i].name == genome[i].first);
        // With --circular a contig comes with its wrap pad, and its length is still the genome's.
        UniqSketchConfig circular = cfg;
        circular.circular = true;
        CandidateSet cc;
        std::vector<std::string> padded;
        assert(load(circular, cc, padded, said) && said.empty());
        assert(padded.size() == 3 && padded[0] == genome[0].second + genome[0].second.substr(0, 20));
    }
    // Written for another k: refused before the reference is read.
    {
        UniqSketchConfig k31 = cfg;
        k31.kmerLen = 31;
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(!load(k31, c, contigs, said) && contigs.empty());
        assert(said == "Error: " + path + " was written for k=21, not k=31\n");
    }
    // Cut at the end of a contig's record: one contig or two where the reference has three.
    for (size_t cut : {header + record[0], header + record[0] + record[1]}) {
        store(whole.substr(0, cut));
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(!load(cfg, c, contigs, said) && said == other);
    }
    // Cut inside a record it is not a candidate file, and neither is a file that is not there.
    {
        store(whole.substr(0, whole.size() - 1));
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(!load(cfg, c, contigs, said) && said == "Error: " + path + ": truncated position list\n");
        std::remove(path.c_str());
        assert(!load(cfg, c, contigs, said) && said == "Error: " + path + ": not a uniqsketch candidate file\n");
        assert(contigs.empty());
    }
    // Cut at the end of its header it holds no candidate, and is the file of a reference
    // that has none: taken as it is, the reference not read. Only the writer can tell
    // that one from a whole file (CandidateWriter::close(), testCandidateFileCut).
    {
        store(whole.substr(0, header));
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(load(cfg, c, contigs, said) && said.empty() && c.total == 0 && contigs.empty());
    }
    // The whole file again, for a reference that is no longer the one that was scanned:
    // a contig one base longer, a contig under another name, a contig more.
    store(whole);
    for (int change = 0; change < 3; change++) {
        Genome changed = genome;
        if (change == 0) changed[1].second += "A";
        else if (change == 1) changed[2].first = "plasmid2";
        else changed.push_back({"chr3", dna(40)});
        writeRef(changed);
        CandidateSet c;
        std::vector<std::string> contigs;
        std::string said;
        assert(!load(cfg, c, contigs, said) && said == other);
    }
    std::remove(path.c_str());
    std::remove(ref.c_str());
    std::cerr << "PASSED: Test candidates held against their reference\n";
}

// A contig whose header holds no name is "-" in the contig column of the sketch:
// the first contig of a file whose first line is ">" alone, and the contig of a
// line of ">" and a tab wherever it stands. (A later line of ">" alone leaves the
// header before it in force, scanFasta: its contig has that name.) The column
// cannot be empty: the query's loader and the within-group selection split a
// sketch line at runs of white space, and a line with an empty column is five
// fields to them. A blank after the ">" was never such a line: scanFasta makes
// the blanks of a header "_", which is then the contig's name, as it was.
void testHeaderWithoutName() {
    std::cerr << "START: Test a header line without a name... \t";
    uint64_t x = 5150;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto dna = [&](size_t n) { std::string d(n, 'A'); for (char& c : d) c = "ACGT"[next() % 4]; return d; };
    // Four records: no name, a name, a tab for a name, a blank for a name. A second
    // reference with a header of the usual kind.
    const std::vector<std::string> contigs = {dna(600), dna(600), dna(600), dna(600)};
    {
        std::ofstream o("noname_A.fa");
        o << ">\n" << contigs[0] << "\n>c2 second\n" << contigs[1] << "\n>\t\n" << contigs[2] << "\n> \n" << contigs[3] << "\n";
    }
    { std::ofstream o("noname_B.fa"); o << ">b\n" << dna(900) << "\n"; }
    UniqSketchConfig cfg;
    cfg.kmerLen = 21;
    cfg.dbfSize = 20000;
    cfg.sbfSize = 2000;
    cfg.sketchnum = 60;
    cfg.numRef = 2;
    cfg.outdir = ".";
    cfg.refstat = "noname_db_uniq_count.tsv";
    cfg.outfile = "noname_sketch.tsv";
    const std::vector<std::string> refs = {"noname_A.fa", "noname_B.fa"};
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    identifyUniqKmers(cfg, refs, dbFilter);
    buildSketch(cfg, cfg.refstat, dbFilter);
    size_t unnamed = 0, named = 0, blank = 0, other = 0;
    for (const std::string& line : fileLines(cfg.outfile)) {
        // Six fields between tabs, none empty, and the same six at runs of white space.
        std::vector<std::string> f;
        for (size_t b = 0, e; b <= line.size(); b = e + 1) {
            e = std::min(line.find('\t', b), line.size());
            f.push_back(line.substr(b, e - b));
        }
        assert(f.size() == 6);
        for (const std::string& field : f) assert(!field.empty());
        std::istringstream ls(line);
        std::string seq, name, contig;
        unsigned refId = 0, numRef = 0, pos = 0;
        ls >> seq >> refId >> name >> numRef >> contig >> pos;
        assert(!ls.fail() && seq == f[0] && name == f[2] && contig == f[4] && std::to_string(pos) == f[5]);
        if (name != "noname_A") { assert(contig == "b"); ++other; continue; }
        // The signature is the k-mer at its position of a contig of that name.
        auto at = [&](size_t c) { return get_canonical(contigs[c].substr(pos, cfg.kmerLen)) == seq; };
        if (contig == "-") { assert(at(0) || at(2)); ++unnamed; }
        else if (contig == "_") { assert(at(3)); ++blank; }
        else { assert(contig == "c2_second" && at(1)); ++named; }
    }
    assert(unnamed + named + blank == 60 && unnamed > 20 && named > 8 && blank > 8 && other == 60);
    for (const std::string& ref : refs) {
        std::remove(ref.c_str());
        std::remove(candidatePath(cfg.outdir, ref).c_str());
    }
    std::remove(cfg.refstat.c_str());
    std::remove(cfg.outfile.c_str());
    std::cerr << "PASSED: Test a header line without a name\n";
}

void testBuildSketch(const UniqSketchConfig& cfg) {
    std::cerr << "START: Test buildSketch... \t";

    /*
    With sketchnum = 2, each ref gets 2 unique k-mers spread along its genome:
    the two 11-bp contigs make two 11-bp windows, and the first candidate of
    each is taken.
    ref_test_1: {AGGCTACAAA (contig 0), GAGACTGAAC (contig 1)}
    ref_test_2: {CTCAGCTAAG (contig 3), AGGCTACAAC (contig 4)}
    Total sketch: 4 unique k-mers. (Slots spaced over the candidate list, as
    selection used to do, took two from contig 3 and none from contig 4.)
    */
    candidatesFromText("expected_ref_test_1.tsv", "ref_test_1.fa", "expected_ref_test_1.cand", cfg.kmerLen);
    candidatesFromText("expected_ref_test_2.tsv", "ref_test_2.fa", "expected_ref_test_2.cand", cfg.kmerLen);
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    buildSketch(cfg, "expected_db_uniq_count.tsv", dbFilter);
    assert(compareFiles(cfg.outfile, "expected_out_uniqsketch.txt") == true);
    assert(std::ifstream("expected_ref_test_1.cand").good() && std::ifstream("expected_ref_test_2.cand").good());

    // --discard-candidates: the same sketch, and each candidate file gone once it
    // has been selected from. The files are written again for the tests that follow.
    UniqSketchConfig discard = cfg;
    discard.keepCandidates = false;
    discard.outfile = "test_out_uniqsketch_discard.txt";
    buildSketch(discard, "expected_db_uniq_count.tsv", dbFilter);
    assert(compareFiles(discard.outfile, "expected_out_uniqsketch.txt") == true);
    assert(!std::ifstream("expected_ref_test_1.cand").good() && !std::ifstream("expected_ref_test_2.cand").good());
    std::remove(discard.outfile.c_str());
    candidatesFromText("expected_ref_test_1.tsv", "ref_test_1.fa", "expected_ref_test_1.cand", cfg.kmerLen);
    candidatesFromText("expected_ref_test_2.tsv", "ref_test_2.fa", "expected_ref_test_2.cand", cfg.kmerLen);

    std::cerr << "PASSED: Test buildSketch\n";
}

void testLowComplexity() {
    std::cerr << "START: Test lowComplexity... \t";

    // These are 81-mers, so the entropy ceiling is that of the default k=81
    // configuration. Previously the test had to hard-code the ceiling (24.56)
    // because buildSketch computed it as a side effect on a global; now it
    // follows from the config.
    UniqSketchConfig cfg;   // kmerLen = 81
    assert(std::abs(cfg.maxEntropy() - 24.56) < 0.01);

    std::string sig1("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGCT");
    std::string sig2("CGTTGCATGGCATGCGGTTCGTCTGCGCGTGCGTGCTGATGCAGTAAAAAAGCTGCATAAAATCGATCGAAAGTACATGCG");

    assert(lowComplexity(cfg, sig1) == true);
    assert(lowComplexity(cfg, sig2) == false);

    // The answer is defined for every string. A byte other than A, C, G, T makes the
    // k-mer low-complexity wherever it stands: among the first three bases its
    // count went past the counters (the sanitizers of the CI stop there), and
    // further on the k-mer was judged as another one, which sig2 with a run of T
    // in it passes. A string of 2000 bases is asked first: one longer than the
    // table of c log2 c serves takes the sum whose counters those are.
    const std::string longSig = [] {
        std::string s;
        uint64_t x = 81;
        for (int i = 0; i < 2000; i++) { x = x * 6364136223846793005ULL + 1442695040888963407ULL; s += "ACGT"[x >> 62]; }
        return s;
    }();
    UniqSketchConfig longCfg;
    longCfg.kmerLen = static_cast<unsigned>(longSig.size());
    assert(lowComplexity(longCfg, longSig) == false);
    for (const size_t at : {size_t(0), size_t(1), size_t(2), size_t(3), size_t(4), size_t(5), size_t(40), size_t(80)}) {
        // The last four are the bytes that ntHash has a seed for beside the letters: a
        // k-mer of a reference that holds one of them is hashed, is a candidate, and
        // selection asks about it (the rule-stack test builds such a reference).
        for (const char other : {'N', 'n', 'U', '-', '*', ' ', '\0', '\xff', '\x01', '\x03', '\x04', '\x07'}) {
            std::string withOther = longSig;
            withOther[at] = other;
            assert(lowComplexity(longCfg, withOther) == true);
            withOther = sig2;
            withOther[at] = other;
            assert(lowComplexity(cfg, withOther) == true);
        }
    }
    // Lower case is the same base, and the answer the same.
    std::string lower = sig2;
    for (char& c : lower) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    assert(lowComplexity(cfg, lower) == false);
    lower = sig1;
    for (size_t i = 0; i < lower.size(); i += 2) lower[i] = static_cast<char>(std::tolower(static_cast<unsigned char>(lower[i])));
    assert(lowComplexity(cfg, lower) == true);
    // A string without a k'-mer for every k' up to kRange has no aggregate: low-complexity,
    // as every string is for a k of kRange or less. One of kRange bases has its aggregate.
    assert(cfg.kRange == 5);
    for (size_t n = 0; n < cfg.kRange; n++) assert(lowComplexity(cfg, sig2.substr(0, n)) == true);
    UniqSketchConfig loose = cfg;
    loose.entropyThreshold = 0.25;                          // ACGTA: 1.92 + 2 + 1.58 + 1 + 0 = 6.5 bits of 24.55
    assert(lowComplexity(loose, "ACGTA") == false && lowComplexity(loose, "AAAAA") == true);
    UniqSketchConfig tiny = loose;
    tiny.kmerLen = 5;
    assert(lowComplexity(tiny, "ACGTA") == true && lowComplexity(tiny, sig2) == true);
    // Nor has any string for a kRange the counters are not sized for.
    UniqSketchConfig wide = cfg;
    wide.kRange = 6;
    assert(lowComplexity(wide, sig2) == true);

    std::cerr << "PASSED: Test lowComplexity\n";
}

// lowComplexity answers from a table (EntropyTable) what the sum it always took
// (aggregateEntropy) answers, for every string and every threshold: by the table's
// sum where that is clear of the threshold, by the old sum within the guard and for
// a string longer than the table serves.
void testEntropyTable() {
    std::cerr << "START: Test lowComplexity from the table of c log2 c... \t";
    uint64_t x = 2026;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    // Low-complexity in places: random stretches between tandem repeats of period 1
    // to 12, with a substitution every few bases or none, so that the rate falls
    // anywhere between 0 and the highest, the thresholds' neighbourhood included.
    auto sequence = [&](size_t n, bool plain) {
        std::string s;
        while (s.size() < n) {
            if (plain || next() % 4 == 0) {
                for (size_t len = plain ? n : 5 + next() % 60; len > 0; len--) s += "ACGT"[next() % 4];
            } else {
                std::string unit;
                for (size_t p = 1 + next() % 12; p > 0; p--) unit += "ACGT"[next() % 4];
                const size_t len = 5 + next() % 120, every = 2 + next() % 12;
                for (size_t i = 0; i < len; i++) s += (every < 10 && next() % every == 0) ? "ACGT"[next() % 4] : unit[i % unit.size()];
            }
        }
        s.resize(n);
        return s;
    };
    const EntropyTable table;
    size_t compared = 0, refused = 0;
    for (const unsigned k : {6u, 7u, 21u, 31u, 81u, 150u, 1024u, 1025u, 1500u}) {
        for (const double threshold : {0.5, 0.65, 0.8, 0.9}) {
            UniqSketchConfig cfg;
            cfg.kmerLen = k;
            cfg.entropyThreshold = threshold;
            for (int i = 0; i < (k <= 150 ? 1500 : 40); i++) {
                const std::string sig = sequence(k, i % 3 == 0);
                const bool expected = aggregateEntropy(cfg, sig) / cfg.maxEntropy() <= threshold;
                assert(lowComplexity(cfg, sig) == expected);
                ++compared;
                refused += expected;
            }
        }
    }
    assert(refused > compared / 20 && refused < compared - compared / 20);      // both answers, many times

    // At the threshold. The two sums are not the same double for most strings, so
    // the table's alone would answer otherwise than the old sum for a threshold set
    // on the string's own rate, or one double below it; within the guard the old sum
    // decides, and beyond it the two agree.
    size_t apart = 0;
    for (const unsigned k : {31u, 81u}) {
        UniqSketchConfig cfg;
        cfg.kmerLen = k;
        for (int i = 0; i < 300; i++) {
            const std::string sig = sequence(k, i % 3 == 0);
            const double exact = aggregateEntropy(cfg, sig) / cfg.maxEntropy();
            const double fromTable = table.aggregate(sig.data(), sig.size(), cfg.kRange) / cfg.maxEntropy();
            assert(std::fabs(fromTable - exact) < 1e-12);
            apart += fromTable != exact;
            for (const double t : {exact, std::nextafter(exact, -1.0), std::nextafter(exact, 2.0), fromTable,
                                   std::nextafter(fromTable, -1.0), std::nextafter(fromTable, 2.0),
                                   exact - 5e-10, exact + 5e-10, exact - 2e-9, exact + 2e-9}) {
                cfg.entropyThreshold = t;
                assert(lowComplexity(cfg, sig) == (exact <= t));
            }
        }
    }
    assert(apart > 100);

    // To the end of the table. A k'-mer met for the (c+1)-th time takes step[c], and
    // the strings above meet none more than a few hundred times, so a table that is
    // wrong from some count on would pass them. One base repeated n times is a single
    // 1-mer met n times: its sum is all of step[0] to step[n - 1], and its aggregate is
    // 0 only if they add up to n log2(n). Every length the table serves is asked, so
    // that each entry of step and of log2of is the last one of a sum; with one other
    // base in the string the counts stop short of its length by a few to many.
    for (unsigned n = 6; n <= EntropyTable::LONGEST; n++) {
        UniqSketchConfig cfg;
        cfg.kmerLen = n;
        std::string s(n, "ACGT"[n % 4]);
        assert(aggregateEntropy(cfg, s) == 0.0);
        assert(std::fabs(table.aggregate(s.data(), n, cfg.kRange)) < 1e-10);
        const size_t at = next() % n;
        s[at] = "ACGT"[(n + 1 + next() % 3) % 4];
        assert(std::fabs(table.aggregate(s.data(), n, cfg.kRange) - aggregateEntropy(cfg, s)) < 1e-10);
    }
    // And the answers there, for strings of 300 to 1024 bases whose k'-mers are met
    // hundreds of times: one base throughout, the same but for up to three bases, nine
    // bases in ten one base, and two letters at random. Each is asked at its own rate,
    // 2e-9 to either side of it (beyond the guard, where the table alone answers), and
    // at 0.65 and 0.1.
    size_t highLow = 0, highClear = 0;
    for (const unsigned n : {300u, 513u, 800u, 1000u, 1023u, 1024u}) {
        UniqSketchConfig cfg;
        cfg.kmerLen = n;
        std::vector<std::string> strings;
        for (const char base : {'A', 'C', 'G', 'T'}) {
            std::string s(n, base);
            strings.push_back(s);
            for (int others = 1; others <= 3; others++) {
                const size_t at = next() % n;
                s[at] = "ACGT"[next() % 4];
                strings.push_back(s);
            }
        }
        for (int i = 0; i < 20; i++) {
            std::string s(n, 'A');
            for (char& c : s) c = next() % 10 ? "GC"[i % 2] : "ACGT"[next() % 4];
            strings.push_back(s);
        }
        for (int i = 0; i < 20; i++) {
            std::string s(n, 'A');
            for (char& c : s) c = "AT"[next() % 2];
            strings.push_back(s);
        }
        for (const std::string& s : strings) {
            const double aggregate = aggregateEntropy(cfg, s);
            assert(std::fabs(table.aggregate(s.data(), s.size(), cfg.kRange) - aggregate) < 1e-10);
            const double exact = aggregate / cfg.maxEntropy();
            for (const double t : {exact, exact + 2e-9, exact - 2e-9, 0.65, 0.1}) {
                cfg.entropyThreshold = t;
                assert(lowComplexity(cfg, s) == (exact <= t));
                (exact <= t ? highLow : highClear) += 1;
            }
        }
    }
    assert(highLow > 600 && highClear > 400);                                    // both answers, many times

    // What the table gives where the aggregate is known: none for a single base
    // repeated, and for ACGT repeated the 2 bits of its bases and of its four
    // 2-mers, 3-mers, 4-mers and 5-mers, less what the 81 bases are short of
    // whole repeats.
    assert(std::fabs(table.aggregate(std::string(81, 'G').data(), 81, 5)) < 1e-12);
    std::string acgt;
    for (int i = 0; i < 81; i++) acgt += "ACGT"[i % 4];
    UniqSketchConfig cfg;
    assert(std::fabs(table.aggregate(acgt.data(), 81, 5) - aggregateEntropy(cfg, acgt)) < 1e-12);
    assert(table.aggregate(acgt.data(), 81, 5) > 9.99 && table.aggregate(acgt.data(), 81, 5) < 10.0);
    std::cerr << "PASSED: Test lowComplexity from the table of c log2 c\n";
}

// The entropy thresholds a build can use (entropyThresholdDefect): at a k above
// kRange those below the highest rate a k-mer of that k can have, which is
// highestEntropy() over maxEntropy(), and those within the rounding of the sums
// above it; at a smaller k none.
void testEntropyThresholdRange() {
    std::cerr << "START: Test the range of the entropy threshold... \t";
    const auto top = [](unsigned k) { UniqSketchConfig cfg; cfg.kmerLen = k; return cfg.highestEntropy() / cfg.maxEntropy(); };
    const auto defect = [](unsigned k, double threshold) {
        UniqSketchConfig cfg;
        cfg.kmerLen = k;
        cfg.entropyThreshold = threshold;
        return entropyThresholdDefect(cfg);
    };
    // The lowest threshold refused at a k, among the doubles: the rate itself is
    // taken, the rate and 1e-9 is not, and the one refusal follows the other.
    const auto lowestRefused = [&top, &defect](unsigned k) {
        double taken = top(k), refused = taken + 1e-9;
        assert(defect(k, taken).empty() && !defect(k, refused).empty());
        while (std::nextafter(taken, 2.0) < refused) {
            const double between = taken + (refused - taken) / 2;
            (defect(k, between).empty() ? taken : refused) = between;
        }
        return refused;
    };
    // Every k-mer of 6, 7 and 8 bases. The highest aggregate among them is
    // highestEntropy(); with the threshold just under the rate of that k-mer some
    // k-mer passes and the threshold is taken, and just over it none passes and it
    // is refused. None passes at the lowest threshold refused, and none has a rate
    // that reaches it, by the sum that decides there.
    for (const unsigned k : {6u, 7u, 8u}) {
        UniqSketchConfig cfg;
        cfg.kmerLen = k;
        UniqSketchConfig under = cfg, over = cfg, least = cfg;
        under.entropyThreshold = top(k) - 1e-9;
        over.entropyThreshold = top(k) + 1e-9;
        least.entropyThreshold = lowestRefused(k);
        double highest = 0.0;
        size_t passUnder = 0, passOver = 0, passLeast = 0;
        std::string kmer(k, 'A');
        for (uint64_t code = 0; code < (uint64_t(1) << (2 * k)); code++) {
            for (unsigned i = 0; i < k; i++) kmer[i] = "ACGT"[(code >> (2 * i)) & 3];
            highest = std::max(highest, aggregateEntropy(cfg, kmer));
            passUnder += !lowComplexity(under, kmer);
            passOver += !lowComplexity(over, kmer);
            passLeast += !lowComplexity(least, kmer);
        }
        assert(std::fabs(highest - cfg.highestEntropy()) < 1e-12);
        assert(passUnder > 0 && passOver == 0 && passLeast == 0);
        assert(highest / cfg.maxEntropy() < least.entropyThreshold);
        assert(entropyThresholdDefect(under).empty() && !entropyThresholdDefect(over).empty());
    }
    // The rate's ceiling at the k of the validation and at its ends: 0.9969 at
    // 81, where a threshold of 0.99 is taken and 0.9969 is not; under the default
    // 0.65 at 6 and again from 138254.
    assert(std::fabs(top(81) - 0.996893) < 1e-6 && std::fabs(top(31) - 0.945703) < 1e-6);
    assert(std::fabs(top(6) - 0.605088) < 1e-6 && std::fabs(top(7) - 0.670009) < 1e-6);
    assert(top(138253) > 0.65 && top(138254) < 0.65 && top(4294967295u) < 0.4);
    for (const double taken : {0.65, 0.99, 0.9968, 0.0, -1.0, -1e300, 1e-320}) assert(defect(81, taken).empty());
    for (const double refused : {0.9969, 1.0, 2.0, 1e300}) {
        const std::string why = defect(81, refused);
        assert(why.find("refuses every k-mer at -k 81: ") == 0 && why.find("at most 0.996893 for 81 bases") != std::string::npos);
    }
    assert(defect(7, 0.65).empty() && defect(138253, 0.65).empty());
    assert(defect(6, 0.65).find("at most 0.605089 for 6 bases") != std::string::npos && defect(6, 0.6).empty());
    assert(defect(138254, 0.65).find("refuses every k-mer at -k 138254: ") == 0);
    // The bound the message gives entails the refusal: it is not below the lowest
    // threshold refused, which no rate reaches, and not above the threshold
    // refused. Six places where they do, as above; nine or twelve for a threshold
    // between the rate and its six places, and that lowest threshold in full for
    // one closer to it than twelve places, written as the threshold is before it
    // (shortestNumber), so that a threshold that is the bound reads as the bound.
    const auto bound = [&defect](unsigned k, double threshold) {
        const std::string why = defect(k, threshold);
        const size_t at = why.find("at most "), end = why.find(" for " + std::to_string(k) + " bases");
        assert(at != std::string::npos && end != std::string::npos && end > at + 8);
        return why.substr(at + 8, end - at - 8);
    };
    assert(bound(81, 0.996893) == "0.996893" && bound(81, 0.9968929) == "0.996892609");
    assert(bound(81, 0.9968927) == "0.996892609" && bound(81, 0.99689261) == "0.996892609");
    assert(bound(81, 0.996892609) == "0.996892609" && bound(81, 0.9968926085) == "0.996892608436");
    const double least81 = lowestRefused(81);
    assert(bound(81, least81) == shortestNumber(least81) && std::strtod(bound(81, least81).c_str(), nullptr) == least81);
    assert(bound(81, least81 + 5e-15) == bound(81, least81));                   // under twelve places of it, and not fifteen
    assert(bound(138254, 0.65) == "0.650000" && bound(6, 0.6050881) == "0.605088044");
    // The margin over the rate, at nine values of k: what the rounding of the sums
    // can come to (2e-13 of the rate) and not ten times that. Below it every
    // threshold is taken, the rate itself too; from it on every one is refused, with
    // a bound between the two. At the last k, 142538, the lowest threshold refused
    // is 0.64876208932300006 and its twelve places, 0.648762089323, read back one
    // double below it: they are not the bound given for it.
    for (const unsigned k : {6u, 7u, 21u, 31u, 81u, 150u, 1000u, 138254u, 142538u}) {
        const double rate = top(k), least = lowestRefused(k);
        assert(rate * (1 + 2e-13) <= least && least <= rate * (1 + 2e-12));
        assert(defect(k, rate).empty() && defect(k, std::nextafter(least, 0.0)).empty());
        for (const double above : {0.0, 1e-16, 1e-14, 3e-13, 1e-12, 4e-10, 1e-9, 2e-7, 1e-6, 1e-3, 0.3}) {
            const double refused = above == 0.0 ? least : std::max(least + above, std::nextafter(least, 2.0));
            const double said = std::strtod(bound(k, refused).c_str(), nullptr);
            assert(least <= said && said <= refused);
        }
    }
    // At a k of kRange or less the filter takes no k-mer, whatever the threshold.
    for (const unsigned k : {1u, 4u, 5u})
        for (const double any : {0.65, 0.0, -1.0})
            assert(defect(k, any).find("-k must be at least 6") != std::string::npos);
    // A k-mer at the ceiling, for k = 81, 100 and 31 (found by a search): it passes
    // just under the ceiling and not just over it. And no threshold is refused at
    // which it passes, among the 81 doubles around the ceiling: the sum that decides
    // there gives the 81-mer a rate 5 doubles above highestEntropy() / maxEntropy()
    // and the 100-mer one 9 doubles above (with the log2 of glibc 2.26), and at the
    // doubles between they pass.
    for (const std::string& best : {std::string("GATTCGTTATGGATACCTGACAGGTACTAACGCAGTGCTCCGGGCCCTCTTAGTTTGCATGTCGAGAAATCACCAAAGCGG"),
                                    std::string("ATTATGCCAGGGGCAAGCCTATCACCGAATGTAGGTGACACTCTTTGTGGTCTCATTTAAGATACGAGCTACCCGGAAAACGGCGTTCGCATCCTGAGTC"),
                                    std::string("TCTGTATTGCATACTTCCACCGGCGAAAGAG")}) {
        UniqSketchConfig cfg;
        cfg.kmerLen = static_cast<unsigned>(best.size());
        assert(std::fabs(aggregateEntropy(cfg, best) - cfg.highestEntropy()) < 1e-12);
        const double ceiling = cfg.highestEntropy() / cfg.maxEntropy();
        cfg.entropyThreshold = ceiling - 1e-9;
        assert(lowComplexity(cfg, best) == false && entropyThresholdDefect(cfg).empty());
        cfg.entropyThreshold = ceiling + 1e-9;
        assert(lowComplexity(cfg, best) == true && !entropyThresholdDefect(cfg).empty());
        cfg.entropyThreshold = ceiling;
        for (int i = 0; i < 40; i++) cfg.entropyThreshold = std::nextafter(cfg.entropyThreshold, 0.0);
        for (int i = 0; i <= 80; i++) {
            assert(lowComplexity(cfg, best) || entropyThresholdDefect(cfg).empty());
            cfg.entropyThreshold = std::nextafter(cfg.entropyThreshold, 2.0);
        }
    }
    // A negative threshold switches the filter off: one base repeated, whose rate
    // is 0, passes; at 0 it is the one k-mer refused.
    UniqSketchConfig off;
    off.entropyThreshold = -1.0;
    assert(lowComplexity(off, std::string(81, 'A')) == false);
    off.entropyThreshold = 0.0;
    assert(lowComplexity(off, std::string(81, 'A')) == true && lowComplexity(off, std::string(80, 'A') + "C") == false);
    std::cerr << "PASSED: Test the range of the entropy threshold\n";
}

void testHasLongHomopolymer() {
    std::cerr << "START: Test hasLongHomopolymer... \t";

    // Filter disabled (0 = off): even a pure homopolymer must pass.
    UniqSketchConfig off;
    off.maxHomopolymer = 0;
    assert(hasLongHomopolymer(off, "AAAAAAAAAAAA") == false);

    // Two configs side by side: no shared state, no restore step needed.
    UniqSketchConfig cfg;
    cfg.maxHomopolymer = 5;

    // Boundary: a run of exactly N is allowed, N+1 is rejected.
    assert(hasLongHomopolymer(cfg, "AAAAA") == false);
    assert(hasLongHomopolymer(cfg, "AAAAAA") == true);

    // Run position must not matter (start, middle, end).
    assert(hasLongHomopolymer(cfg, "GGGGGGCTACTA") == true);
    assert(hasLongHomopolymer(cfg, "CTAGGGGGGCTA") == true);
    assert(hasLongHomopolymer(cfg, "CTACTAGGGGGG") == true);

    // Run length resets on a base change: two runs of 5 are still acceptable.
    assert(hasLongHomopolymer(cfg, "AAAAACAAAAA") == false);

    // Mixed sequence with only short runs.
    assert(hasLongHomopolymer(cfg, "AACCGGTTAACCGGTT") == false);

    // Degenerate inputs.
    assert(hasLongHomopolymer(cfg, "") == false);
    assert(hasLongHomopolymer(cfg, "A") == false);

    std::cerr << "PASSED: Test hasLongHomopolymer\n";
}

// --max-homopolymer in a build. testHasLongHomopolymer asks the filter about
// strings; nothing asked selection, and a build whose selection no longer called
// hasLongHomopolymer passed every suite and the rule-stack test. Here a reference
// of twelve windows has a run of eight G at the head of each, so that without a
// cap the first candidate of a window, which is the one selection takes, holds
// the run. With a cap of 6 the sketch has to hold no run above 6, and for each
// window the first candidate that the cap and the entropy filter pass, which
// lies behind the run: the place is given to the next usable candidate, not
// lost. Selection asks the filters at three places, one for each way the margin
// is held (none, a soft margin of 2, a strict one), so each is built.
void testHomopolymerCapInSelection() {
    std::cerr << "START: Test --max-homopolymer in selection... \t";
    uint64_t x = 8086;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto dna = [&](size_t n) { std::string d(n, 'A'); for (char& c : d) c = "ACGT"[next() % 4]; return d; };
    auto longestRun = [](const std::string& seq) {
        size_t longest = 0, run = 0;
        for (size_t i = 0; i < seq.size(); i++) {
            run = (i > 0 && seq[i] == seq[i - 1]) ? run + 1 : 1;
            longest = std::max(longest, run);
        }
        return longest;
    };
    const size_t windows = 12, windowLen = 400, cap = 6;
    std::string capped = dna(windows * windowLen);
    for (size_t w = 0; w < windows; w++) capped.replace(w * windowLen + 10, 8, "GGGGGGGG");
    const std::vector<std::string> refs = {"hp_A.fa", "hp_B.fa"};
    { std::ofstream o(refs[0]); o << ">a\n" << capped << "\n"; }
    { std::ofstream o(refs[1]); o << ">b\n" << dna(3000) << "\n"; }

    UniqSketchConfig cfg;                                   // k = 81
    cfg.bits = 128;
    cfg.dbfSize = 20000;
    cfg.sbfSize = 2000;
    cfg.sketchnum = static_cast<int>(windows);              // one signature a window
    cfg.numRef = refs.size();
    cfg.outdir = ".";
    cfg.refstat = "hp_db_uniq_count.tsv";
    cfg.outfile = "hp_sketch.tsv";

    for (int mode = 0; mode < 3; mode++) {                  // 0: no margin, 1: soft margin 2, 2: strict margin 2
        cfg.minMargin = mode == 0 ? 1 : 2;
        cfg.strictMargin = mode == 2;
        // The signatures of hp_A by position, built without the cap and with it.
        std::map<size_t, std::string> built[2];
        for (int with = 0; with < 2; with++) {
            cfg.maxHomopolymer = with ? cap : 0;
            BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
            identifyUniqKmers(cfg, refs, dbFilter);
            buildSketch(cfg, cfg.refstat, dbFilter);
            for (const std::string& line : fileLines(cfg.outfile)) {
                std::istringstream ls(line);
                std::string seq, id, name, numRef, contig;
                size_t pos;
                ls >> seq >> id >> name >> numRef >> contig >> pos;
                assert(!ls.fail());
                if (name == "hp_A") built[with][pos] = seq;
            }
            // What selection has to take: in each window, the first candidate that
            // the filters pass, asked here one at a time.
            CandidateSet cand;
            assert(readCandidates(candidatePath(cfg.outdir, refs[0]), cand));
            std::map<size_t, std::string> expected;
            std::vector<char> supplied(windows, 0);
            for (const uint32_t pos : cand.runs.at(0).pos) {
                const size_t w = std::min(windows - 1, static_cast<size_t>(pos) * windows / capped.size());
                const std::string kmer = get_canonical(capped.substr(pos, cfg.kmerLen));
                if (supplied[w] || lowComplexity(cfg, kmer) || hasLongHomopolymer(cfg, kmer)) continue;
                if (mode != 0 && !isTwoSafe(cfg, kmer, dbFilter)) continue;
                supplied[w] = 1;
                expected[pos] = kmer;
            }
            assert(expected.size() == windows && built[with] == expected);
        }
        // Without the cap every window gives the candidate at its head, run and all;
        // with it no signature holds a run above the cap, and each window's is one
        // of the candidates behind the first that is clear of the run.
        assert(built[0].size() == windows && built[1].size() == windows);
        auto plain = built[0].begin(), held = built[1].begin();
        for (size_t w = 0; w < windows; w++, ++plain, ++held) {
            assert(plain->first == w * windowLen && longestRun(plain->second) >= 8);
            assert(held->first >= w * windowLen + 12 && held->first < (w + 1) * windowLen && longestRun(held->second) <= cap);
        }
    }
    for (const std::string& ref : refs) {
        std::remove(ref.c_str());
        std::remove(candidatePath(cfg.outdir, ref).c_str());
    }
    std::remove(cfg.refstat.c_str());
    std::remove(cfg.outfile.c_str());
    std::cerr << "PASSED: Test --max-homopolymer in selection\n";
}

void testGetCanonical() {
    std::cerr << "START: Test get_canonical... \t";

    assert(get_canonical("GTTTATTTACC") == "GGTAAATAAAC");
    assert(get_canonical("AGGTTAGCTTTC") == "AGGTTAGCTTTC");

    std::cerr << "PASSED: Test get_canonical\n";
}

void testGetBaseId() {
    std::cerr << "START: Test getBaseId... \t";

    assert(getBaseId("/home/user/workspace/test/ref1.fasta") == "ref1");
    assert(getBaseId("ref2.fa") == "ref2");
    // Multiple dots — only strip last extension
    assert(getBaseId("/path/to/ref.test.fa") == "ref.test");
    // No directory separator
    assert(getBaseId("genome.fna") == "genome");
    // No extension
    assert(getBaseId("refonly") == "refonly");
    assert(getBaseId("/path/to/refonly") == "refonly");
    // A compression suffix is not the extension
    assert(getBaseId("ref.fa.gz") == "ref");
    assert(getBaseId("/path/to/genome.fna.gz") == "genome");
    assert(getBaseId("ref.fa.bgz") == "ref");
    assert(getBaseId("ref.gz") == "ref");

    std::cerr << "PASSED: Test getBaseId\n";
}

// NTMC64sub must reproduce NTMC64 bit for bit on every single-base substitution.
// isTwoSafe relies on that to test a candidate's 3k neighbours without
// rehashing, so an error here would change which signatures are selected.
// Exercised across k values with different remainders mod 31 and 33 (the
// rotation tables are indexed by those), at every position and for every
// base, including a no-op substitution, lowercase bases and N.
void testSubstitutionHash() {
    std::cerr << "START: Test NTMC64sub matches NTMC64... \t";
    const unsigned m = 5;
    const char* alphabet = "ACGTACGTACGTACGTacgtN";   // mostly upper case
    uint64_t x = 20260923;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    size_t checked = 0;
    for (unsigned k : {21u, 31u, 33u, 62u, 64u, 81u, 100u}) {
        for (int rep = 0; rep < 40; rep++) {
            std::string s(k, 'A');
            for (unsigned i = 0; i < k; i++) s[i] = alphabet[next() % 21];
            uint64_t fh = 0, rh = 0;
            NTC64(s.c_str(), k, fh, rh);
            uint64_t expect[m], got[m];
            for (unsigned i = 0; i < k; i++) {
                for (char b : {'A', 'C', 'G', 'T', 'N', 'a'}) {
                    std::string t = s;
                    t[i] = b;
                    NTMC64(t.c_str(), k, m, expect);
                    NTMC64sub(fh, rh, i, s[i], b, k, m, got);
                    for (unsigned j = 0; j < m; j++) assert(got[j] == expect[j]);
                    ++checked;
                }
            }
        }
    }
    std::cerr << "PASSED: Test NTMC64sub matches NTMC64 (" << checked << " substitutions)\n";
}

// forEachKmerAhead must hand use() exactly what a plain ntHashIterator loop
// yields: the same k-mers, hash values and positions, in the same order, each one
// requested before it is used and never more than KMER_LOOKAHEAD requests ahead.
// The passes rewritten with it rely on that to perform the same operations in the
// same order. Sequences shorter than k, of exactly k, around the look-ahead
// distance, with runs of N (the iterator skips them) and lower case.
void testKmerLookAhead() {
    std::cerr << "START: Test k-mer look-ahead keeps the order of a plain scan... \t";
    uint64_t x = 99;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto dna = [&](size_t n) { std::string d(n, 'A'); for (char& c : d) c = "ACGT"[next() % 4]; return d; };
    const unsigned k = 21;
    std::vector<std::string> seqs = {"", dna(k - 1), dna(k), dna(k + 1)};
    for (size_t extra : {KMER_LOOKAHEAD - 1, KMER_LOOKAHEAD, KMER_LOOKAHEAD + 1, 2 * KMER_LOOKAHEAD + 3, 5000u})
        seqs.push_back(dna(k + extra - 1));                // `extra` k-mers
    seqs.push_back(dna(300) + std::string(40, 'N') + dna(10) + "N" + dna(200));
    seqs.push_back(std::string(k, 'N'));
    std::string lower = dna(400);
    for (size_t i = 100; i < 200; i++) lower[i] = static_cast<char>(std::tolower(lower[i]));
    seqs.push_back(lower);
    size_t kmers = 0;
    for (const std::string& seq : seqs) {
        for (unsigned nh : {1u, 4u, 5u}) {
            std::vector<std::pair<size_t, std::vector<uint64_t>>> expect, requested, used;
            for (ntHashIterator itr(seq, nh, k); itr != itr.end(); ++itr)
                expect.push_back({itr.get_pos(), std::vector<uint64_t>(*itr, *itr + nh)});
            forEachKmerAhead(seq, nh, k,
                [&](const uint64_t* hVal) {
                    requested.push_back({0, std::vector<uint64_t>(hVal, hVal + nh)});
                    assert(requested.size() - used.size() <= KMER_LOOKAHEAD);
                },
                [&](const uint64_t* hVal, size_t pos) {
                    used.push_back({pos, std::vector<uint64_t>(hVal, hVal + nh)});
                    assert(used.size() <= requested.size());                      // requested first
                    assert(requested[used.size() - 1].second == used.back().second);
                });
            assert(used == expect);
            assert(requested.size() == expect.size());
            kmers += expect.size();
        }
    }
    assert(kmers > 15000);
    std::cerr << "PASSED: Test k-mer look-ahead keeps the order of a plain scan\n";
}

// Readable bytes that end where a page that cannot be read begins. A sequence
// copied to their end has nothing readable after its last byte, so a loop that
// reads past the sequence it was given ends the suite there (a segmentation
// fault), whatever bytes would have followed it in a string or on the heap.
class EndsAtUnreadablePage {
public:
    explicit EndsAtUnreadablePage(size_t bytes) : page_(static_cast<size_t>(sysconf(_SC_PAGESIZE))) {
        size_ = (bytes / page_ + 1) * page_;
        void* m = mmap(nullptr, size_ + page_, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
        assert(m != MAP_FAILED);
        base_ = static_cast<char*>(m);
        const int rc = mprotect(base_ + size_, page_, PROT_NONE);
        assert(rc == 0);
    }
    ~EndsAtUnreadablePage() { munmap(base_, size_ + page_); }
    EndsAtUnreadablePage(const EndsAtUnreadablePage&) = delete;
    EndsAtUnreadablePage& operator=(const EndsAtUnreadablePage&) = delete;

    /** A copy of `s` whose last byte is the last readable one. */
    const char* put(const std::string& s) {
        assert(s.size() <= size_);
        char* at = base_ + size_ - s.size();
        std::memcpy(at, s.data(), s.size());
        return at;
    }

private:
    size_t page_, size_ = 0;
    char* base_ = nullptr;
};

// The hashing loop of the build's passes (forEachNtHash with the terms of NtRoll,
// which forEachKmerAhead and GroupScanner::flush hash through) against hash values
// computed from nothing: every window of k bytes that all have a seed is hashed on
// its own by NTMC64(kmer, k, m, hVal), which walks the k bytes on both strands, so
// no sliding update and no skipping rule is shared with what is tested. The loop,
// forEachKmerAhead with one to five hash values and ntHashIterator (the passes
// that were not rewritten hash through it, and their filters are probed by those
// that were) must each give exactly those k-mers, positions and values, in order.
// Before that, ntSrol and ntSror are held to the two calls each stands for, on
// every word with one bit set or one bit clear.
//
// k is every value from 1 to 34, so that the terms are read from every entry of
// the tables (a seed rotated k%31 and k%33 times), and odd and even values up to
// 257. For each k: sequences of 0, 1, k-1, k, k+1, 2k-1, 2k and 2k+1 bytes and of
// 15, 16 and 17 k-mers (the look-ahead distance); lower and mixed case; one N in
// ten places; runs of N at the start, inside and at the end; an N after every k
// bases (each k-mer is found by a restart) and after every k-1 (there is none);
// IUPAC codes; arbitrary bytes. And every byte value as the first byte of a
// sequence, inside it and as its last byte: one that has a seed leaves the first
// k-mer, enters and leaves inside and enters the last, one that has none ends the
// k-mers before it and restarts them after it. seedTab gives a seed to twelve
// byte values, the letters in either case and the bytes 1, 3, 4 and 7; a loop
// whose forward table has eight entries filled from the letters hashes those four
// as A, C, T and G, and the sequences that hold them are where it fails.
//
// The loop runs on a copy of each sequence with nothing readable after it
// (EndsAtUnreadablePage): hashing a piece of a contig where it lies, as
// GroupScanner::flush does, it must not read past the piece's last base.
void testKmerHashLoop() {
    std::cerr << "START: Test the k-mer hashing loop against k-mers hashed one by one... \t";
    uint64_t x = 0x2545F4914F6CDD1Dull;
    auto next = [&x]() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    auto over = [&](size_t n, const std::string& alphabet) {
        std::string s(n, 'A');
        for (char& c : s) c = alphabet[next() % alphabet.size()];
        return s;
    };
    const std::string ACGT = "ACGT", iupac = "RYSWKMBDHVNUryswkmbdhvnu-.*";
    std::string seeded;                                     // the byte values that have a seed
    for (int b = 0; b < 256; b++)
        if (seedTab[b] != seedN) seeded.push_back(static_cast<char>(b));

    std::vector<uint64_t> words = {0, ~uint64_t(0)};
    for (int b = 0; b < 64; b++) {
        words.push_back(uint64_t(1) << b);
        words.push_back(~(uint64_t(1) << b));
    }
    for (int i = 0; i < 2000; i++) words.push_back(next());
    for (uint64_t v : words) assert(ntSrol(v) == swapbits033(rol1(v)) && ntSror(v) == swapbits3263(ror1(v)));

    const unsigned M = 5;                                   // hash values per k-mer
    // The k-mers of s, each hashed on its own: position, then M hash values.
    auto oneByOne = [&](const std::string& s, unsigned k) {
        std::vector<uint64_t> out;
        size_t unseeded = 0;                                // bytes without a seed among the last k
        for (size_t i = 0; i < s.size(); i++) {
            unseeded += seedTab[static_cast<unsigned char>(s[i])] == seedN;
            if (i >= k) unseeded -= seedTab[static_cast<unsigned char>(s[i - k])] == seedN;
            if (i + 1 < k || unseeded != 0) continue;
            uint64_t h[M];
            NTMC64(s.data() + (i + 1 - k), k, M, h);
            out.push_back(i + 1 - k);
            out.insert(out.end(), h, h + M);
        }
        return out;
    };

    EndsAtUnreadablePage guarded(8192);
    size_t sequences = 0, kmers = 0;
    // Holds the three loops to the k-mers of s hashed one by one; returns their number.
    auto check = [&](const std::string& s, unsigned k) {
        const std::vector<uint64_t> expect = oneByOne(s, k);
        const size_t n = expect.size() / (M + 1);
        std::vector<uint64_t> got;
        const NtRoll roll(k);
        forEachNtHash(guarded.put(s), s.size(), roll, [&](size_t pos, uint64_t h0) {
            got.push_back(pos);
            got.push_back(h0);
            for (unsigned i = 1; i < M; i++) got.push_back(roll.extra(h0, i));
        });
        assert(got == expect);
        for (unsigned nh = 1; nh <= M; nh++) {
            size_t requested = 0, used = 0;
            forEachKmerAhead(s, nh, k,
                [&](const uint64_t*) { ++requested; },
                [&](const uint64_t* hVal, size_t pos) {
                    assert(used < n);
                    const uint64_t* e = &expect[used * (M + 1)];
                    assert(pos == e[0] && std::equal(hVal, hVal + nh, e + 1));
                    ++used;
                });
            assert(requested == n && used == n);
        }
        size_t i = 0;
        for (ntHashIterator itr(s, M, k); itr != itr.end(); ++itr, ++i) {
            assert(i < n);
            const uint64_t* e = &expect[i * (M + 1)];
            assert(itr.get_pos() == e[0] && std::equal(*itr, *itr + M, e + 1));
        }
        assert(i == n);
        ++sequences;
        kmers += n;
        return n;
    };

    size_t withControlByte = 0;                             // k-mers of the sequences that hold a seeded byte below 8
    std::vector<unsigned> ks;
    for (unsigned k = 1; k <= 34; k++) ks.push_back(k);
    for (unsigned k : {61u, 62u, 63u, 64u, 65u, 66u, 81u, 93u, 99u, 100u, 127u, 128u, 129u, 200u, 201u, 255u, 256u, 257u})
        ks.push_back(k);
    for (unsigned k : ks) {
        for (size_t len : {size_t(0), size_t(1), size_t(k - 1), size_t(k), size_t(k + 1),
                           size_t(2 * k - 1), size_t(2 * k), size_t(2 * k + 1),
                           size_t(k + KMER_LOOKAHEAD - 2), size_t(k + KMER_LOOKAHEAD - 1), size_t(k + KMER_LOOKAHEAD)})
            assert(check(over(len, ACGT), k) == (len < k ? 0 : len - k + 1));
        const size_t L = 2 * k + 60;
        check(over(L, "acgt"), k);
        check(over(L, "ACGTacgt"), k);
        assert(check(over(L, seeded), k) == L - k + 1);     // every byte that has a seed, leaving and entering
        for (size_t p : {size_t(0), size_t(1), size_t(k - 1), size_t(k), size_t(k + 1),
                         L / 2, L - k - 1, L - k, L - 2, L - 1}) {
            std::string s = over(L, ACGT);
            s[p] = 'N';
            check(s, k);
        }
        for (size_t run : {size_t(2), size_t(k - 1), size_t(k), size_t(k + 1), size_t(2 * k + 5)}) {
            const std::string n(run, 'N');
            assert(check(n + over(k + 3, ACGT) + n + over(k + 3, ACGT) + n, k) == (run == 0 ? k + 7 : 8));
        }
        {
            std::string s = over(6 * (k + 1), ACGT);        // an N after every k bases
            for (size_t p = k; p < s.size(); p += k + 1) s[p] = 'N';
            assert(check(s, k) == 6);
            s = over(6 * k, ACGT);                          // an N after every k-1 bases
            for (size_t p = k - 1; p < s.size(); p += k) s[p] = 'N';
            assert(check(s, k) == 0);
            assert(check(std::string(L, 'N'), k) == 0);
            assert(check(over(k + 3, ACGT) + iupac + over(k + 3, ACGT), k) == 8);
            s = over(L, ACGT);
            for (int i = 0; i < 4; i++) s[next() % L] = iupac[next() % iupac.size()];
            check(s, k);
            s = over(L, ACGT);
            for (int i = 0; i < 4; i++) s[next() % L] = static_cast<char>(next() % 256);
            check(s, k);
            for (char& c : s) c = static_cast<char>(next() % 256);
            check(s, k);
        }
        for (int b = 0; b < 256; b++) {
            std::string s = over(2 * k + 9, ACGT);
            s[0] = s[k + 4] = s[2 * k + 8] = static_cast<char>(b);
            const size_t n = check(s, k);
            const bool hasSeed = seedTab[b] != seedN;
            assert(n == (hasSeed ? k + 10 : 8));
            if (hasSeed && b < 8) withControlByte += n;
        }
    }
    // Thousands of sliding steps between two restarts.
    for (unsigned k : {21u, 81u, 201u}) {
        assert(check(over(5000, ACGT), k) == 5000 - k + 1);
        assert(check(over(5000, seeded), k) == 5000 - k + 1);
    }
    // The fixture holds what it is meant to: the bytes below 8 that an eight-entry
    // forward table gets wrong were hashed inside k-mers.
    assert(seeded.size() == 12 && withControlByte > 0);

    // k = 0, which the tools refuse: nothing is called, as in forEachCanonicalHash.
    // (ntHashIterator yields a position more than the sequence has bytes, each with
    // hash values of 0.)
    {
        const std::string s = over(40, ACGT);
        size_t calls = 0;
        forEachNtHash(s.data(), s.size(), NtRoll(0), [&](size_t, uint64_t) { ++calls; });
        forEachKmerAhead(s, 3, 0, [&](const uint64_t*) { ++calls; }, [&](const uint64_t*, size_t) { ++calls; });
        assert(calls == 0);
    }
    std::cerr << "PASSED: Test the k-mer hashing loop against k-mers hashed one by one ("
              << sequences << " sequences, " << kmers << " k-mers)\n";
}

// scanFasta folds the lower-case letters and nothing else: every other byte value
// a sequence line can hold reaches the scanners as it is in the file, the bytes
// next to the letters ('`' and '{') and those above 127, negative where char is
// signed, among them. The fold is one unsigned comparison and no branch; written
// as a mask of the case bit, or with its bound one off, it moves some of those
// bytes or leaves a z, and still passes the soft-masked ACGT of
// testScanFastaLineEndings.
void testScanFastaCaseFold() {
    std::cerr << "START: Test scanFasta folds a to z and no other byte... \t";
    std::string line, expect;                               // every byte value but the line feed
    for (int b = 0; b < 256; b++) {
        if (b == '\n') continue;
        line.push_back(static_cast<char>(b));
        expect.push_back(static_cast<char>(b >= 'a' && b <= 'z' ? b - 'a' + 'A' : b));
    }
    { std::ofstream o("scan_bytes.fa", std::ios::binary); o << ">every byte\n" << line << "\n" << line << "\n"; }
    size_t contigs = 0;
    scanFasta("scan_bytes.fa", [&](const std::string& header, std::string& seq, size_t trueLen) {
        assert(header == "every_byte" && seq == expect + expect && trueLen == 2 * expect.size());
        ++contigs;
    });
    assert(contigs == 1);
    std::remove("scan_bytes.fa");
    std::cerr << "PASSED: Test scanFasta folds a to z and no other byte\n";
}

// isTwoSafe against a brute-force definition on a small universe: a candidate
// is 2-safe iff none of its Hamming-1 neighbours is in the universe. The
// filter is sized so that false positives cannot occur at this scale.
void testIsTwoSafe() {
    std::cerr << "START: Test isTwoSafe... \t";
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.dbfSize = 100000;
    BloomFilter dbf(cfg.m1(), cfg.nhash1, cfg.kmerLen);

    uint64_t x = 777;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto randKmer = [&]() { std::string s(cfg.kmerLen, 'A'); for (auto& c : s) c = "ACGT"[next() % 4]; return s; };

    // Universe: 200 random k-mers plus, for 50 further candidates, exactly one
    // Hamming-1 neighbour each (at a random position, random other base).
    std::vector<std::string> safe, unsafe;
    std::vector<unsigned> plantedAt;                       // the neighbour's position, per unsafe candidate
    for (int i = 0; i < 200; i++) { std::string u = randKmer(); dbf.insert(u.c_str()); safe.push_back(u); }
    for (int i = 0; i < 50; i++) {
        std::string c = randKmer(), n = c;
        unsigned pos = next() % cfg.kmerLen;
        char b; do { b = "ACGT"[next() % 4]; } while (b == c[pos]);
        n[pos] = b;
        dbf.insert(n.c_str());
        unsafe.push_back(c);
        plantedAt.push_back(pos);
    }
    // A universe k-mer's own presence is not a neighbour; a random 31-mer has
    // no neighbour in a 250-k-mer universe, so the first set is 2-safe ...
    for (const std::string& s : safe) assert(isTwoSafe(cfg, s, dbf));
    // ... and every candidate with a planted neighbour is not.
    for (const std::string& s : unsafe) assert(!isTwoSafe(cfg, s, dbf));
    // Reverse complement of a planted neighbour is the same k-mer to ntHash.
    for (const std::string& s : unsafe) {
        std::string rc(s.rbegin(), s.rend());
        for (auto& c : rc) c = (c == 'A') ? 'T' : (c == 'T') ? 'A' : (c == 'C') ? 'G' : 'C';
        assert(!isTwoSafe(cfg, rc, dbf));
    }
    // The hint says where to probe first and never changes the answer: with every
    // offset, with none (-1) and with one past the k-mer, a candidate is judged as
    // without a hint. On a failure the hint comes back as the offset whose neighbour
    // is present (there is exactly one, the planted one), on success as -1.
    for (size_t i = 0; i < unsafe.size(); i++) {
        for (int h = -1; h <= static_cast<int>(cfg.kmerLen); h++) {
            int at = h;
            assert(!isTwoSafe(cfg, unsafe[i], dbf, &at));
            assert(at == static_cast<int>(plantedAt[i]));
        }
    }
    for (size_t i = 0; i < 20; i++) {
        for (int h = -1; h <= static_cast<int>(cfg.kmerLen); h++) {
            int at = h;
            assert(isTwoSafe(cfg, safe[i], dbf, &at));
            assert(at == -1);
        }
    }
    std::cerr << "PASSED: Test isTwoSafe\n";
}

// The order in which selection tests a candidate (margin before entropy, see
// examine in getUniqSet) must not change what it picks. With a quota of one the
// genome is a single window and the rule is short enough to state here: the first
// candidate that is usable (entropy, homopolymer) and 2-safe; failing that, in
// soft-margin mode, the first usable one; without a margin, the first usable one.
// The genomes put the cases selection could confuse ahead of the candidate it must
// take: a low-complexity stretch that is 2-safe (unusable, and not a fallback
// either), a stretch a substitution away from the other reference (usable, fails
// the margin), then ordinary sequence. Each expectation is computed from the
// candidate file with the filters called one at a time.
void testSelectionFilterOrder() {
    std::cerr << "START: Test selection picks the same candidate whatever the filter order... \t";
    uint64_t x = 424242;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto dna = [&](size_t n) { std::string d(n, 'A'); for (char& c : d) c = "ACGT"[next() % 4]; return d; };
    // Low entropy but not periodic, so its k-mers are distinct: A with a C, G or T
    // at irregular intervals.
    auto lowEntropy = [&](size_t n) {
        std::string d(n, 'A');
        for (size_t i = 5; i < n; i += 9 + next() % 7) d[i] = "CGT"[next() % 3];
        return d;
    };
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 128;
    cfg.dbfSize = 20000;
    cfg.sbfSize = 2000;
    cfg.sketchnum = 1;                                      // one window: the whole genome
    cfg.outdir = ".";
    cfg.refstat = "sel_db_uniq_count.tsv";
    cfg.outfile = "sel_sketch.tsv";

    // A copy with one substitution every k bases: every k-mer of the original then
    // has exactly one base different from the copy's k-mer at the same place, so
    // none of them is 2-safe once the copy is in the universe.
    auto relative = [&](std::string d) {
        for (size_t i = cfg.kmerLen / 2; i < d.size(); i += cfg.kmerLen) d[i] = (d[i] == 'A') ? 'C' : 'A';
        return d;
    };
    // sel_A: a low-complexity stretch (2-safe), a stretch the relative makes fail
    //        the margin, then ordinary sequence.
    // sel_B: a low-complexity stretch and ordinary sequence, all of it one
    //        substitution from the relative: nothing 2-safe, and the first
    //        candidates are unusable as well as margin-failing.
    // sel_C: the relative.
    const std::string low = lowEntropy(200), near = dna(300), plain = dna(400);
    const std::string wholeB = lowEntropy(200) + dna(300);
    const std::vector<std::string> refs = {"sel_A.fa", "sel_B.fa", "sel_C.fa"};
    { std::ofstream o(refs[0]); o << ">a\n" << low << near << plain << "\n"; }
    { std::ofstream o(refs[1]); o << ">b\n" << wholeB << "\n"; }
    { std::ofstream o(refs[2]); o << ">c\n" << relative(near) << dna(60) << relative(wholeB) << "\n"; }
    cfg.numRef = refs.size();

    for (int mode = 0; mode < 3; mode++) {                  // 0: no margin, 1: soft margin 2, 2: strict margin 2
        cfg.minMargin = mode == 0 ? 1 : 2;
        cfg.strictMargin = mode == 2;
        BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        identifyUniqKmers(cfg, refs, dbFilter);
        buildSketch(cfg, cfg.refstat, dbFilter);
        std::map<std::string, std::string> got;             // reference -> its one signature
        for (const std::string& line : fileLines(cfg.outfile)) {
            std::istringstream ls(line);
            std::string seq, id, name;
            ls >> seq >> id >> name;
            assert(!got.count(name));
            got[name] = seq;
        }
        size_t unusableSafe = 0, usableUnsafe = 0;
        for (const std::string& ref : refs) {
            CandidateSet cand;
            assert(readCandidates(candidatePath(cfg.outdir, ref), cand));
            std::string contig;
            scanFasta(ref, [&](const std::string&, std::string& seq, size_t) { contig = seq; });
            std::string firstSafe, firstUsable;
            for (uint32_t pos : cand.runs.at(0).pos) {
                const std::string kmer = get_canonical(contig.substr(pos, cfg.kmerLen));
                const bool usable = !lowComplexity(cfg, kmer) && !hasLongHomopolymer(cfg, kmer);
                const bool safeKmer = isTwoSafe(cfg, kmer, dbFilter);
                unusableSafe += !usable && safeKmer;
                usableUnsafe += usable && !safeKmer;
                if (usable && firstUsable.empty()) firstUsable = kmer;
                if (usable && safeKmer && firstSafe.empty()) firstSafe = kmer;
            }
            const std::string expect = mode == 0 ? firstUsable
                                     : mode == 1 ? (firstSafe.empty() ? firstUsable : firstSafe)
                                     : firstSafe;
            const std::string name = getBaseId(ref);
            assert((expect.empty() && !got.count(name)) || (got.count(name) && got[name] == expect));
        }
        // The fixture holds what it is meant to: candidates each filter alone rejects.
        assert(unusableSafe > 0 && usableUnsafe > 0);
        // sel_B has no 2-safe k-mer: nothing in strict mode, and in soft mode its
        // first usable candidate, which is not its first candidate.
        if (mode == 2) assert(!got.count("sel_B") && got.count("sel_A"));
        if (mode == 1) assert(got.count("sel_B") && !lowComplexity(cfg, got["sel_B"]) &&
                              got["sel_B"] != get_canonical(wholeB.substr(0, cfg.kmerLen)));
    }
    for (const std::string& ref : refs) {
        std::remove(ref.c_str());
        std::remove(candidatePath(cfg.outdir, ref).c_str());
    }
    std::remove(cfg.refstat.c_str());
    std::remove(cfg.outfile.c_str());
    std::cerr << "PASSED: Test selection picks the same candidate whatever the filter order\n";
}

// optionValue (OptionUtil.hpp): what the option loops of the three tools take for a
// number. Each argument refused here was taken before: a negative number wrapped in
// an unsigned field (-t -1 was 4294967295), a number beyond the field was stored as
// the field's limit (-c 4294967296 was 2147483647), an empty argument left the option
// at its default. What was taken for a number in range still is.
void testOptionValue() {
    std::cerr << "START: Test optionValue... \t";
    // The argument through the helper, as a loop passes it; `left` is whether the
    // field kept the value it had.
    const auto take = [](const std::string& text, auto& field, auto... limits) {
        std::istringstream arg(text);
        const std::string problem = optionValue(arg, field, limits...);
        assert(!problem.empty() || arg.eof());      // a number taken leaves nothing for the loop's own test
        return problem;
    };
    const auto has = [](const std::string& problem, const std::string& what) { return problem.find(what) != std::string::npos; };

    // A thread count: 0 to MAX_THREADS.
    unsigned t = 7;
    assert(take("8", t, 0u, MAX_THREADS).empty() && t == 8);
    assert(take("0", t, 0u, MAX_THREADS).empty() && t == 0);
    assert(take("8192", t, 0u, MAX_THREADS).empty() && t == 8192 && MAX_THREADS == 8192);
    assert(take("+2", t, 0u, MAX_THREADS).empty() && t == 2);           // as the extraction always took them
    assert(take(" 3", t, 0u, MAX_THREADS).empty() && t == 3);
    assert(take("\t4", t, 0u, MAX_THREADS).empty() && t == 4);
    assert(take("\n \r5", t, 0u, MAX_THREADS).empty() && t == 5);
    assert(take("007", t, 0u, MAX_THREADS).empty() && t == 7);
    assert(take("-0", t, 0u, MAX_THREADS).empty() && t == 0);
    t = 7;
    assert(has(take("8193", t, 0u, MAX_THREADS), "is too large (at most 8192)") && t == 7);
    assert(has(take("100000", t, 0u, MAX_THREADS), "is too large (at most 8192)"));
    assert(has(take("4294967296", t, 0u, MAX_THREADS), "is too large (at most 8192)"));
    assert(take("-1", t, 0u, MAX_THREADS) == "is negative");
    assert(take("-4", t, 0u, MAX_THREADS) == "is negative");
    assert(take("-99999999999999999999", t, 0u, MAX_THREADS) == "is negative");
    for (const char* bad : {"", " ", "+", "-", "abc", "2x", "3 ", "1e3", "1.5", "0x10", "1,000", "--2"})
        assert(take(bad, t, 0u, MAX_THREADS) == "is not an integer");
    assert(t == 7);                                                     // a refused argument leaves the field alone

    // A hash count: at most MAX_HASHES. An unsigned field without a ceiling: its type's.
    unsigned h = 5;
    assert(take("512", h, 0u, MAX_HASHES).empty() && h == 512 && MAX_HASHES == 512);
    assert(has(take("513", h, 0u, MAX_HASHES), "is too large (at most 512)"));
    assert(has(take("2000000", h, 0u, MAX_HASHES), "is too large (at most 512)"));
    assert(take("-1", h, 0u, MAX_HASHES) == "is negative" && h == 512);
    unsigned k = 81;
    assert(take("4294967295", k).empty() && k == 4294967295u);
    assert(has(take("4294967296", k), "is too large (at most 4294967295)"));
    assert(take("-1", k) == "is negative" && k == 4294967295u);

    // A signed field. Without a floor a negative number is taken, for the test that
    // follows the loop (-c, -h, -s); with a floor of 0 it is refused here (--tree-prune,
    // --node-carriers).
    int c = 100;
    assert(take("-5", c).empty() && c == -5);
    assert(take("2147483647", c).empty() && c == 2147483647);
    assert(has(take("2147483648", c), "is too large (at most 2147483647)"));
    assert(has(take("4294967296", c), "is too large (at most 2147483647)"));
    assert(has(take("-2147483649", c), "is too small (at least -2147483648)"));
    assert(take("", c) == "is not an integer" && c == 2147483647);
    int prune = 1;
    assert(take("0", prune, 0).empty() && prune == 0);
    assert(take("5", prune, 0).empty() && prune == 5);
    assert(take("-5", prune, 0) == "is negative" && prune == 5);
    assert(take("-2147483649", prune, 0) == "is negative");
    assert(has(take("2147483648", prune, 0), "is too large (at most 2147483647)"));

    // A size, with a ceiling below its type's (comparesketch -m, in GB).
    size_t gb = 64;
    const size_t most = std::numeric_limits<size_t>::max() >> 30;
    assert(take("0", gb, size_t(0), most).empty() && gb == 0);
    assert(take(std::to_string(most), gb, size_t(0), most).empty() && gb == most);
    assert(has(take(std::to_string(most + 1), gb, size_t(0), most), "is too large (at most " + std::to_string(most) + ")"));
    assert(has(take("99999999999999999999999", gb, size_t(0), most), "is too large"));
    assert(take("-1", gb, size_t(0), most) == "is negative" && gb == most);

    // A fraction or a rate. A negative one is taken unless the option has a floor.
    double f = 0.65;
    assert(take("0.9", f).empty() && f == 0.9);
    assert(take("1e-3", f).empty() && f == 1e-3);
    assert(take(".5", f).empty() && f == 0.5);
    assert(take("5.", f).empty() && f == 5.0);
    assert(take("0", f).empty() && f == 0.0);
    assert(take("-0.5", f).empty() && f == -0.5);
    assert(take("-0.5", f, 0.0) == "is negative" && f == -0.5);
    assert(take("0.001", f, 0.0).empty() && f == 0.001);
    for (const char* bad : {"", " ", "nan", "inf", "-inf", "infinity", "1e999", "-1e999", "abc", "0.5x", "0.5 ", "1,5"})
        assert(take(bad, f) == "is not a number");
    assert(f == 0.001);
    std::cerr << "PASSED: Test optionValue\n";
}

// uncompressedSize takes the size a gzip file states in its last four bytes when it
// is at most 16 times the file's bytes, and counts by decompressing when it is more.
// The last four bytes of a file cut short are bytes of its data: what they state,
// gigabytes for a file of kilobytes, sized a tree build's filter and a comparison's
// vector for the genome before the file was read and found cut short.
void testStatedGzipSize() {
    std::cerr << "START: Test uncompressedSize takes a stated size of up to 16 times the file's bytes... \t";
    const auto sequence = [](size_t lines, unsigned seed) {     // lines of 70 bases, which compress about 3.5 to 1
        std::string text;
        unsigned x = seed;
        for (size_t i = 0; i < lines; i++) {
            for (int j = 0; j < 70; j++) { x = x * 1103515245u + 12345u; text += "ACGT"[(x >> 16) & 3]; }
            text += '\n';
        }
        return text;
    };
    const std::string body = sequence(600, 2026);
    writeGzip("gzsize.gz", body);
    const std::string bytes = slurp("gzsize.gz");
    assert(bytes.size() > 5000 && bytes.size() < body.size());
    assert(uncompressedSize("gzsize.gz") == body.size());           // the trailer of a whole file, as before

    const auto write = [](const std::string& path, const std::string& content) {
        std::ofstream o(path, std::ios::binary);
        o << content;
    };
    // The whole stream with another size in its trailer. Up to 16 times the bytes it
    // is taken as it is stated; more than that, or less than the bytes, is not.
    const auto stating = [&](size_t size) {
        std::string other = bytes;
        for (size_t i = 0; i < 4; i++) other[other.size() - 4 + i] = static_cast<char>((size >> (8 * i)) & 255);
        write("gzsize_stated.gz", other);
        return uncompressedSize("gzsize_stated.gz");
    };
    const size_t most = 16 * bytes.size();
    assert(stating(body.size()) == body.size());
    assert(stating(most) == most);
    for (size_t beyond : {most + 1, 1032 * bytes.size(), size_t(0xFFFFFFFFu), bytes.size() - 1}) {
        const size_t counted = stating(beyond);                     // zlib's count, or the file's bytes
        assert(counted != beyond && counted >= bytes.size() && counted <= body.size());
    }

    // The size the last four bytes of the first n bytes state.
    const auto stated = [](const std::string& stream, size_t n) {
        size_t size = 0;
        for (size_t i = 0; i < 4; i++) size |= static_cast<size_t>(static_cast<unsigned char>(stream[n - 4 + i])) << (8 * i);
        return size;
    };
    // Cut short, at the first byte from half the stream on where the last four bytes
    // state more than 16 times the bytes, as nearly any four of this stream do.
    size_t cut = bytes.size() / 2;
    while (stated(bytes, cut) <= 16 * cut) ++cut;
    assert(cut < bytes.size() - 8);
    write("gzsize_cut.gz", bytes.substr(0, cut));
    size_t counted = uncompressedSize("gzsize_cut.gz");
    assert(counted >= cut && counted < body.size());                // not what the four bytes state

    // A genome of 2 MB cut short. A bound of 1032 to 1, the most a deflate stream
    // expands, takes a fifth of the cuts of a file of megabytes at their word: the
    // file is cut at the first byte from half the stream on that states between 16
    // and 1032 times the bytes, more than the whole genome.
    const std::string genome = sequence(28200, 7);
    writeGzip("gzsize_genome.gz", genome);
    const std::string genomeBytes = slurp("gzsize_genome.gz");
    for (cut = genomeBytes.size() / 2; stated(genomeBytes, cut) <= 16 * cut || stated(genomeBytes, cut) > 1032 * cut;) ++cut;
    assert(cut < genomeBytes.size() - 8 && stated(genomeBytes, cut) > genome.size());
    write("gzsize_cut.gz", genomeBytes.substr(0, cut));
    counted = uncompressedSize("gzsize_cut.gz");
    assert(counted >= cut && counted < genome.size());

    // A whole file that compresses better than 16 to 1 gives its size, by the count.
    const std::string gap = std::string(300000, 'N') + "\n";
    writeGzip("gzsize_gap.gz", gap);
    assert(16 * slurp("gzsize_gap.gz").size() < gap.size());
    assert(uncompressedSize("gzsize_gap.gz") == gap.size());

    // Two members: the trailer is the last member's size. From the file's bytes to
    // 16 times as many it is taken, as before, and the file is sized by its last
    // member. Beyond that the file is counted like any other, and the count is its
    // whole text: a whole file to which the bound gives another size than it had.
    const std::string gapBytes = slurp("gzsize_gap.gz");
    const size_t twoBytes = bytes.size() + gapBytes.size();
    assert(body.size() >= twoBytes && body.size() <= 16 * twoBytes && gap.size() > 16 * twoBytes);
    write("gzsize_two.gz", gapBytes + bytes);
    assert(uncompressedSize("gzsize_two.gz") == body.size());
    write("gzsize_two.gz", bytes + gapBytes);
    assert(uncompressedSize("gzsize_two.gz") == body.size() + gap.size());
    std::remove("gzsize_two.gz");

    for (const char* f : {"gzsize.gz", "gzsize_stated.gz", "gzsize_cut.gz", "gzsize_genome.gz", "gzsize_gap.gz"}) std::remove(f);
    std::cerr << "PASSED: Test uncompressedSize takes a stated size of up to 16 times the file's bytes\n";
}

// A gzip stream cut where the buffer its text is inflated into becomes full read
// like a whole file that is shorter through zlib's gzread: the next read returned 0,
// and what gzerror then said depended on the zlib (GzInput.hpp). The tools' reader
// says it of every cut, and GzLineReader asks it. The cut points are swept: every
// byte of a small stream behind a small buffer, and for GzLineReader, whose buffer
// holds 2 MB of text, the bytes around each 2 MB of a 4.4 MB file and its last ones.
void testGzipCutAtFullBuffer() {
    std::cerr << "START: Test a gzip stream cut where a read buffer fills is recognised... \t";
    const auto sequence = [](size_t lines, unsigned seed) {
        std::string text;
        unsigned x = seed;
        for (size_t i = 0; i < lines; i++) {
            for (int j = 0; j < 70; j++) { x = x * 1103515245u + 12345u; text += "ACGT"[(x >> 16) & 3]; }
            text += '\n';
        }
        return text;
    };
    // Every cut of a 14 kb stream behind a buffer of 1024 bytes of text, which fills
    // thirteen times: read 256 bytes at a time it is that buffer that fills, 2048 at
    // a time the caller's. The cut stream is handed to the reader in a pipe. From its
    // second byte on it is gzip.
    writeGzip("gzcut.gz", sequence(200, 7));
    const std::string bytes = slurp("gzcut.gz");
    const auto firstBytes = [&bytes](size_t n) {
        int ends[2];
        assert(pipe(ends) == 0);
        assert(write(ends[1], bytes.data(), n) == static_cast<ssize_t>(n));
        close(ends[1]);
        return GzInput::over(ends[0], "gzcut.gz");
    };
    assert(bytes.size() > 3000 && bytes.size() < 8000);                 // what a pipe holds
    for (unsigned len : {256u, 2048u}) {
        assert(!readerReportsCut(firstBytes(bytes.size()), 512, len));  // the whole stream
        for (size_t n = 2; n < bytes.size(); n++) assert(readerReportsCut(firstBytes(n), 512, len));
    }

    // GzLineReader on 62000 lines, 4.4 MB: cut where zlib's buffer is full for the
    // first and for the second time, at the 12 bytes on either side of each, and at
    // each of the file's last 12 bytes.
    const std::string large = sequence(62000, 11);
    {
        gzFile g = gzopen("gzcut_large.gz", "wb1");
        assert(g);
        assert(gzwrite(g, large.data(), static_cast<unsigned>(large.size())) == static_cast<int>(large.size()));
        gzclose(g);
    }
    const size_t largeBytes = slurp("gzcut_large.gz").size();
    const auto readsToEnd = [](const std::string& path, size_t lines) {
        GzLineReader r(path);
        size_t n = 0;
        for (std::string l; r.getline(l);) ++n;
        return !r.failed() && n == lines;
    };
    assert(readsToEnd("gzcut_large.gz", 62000));
    const std::vector<size_t> cuts = cutsAtFullBuffers("gzcut_large.gz", largeBytes, 1 << 20, 2 << 20, 2, 12);
    assert(cuts.size() == 12 + 2 * 25);
    { std::ofstream o("gzcut_part.gz", std::ios::binary); o << slurp("gzcut_large.gz"); }
    for (size_t n : cuts) {                                             // from the longest to the shortest
        assert(truncate("gzcut_part.gz", static_cast<off_t>(n)) == 0);
        GzLineReader r("gzcut_part.gz");
        for (std::string l; r.getline(l);) {}
        assert(r.failed());
    }

    for (const char* f : {"gzcut.gz", "gzcut_part.gz", "gzcut_large.gz"}) std::remove(f);
    std::cerr << "PASSED: Test a gzip stream cut where a read buffer fills is recognised\n";
}

// FASTA text of `bytes` bytes (four at least): a header line and lines of 70 bases.
static std::string fastaOfBytes(size_t bytes, unsigned seed) {
    std::string text = ">g\n";
    unsigned x = seed;
    for (size_t col = 0; text.size() + 1 < bytes;) {
        if (col == 70) { text += '\n'; col = 0; continue; }
        x = x * 1103515245u + 12345u;
        text += "ACGT"[(x >> 16) & 3];
        ++col;
    }
    return text + '\n';
}

// One gzip member of which every byte is written here, the same whatever zlib is loaded: the header (with a
// comment field of `pad` bytes when `pad` is not 0), the text in stored blocks of 1000 bytes, its CRC-32 and
// its length. 10 + (pad + 1) + 5 a block + the text + 8 bytes.
static std::string storedGzipMember(const std::string& text, size_t pad = 0) {
    const auto le32 = [](unsigned long v) {
        std::string s;
        for (int i = 0; i < 4; i++) s += static_cast<char>((v >> (8 * i)) & 0xff);
        return s;
    };
    std::string m("\x1f\x8b\x08", 3);
    m += pad ? '\x10' : '\0';
    m += std::string(5, '\0') + '\x03';
    if (pad) m += std::string(pad, 'c') + '\0';
    size_t at = 0;
    do {
        const size_t n = std::min<size_t>(1000, text.size() - at);
        m += at + n == text.size() ? '\x01' : '\0';
        for (const size_t v : {n, ~n}) { m += static_cast<char>(v & 0xff); m += static_cast<char>((v >> 8) & 0xff); }
        m += text.substr(at, n);
        at += n;
    } while (at < text.size());
    return m + le32(crc32(0L, reinterpret_cast<const Bytef*>(text.data()), static_cast<uInt>(text.size()))) + le32(text.size());
}

// Where a gzip stream ends is the reader's to tell (GzInput.hpp): it inflates the
// file itself, and a member is whole when inflate has read and checked its trailer.
// The gz functions of zlib, through which the tools read before, answer for the
// library that is loaded: zlib 1.3.2 handed a file cut short over as a complete one
// (12706 of the 12755 lengths the gzip of a 40 kb reference can be cut to) and
// refused complete files whose bytes end where its buffer is full. So the reader is
// held on files of which this test writes every byte, in stored blocks, the same
// whatever zlib is loaded: at EVERY length each can be cut to, behind a small buffer
// and in kseq's reads through a pipe, and at 1159 of them through GzLineReader. A length inside a
// member, from the member's second byte on, is a file cut short. The end of a
// member is not, nor are bytes after the last member that begin no member (the first
// byte of a next member among them: one byte tells nothing), nor a file of no byte
// or of one. The files: one member; two; a member and an empty one, as block gzip
// ends; a member and five bytes; and a member of 3584 bytes with 3072 of text, whose
// end is where the buffer of the file's bytes (512), that of its text (1024) and the
// caller's (2048) are full at once. And the answer is the reader's from the read on
// that finds the file's end, while text may still wait: held at every cut of the
// first file, read a byte at a time with a question after each.
void testGzipEndToldByTheReader() {
    std::cerr << "START: Test the reader tells where a gzip stream ends, at every cut of every shape... \t";
    const auto fasta = fastaOfBytes;
    struct Shape {
        std::string bytes, text;
        std::vector<std::pair<size_t, size_t>> members;         // where each begins and ends
    };
    const auto shape = [](const std::vector<std::string>& texts, const std::string& after, size_t pad) {
        Shape s;
        for (const std::string& t : texts) {
            const std::string m = storedGzipMember(t, pad);
            s.members.emplace_back(s.bytes.size(), s.bytes.size() + m.size());
            s.bytes += m;
            s.text += t;
        }
        s.bytes += after;
        return s;
    };
    const std::string text = fasta(3000, 3), full = fasta(3072, 4);
    const std::vector<Shape> shapes = {shape({text}, "", 0), shape({text.substr(0, 1700), text.substr(1700)}, "", 0),
                                       shape({text, ""}, "", 0), shape({text}, std::string(5, '\0'), 0), shape({full}, "", 473)};
    assert(text.size() == 3000 && full.size() == 3072 && shapes[4].bytes.size() == 3584 && shapes[2].bytes.size() == shapes[0].bytes.size() + 23);
    const auto cutShort = [](const Shape& s, size_t n) {
        for (const auto& m : s.members)
            if (n > m.first + 1 && n < m.second) return true;
        return false;
    };
    const auto firstBytes = [](const std::string& bytes, size_t n) {
        int ends[2];
        assert(pipe(ends) == 0);
        assert(write(ends[1], bytes.data(), n) == static_cast<ssize_t>(n));
        close(ends[1]);
        return GzInput::over(ends[0], "gzend.gz");
    };
    size_t cuts = 0;
    for (const Shape& s : shapes) {
        // The whole file is its text, and the reader's answer stays whatever is read or asked after it.
        {
            GzInput* in = firstBytes(s.bytes, s.bytes.size());
            assert(in);
            in->buffer(512);
            std::string got(s.text.size() + 1, '\0');
            int code = Z_OK;
            assert(in->read(&got[0], static_cast<unsigned>(got.size())) == static_cast<int>(s.text.size()));
            assert(got.compare(0, s.text.size(), s.text) == 0 && *in->error(&code) == '\0' && code == Z_OK);
            GzInput::close(in);
            in = firstBytes(s.bytes, s.members[0].second - 1);              // the first member less its last byte
            assert(in);
            for (int asked = 0; asked < 3; asked++) {
                while (in->read(&got[0], 100) > 0) {}
                assert(std::string(in->error(&code)) == "gzend.gz: unexpected end of file" && code == Z_BUF_ERROR);
            }
            GzInput::close(in);
        }
        // Every length, in a pipe: behind a buffer of 512 bytes read 256 and 2048 bytes at a time, and as kseq reads.
        for (size_t n = 0; n <= s.bytes.size(); n++) {
            const bool cut = cutShort(s, n);
            cuts += cut;
            for (unsigned len : {256u, 2048u}) assert(readerReportsCut(firstBytes(s.bytes, n), 512, len) == cut);
            assert(readerReportsCut(firstBytes(s.bytes, n), 0, 16384) == cut);
        }
        // Through GzLineReader, a file cut for each length, from the longest to the shortest: the 12 lengths on
        // either side of each end of a member and every sixteenth of the others. It fails on the files cut short
        // and on no other, with the file named, and the whole file is its lines.
        { std::ofstream o("gzend.gz", std::ios::binary); o << s.bytes; }
        for (size_t n = s.bytes.size();; n--) {
            bool read = n % 16 == 0;
            for (const auto& m : s.members)
                for (const size_t end : {m.first, m.second}) read = read || (n + 12 >= end && n <= end + 12);
            if (read) {
                assert(truncate("gzend.gz", static_cast<off_t>(n)) == 0);
                GzLineReader r("gzend.gz");
                std::string lines;
                for (std::string l; r.getline(l);) lines += l + "\n";
                assert(r.failed() == cutShort(s, n));
                assert(!r.failed() || r.error() == "gzend.gz: unexpected end of file");
                assert(n < s.members.back().second || lines == s.text);
            }
            if (n == 0) break;
        }
    }
    // The answer is given by the read for which the reader comes to the end of the file, not by the one for which
    // the caller comes to the end of the text, and no read or question after it takes it back. Every cut of the
    // file of one member, read a byte at a time behind a buffer of 64 bytes, so that its text is inflated 128
    // bytes at a time: the cut is told with the first byte of the text's last 128 or fewer, a read that is filled
    // while text still waits, and with the read that returns 0 only when the text is a multiple of 128 bytes.
    for (size_t n = 2; n < shapes[0].bytes.size(); n++) {
        GzInput* in = firstBytes(shapes[0].bytes, n);
        assert(in);
        in->buffer(64);
        size_t text = 0, told = std::string::npos;      // bytes handed over: in all, and before the read that was told first
        char byte;
        int code = Z_OK, last;
        do {
            last = in->read(&byte, 1);
            in->error(&code);
            if (told == std::string::npos && code == Z_BUF_ERROR) told = text;
            assert(code == (told == std::string::npos ? Z_OK : Z_BUF_ERROR));
            if (last > 0) ++text;
        } while (last > 0);
        assert(last == 0 && told == text - text % 128);
        GzInput::close(in);
    }
    assert(cuts == 3031 + 3052 + 3052 + 3031 + 3582);   // of 15772 lengths: a cutShort that calls none cut would pass the lines above
    std::remove("gzend.gz");
    std::cerr << "PASSED: Test the reader tells where a gzip stream ends, at every cut of every shape\n";
}

// What the reader keeps of the gzread of zlib 1.2.7 (GzInput.hpp), on which the
// tools were validated and which a later zlib does not keep in all of it. Held on
// files of which this test writes every byte, each read in five ways: behind a
// buffer of 512 bytes a byte, 256 and 2048 bytes at a time, as kseq reads (16384
// behind the reader's own 8192) and as GzLineReader does (65536 behind a megabyte).
//   - A file that does not begin 1f 8b is its bytes, at lengths around the buffers.
//   - A file that begins 1f 8b is gzip whatever follows, and a member that inflate
//     refuses is -1 from the read that meets it and from every read after it, with
//     Z_DATA_ERROR and inflate's words behind the file's name: a wrong method, header
//     flags that are reserved, a block of no type, a stored block with a wrong
//     length, a wrong CRC-32, a wrong length, 1f 8b 08 00 before zeros and 1f 8b
//     before text. What earlier reads handed over is the beginning of the text.
//   - Behind a member, 1f 8b begins the next: its text follows, a cut one hands
//     over what it held and is "unexpected end of file", a corrupt one is an error.
//   - Behind a member, anything else is passed over with all that follows it, and
//     the file is not read beyond the buffer in which the member ended, however
//     often the reader is asked. So it is too where what follows the padding begins
//     1f 8b at the first byte of the next buffer, be it a member that is cut,
//     corrupt or whole: the tools asked how a file had ended by reading once more
//     (gzErrorAtEnd), which looked at that one place and at no other, refused a
//     file for what stood there and gave a whole member there on as more text.
//   - A byte that getc() gave is put back by ungetc() and read again, as
//     comparesketch does with the first character of a header line.
//   - A path that cannot be opened is no reader, with open's errno, and a directory
//     is a read error with strerror's words.
void testReaderKeepsWhatGzreadGave() {
    std::cerr << "START: Test the reader on plain text, corrupt members, what follows the last member and a byte put back... \t";
    const char* const path = "gzkeep.gz";
    const auto put = [path](const std::string& bytes) {
        std::ofstream o(path, std::ios::binary);
        o << bytes;
        o.close();
        assert(o);
    };
    // The file read to its end, `len` bytes at a time behind a buffer of `zbuf` bytes (0: the reader's own): its
    // text, what the last read returned, the reader's answer, and how far the file itself was read. The answer
    // is the reader's state: a read and a question more change neither.
    struct Read {
        std::string text, said;
        int last = 0, code = Z_OK;
        size_t taken = 0;
    };
    const auto readAll = [path](unsigned zbuf, unsigned len) {
        Read r;
        const int fd = open(path, O_RDONLY);
        assert(fd >= 0);
        GzInput* in = GzInput::over(fd, path);
        assert(in);
        if (zbuf) in->buffer(zbuf);
        std::vector<char> piece(len);
        while ((r.last = in->read(piece.data(), len)) > 0) r.text.append(piece.data(), static_cast<size_t>(r.last));
        r.said = in->error(&r.code);
        int again = Z_OK;
        assert(in->read(piece.data(), len) == r.last && in->getc() == -1);
        assert(r.said == in->error(&again) && again == r.code);
        r.taken = static_cast<size_t>(lseek(fd, 0, SEEK_CUR));
        GzInput::close(in);
        return r;
    };
    const std::vector<std::pair<unsigned, unsigned>> ways = {{512, 1}, {512, 256}, {512, 2048}, {0, 16384}, {1 << 20, 1 << 16}};
    const auto whole = [](const Read& r, const std::string& text) {
        return r.text == text && r.last == 0 && r.code == Z_OK && r.said.empty();
    };

    // Plain text.
    const std::string body = fastaOfBytes(5000, 5);
    std::vector<std::string> plain = {std::string(1, '\x1f'), std::string("\x1f\x8c", 2) + body.substr(0, 700),
                                      std::string("\x8b\x1f", 2) + body.substr(0, 700), std::string(3000, '\0')};
    for (const size_t n : {0u, 1u, 2u, 3u, 511u, 512u, 513u, 1023u, 1024u, 1025u, 2047u, 2048u, 2049u, 5000u}) plain.push_back(body.substr(0, n));
    for (const std::string& text : plain) {
        put(text);
        for (const auto& way : ways) {
            const Read r = readAll(way.first, way.second);
            assert(whole(r, text) && r.taken == text.size());
        }
    }

    // Members that inflate refuses. The bytes of a member of three stored blocks: 10 of the header, then a
    // block's first byte (its type), its length and the complement of that; the last 8 are the CRC-32 and the length.
    const std::string text = fastaOfBytes(3000, 3), member = storedGzipMember(text);
    assert(member.size() == 3033 && member[10] == '\0' && member[13] == '\x17');
    const auto with = [](std::string bytes, size_t at, char byte) {
        bytes[at] = byte;
        return bytes;
    };
    const std::string wrongCrc = with(member, member.size() - 8, static_cast<char>(member[member.size() - 8] ^ 1));
    struct Refused {
        std::string bytes;
        const char* why;
        size_t before;                  // bytes of text that reads before the refusal may hand over, at most
    };
    const std::vector<Refused> refused = {
        {with(member, 2, '\x07'), "unknown compression method", 0},
        {with(member, 3, '\xe0'), "unknown header flags set", 0},
        {with(member, 10, '\x06'), "invalid block type", 0},
        {with(member, 13, '\0'), "invalid stored block lengths", 0},
        {wrongCrc, "incorrect data check", text.size()},
        {with(member, member.size() - 4, static_cast<char>(member[member.size() - 4] ^ 1)), "incorrect length check", text.size()},
        {std::string("\x1f\x8b\x08\0", 4) + std::string(100, '\0'), "invalid stored block lengths", 0},
        {std::string("\x1f\x8b", 2) + text, "unknown compression method", 0},
        {member + with(member, 2, '\x07'), "unknown compression method", text.size()},
        {member + wrongCrc, "incorrect data check", 2 * text.size()},
    };
    for (const Refused& f : refused) {
        put(f.bytes);
        for (const auto& way : ways) {
            const Read r = readAll(way.first, way.second);
            assert(r.last == -1 && r.code == Z_DATA_ERROR && r.said == std::string(path) + ": " + f.why);
            assert(r.text.size() <= f.before && (text + text).compare(0, r.text.size(), r.text) == 0);
        }
    }

    // Behind a member: the next member, whole and cut (its first 100 bytes hold 85 of text).
    for (const auto& way : ways) {
        put(member + member);
        assert(whole(readAll(way.first, way.second), text + text));
        put(member + member.substr(0, 100));
        const Read r = readAll(way.first, way.second);
        assert(r.text == text + text.substr(0, 85) && r.last == 0 && r.code == Z_BUF_ERROR);
        assert(r.said == std::string(path) + ": unexpected end of file");
    }

    // Behind a member: bytes that begin no member, and behind those a member, cut, corrupt and whole, one and
    // two bytes behind the first, and where the next buffer of the file begins, a byte before it and a byte
    // behind it. The file is its first member, and nothing of it is read from where that buffer begins.
    for (const auto& way : ways) {
        const size_t size = way.first ? way.first : 8192;
        const size_t next = (member.size() / size + 1) * size;
        for (const std::string& behind : {member.substr(0, 100), wrongCrc, member}) {
            for (const size_t at : {member.size() + 1, member.size() + 2, next - 1, next, next + 1}) {
                const std::string bytes = member + std::string(at - member.size(), '\0') + behind;
                put(bytes);
                const Read r = readAll(way.first, way.second);
                assert(whole(r, text) && r.taken == std::min(next, bytes.size()));
            }
        }
    }

    // A byte put back. Behind what comparesketch passes over the header line is read whole; of a byte that
    // was the file's first there is room for that one and no other; the file's last byte is read again.
    for (const bool gzip : {false, true}) {
        const std::string lead = " \n\t\n", record = ">g\nACGT\n";
        char got[32];
        int code = Z_OK;
        put(gzip ? storedGzipMember(lead + record) : lead + record);
        GzInput* in = GzInput::open(path);
        assert(in);
        int c = in->getc();
        size_t passed = 0;
        for (; c != -1 && c != '>'; c = in->getc()) ++passed;
        assert(c == '>' && passed == lead.size() && in->ungetc(c) == '>');
        assert(in->read(got, sizeof got) == static_cast<int>(record.size()) && record.compare(0, record.size(), got, record.size()) == 0);
        assert(in->getc() == -1 && *in->error(&code) == '\0' && code == Z_OK);
        GzInput::close(in);

        put(gzip ? storedGzipMember(record) : record);
        in = GzInput::open(path);
        assert(in);
        assert(in->getc() == '>' && in->ungetc('>') == '>' && in->ungetc('x') == -1 && in->ungetc(-1) == -1);
        for (const char expected : record) assert(in->getc() == expected);
        assert(in->getc() == -1 && in->ungetc('\n') == '\n' && in->getc() == '\n' && in->getc() == -1);
        assert(*in->error(&code) == '\0' && code == Z_OK);
        GzInput::close(in);
    }
    put("");
    {
        GzInput* in = GzInput::open(path);
        int code = Z_BUF_ERROR;
        assert(in && in->getc() == -1 && in->ungetc(-1) == -1 && in->getc() == -1);
        assert(*in->error(&code) == '\0' && code == Z_OK);
        GzInput::close(in);
    }
    put(wrongCrc);
    {
        GzInput* in = GzInput::open(path);
        int code = Z_OK;
        assert(in && in->getc() == -1 && in->ungetc('>') == -1 && in->getc() == -1);
        assert(in->error(&code) == std::string(path) + ": incorrect data check" && code == Z_DATA_ERROR);
        GzInput::close(in);
    }

    // No file, and a directory.
    std::remove(path);
    errno = 0;
    assert(GzInput::open(path) == nullptr && errno == ENOENT);
    GzInput::close(nullptr);
    {
        GzInput* in = GzInput::open(".");
        char got[16];
        int code = Z_OK;
        assert(in && in->read(got, sizeof got) == -1 && in->getc() == -1);
        assert(in->error(&code) == std::string(".: ") + std::strerror(EISDIR) && code == Z_ERRNO);
        GzInput::close(in);
    }
    std::cerr << "PASSED: Test the reader on plain text, corrupt members, what follows the last member and a byte put back\n";
}

// compareFiles (TestUtil.hpp) is what the golden-file assertions of this suite and
// of querysketchtest rest on, and its first argument there is the file the code
// under test has just written. Two files are equal when both can be opened and hold
// the same bytes: an output that is missing, empty, cut short or longer is not the
// expected file, whichever of the two is named first.
void testCompareFiles() {
    std::cerr << "START: Test compareFiles... \t";
    auto put = [](const std::string& path, const std::string& bytes) {
        std::ofstream o(path, std::ios::binary);
        o << bytes;
    };
    const std::string expected = "AGGCTACAAA\t0\tref_1\nGAGACTGAAC\t0\tref_1\n";
    std::string crlf, oneByte = expected;
    for (char c : expected) { if (c == '\n') crlf += '\r'; crlf += c; }
    oneByte[oneByte.size() - 2] = '2';
    const std::vector<std::pair<std::string, std::string>> unequal = {
        {"cmpfiles_empty.txt", ""},
        {"cmpfiles_first_line.txt", expected.substr(0, expected.find('\n') + 1)},
        {"cmpfiles_cut.txt", expected.substr(0, expected.size() - 4)},       // cut inside its last line
        {"cmpfiles_longer.txt", expected + "CTCAGCTAAG\t1\tref_2\n"},
        {"cmpfiles_one_byte.txt", oneByte},                                  // the same length
        {"cmpfiles_crlf.txt", crlf},                                         // other line endings are other bytes
    };
    put("cmpfiles_expected.txt", expected);
    put("cmpfiles_same.txt", expected);
    for (const auto& f : unequal) put(f.first, f.second);
    std::remove("cmpfiles_missing.txt");

    assert(compareFiles("cmpfiles_same.txt", "cmpfiles_expected.txt"));
    assert(compareFiles("cmpfiles_expected.txt", "cmpfiles_expected.txt"));
    for (const auto& f : unequal) {
        assert(!compareFiles(f.first, "cmpfiles_expected.txt"));
        assert(!compareFiles("cmpfiles_expected.txt", f.first));
    }
    // A file that is not there equals nothing, an empty file and itself included,
    // whichever argument names it: read as it would be without the check, a
    // missing file is an empty one. Two empty files hold the same bytes.
    assert(!compareFiles("cmpfiles_missing.txt", "cmpfiles_expected.txt"));
    assert(!compareFiles("cmpfiles_expected.txt", "cmpfiles_missing.txt"));
    assert(!compareFiles("cmpfiles_missing.txt", "cmpfiles_empty.txt"));
    assert(!compareFiles("cmpfiles_empty.txt", "cmpfiles_missing.txt"));
    assert(!compareFiles("cmpfiles_missing.txt", "cmpfiles_missing.txt"));
    assert(compareFiles("cmpfiles_empty.txt", "cmpfiles_empty.txt"));
    // Every byte counts, those after a zero byte included.
    put("cmpfiles_zero_a.bin", std::string("AC\0GT\xff\n", 7));
    put("cmpfiles_zero_b.bin", std::string("AC\0GT\xff\n", 7));
    put("cmpfiles_zero_c.bin", std::string("AC\0GA\xff\n", 7));
    assert(compareFiles("cmpfiles_zero_a.bin", "cmpfiles_zero_b.bin"));
    assert(!compareFiles("cmpfiles_zero_a.bin", "cmpfiles_zero_c.bin"));

    for (const auto& f : unequal) std::remove(f.first.c_str());
    for (const char* f : {"cmpfiles_expected.txt", "cmpfiles_same.txt", "cmpfiles_zero_a.bin", "cmpfiles_zero_b.bin",
                          "cmpfiles_zero_c.bin"})
        std::remove(f);
    std::cerr << "PASSED: Test compareFiles\n";
}

// Pass 2 of selection (getUniqSet), for a reference that reaches its quota: a
// window's share is its share of the candidates capped at a common level, and the
// share is laid out as equal runs of the window's candidates, one pick per run.
// Where every run gives a pick, as here, the cap does not decide how many picks a
// window ends with: the rounds of pass 2 stop at the quota, so without the cap a
// dense window ends with the same number. It keeps its larger share, is cut into
// more and narrower runs, the quota runs out after the first of them, and its picks
// sit at the front of the window. What the cap gives is the layout, picks over the
// whole of a window that is at the level, so the layout is what is asserted here;
// the counts alone are the same with the cap removed and with the level replaced
// by the largest share.
//
// One contig of 1600 bases and a quota of 16: sixteen windows of 100 bases. No
// margin and ordinary sequence, so every candidate is usable and a run gives its
// first candidate. Three dense windows (60, 40 and 30 candidates) and five of four
// candidates. The expectation is restated from the rule, not recorded: one pick
// for every window that has a candidate, then one more at a time, in position
// order, to each window still below its candidate share, until the quota is spent;
// pick j of a window that ends with s picks of its n candidates is candidate
// floor(j n / s).
void testSelectionShareCap() {
    std::cerr << "START: Test selection caps a window's share and lays it over the window... \t";
    uint64_t x = 5150;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.minMargin = 1;                                      // no margin
    cfg.sketchnum = 16;
    cfg.numRef = 1;
    cfg.outdir = ".";
    const size_t windowLen = 100, windows = 16;
    std::string genome(windowLen * windows, 'A');
    for (char& c : genome) c = "ACGT"[next() % 4];
    const std::string ref = "cap_ref.fa", candFile = "cap_ref.cand";
    { std::ofstream o(ref); o << ">cap\n" << genome << "\n"; }
    std::map<size_t, std::vector<uint32_t>> layout;         // window -> positions of its candidates
    for (uint32_t i = 0; i < 60; i++) layout[0].push_back(i);
    for (uint32_t i = 0; i < 40; i++) layout[3].push_back(300 + i);
    for (uint32_t i = 0; i < 30; i++) layout[6].push_back(600 + 2 * i);
    for (size_t w : {8u, 10u, 12u, 14u, 15u})
        for (uint32_t i = 0; i < 4; i++) layout[w].push_back(static_cast<uint32_t>(w * windowLen + 10 * i));
    size_t total = 0;
    {
        CandidateWriter w(candFile, cfg.kmerLen, ref);
        scanFasta(ref, [&](const std::string& header, const std::string& seq, size_t) {
            w.beginContig(header, seq.size());
            for (const auto& win : layout)
                for (uint32_t p : win.second) {
                    assert(!lowComplexity(cfg, get_canonical(seq.substr(p, cfg.kmerLen))));    // usable, every one
                    w.add(p);
                    ++total;
                }
            w.endContig();
        });
        assert(w.good());
    }
    const size_t quota = static_cast<size_t>(cfg.sketchnum);
    std::map<size_t, size_t> candShare, share;
    for (const auto& win : layout) {
        candShare[win.first] = std::max<size_t>(1, (win.second.size() * quota + total - 1) / total);
        share[win.first] = 1;
    }
    size_t dealt = layout.size();
    assert(dealt < quota);
    for (bool more = true; more && dealt < quota;) {
        more = false;
        for (auto& sh : share) {
            if (dealt == quota) break;
            if (sh.second < candShare[sh.first]) { ++sh.second; ++dealt; more = true; }
        }
    }
    assert(dealt == quota);
    // The fixture is one where the cap binds: the candidate shares (7, 5, 4 and
    // five of 1) add up to more than the quota, the three dense windows end below
    // theirs, and not level: the common level is 3, and the two picks left over go
    // to the first two of them in position order (4, 4, 3).
    size_t sumShares = 0, capped = 0;
    for (const auto& cs : candShare) { sumShares += cs.second; capped += share[cs.first] < cs.second; }
    assert(sumShares > quota && capped == 3 && share[0] == share[3] && share[3] == share[6] + 1);

    BloomFilter dbFilter(1 << 16, cfg.nhash1, cfg.kmerLen); // not read without a margin
    std::ostringstream out;
    const SketchStat st = getUniqSet(cfg, candFile, 0, out, dbFilter);
    std::map<size_t, std::vector<uint32_t>> got;            // window -> picked positions, ascending
    std::istringstream lines(out.str());
    for (std::string line; std::getline(lines, line);) {
        std::istringstream ls(line);
        std::string seq, name, contig;
        unsigned id, n;
        uint32_t pos;
        ls >> seq >> id >> name >> n >> contig >> pos;
        assert(seq == get_canonical(genome.substr(pos, cfg.kmerLen)));
        got[pos / windowLen].push_back(pos);
    }
    assert(st.selected == quota);                           // candidates to spare: the quota is reached
    assert(got.size() == layout.size());                    // every window that has a candidate supplies
    for (const auto& win : layout) {
        const std::vector<uint32_t>& cand = win.second;
        const std::vector<uint32_t>& picks = got[win.first];
        const size_t s = share[win.first];
        assert(picks.size() == s);
        for (size_t j = 0; j < s; j++) assert(picks[j] == cand[j * cand.size() / s]);   // over the whole window
    }
    std::remove(ref.c_str());
    std::remove(candFile.c_str());
    std::cerr << "PASSED: Test selection caps a window's share and lays it over the window\n";
}

// The reverse complement of a sequence of A, C, G and T.
static std::string reverseComplement(const std::string& s) {
    std::string rc(s.rbegin(), s.rend());
    for (char& c : rc) c = (c == 'A') ? 'T' : (c == 'T') ? 'A' : (c == 'C') ? 'G' : 'C';
    return rc;
}

// hasRunNeighbour (--run-margin=N) against the rule it states: a candidate is refused
// when the universe holds a sequence that a read shows as the candidate after one
// base gained or lost in a run of N bases or more, N counted on the run of that
// sequence, the one that is misread, and not on the candidate's.
//
// First on hand-made k-mers: a candidate with one run written into sequence that has
// no run of two, and a universe of one other sequence between flanks of its own, the
// candidate's with that run a base longer or shorter. Each case is asked of the
// candidate and of its reverse complement, with the other sequence on either strand,
// and the four answers have to be one. Then against the errors themselves, on a
// universe of related genomes: every k-mer that a read shows across one base gained or
// lost in a run of N or more of one of the genomes is made by editing the genome, and
// the function has to refuse those k-mers and no other. The filter is sized so that
// false positives cannot occur at this scale.
void testRunNeighbour() {
    std::cerr << "START: Test hasRunNeighbour... \t";
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.dbfSize = 100000;
    const unsigned k = cfg.kmerLen;
    uint64_t x = 20261203;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    // n bases without a run of two, the first another base than `notFirst`.
    auto plain = [&](size_t n, char notFirst = 0) {
        std::string d;
        while (d.size() < n) {
            const char c = "ACGT"[next() % 4];
            if (c != (d.empty() ? notFirst : d.back())) d += c;
        }
        return d;
    };
    // A sequence as a genome holds it: behind 40 bases that end with another base than
    // `notBefore` and before 40 that begin with another base than `notAfter`.
    auto between = [&](const std::string& core, char notBefore, char notAfter) {
        std::string before = plain(41);
        if (before.back() == notBefore) before.pop_back();
        return before + core + plain(40, notAfter);
    };
    auto within = [&](const std::string& core) { return between(core, core.front(), core.back()); };
    // The answer for `sig` at --run-margin=least in the universe of `genomes`.
    auto asked = [&](const std::string& sig, const std::vector<std::string>& genomes, unsigned least) {
        UniqSketchConfig c = cfg;
        c.runMargin = least;
        int refused = 0;
        for (int strand = 0; strand < 2; strand++) {
            BloomFilter dbf(c.m1(), c.nhash1, k);
            for (const std::string& g : genomes) {
                const std::string s = strand ? reverseComplement(g) : g;
                for (size_t p = 0; p + k <= s.size(); p++) dbf.insert(s.substr(p, k).c_str());
            }
            refused += hasRunNeighbour(c, sig, dbf) + hasRunNeighbour(c, reverseComplement(sig), dbf);
        }
        assert(refused == 0 || refused == 4);               // one answer, on both strands of either
        return refused == 4;
    };
    // a bases, the base r of a run, b bases: the a end and the b begin with another base than r.
    struct Flanks { std::string left, right; char r; };
    auto flanks = [&](size_t a, size_t b) {
        Flanks f;
        f.left = plain(a);
        do { f.r = "ACGT"[next() % 4]; } while (!f.left.empty() && f.r == f.left.back());
        f.right = plain(b, f.r);
        return f;
    };
    auto with = [](const Flanks& f, size_t n) { return f.left + std::string(n, f.r) + f.right; };

    // Every length m of the other sequence's run from 1 to 9 against every N from 2 to 7: the candidate is
    // refused when m >= N and kept below, whatever its own run has, which is m - 1 bases where the read loses a
    // base (a), m + 1 where it gains one, inside the k-mer (b) or at an end of it (c).
    for (unsigned least = 2; least <= 7; least++) {
        for (size_t m = 1; m <= 9; m++) {
            if (m >= 2) {
                const Flanks f = flanks(10, k - 10 - (m - 1));
                assert(asked(with(f, m - 1), {within(with(f, m))}, least) == (m >= least));                    // (a)
            }
            const Flanks f = flanks(10, k - 10 - (m + 1));
            assert(asked(with(f, m + 1), {within(with(f, m))}, least) == (m >= least));                        // (b)
            const Flanks last = flanks(k - (m + 1), 0), first = flanks(0, k - (m + 1));
            assert(asked(with(last, m + 1), {within(with(last, m))}, least) == (m >= least));                  // (c), the last bases
            assert(asked(with(first, m + 1), {within(with(first, m))}, least) == (m >= least));                // (c), the first
        }
    }
    {
        // The two cases on either side of N = 4 once more, spelled out, with the option off and with a k-mer of
        // another length than k (not asked about).
        const Flanks f = flanks(10, k - 10 - 3);
        const std::string three = with(f, 3), four = within(with(f, 4));
        assert(asked(three, {four}, 4) && !asked(three, {four}, 5) && !asked(three, {four}, 0));
        const Flanks g = flanks(10, k - 10 - 4);
        assert(!asked(with(g, 4), {within(with(g, 3))}, 4) && asked(with(g, 4), {within(with(g, 3))}, 3));
        UniqSketchConfig on = cfg;
        on.runMargin = 4;
        BloomFilter dbf(on.m1(), on.nhash1, k);
        for (size_t p = 0; p + k <= four.size(); p++) dbf.insert(four.substr(p, k).c_str());
        assert(hasRunNeighbour(on, three, dbf) && !hasRunNeighbour(on, three + "A", dbf) && !hasRunNeighbour(on, three.substr(1), dbf));
        // The run of a refusal by (a) or (b) is given back, as it lies in the k-mer asked about, and is
        // refused when asked about alone (the hint of selection); there is none without a neighbour.
        std::pair<size_t, size_t> inner(7, 7);
        std::string probe;
        assert(hasRunNeighbour(on, three, dbf, &inner) && inner == std::make_pair(size_t(10), size_t(13)));
        assert(innerRunNeighbour(4, three, 10, 13, dbf, probe) && !innerRunNeighbour(5, three, 10, 13, dbf, probe));
        assert(hasRunNeighbour(on, reverseComplement(three), dbf, &inner) && inner == std::make_pair(size_t(k - 13), size_t(k - 10)));
        assert(!hasRunNeighbour(on, with(g, 4), dbf, &inner) && inner == std::make_pair(size_t(0), size_t(0)));
    }
    {
        // A run at an end of the candidate is no neighbour by a base lost: the k-mer is the other sequence's own.
        const Flanks last = flanks(k - 5, 0), first = flanks(0, k - 5);
        for (unsigned least = 2; least <= 6; least++) {
            assert(!asked(with(last, 5), {within(with(last, 6))}, least));
            assert(!asked(with(first, 5), {within(with(first, 6))}, least));
        }
        // A refusal by (c) gives no run back: it is none that lies inside the k-mer.
        UniqSketchConfig on = cfg;
        on.runMargin = 4;
        BloomFilter dbf(on.m1(), on.nhash1, k);
        const std::string four = within(with(last, 4));
        for (size_t p = 0; p + k <= four.size(); p++) dbf.insert(four.substr(p, k).c_str());
        std::pair<size_t, size_t> inner(7, 7);
        assert(hasRunNeighbour(on, with(last, 5), dbf, &inner) && inner == std::make_pair(size_t(0), size_t(0)));
        // And only the end that the run is at is asked about: the candidate with its other end base replaced.
        std::string other = with(last, 5);
        other[0] = other[0] == 'A' ? 'C' : 'A';
        assert(!asked(with(last, 5), {within(other)}, 4));
        other = with(first, 5);
        other[k - 1] = other[k - 1] == 'A' ? 'C' : 'A';
        assert(!asked(with(first, 5), {within(other)}, 4));
    }
    {
        // (a) asks the two k-mers of the k + 1 bases, and both have to be held: a sequence that holds the first
        // and goes on with another base, or holds the second behind another base, is no neighbour.
        const Flanks f = flanks(10, k - 10 - 3);
        const std::string sig = with(f, 3), longer = with(f, 4);
        const char z = longer[k] == 'A' ? 'C' : 'A', y = longer[0] == 'A' ? 'C' : 'A';
        const std::string firstOnly = between(longer.substr(0, k) + z, longer[0], z);
        const std::string secondOnly = between(y + longer.substr(1), y, longer[k]);
        assert(!asked(sig, {firstOnly}, 4) && !asked(sig, {secondOnly}, 4));
        assert(asked(sig, {firstOnly, secondOnly}, 4) && asked(sig, {within(longer)}, 4));
    }
    {
        // (b) asks the k - 1 bases behind every base and before every base: they are found where they begin a
        // contig, whatever follows them, and where they end one, whatever precedes them.
        const Flanks f = flanks(10, k - 10 - 5);
        const std::string sig = with(f, 5), shorter = with(f, 4);
        for (const char b : {'A', 'C', 'G', 'T'}) {
            assert(asked(sig, {shorter + b + plain(40, b)}, 4));
            std::string before = plain(41);
            if (before.back() == b) before.pop_back();
            assert(asked(sig, {before + b + shorter}, 4));
        }
    }

    // The errors themselves. Genomes with runs of up to nine bases (long ones more often than chance), none at
    // an end of a contig, and relatives of them that differ by a base of some runs, of every length.
    using Runs = std::vector<std::pair<char, size_t>>;
    auto joined = [](const Runs& runs) {
        std::string d;
        for (const auto& run : runs) d.append(run.second, run.first);
        return d;
    };
    auto genome = [&](size_t n) {
        Runs runs;
        for (size_t bases = 0; bases < n;) {
            char c;
            do { c = "ACGT"[next() % 4]; } while (!runs.empty() && c == runs.back().first);
            size_t len = 1;
            while (len < 9 && next() % 2 == 0) ++len;
            runs.emplace_back(c, len);
            bases += len;
        }
        runs.front().second = runs.back().second = 1;
        return runs;
    };
    auto relative = [&](Runs runs, size_t edits) {
        for (size_t i = 0; i < edits; i++) {
            // a run of at least 1, 2, .. 8 bases in turn (not the first or the last), a base longer or shorter
            size_t at = 1 + next() % (runs.size() - 2);
            for (size_t tries = 0; runs[at].second < 1 + i % 8 && tries < runs.size(); tries++) at = 1 + at % (runs.size() - 2);
            if (runs[at].second >= 2 && next() % 2) --runs[at].second; else ++runs[at].second;
        }
        return runs;
    };
    const Runs a = genome(600), d = genome(600), b = relative(a, 16);
    const std::vector<std::string> genomes = {joined(a), joined(b), joined(relative(a, 16)), joined(relative(b, 8)),
                                              joined(d), joined(relative(d, 16))};
    BloomFilter dbf(cfg.m1(), cfg.nhash1, k);
    std::set<std::string> asks;                             // the k-mers asked about: those of the genomes ...
    for (const std::string& g : genomes) {
        for (size_t p = 0; p + k <= g.size(); p++) {
            dbf.insert(g.substr(p, k).c_str());
            asks.insert(g.substr(p, k));
        }
    }
    // The k-mers a read of a genome shows across one base lost or gained in a run of `least` bases or more:
    // with a base lost, those that hold what is left of the run and a base on either side of it; with a base
    // gained, those that hold all of the longer run.
    auto shownBy = [&](unsigned least) {
        std::set<std::string> shown;
        for (const std::string& g : genomes) {
            for (size_t s = 0, e; s < g.size(); s = e) {
                for (e = s + 1; e < g.size() && g[e] == g[s]; ++e) {}
                const size_t m = e - s;
                if (m < least) continue;
                const std::string lost = g.substr(0, s) + g.substr(s + 1);
                for (size_t w = 0; w + k <= lost.size(); w++)
                    if (w + 1 <= s && w + k >= s + m) shown.insert(get_canonical(lost.substr(w, k)));
                const std::string gained = g.substr(0, s) + g[s] + g.substr(s);
                for (size_t w = 0; w + k <= gained.size(); w++)
                    if (w <= s && w + k >= s + m + 1) shown.insert(get_canonical(gained.substr(w, k)));
            }
        }
        return shown;
    };
    // ... those that an error at a run of two or more shows, on both strands, and 300 that are neither.
    for (const std::string& s : shownBy(2)) {
        asks.insert(s);
        asks.insert(reverseComplement(s));
    }
    for (int i = 0; i < 300; i++) asks.insert(joined(genome(k)).substr(0, k));
    size_t refusedBefore = asks.size();
    for (const unsigned least : {2u, 3u, 4u, 5u, 7u}) {
        const std::set<std::string> shown = shownBy(least);
        UniqSketchConfig c = cfg;
        c.runMargin = least;
        size_t refused = 0, refusedOfGenomes = 0, keptOfGenomes = 0;
        std::string probe;
        for (const std::string& s : asks) {
            const bool neighbour = shown.count(get_canonical(s)) != 0;
            std::pair<size_t, size_t> inner;
            assert(hasRunNeighbour(c, s, dbf, &inner) == neighbour);
            // The run given back is a run of the k-mer with a base on either side, refused when asked about alone.
            if (inner.second != 0) {
                assert(neighbour && inner.first >= 1 && inner.second < k && s[inner.first - 1] != s[inner.first] &&
                       s[inner.second] != s[inner.first] &&
                       s.find_first_not_of(s[inner.first], inner.first) == inner.second);
                assert(innerRunNeighbour(least, s, inner.first, inner.second, dbf, probe));
            }
            refused += neighbour;
        }
        for (const std::string& g : genomes) {
            for (size_t p = 0; p + k <= g.size(); p++) {
                const bool neighbour = shown.count(get_canonical(g.substr(p, k))) != 0;
                refusedOfGenomes += neighbour;
                keptOfGenomes += !neighbour;
            }
        }
        // The universe is one in which the rule decides: k-mers of the genomes themselves are refused and kept
        // at every N, and fewer are refused as N grows.
        assert(refusedOfGenomes >= 20 && keptOfGenomes >= 20 && refused < refusedBefore);
        refusedBefore = refused;
    }
    std::cerr << "PASSED: Test hasRunNeighbour (" << asks.size() << " k-mers at each of five N)\n";
}

// Selection with the run margin (cfg.runMargin, --run-margin=N), through the candidate
// files and buildSketch. With a quota of one the rule is short enough to state: the
// pick is the first candidate that is usable, which now says that it has no such
// neighbour either, and 2-safe; failing that, in soft-margin mode, the first usable
// one; without a margin, the first usable one. The run margin is no preference: a
// reference whose every candidate has such a neighbour gets no signature in any mode.
//
// rm_A and rm_B are one sequence but for a run, of three bases in A and of four in B,
// and a private end each; rm_C and rm_D are such a pair without private ends. The
// k-mers that tell a pair apart hold the run, and they come first among the candidates.
// At N = 4 those of A and C are what a read of B or D shows after a base lost from its
// four, and those of B and D are kept (a base gained in a run of three is not asked
// about); at N = 3 all four references lose them. rm_C has a carried pool as well, a
// second candidate file of the same k-mers, which selection draws from when the first
// leaves the quota short: it is held to the margin like the first.
//
// rm_F is told apart by a run of three as well, but rm_G holds its sequence with a run
// of four only as far as 20 bases behind the run: the first candidates of F that hold
// the run have that neighbour, the last ones reach beyond it and have none. Selection
// asks a candidate about the run its predecessor was refused for before anything else
// (the hint in examine), and has to take the first that has no neighbour there.
void testRunMarginSelection() {
    std::cerr << "START: Test selection with the run margin... \t";
    uint64_t x = 3141592;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto plain = [&](size_t n, char notFirst = 0) {         // no run of two, the first base another than `notFirst`
        std::string d;
        while (d.size() < n) {
            const char c = "ACGT"[next() % 4];
            if (c != (d.empty() ? notFirst : d.back())) d += c;
        }
        return d;
    };
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 128;
    cfg.dbfSize = 20000;
    cfg.sbfSize = 2000;
    cfg.sketchnum = 1;                                      // one window: the whole genome
    cfg.outdir = ".";
    cfg.refstat = "rm_db_uniq_count.tsv";
    cfg.outfile = "rm_sketch.tsv";
    const size_t shared = 120;
    auto pair = [&](const std::string& endOfFirst, const std::string& endOfSecond) {
        const std::string left = plain(shared);
        const char r = left.back() == 'G' ? 'T' : 'G';
        const std::string right = plain(shared, r);
        return std::make_pair(left + std::string(3, r) + right + endOfFirst, left + std::string(4, r) + right + endOfSecond);
    };
    const auto ab = pair(plain(150), plain(150)), cd = pair("", "");
    // F: 120 bases that H has too, a run of three, 120 bases of its own. G: the last 60 of the 120, the run
    // with four bases and the next 20, between sequence of its own.
    const std::string before = plain(shared);
    const char r = before.back() == 'G' ? 'T' : 'G';
    const std::string behind = plain(shared, r);
    std::string gHead = plain(101);
    if (gHead.back() == before[59]) gHead.pop_back();
    const std::string f = before + std::string(3, r) + behind;
    const std::string g = gHead + before.substr(60) + std::string(4, r) + behind.substr(0, 20) + plain(100, behind[20]);
    const std::string h = before + plain(150, r);
    const std::vector<std::string> refs = {"rm_A.fa", "rm_B.fa", "rm_C.fa", "rm_D.fa", "rm_E.fa", "rm_F.fa", "rm_G.fa", "rm_H.fa"};
    const std::vector<std::string> seqs = {ab.first, ab.second, cd.first, cd.second, plain(400), f, g, h};
    for (size_t i = 0; i < refs.size(); i++) { std::ofstream o(refs[i]); o << ">" << getBaseId(refs[i]) << "\n" << seqs[i] << "\n"; }
    cfg.numRef = refs.size();

    // picks[N][mode][reference]: the position of its one signature, or -1 when it has none.
    std::map<unsigned, std::map<int, std::map<std::string, long>>> picks;
    for (const unsigned least : {0u, 3u, 4u}) {
        for (int mode = 0; mode < 3; mode++) {              // 0: no margin, 1: soft margin 2, 2: strict margin 2
            cfg.runMargin = least;
            cfg.minMargin = mode == 0 ? 1 : 2;
            cfg.strictMargin = mode == 2;
            BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
            identifyUniqKmers(cfg, refs, dbFilter);
            {
                // C's carried pool: its candidates once more (the scan above removes a pool left beside them).
                CandidateSet cand;
                assert(readCandidates(candidatePath(cfg.outdir, refs[2]), cand));
                CandidateWriter w(carriedCandidatePath(candidatePath(cfg.outdir, refs[2])), cfg.kmerLen, refs[2]);
                w.beginContig(cand.runs.at(0).name, cand.runs.at(0).seqLen);
                for (uint32_t pos : cand.runs.at(0).pos) w.add(pos);
                w.endContig();
                assert(cand.total >= 20 && w.close());
            }
            buildSketch(cfg, cfg.refstat, dbFilter);
            std::map<std::string, std::pair<std::string, long>> got;    // reference -> its signature and position
            for (const std::string& line : fileLines(cfg.outfile)) {
                std::istringstream ls(line);
                std::string seq, id, name, numRef, contig;
                long pos = -1;
                ls >> seq >> id >> name >> numRef >> contig >> pos;
                assert(!got.count(name));
                got[name] = {seq, pos};
            }
            // The expectation, from the candidate file with the filters called one at a time.
            for (size_t i = 0; i < refs.size(); i++) {
                CandidateSet cand;
                assert(readCandidates(candidatePath(cfg.outdir, refs[i]), cand));
                std::string firstSafe, firstUsable;
                for (uint32_t pos : cand.runs.at(0).pos) {
                    const std::string kmer = get_canonical(seqs[i].substr(pos, cfg.kmerLen));
                    const bool usable = !lowComplexity(cfg, kmer) && !hasRunNeighbour(cfg, kmer, dbFilter);
                    const bool safeKmer = isTwoSafe(cfg, kmer, dbFilter);
                    if (usable && firstUsable.empty()) firstUsable = kmer;
                    if (usable && safeKmer && firstSafe.empty()) firstSafe = kmer;
                }
                const std::string expect = mode == 0 ? firstUsable
                                         : mode == 1 ? (firstSafe.empty() ? firstUsable : firstSafe)
                                         : firstSafe;
                const std::string name = getBaseId(refs[i]);
                assert((expect.empty() && !got.count(name)) || (got.count(name) && got[name].first == expect));
                picks[least][mode][name] = got.count(name) ? got[name].second : -1;
            }
        }
    }
    for (int mode = 0; mode < 3; mode++) {
        const auto& off = picks[0][mode];
        const auto& four = picks[4][mode];
        const auto& three = picks[3][mode];
        // A k-mer that holds the run begins before it; the next candidates are those of a private end, which
        // begin well behind it (the k-mers between are both references').
        const auto holdsRun = [&](long pos) { return pos >= 0 && pos < static_cast<long>(shared); };
        const auto ofPrivateEnd = [&](long pos) { return pos > static_cast<long>(shared + cfg.kmerLen); };
        // Without the option the four related references are told apart by the run.
        for (const char* name : {"rm_A", "rm_B", "rm_C", "rm_D"}) assert(holdsRun(off.at(name)));
        // At 4, A's signature is of its private end and C has none; B and D keep theirs.
        assert(ofPrivateEnd(four.at("rm_A")) && four.at("rm_C") == -1);
        assert(four.at("rm_B") == off.at("rm_B") && four.at("rm_D") == off.at("rm_D"));
        // At 3, B's is of its private end as well and D has none either.
        assert(three.at("rm_A") == four.at("rm_A") && three.at("rm_C") == -1);
        assert(ofPrivateEnd(three.at("rm_B")) && three.at("rm_D") == -1);
        // The unrelated reference has its first candidate throughout.
        assert(off.at("rm_E") == 0 && four.at("rm_E") == 0 && three.at("rm_E") == 0);
        // F: at 4 a later k-mer that holds the run, the first that reaches beyond what G holds of it
        // (the run begins at `shared` and G's copy ends 20 bases behind its three bases).
        assert(holdsRun(off.at("rm_F")) && holdsRun(four.at("rm_F")) && four.at("rm_F") > off.at("rm_F"));
        assert(four.at("rm_F") + static_cast<long>(cfg.kmerLen) > static_cast<long>(shared + 3 + 20));
    }
    for (const std::string& ref : refs) {
        std::remove(ref.c_str());
        std::remove(candidatePath(cfg.outdir, ref).c_str());
        std::remove(carriedCandidatePath(candidatePath(cfg.outdir, ref)).c_str());
    }
    std::remove(cfg.refstat.c_str());
    std::remove(cfg.outfile.c_str());
    std::cerr << "PASSED: Test selection with the run margin\n";
}

// The hint of selection (examine in getUniqSet: a candidate is asked first about the run its predecessor was
// refused for) changes no pick. With a quota of the genome's length every window holds one position, so
// selection examines every candidate in walking order with the hint carried from one to the next, and the
// sketch has to be exactly the candidates that pass the filters called one at a time: a refusal the hint makes
// where the rule has none is a missing line.
//
// The universe is made for the cases in which a hint that asks about the wrong bases finds something: a genome
// of many short contigs with runs of up to four bases, and relatives that are the genome with single bases
// doubled (a run of any length one base longer, a run of three among them, which --run-margin=4 refuses) and a
// few substitutions, which end a neighbour a few bases behind a run. A candidate behind such an end holds the
// run of the last refusal and has no neighbour there; the bases the hint would ask about in another contig, at
// the other end of a reverse-complement signature or of a k-mer that begins with the run are, somewhere in such a
// universe, what a relative has with a base doubled. (A k-mer that ends with the run is not met with a hint for
// it in this order: runMarginHintWalkBack below.)
static void runMarginHintUniverse(uint64_t seed, size_t& refusedByRun, size_t& behindRefusal, size_t& kept) {
    const unsigned CONTIGS = 24, RELATIVES = 6;
    uint64_t x = seed;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 128;
    cfg.dbfSize = 400000;                                   // no false positive at this scale
    cfg.sbfSize = 400000;
    cfg.sketchnum = 1000000;                                // more than a genome's bases: every window is one position
    cfg.outdir = ".";
    cfg.refstat = "rh_db_uniq_count.tsv";
    cfg.outfile = "rh_sketch.tsv";
    const unsigned k = cfg.kmerLen;
    // A contig of about n bases: runs of one to four bases, the longer the rarer, none at its ends.
    auto contig = [&](size_t n) {
        std::string d;
        while (d.size() < n) {
            char c;
            do { c = "ACGT"[next() % 4]; } while (!d.empty() && c == d.back());
            size_t len = 1;
            while (len < 4 && next() % 3 == 0) ++len;
            if (d.empty()) len = 1;
            d.append(len, c);
        }
        while (d.size() >= 2 && d[d.size() - 1] == d[d.size() - 2]) d.pop_back();
        return d;
    };
    // A relative of a contig: one base in `every` doubled, one in 4 * `every` replaced.
    auto relative = [&](const std::string& g, unsigned every) {
        std::string out;
        for (size_t i = 0; i < g.size(); i++) {
            char c = g[i];
            if (next() % (4 * every) == 0) { do { c = "ACGT"[next() % 4]; } while (c == g[i]); }
            out += c;
            if (i > 0 && i + 1 < g.size() && next() % every == 0) out += c;
        }
        return out;
    };
    std::vector<std::vector<std::string>> genomes(1 + RELATIVES);
    for (unsigned c = 0; c < CONTIGS; c++) {
        genomes[0].push_back(contig(140 + next() % 60));
        for (unsigned r = 1; r <= RELATIVES; r++) genomes[r].push_back(relative(genomes[0][c], 30));
    }
    std::vector<std::string> refs;
    for (size_t g = 0; g < genomes.size(); g++) {
        refs.push_back("rh_" + std::string(1, static_cast<char>('A' + g)) + ".fa");
        std::ofstream o(refs.back());
        for (size_t c = 0; c < genomes[g].size(); c++) {
            char name[16];
            std::snprintf(name, sizeof name, "c%03zu", c);     // name order is file order
            o << ">" << name << "\n" << genomes[g][c] << "\n";
        }
    }
    cfg.numRef = refs.size();

    for (const unsigned least : {4u, 3u}) {
        for (int mode = 0; mode < 3; mode++) {              // 0: no margin, 1: soft margin 2, 2: strict margin 2
            cfg.runMargin = least;
            cfg.minMargin = mode == 0 ? 1 : 2;
            cfg.strictMargin = mode == 2;
            BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
            identifyUniqKmers(cfg, refs, dbFilter);
            buildSketch(cfg, cfg.refstat, dbFilter);
            std::set<std::string> got;                      // reference, contig, position, signature
            for (const std::string& line : fileLines(cfg.outfile)) {
                std::istringstream ls(line);
                std::string seq, id, name, numRef, contigName, pos;
                ls >> seq >> id >> name >> numRef >> contigName >> pos;
                assert(got.insert(name + "\t" + contigName + "\t" + pos + "\t" + seq).second);
            }
            std::set<std::string> want;
            for (size_t g = 0; g < refs.size(); g++) {
                CandidateSet cand;
                assert(readCandidates(candidatePath(cfg.outdir, refs[g]), cand));
                assert(cand.runs.size() == genomes[g].size());
                for (size_t c = 0; c < cand.runs.size(); c++) {
                    bool refusedBefore = false;
                    for (uint32_t pos : cand.runs[c].pos) {
                        const std::string kmer = get_canonical(genomes[g][c].substr(pos, k));
                        const bool neighbour = hasRunNeighbour(cfg, kmer, dbFilter);
                        const bool usable = !lowComplexity(cfg, kmer) && !neighbour;
                        const bool safeKmer = isTwoSafe(cfg, kmer, dbFilter);
                        refusedByRun += neighbour;
                        behindRefusal += !neighbour && refusedBefore;
                        refusedBefore = neighbour;
                        if (usable && (mode != 2 || safeKmer)) {
                            want.insert(getBaseId(refs[g]) + "\t" + cand.runs[c].name + "\t" + std::to_string(pos) + "\t" + kmer);
                            ++kept;
                        }
                    }
                }
            }
            if (got != want) {
                size_t missing = 0, extra = 0;
                for (const std::string& w : want) missing += !got.count(w);
                for (const std::string& gline : got) extra += !want.count(gline);
                std::cerr << "\nN " << least << " mode " << mode << ": " << missing << " of " << want.size()
                          << " expected signatures missing, " << extra << " not expected\n";
            }
            assert(got == want);
        }
    }
    for (const std::string& ref : refs) {
        std::remove(ref.c_str());
        std::remove(candidatePath(cfg.outdir, ref).c_str());
    }
    std::remove(cfg.refstat.c_str());
    std::remove(cfg.outfile.c_str());
}

// The bound of the hint at the run's end, which the universes above cannot reach. A candidate whose k-mer ends
// with the run of the last refusal is not put the hint's question: its run is the last bases of the signature,
// where a base lost is no neighbour (hasRunNeighbour), and the question for a run inside, innerRunNeighbour,
// would refuse it. Examined in ascending order, as with a quota of the genome's length, the candidate that ends
// with a run comes before those that hold it inside, so no hint for that run is there when it is asked. Below
// that quota selection walks back: pass 2 returns to a window that pass 1 has left, with the hint that a later
// window left behind.
//
// X has a run of three bases behind 100 bases without a run. The other reference Y begins with the 27 bases
// before that run, has it with four bases and goes on as X does for 30 bases. At --run-margin=4 a k-mer of X
// that holds the run with a base of X on either side is what a read of Y shows after a base lost, and is
// refused; the k-mer that ends with the run, 28 bases and the run, is none: Y holds nothing before its 27 bases.
// The candidate file of X is written here with four candidates, and a quota of three cuts its 219 bases into
// three windows of 73: the candidate at 10 and the one that ends with the run, at 72, in the first, the one at
// 86, which holds the run inside, alone in the second, the one at 160 in the third. Pass 1 takes 10, finds
// nothing in the second window, whose refusal leaves the run as the hint, and takes 160; pass 2 gives the
// signature that is left to the first window, whose second candidate ends with that run and is the pick. Each of
// the four is two substitutions away from every other k-mer, so the three margin modes select the same.
static void runMarginHintWalkBack() {
    uint64_t x = 271828;
    auto next = [&x]() { x = x * 6364136223846793005ULL + 1442695040888963407ULL; return x >> 33; };
    auto plain = [&](size_t n, char notFirst = 0) {         // no run of two, the first base another than `notFirst`
        std::string d;
        while (d.size() < n) {
            const char c = "ACGT"[next() % 4];
            if (c != (d.empty() ? notFirst : d.back())) d += c;
        }
        return d;
    };
    UniqSketchConfig cfg;
    cfg.kmerLen = 31;
    cfg.bits = 128;
    cfg.dbfSize = 20000;
    cfg.runMargin = 4;
    cfg.sketchnum = 3;
    cfg.numRef = 2;
    cfg.outdir = ".";
    const size_t k = cfg.kmerLen, window = 73, runAt = 100, runLen = 3;
    const std::string left = plain(runAt);
    const char r = left.back() == 'G' ? 'T' : 'G';
    const std::string right = plain(3 * window - runAt - runLen, r);
    const std::string genomeX = left + std::string(runLen, r) + right;
    const size_t endsWithRun = runAt + runLen - k, holdsRun = 86, before = 10, behind = 160;
    assert(endsWithRun == window - 1 && holdsRun / window == 1 && behind / window == 2);
    const std::string genomeY = genomeX.substr(endsWithRun + 1, runAt - endsWithRun - 1) + std::string(runLen + 1, r) +
                                right.substr(0, 30) + plain(60, right[29]);
    BloomFilter dbFilter(cfg.m1(), cfg.nhash1, cfg.kmerLen);
    for (const std::string& g : {genomeX, genomeY})
        for (size_t p = 0; p + k <= g.size(); p++) dbFilter.insert(g.substr(p, k).c_str());
    const std::string ref = "rw_X.fa", candFile = "rw_X.cand";
    { std::ofstream o(ref); o << ">x\n" << genomeX << "\n"; }
    {
        CandidateWriter w(candFile, cfg.kmerLen, ref);
        scanFasta(ref, [&](const std::string& header, const std::string& seq, size_t) {
            w.beginContig(header, seq.size());
            for (const size_t p : {before, endsWithRun, holdsRun, behind}) w.add(static_cast<uint32_t>(p));
            w.endContig();
        });
        assert(w.good());
    }
    auto kmerAt = [&](size_t p) { return get_canonical(genomeX.substr(p, k)); };
    // The four, each asked alone: three are usable and the one that holds the run inside is refused for it ...
    std::pair<size_t, size_t> inner;
    for (const size_t p : {before, endsWithRun, behind})
        assert(!lowComplexity(cfg, kmerAt(p)) && !hasRunNeighbour(cfg, kmerAt(p), dbFilter));
    assert(!lowComplexity(cfg, kmerAt(holdsRun)) && hasRunNeighbour(cfg, kmerAt(holdsRun), dbFilter, &inner) &&
           inner.second - inner.first == runLen);
    {
        UniqSketchConfig margin = cfg;
        margin.minMargin = 2;
        for (const size_t p : {before, endsWithRun, holdsRun, behind}) assert(isTwoSafe(margin, kmerAt(p), dbFilter));
    }
    // ... and the one that ends with the run would be, asked about the run as the hint asks about a run inside.
    {
        const std::string sig = kmerAt(endsWithRun);
        const bool rc = sig != genomeX.substr(endsWithRun, k);
        std::string probe;
        assert(innerRunNeighbour(cfg.runMargin, sig, rc ? 0 : k - runLen, rc ? runLen : k, dbFilter, probe));
    }
    for (int mode = 0; mode < 3; mode++) {                  // 0: no margin, 1: soft margin 2, 2: strict margin 2
        cfg.minMargin = mode == 0 ? 1 : 2;
        cfg.strictMargin = mode == 2;
        std::ostringstream out;
        const SketchStat st = getUniqSet(cfg, candFile, 0, out, dbFilter);
        std::vector<size_t> got;
        std::istringstream lines(out.str());
        for (std::string line; std::getline(lines, line);) {
            std::istringstream ls(line);
            std::string seq, name, contig;
            unsigned id, n;
            size_t pos;
            ls >> seq >> id >> name >> n >> contig >> pos;
            assert(seq == kmerAt(pos));
            got.push_back(pos);
        }
        if (got != std::vector<size_t>({before, endsWithRun, behind})) {
            std::cerr << "\nmode " << mode << ": the picks are at";
            for (const size_t pos : got) std::cerr << " " << pos;
            std::cerr << ", not at " << before << ", " << endsWithRun << " and " << behind << "\n";
        }
        assert(st.selected == 3 && got == std::vector<size_t>({before, endsWithRun, behind}));
    }
    std::remove(ref.c_str());
    std::remove(candFile.c_str());
}

void testRunMarginHint() {
    std::cerr << "START: Test the hint of selection with the run margin changes no pick... \t";
    size_t refusedByRun = 0, behindRefusal = 0, kept = 0;
    for (const uint64_t seed : {1, 2}) runMarginHintUniverse(seed, refusedByRun, behindRefusal, kept);
    runMarginHintWalkBack();
    // The universe is one in which the hint is in play: candidates the run margin refuses, and candidates
    // that directly follow one and have no neighbour themselves.
    assert(refusedByRun >= 1000 && behindRefusal >= 100 && kept >= 10000);
    std::cerr << "PASSED: Test the hint of selection with the run margin changes no pick (" << refusedByRun
              << " candidates refused for a run, " << behindRefusal << " kept directly behind one)\n";
}

int main() {
    testScanFastaHeaderLine();       // first: it forks (exitStatusOf), and has to while the process has one thread

    // Shared fixture for the two-reference, k=10 index tests. m1/m2 are now
    // derived (bits * size) rather than set by hand.
    UniqSketchConfig cfg;
    cfg.kmerLen = 10;
    cfg.bits = 128;
    cfg.dbfSize = 7;
    cfg.sbfSize = 1;
    cfg.numRef = 2;
    cfg.sketchnum = 2;
    cfg.outfile = "test_out_uniqsketch.txt";
    cfg.outdir = ".";

    std::vector<std::string> refFiles = {"ref_test_1.fa", "ref_test_2.fa"};

    testIdentifyUniqKmers(cfg, refFiles);
    testGroupRepeatExclusion(cfg);
    testGroupScanIdentical();
    testGroupScanFiltersReused();
    testKmerLookAhead();
    testKmerHashLoop();
    testScanFastaCaseFold();
    testGzLineReader();
    testOutputProbes();
    testSketchFileDefect();
    testScanFastaLineEndings();
    testGzipReference(cfg);
    testCandidateFile();
    testCandidateFileCut();
    testLoadCandidates();
    testHeaderWithoutName();
    testBuildSketch(cfg);
    testLowComplexity();
    testEntropyTable();
    testEntropyThresholdRange();
    testHasLongHomopolymer();
    testHomopolymerCapInSelection();
    testGetCanonical();
    testGetBaseId();
    testSubstitutionHash();
    testIsTwoSafe();
    testSelectionFilterOrder();
    testRunNeighbour();
    testRunMarginSelection();
    testRunMarginHint();
    testOptionValue();
    testStatedGzipSize();
    testGzipCutAtFullBuffer();
    testGzipEndToldByTheReader();
    testReaderKeepsWhatGzreadGave();
    testCompareFiles();
    testSelectionShareCap();

    std::cerr << "UniqSketch: All tests PASSED!\n\n";
    return 0;
}