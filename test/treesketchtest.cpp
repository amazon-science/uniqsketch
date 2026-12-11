// The suites check with assert(); with NDEBUG defined (CMake's RelWithDebInfo and
// MinSizeRel, a packager's CPPFLAGS) every check compiled away, calls made inside
// an assert were not made at all, and the suite still printed PASSED and exited 0.
#undef NDEBUG
// Before any header: the readers of this suite end a run when they are refused
// memory, as those of uniqsketch do (MemoryUtil.hpp); testNoMemoryEnding asks them.
#define UNIQSKETCH_READERS_END_FOR_MEMORY
#include <cassert>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include <utime.h>

#include "TestUtil.hpp"
#include "SketchPairsUtil.hpp"   // before TreeSketchUtil.hpp, as in uniqsketch
#include "TreeSketchUtil.hpp"
#include "TreeFileUtil.hpp"
#include "GroupSketchUtil.hpp"
#include "NodeCarrierUtil.hpp"
#include "SketchLineUtil.hpp"

// Deterministic pseudo-random DNA (varied, so its k-mers are mostly distinct).
static std::string randDNA(size_t n, uint64_t seed) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    std::string s;
    s.reserve(n);
    uint64_t x = seed;
    for (size_t i = 0; i < n; i++) {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        s.push_back(B[(x >> 33) & 3]);
    }
    return s;
}

// The within-group sketch as the build wrote it, a line a signature; empty when the
// file is not there. Every line must be one writeGroupSketch writes.
static std::vector<GroupSignature> readGroupSketch(const std::string& path) {
    std::vector<GroupSignature> out;
    std::ifstream in(path);
    std::string line;
    SketchField f[SKETCH_COLUMNS];
    while (std::getline(in, line)) {
        const size_t fields = splitSketchLine(line.data(), line.data() + line.size(), SKETCH_COLUMNS, f);
        assert(fields == SKETCH_COLUMNS && f[SKETCH_NODE].end == line.data() + line.size());
        GroupSignature g;
        uint32_t numRef = 0;
        g.seq.assign(f[SKETCH_SEQ].begin, f[SKETCH_SEQ].end);
        g.refName.assign(f[SKETCH_REF_NAME].begin, f[SKETCH_REF_NAME].end);
        g.contig.assign(f[SKETCH_CONTIG].begin, f[SKETCH_CONTIG].end);
        g.node.assign(f[SKETCH_NODE].begin, f[SKETCH_NODE].end);
        const bool numbers = sketchNumber(f[SKETCH_REF_ID], g.refId) && sketchNumber(f[SKETCH_NUM_REF], numRef) &&
                             sketchNumber(f[SKETCH_POS], g.pos);
        const bool carriers = forEachSketchCarrier(f[SKETCH_CARRIERS], [&](uint32_t id) { g.carriers.push_back(id); });
        assert(numbers && carriers && g.refId < numRef);
        out.push_back(std::move(g));
    }
    return out;
}

static void writeFasta(const std::string& path, const std::string& seq) {
    std::ofstream o(path);
    o << ">seq\n";
    for (size_t i = 0; i < seq.size(); i += 70) o << seq.substr(i, 70) << "\n";
}

// loadTree must parse a leaf row whose children column is EMPTY without shifting the
// file-path field left (the tab-parse bug that motivated the explicit split).
void testLoadTree() {
    std::cerr << "START: Test loadTree... \t";
    const char* tf = "tree_test_index.tsv";
    {
        std::ofstream o(tf);
        o << "node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n";
        o << "0\tleafA\t2\t2\tyes\t\t/data/A.fa\n";
        o << "1\tleafB\t2\t2\tyes\t\t/data/B.fa\n";
        o << "2\tcluster_L0_A\t0\t-1\tno\t0,1\t/data/A.fa\n";
    }
    std::vector<TreeNode> tree = loadTree(tf);
    assert(tree.size() == 3);
    assert(tree[0].isLeaf && tree[0].parentId == 2 && tree[0].children.empty());
    assert(tree[0].filePath == "/data/A.fa");   // not shifted by the empty children column
    assert(!tree[2].isLeaf && tree[2].children.size() == 2);
    assert(tree[2].children[0] == 0 && tree[2].children[1] == 1);
    assert(tree[2].filePath == "/data/A.fa");
    std::remove(tf);
    std::cerr << "PASSED: Test loadTree\n";
}

// build_params.tsv round-trips, and its absence is reported rather than guessed:
// querysketch lowers the read cutoff only for a record that says strict margin 2.
// treeDefect: the structural damage the query refuses (a parent that is not in the
// file, a cycle of parents, a tree without leaves, an id used twice). Each of the
// first three used to end in an uncaught exception, a hang, or wrong rows.
void testTreeDefect() {
    std::cerr << "START: Test treeDefect... \t";
    auto node = [](unsigned id, int parent, bool leaf, unsigned level) {
        TreeNode n;
        n.id = id; n.name = "n" + std::to_string(id); n.level = level; n.parentId = parent; n.isLeaf = leaf;
        return n;
    };
    // Two leaves under node 2, node 2 under node 3, one leaf on its own.
    std::vector<TreeNode> tree = {node(0, 2, true, 2), node(1, 2, true, 2), node(4, -1, true, 2),
                                  node(2, 3, false, 1), node(3, -1, false, 0)};
    assert(treeDefect(tree).empty());
    assert(treeLevelPartition(tree).size() == 2);

    std::vector<TreeNode> dangling = tree;
    dangling.pop_back();                                   // the file cut before its last row
    assert(treeDefect(dangling).find("not in the file") != std::string::npos);

    std::vector<TreeNode> cycle = tree;
    cycle[4].parentId = 2;                                 // 2 -> 3 -> 2
    assert(treeDefect(cycle).find("its own ancestor") != std::string::npos);
    std::vector<TreeNode> self = tree;
    self[4].parentId = 3;
    assert(treeDefect(self).find("its own ancestor") != std::string::npos);

    assert(treeDefect({}).find("no leaf") != std::string::npos);
    assert(treeDefect({node(0, -1, false, 0)}).find("no leaf") != std::string::npos);

    std::vector<TreeNode> twice = tree;
    twice[1].id = 0;
    assert(treeDefect(twice).find("appears twice") != std::string::npos);
    std::cerr << "PASSED: Test treeDefect\n";
}

// parseTreeThresholds: what --tree accepts. Everything refused here used to build
// some other tree with exit status 0, or end in an uncaught std::stoi exception.
void testParseTreeThresholds() {
    std::cerr << "START: Test parseTreeThresholds... \t";
    std::vector<unsigned> t;
    assert(parseTreeThresholds("1000000,300000,100000,10000", t).empty());
    assert(t == std::vector<unsigned>({1000000, 300000, 100000, 10000}));
    t.clear();
    assert(parseTreeThresholds("100,,5000,", t).empty());            // empty tokens are skipped, order is kept
    assert(t == std::vector<unsigned>({100, 5000}));
    t.clear();
    assert(parseTreeThresholds("4294967295,0", t).empty());          // the range of the unsigned threshold
    assert(t == std::vector<unsigned>({4294967295u, 0}));
    for (const char* bad : {"1e6,1e5", "10k", "-5", "+5", "abc", "4000,abc", "1.5", "0x10", "4294967296",
                            "99999999999", "", ",", "-c500"}) {
        t.clear();
        assert(!parseTreeThresholds(bad, t).empty());
    }
    std::cerr << "PASSED: Test parseTreeThresholds\n";
}

// leafSketchMismatch: what ties --ref to --tree.
void testLeafSketchIdentity() {
    std::cerr << "START: Test leaf sketch identity... \t";
    auto leaf = [](unsigned id, const std::string& path) {
        TreeNode n;
        n.id = id; n.name = getBaseId(path); n.level = 1; n.parentId = -1; n.isLeaf = true; n.filePath = path;
        return n;
    };
    const std::vector<TreeNode> tree = {leaf(0, "/d/A.fa"), leaf(1, "/d/B.fa"), leaf(2, "/d/C.fa")};
    const std::vector<std::string> recorded = {"B", "A", "C"};               // the build's numbering
    assert(leafSketchMismatch({"B", "A", "C"}, recorded, tree).empty());
    assert(leafSketchMismatch({"B", "", "C"}, recorded, tree).empty());      // a leaf without signatures has no name
    assert(leafSketchMismatch({}, recorded, tree).empty());                  // no leaf has a signature
    assert(!leafSketchMismatch({"A", "B", "C"}, recorded, tree).empty());    // same genomes, another order (a flat build)
    assert(!leafSketchMismatch({"B", "A"}, recorded, tree).empty());         // fewer references (a level sketch)
    assert(!leafSketchMismatch({"B", "A", "C", "D"}, recorded, tree).empty());
    // An index older than leaves.tsv: the names must be leaves of the tree.
    assert(leafSketchMismatch({"A", "B", "C"}, {}, tree).empty());
    assert(leafSketchMismatch({"C", "", "A"}, {}, tree).empty());
    assert(!leafSketchMismatch({"A", "B", "X"}, {}, tree).empty());
    std::cerr << "PASSED: Test leaf sketch identity\n";
}

void testBuildParamsRoundTrip() {
    std::cerr << "START: Test build params round trip... \t";
    const char* dir = ".";
    std::string path = treeBuildParamsPath(dir);
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true;
    p.maxHomopolymer = 6; p.groupSignatures = true; p.thresholds = "10000,1000,100";
    p.bloomFilter = bloomFilterName();
    p.nodeCarriers = 12; p.centralRepresentative = true;
    writeTreeBuildParams(path, p);
    TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.loaded);
    assert(q.nodeCarriers == 12 && q.centralRepresentative);
    assert(q.kmerLen == 81 && q.sketchnum == 500);
    assert(q.minMargin == 2 && q.strictMargin);
    assert(q.maxHomopolymer == 6 && q.thresholds == "10000,1000,100");
    assert(q.groupSignatures);
    assert(q.bloomFilter == bloomFilterName());               // the layout that built it, named
    assert(q.bloomFilter == "blocked" || q.bloomFilter == "standard");
    std::remove(path.c_str());

    TreeBuildParams missing = loadTreeBuildParams(path);
    assert(!missing.loaded);
    assert(missing.bloomFilter.empty());                      // no layout recorded
    assert(missing.minMargin == 1 && !missing.strictMargin);  // pre-2.0 index: no margin assumed
    assert(missing.nodeCarriers == 0 && !missing.centralRepresentative);   // nor carriers, nor the central representative
    assert(!missing.groupSignatures);                         // and no within-group signatures
    // A file from before the field existed loads with the field empty, so the
    // query's mismatch check stays silent on older indexes.
    { std::ofstream old(path); old << "kmer\t81\ncov\t500\nmin_margin\t2\nstrict_margin\t1\n"; }
    TreeBuildParams older = loadTreeBuildParams(path);
    assert(older.loaded && older.bloomFilter.empty());
    std::remove(path.c_str());
    std::cerr << "PASSED: Test build params round trip\n";
}

// leaves.tsv names every leaf by refId, including the ones no sketch mentions.
// The query relies on it to treat a signature-less leaf as the carrier of its
// relatives' within-group signatures; an index without it must load as empty so
// the query can fall back rather than fail.
void testTreeLeavesRoundTrip() {
    std::cerr << "START: Test leaves.tsv round trip... \t";
    const char* dir = ".";
    std::string path = treeLeavesPath(dir);
    std::vector<std::string> files = {"refs/GCF_1_A.fna", "refs/GCF_2_B.fna.gz", "GCF_3_C with space.fa"};
    writeTreeLeaves(path, files);
    std::vector<std::string> names = loadTreeLeaves(path);
    assert(names.size() == 3);
    assert(names[0] == "GCF_1_A" && names[1] == "GCF_2_B" && names[2] == "GCF_3_C with space");
    // The name column is what getBaseId gives the sketches, so the two agree.
    for (size_t i = 0; i < files.size(); i++) assert(names[i] == getBaseId(files[i]));
    std::remove(path.c_str());
    assert(loadTreeLeaves(path).empty());                       // pre-leaves.tsv index
    // A damaged line is skipped, not fatal; ids need not be dense.
    { std::ofstream bad(path); bad << "ref_id\tname\tfile_path\n0\tX\tx.fa\nnot-a-number\tY\ty.fa\n2\tZ\tz.fa\n"; }
    names = loadTreeLeaves(path);
    assert(names.size() == 3 && names[0] == "X" && names[1].empty() && names[2] == "Z");
    std::remove(path.c_str());
    std::cerr << "PASSED: Test leaves.tsv round trip\n";
}

// getTreeLevelRefs must group internal-node representatives by their level.
void testGetTreeLevelRefs() {
    std::cerr << "START: Test getTreeLevelRefs... \t";
    std::vector<TreeNode> tree;
    TreeNode a; a.id = 0; a.name = "A"; a.filePath = "/d/A.fa"; a.level = 1; a.parentId = 2; a.isLeaf = true; tree.push_back(a);
    TreeNode b; b.id = 1; b.name = "B"; b.filePath = "/d/B.fa"; b.level = 1; b.parentId = 2; b.isLeaf = true; tree.push_back(b);
    TreeNode c; c.id = 2; c.name = "cl"; c.filePath = "/d/A.fa"; c.level = 0; c.parentId = -1; c.isLeaf = false; c.children = {0, 1}; tree.push_back(c);

    auto levels = getTreeLevelRefs(tree);
    bool foundL0 = false;
    for (const auto& lr : levels)
        if (lr.first == 0) { assert(lr.second.size() == 1 && lr.second[0] == "/d/A.fa"); foundL0 = true; }
    assert(foundL0);
    std::cerr << "PASSED: Test getTreeLevelRefs\n";
}

// treeLevelPartition must cover every leaf exactly once at every internal level:
// a node stands for its leaves from just below its parent down to its own level,
// an orphan node from the top down, and a leaf that never merged stands for
// itself everywhere. This is the shape that broke the query on the E. coli set
// (singletons and orphans were never scored at the coarse levels and vanished).
void testTreeLevelPartition() {
    std::cerr << "START: Test treeLevelPartition... \t";
    // Thresholds T0 > T1 > T2 -> internal levels 0,1,2; leaves at level 3.
    //   node N (level 2) = {A, B}, parent P (level 0) = {A, B, C}   -> N spans 1..2
    //   node O (level 1) = {D, E}, orphan                            -> O spans 0..1
    //   leaf F never merges                                          -> itself at 0,1,2
    std::vector<TreeNode> t;
    auto leaf = [&](unsigned id, const char* n, int parent) {
        TreeNode x; x.id = id; x.name = n; x.filePath = std::string("/d/") + n + ".fa";
        x.level = 3; x.parentId = parent; x.isLeaf = true; t.push_back(x);
    };
    leaf(0, "A", 6); leaf(1, "B", 6); leaf(2, "C", 7); leaf(3, "D", 8); leaf(4, "E", 8); leaf(5, "F", -1);
    TreeNode N; N.id = 6; N.name = "N"; N.filePath = "/d/A.fa"; N.level = 2; N.parentId = 7; N.isLeaf = false; N.children = {0, 1}; t.push_back(N);
    TreeNode P; P.id = 7; P.name = "P"; P.filePath = "/d/A.fa"; P.level = 0; P.parentId = -1; P.isLeaf = false; P.children = {6, 2}; t.push_back(P);
    TreeNode O; O.id = 8; O.name = "O"; O.filePath = "/d/D.fa"; O.level = 1; O.parentId = -1; O.isLeaf = false; O.children = {3, 4}; t.push_back(O);

    auto part = treeLevelPartition(t);
    assert(part.size() == 3);
    for (const auto& [lvl, entries] : part) {
        std::set<std::string> covered;
        size_t n = 0;
        for (const auto& e : entries) for (const auto& p : e.leafPaths) { covered.insert(p); ++n; }
        assert(n == 6 && covered.size() == 6);          // every leaf exactly once
    }
    auto find = [&](unsigned lvl, const std::string& rep) -> const LevelEntry* {
        for (const auto& e : part[lvl].second) if (e.repPath == rep) return &e;
        return nullptr;
    };
    // level 0: P{A,B,C}, O{D,E} (orphan reaches the top), F
    assert(part[0].second.size() == 3);
    assert(find(0, "/d/A.fa") && find(0, "/d/A.fa")->name == "P" && find(0, "/d/A.fa")->leafPaths.size() == 3);
    assert(find(0, "/d/D.fa") && find(0, "/d/D.fa")->name == "O" && find(0, "/d/D.fa")->isNode);
    assert(find(0, "/d/F.fa") && !find(0, "/d/F.fa")->isNode);
    // level 1: N{A,B} (spans the gap below P), C itself, O{D,E}, F
    assert(part[1].second.size() == 4);
    assert(find(1, "/d/A.fa") && find(1, "/d/A.fa")->name == "N" && find(1, "/d/A.fa")->leafPaths.size() == 2);
    assert(find(1, "/d/C.fa") && !find(1, "/d/C.fa")->isNode);
    assert(find(1, "/d/D.fa") && find(1, "/d/D.fa")->name == "O");
    // level 2: N{A,B}, C, D, E, F
    assert(part[2].second.size() == 5);
    assert(find(2, "/d/A.fa") && find(2, "/d/A.fa")->name == "N");
    assert(find(2, "/d/D.fa") && !find(2, "/d/D.fa")->isNode);
    // levels 1 and 2 differ; a level identical to the next is detectable
    assert(!samePartition(part[1].second, part[2].second));
    assert(samePartition(part[2].second, part[2].second));
    std::cerr << "PASSED: Test treeLevelPartition\n";
}

// Within-group signatures: the groups come from direct parents, and every
// signature's carriers are exactly the other genomes that contain it.
void testGroupSignatures() {
    std::cerr << "START: Test within-group signature groups and carriers... \t";
    const unsigned k = 21;
    // A and B differ at two sites 300 bp apart; C is unrelated; D is C plus a copy
    // of A's neighbourhood around the first site, so A's within-group k-mers
    // spanning site 1 are carried by D and those spanning site 2 are not.
    std::string a = randDNA(1200, 4242);
    std::string b = a;
    b[400] = (a[400] == 'A') ? 'C' : 'A';
    b[700] = (a[700] == 'G') ? 'T' : 'G';
    std::string c = randDNA(1200, 9797);
    std::string d = c + a.substr(340, 120);
    writeFasta("grp_A.fa", a); writeFasta("grp_B.fa", b);
    writeFasta("grp_C.fa", c); writeFasta("grp_D.fa", d);
    std::vector<std::string> refs = {"grp_A.fa", "grp_B.fa", "grp_C.fa", "grp_D.fa"};

    // Tree: node N (level 0) = {A, B}; C and D never merged.
    std::vector<TreeNode> t;
    auto leaf = [&](unsigned id, const char* n, const std::string& p, int parent) {
        TreeNode x; x.id = id; x.name = n; x.filePath = p; x.level = 1; x.parentId = parent; x.isLeaf = true; t.push_back(x);
    };
    leaf(0, "A", "grp_A.fa", 4); leaf(1, "B", "grp_B.fa", 4); leaf(2, "C", "grp_C.fa", -1); leaf(3, "D", "grp_D.fa", -1);
    TreeNode N; N.id = 4; N.name = "N"; N.filePath = "grp_A.fa"; N.level = 0; N.parentId = -1; N.isLeaf = false; N.children = {0, 1}; t.push_back(N);

    auto groups = signatureGroups(t, refs);
    assert(groups.size() == 1);
    assert(groups[0].nodeName == "N");
    assert(groups[0].members == std::vector<unsigned>({0, 1}));
    assert(groups[0].directLeaves.size() == 2);

    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    std::vector<GroupSignature> sigs;
    auto add = [&](size_t pos) {   // A's k-mer starting at pos, as A's signature
        GroupSignature s; s.seq = get_canonical(a.substr(pos, k)); s.refId = 0; s.refName = "A";
        s.contig = "seq"; s.pos = static_cast<unsigned>(pos); s.node = "N"; sigs.push_back(s);
    };
    add(390);   // spans site 1 (400): absent from B, present in D
    add(690);   // spans site 2 (700): absent from B, absent from D
    add(100);   // shared by A and B, nowhere else
    findCarriers(cfg, sigs, refs);
    assert(sigs[0].carriers == std::vector<unsigned>({3}));
    assert(sigs[1].carriers.empty());
    assert(sigs[2].carriers == std::vector<unsigned>({1}));

    // A second carrier that holds the site-1 neighbourhood twice, once on each
    // strand: it is listed once, after D (carriers are in leaf order), and the
    // signature's own leaf is never among them.
    {
        std::string rc(a.substr(340, 120));
        std::reverse(rc.begin(), rc.end());
        for (char& ch : rc) ch = (ch == 'A') ? 'T' : (ch == 'T') ? 'A' : (ch == 'C') ? 'G' : 'C';
        writeFasta("grp_E.fa", randDNA(500, 1313) + a.substr(340, 120) + randDNA(300, 1717) + rc);
        std::vector<std::string> refs5 = refs;
        refs5.push_back("grp_E.fa");
        std::vector<GroupSignature> again = sigs;
        for (GroupSignature& s : again) s.carriers.clear();
        findCarriers(cfg, again, refs5);
        assert(again[0].carriers == std::vector<unsigned>({3, 4}));
        assert(again[1].carriers.empty());
        assert(again[2].carriers == std::vector<unsigned>({1}));
        std::remove("grp_E.fa");
    }

    // Round trip through the index file.
    writeGroupSketch("grp_sketch.tsv", sigs, 4);
    auto back = readGroupSketch("grp_sketch.tsv");
    assert(back.size() == 3);
    assert(back[0].carriers == std::vector<unsigned>({3}) && back[0].refId == 0 && back[0].node == "N");
    assert(back[1].carriers.empty() && back[1].seq == sigs[1].seq);
    assert(back[2].carriers == std::vector<unsigned>({1}) && back[2].pos == 100);
    assert(readGroupSketch("grp_sketch_missing.tsv").empty());

    for (const char* f : {"grp_A.fa", "grp_B.fa", "grp_C.fa", "grp_D.fa", "grp_sketch.tsv"}) std::remove(f);
    std::cerr << "PASSED: Test within-group signature groups and carriers\n";
}

// SignatureIndex against the map it replaced: for every signature's hash, the
// signatures with that hash in ascending order (a sequence listed twice, and a
// sequence and its reverse complement, share a hash and so a run); nothing for a
// hash that is no signature's; and scanSignatures reports, for a genome, exactly
// the (signature, position) pairs a plain scan against the map finds, in order.
void testSignatureIndex() {
    std::cerr << "START: Test signature index and scan... \t";
    const unsigned k = 21;
    const std::string g = randDNA(3000, 5151);
    std::vector<std::string> sigSeq;
    for (size_t pos : {10u, 500u, 501u, 1200u, 10u, 2900u}) sigSeq.push_back(g.substr(pos, k));   // 10 twice
    std::string rc(g.substr(500, k));                       // reverse complement of signature 1
    std::reverse(rc.begin(), rc.end());
    for (char& ch : rc) ch = (ch == 'A') ? 'T' : (ch == 'T') ? 'A' : (ch == 'C') ? 'G' : 'C';
    sigSeq.push_back(rc);
    sigSeq.push_back(randDNA(k, 777));                      // in no genome
    const SignatureIndex index(sigSeq.size(), k, [&](size_t i) -> const std::string& { return sigSeq[i]; });
    std::unordered_map<uint64_t, std::vector<unsigned>> byHash;
    for (unsigned i = 0; i < sigSeq.size(); i++) byHash[NTC64(sigSeq[i].c_str(), k)].push_back(i);
    for (const auto& kv : byHash) {
        const auto run = index.find(kv.first);
        assert(std::vector<unsigned>(run.first, run.second) == kv.second);
    }
    assert(byHash[NTC64(sigSeq[0].c_str(), k)] == std::vector<unsigned>({0, 4}));
    assert(byHash[NTC64(sigSeq[1].c_str(), k)] == std::vector<unsigned>({1, 6}));
    const auto none = index.find(NTC64(randDNA(k, 31337).c_str(), k));
    assert(none.first == none.second);
    const SignatureIndex empty(0, k, [&](size_t i) -> const std::string& { return sigSeq[i]; });
    const auto nothing = empty.find(NTC64(sigSeq[0].c_str(), k));
    assert(nothing.first == nothing.second);

    // A genome that holds the signatures' neighbourhood twice and a short contig.
    {
        std::ofstream o("sigidx_G.fa");
        o << ">one\n" << g << "\n>short\nACGT\n>two\n" << g.substr(480, 60) << randDNA(100, 88) << "\n";
    }
    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    std::vector<std::pair<unsigned, std::string>> expect, got;   // (signature, the k-mer as it stands in the genome)
    scanFasta("sigidx_G.fa", [&](const std::string&, const std::string& seq, size_t) {
        if (seq.size() < k) return;
        for (ntHashIterator itr(seq, 1, k); itr != itr.end(); ++itr) {
            auto it = byHash.find((*itr)[0]);
            if (it == byHash.end()) continue;
            for (unsigned idx : it->second) expect.push_back({idx, seq.substr(itr.get_pos(), k)});
        }
    });
    scanSignatures(cfg, "sigidx_G.fa", index, [&](uint32_t idx, const char* kp) {
        got.push_back({idx, std::string(kp, k)});
    });
    assert(got == expect);
    assert(got.size() == 7 + 3);                            // `one`: 10 and 500 for two signatures each, 501, 1200, 2900; `two`: 500 (two) and 501
    std::remove("sigidx_G.fa");
    std::cerr << "PASSED: Test signature index and scan\n";
}

// buildGroupSketch end to end, on the same fixture: A and B differ at two sites,
// D carries A's neighbourhood around the first. A's k-mers spanning site 1 are
// therefore unique within the group {A, B} but not globally, and are the only
// within-group signatures the build should add: A's site-2 k-mers and all of
// B's are globally unique and already in the leaf sketch. The build runs its
// candidate and selection phases as parallel job lists; the output must not
// depend on that, so two builds must be byte-identical.
void testBuildGroupSketch() {
    std::cerr << "START: Test buildGroupSketch... \t";
    const unsigned k = 21;
    std::string a = randDNA(1200, 4242);
    std::string b = a;
    b[400] = (a[400] == 'A') ? 'C' : 'A';
    b[700] = (a[700] == 'G') ? 'T' : 'G';
    std::string c = randDNA(1200, 9797);
    std::string d = c + a.substr(340, 120);
    writeFasta("gb_A.fa", a); writeFasta("gb_B.fa", b);
    writeFasta("gb_C.fa", c); writeFasta("gb_D.fa", d);
    std::vector<std::string> refs = {"gb_A.fa", "gb_B.fa", "gb_C.fa", "gb_D.fa"};

    std::vector<TreeNode> t;
    auto leaf = [&](unsigned id, const char* n, const std::string& p, int parent) {
        TreeNode x; x.id = id; x.name = n; x.filePath = p; x.level = 1; x.parentId = parent; x.isLeaf = true; t.push_back(x);
    };
    leaf(0, "A", "gb_A.fa", 4); leaf(1, "B", "gb_B.fa", 4); leaf(2, "C", "gb_C.fa", -1); leaf(3, "D", "gb_D.fa", -1);
    TreeNode N; N.id = 4; N.name = "N"; N.filePath = "gb_A.fa"; N.level = 0; N.parentId = -1; N.isLeaf = false; N.children = {0, 1}; t.push_back(N);

    // The leaf sketch, as uniqsketch's main builds it, then the group sketch.
    auto build = [&](const std::string& dir) {
        mkdir(dir.c_str(), 0777);
        UniqSketchConfig cfg;
        cfg.kmerLen = k;
        cfg.threads = 4;
        cfg.outdir = dir;
        cfg.outfile = dir + "/sketch_uniq.tsv";
        cfg.refstat = dir + "/db_uniq_count.tsv";
        cfg.numRef = refs.size();
        size_t total = 0;
        getCardinality(total, cfg.dbfSize, cfg.sbfSize, cfg.kmerLen, cfg.threads, refs);
        assert(resolveBloomSizes(total, cfg.dbfSize, cfg.sbfSize));
        BloomFilter dbf(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        identifyUniqKmers(cfg, refs, dbf);
        buildSketch(cfg, cfg.refstat, dbf);
        return buildGroupSketch(cfg, t, refs, dbf);
    };
    size_t n1 = build("gb_idx1");
    size_t n2 = build("gb_idx2");
    assert(n1 == n2 && n1 > 0);

    std::vector<GroupSignature> sigs = readGroupSketch(groupSketchPath("gb_idx1"));
    assert(sigs.size() == n1);
    std::set<std::string> leafSigs;
    {
        std::ifstream in("gb_idx1/sketch_uniq.tsv");
        std::string seq, rest;
        while (in >> seq && std::getline(in, rest)) leafSigs.insert(seq);
    }
    for (const GroupSignature& s : sigs) {
        assert(s.refId == 0 && s.refName == "gb_A" && s.node == "N");
        assert(s.pos + k > 400 && s.pos <= 400);                    // spans site 1
        assert(s.seq == get_canonical(a.substr(s.pos, k)));         // and is A's k-mer there
        assert(s.carriers == std::vector<unsigned>({3}));           // carried by D only
        assert(leafSigs.count(s.seq) == 0);                         // not repeated from the leaf sketch
    }

    // Byte-identical across builds: the parallel job lists must not leak scheduling.
    auto contents = [](const std::string& p) { std::ifstream in(p); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    assert(contents(groupSketchPath("gb_idx1")) == contents(groupSketchPath("gb_idx2")));
    assert(contents("gb_idx1/sketch_uniq.tsv") == contents("gb_idx2/sketch_uniq.tsv"));

    for (const char* f : {"gb_A.fa", "gb_B.fa", "gb_C.fa", "gb_D.fa"}) std::remove(f);
    system("rm -rf gb_idx1 gb_idx2");
    std::cerr << "PASSED: Test buildGroupSketch (" << n1 << " within-group signatures)\n";
}

// removeEarlierTreeFiles takes out of an output directory the level sketches, the
// within-group sketch and the table of representatives, which a tree build does
// not write every time, and nothing else: not the files every tree build writes,
// not the earlier build's scratch, not a file whose name is not one the build
// spells (a level with a leading zero, a copy, the carriers' temporary, a name
// that is a level sketch's but for its beginning or its ending). They go together
// or not at all: with a write-protected file, a link or a directory under one of
// the names, or in a directory that cannot be listed, nothing is removed and the
// build is told why it cannot go on.
void testRemoveEarlierTreeFiles() {
    std::cerr << "START: Test files left by an earlier tree build are removed... \t";
    const std::string dir = "earlier_idx";
    const int cleared = system(("chmod -R u+rwx " + dir + " 2>/dev/null; rm -rf " + dir).c_str());
    assert(cleared == 0);                   // rm's status: nothing of an earlier run is in the way
    mkdir(dir.c_str(), 0777);
    mkdir((dir + "/level_0").c_str(), 0777);
    mkdir((dir + "/groups").c_str(), 0777);
    auto there = [&](const std::string& name) {
        struct stat st;
        return lstat((dir + "/" + name).c_str(), &st) == 0;
    };
    auto isLink = [&](const std::string& name) {
        struct stat st;
        return lstat((dir + "/" + name).c_str(), &st) == 0 && S_ISLNK(st.st_mode);
    };
    auto make = [&](const std::string& name) { std::ofstream(dir + "/" + name) << name << "\n"; };
    typedef std::vector<std::string> Names;
    const Names ours = {"sketch_level_0.tsv", "sketch_level_2.tsv", "sketch_level_10.tsv",
                        "sketch_level_123.tsv", "sketch_group.tsv", "node_representatives.tsv"};
    const Names others = {
        // written by every tree build
        "tree_index.tsv", "leaves.tsv", "build_params.tsv", "reachability.tsv", "ancestor_signatures.tsv",
        // scratch, or not at the top of the directory
        "A.cand", "A.carried", "level_0/A.cand", "level_0/db_uniq_count.tsv", "groups/sketch_group.tsv",
        // not a level as the build spells it, or not one of the names
        "sketch_level_01.tsv", "sketch_level_.tsv", "sketch_level_x.tsv", "sketch_level_-1.tsv",
        "sketch_level_1234567890.tsv", "sketch_level_1.tsv.carriers.tmp", "sketch_level_1.tsv.bak",
        "my_sketch_level_1.tsv", "sketch_group.tsv.old", "clusters.tsv",
        // the shape of a level sketch's name, and not one: its beginning with another
        // ending, its ending with another beginning, digits where the level stands
        "sketch_level_7.bak", "sketch_level_12.txt", "my_own_level_7.tsv"};
    // Made last first: a directory may list its files in the order they were made.
    for (size_t i = ours.size(); i-- > 0;) make(ours[i]);
    for (const std::string& name : others) make(name);
    Names removed;
    // Level sketches by level (2 before 10), then the other two.
    assert(removeEarlierTreeFiles(dir, removed).empty() && removed == ours);
    for (const std::string& name : ours) assert(!there(name));
    for (const std::string& name : others) assert(there(name));
    // Nothing of an earlier build: nothing removed, and what a call before it removed is not handed back again.
    assert(removeEarlierTreeFiles(dir, removed).empty() && removed.empty());

    // What is in the way, and nothing removed beside it. A link under one of the names,
    // to a file or to nothing: someone keeps that sketch elsewhere, and the build neither
    // takes the link away, which would leave the earlier build's bytes there, nor writes
    // through it. Both are named, in the order of the removal, and stay links.
    const std::string after = ", which a tree build removes before it writes its own";
    make("sketch_level_3.tsv");
    make("node_representatives.tsv");
    assert(symlink("tree_index.tsv", (dir + "/sketch_level_4.tsv").c_str()) == 0);
    assert(symlink("no_such_file", (dir + "/sketch_group.tsv").c_str()) == 0);
    assert(removeEarlierTreeFiles(dir, removed) == "cannot remove sketch_level_4.tsv (a symbolic link), sketch_group.tsv (a symbolic link)" +
                                                    after + "; nothing was removed");
    assert(removed.empty() && isLink("sketch_level_4.tsv") && isLink("sketch_group.tsv"));
    assert(there("sketch_level_3.tsv") && there("node_representatives.tsv") && there("tree_index.tsv"));
    unlink((dir + "/sketch_level_4.tsv").c_str());
    unlink((dir + "/sketch_group.tsv").c_str());
    // A directory under one of the names, also an empty one, which remove() would take:
    // it is not a file of a build.
    mkdir((dir + "/sketch_group.tsv").c_str(), 0777);
    assert(removeEarlierTreeFiles(dir, removed) == "cannot remove sketch_group.tsv (not a file)" + after + "; nothing was removed");
    assert(removed.empty() && there("sketch_level_3.tsv") && there("sketch_group.tsv") && there("node_representatives.tsv"));
    // A write-protected file, which the directory's owner can remove all the same. Both are named, in
    // the order of the removal. (Not for a user whom the file's mode does not stop.)
    make("sketch_level_1.tsv");
    chmod((dir + "/sketch_level_1.tsv").c_str(), 0444);
    if (access((dir + "/sketch_level_1.tsv").c_str(), W_OK) != 0) {
        assert(removeEarlierTreeFiles(dir, removed) == "cannot remove sketch_level_1.tsv (write-protected), sketch_group.tsv (not a file)" +
                                                        after + "; nothing was removed");
        assert(removed.empty() && there("sketch_level_1.tsv") && there("sketch_level_3.tsv") && there("node_representatives.tsv"));
        rmdir((dir + "/sketch_group.tsv").c_str());
        assert(removeEarlierTreeFiles(dir, removed) == "cannot remove sketch_level_1.tsv (write-protected)" + after +
                                                        "; nothing was removed");
        assert(removed.empty() && there("sketch_level_1.tsv") && there("sketch_level_3.tsv") && there("node_representatives.tsv"));
    }
    rmdir((dir + "/sketch_group.tsv").c_str());
    chmod((dir + "/sketch_level_1.tsv").c_str(), 0644);

    // A directory that cannot be listed, or is not there: the level sketches in it cannot be found.
    // The directory has its mode back before anything is asserted, here and below, so that a
    // failure leaves nothing behind that cannot be deleted.
    const std::string unlisted = "cannot be listed, so what an earlier tree build left in it cannot be removed";
    assert(removeEarlierTreeFiles(dir + "/no_such_dir", removed) == unlisted && removed.empty());
    chmod(dir.c_str(), 0300);
    if (access(dir.c_str(), R_OK) != 0) {
        const std::string said = removeEarlierTreeFiles(dir, removed);
        chmod(dir.c_str(), 0755);
        assert(said == unlisted && removed.empty());
        assert(there("sketch_level_1.tsv") && there("sketch_level_3.tsv") && there("node_representatives.tsv"));
    }
    // A removal that fails (nothing can be taken out of a directory that is read-only) is said, with its file.
    chmod(dir.c_str(), 0555);
    if (access(dir.c_str(), W_OK) != 0) {
        const std::string said = removeEarlierTreeFiles(dir, removed);
        chmod(dir.c_str(), 0755);
        assert(said == "cannot remove sketch_level_1.tsv" + after && removed.empty());
        assert(there("sketch_level_1.tsv") && there("sketch_level_3.tsv") && there("node_representatives.tsv"));
    }
    chmod(dir.c_str(), 0755);
    assert(removeEarlierTreeFiles(dir, removed).empty());
    assert(removed == Names({"sketch_level_1.tsv", "sketch_level_3.tsv", "node_representatives.tsv"}));
    for (const std::string& name : others) assert(there(name));
    const int cleaned = system(("rm -rf " + dir).c_str());
    assert(cleaned == 0);
    std::cerr << "PASSED: Test files left by an earlier tree build are removed\n";
}

// buildHierarchicalTree calls its caller back once, when the tree is made and no
// file is written yet: there uniqsketch removes what an earlier build left in the
// output directory, so that a build which stops while it sketches and clusters the
// references leaves the earlier index whole. Without a callback the tree is the
// same and so is the file.
void testTreeWrittenAfterCallback() {
    std::cerr << "START: Test the tree is written after the caller's last step... \t";
    const std::string ab = randDNA(1000, 4711);
    writeFasta("cb_A.fa", ab);
    writeFasta("cb_B.fa", ab);
    writeFasta("cb_C.fa", randDNA(1000, 4712));
    const std::vector<std::string> refs = {"cb_A.fa", "cb_B.fa", "cb_C.fa"};
    const std::vector<unsigned> thresholds = {100};
    const std::string treeFile = "cb_tree.tsv", plainFile = "cb_tree_plain.tsv";
    auto slurp = [](const std::string& path) {
        std::ifstream in(path);
        return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    };
    // The file of an earlier build under the tree's name: it is the earlier one when the callback runs.
    { std::ofstream(treeFile) << "earlier\n"; }
    int calls = 0;
    std::string seen;
    const std::vector<TreeNode> tree = buildHierarchicalTree(refs, thresholds, 21, 1, 16, 100000, treeFile, MINHASH_SKETCH_SIZE,
                                                             [&] { ++calls; seen = slurp(treeFile); });
    assert(calls == 1 && seen == "earlier\n");
    const std::vector<TreeNode> plain = buildHierarchicalTree(refs, thresholds, 21, 1, 16, 100000, plainFile);
    assert(tree.size() == 4 && plain.size() == tree.size());
    const std::string written = slurp(treeFile);
    assert(written.compare(0, 8, "node_id\t") == 0 && written == slurp(plainFile));
    for (const std::string& f : {std::string("cb_A.fa"), std::string("cb_B.fa"), std::string("cb_C.fa"), treeFile, plainFile})
        std::remove(f.c_str());
    std::cerr << "PASSED: Test the tree is written after the caller's last step\n";
}

// buildHierarchicalTree must group near-identical references and keep distinct ones apart.
void testBuildHierarchicalTree() {
    std::cerr << "START: Test buildHierarchicalTree... \t";
    std::string ab = randDNA(1000, 12345);   // A and B share this sequence exactly
    std::string cc = randDNA(1000, 99999);   // C is unrelated
    writeFasta("tree_A.fa", ab);
    writeFasta("tree_B.fa", ab);
    writeFasta("tree_C.fa", cc);

    std::vector<std::string> refs = {"tree_A.fa", "tree_B.fa", "tree_C.fa"};
    std::vector<unsigned> thresholds = {100};   // merge when < 100 distinguishing k-mers
    auto tree = buildHierarchicalTree(refs, thresholds, /*k*/ 21, /*nhash*/ 1,
                                      /*bits*/ 16, /*dbfSize*/ 100000, "tree_out.tsv");

    int leaves = 0, internal = 0;
    for (const auto& n : tree) { if (n.isLeaf) ++leaves; else ++internal; }
    assert(leaves == 3);
    assert(internal >= 1);

    // Some internal node groups A and B but not C.
    bool abGrouped = false;
    for (const auto& n : tree) {
        if (n.isLeaf) continue;
        bool hasA = false, hasB = false, hasC = false;
        for (unsigned c : n.children) {
            if (c >= tree.size() || !tree[c].isLeaf) continue;
            if (tree[c].name == "tree_A") hasA = true;
            if (tree[c].name == "tree_B") hasB = true;
            if (tree[c].name == "tree_C") hasC = true;
        }
        if (hasA && hasB) { abGrouped = true; assert(!hasC); }
    }
    assert(abGrouped);

    std::remove("tree_A.fa"); std::remove("tree_B.fa"); std::remove("tree_C.fa");
    std::remove("tree_out.tsv");

    std::cerr << "PASSED: Test buildHierarchicalTree\n";
}

// The merges as buildHierarchicalTree made them before it collected its merge
// candidates: every level walks the whole pair map in its iteration order, finds
// the two members among the current representatives and looks the pair up again
// for its estimate. Kept here as the loop stood, as what the function is held to.
static std::vector<TreeNode> mergeByWholeMapWalks(const std::vector<std::string>& refFiles,
                                                  const std::vector<unsigned>& thresholds,
                                                  const std::vector<std::vector<uint64_t>>& sketches,
                                                  const std::vector<size_t>& kmerCount,
                                                  const std::unordered_map<uint64_t, uint32_t>& sharedCnt) {
    const size_t n = refFiles.size();
    auto uniqueEst = [&](unsigned i, unsigned j) -> double {
        if (i > j) std::swap(i, j);
        auto it = sharedCnt.find((static_cast<uint64_t>(i) << 32) | j);
        if (it == sharedCnt.end()) return 1e18;
        size_t denom = std::min(sketches[i].size(), sketches[j].size());
        if (denom == 0) return 1e18;
        double overlap = static_cast<double>(it->second) / static_cast<double>(denom);
        return static_cast<double>(std::min(kmerCount[i], kmerCount[j])) * (1.0 - overlap);
    };
    std::vector<TreeNode> tree;
    tree.reserve(n * 2);
    for (unsigned i = 0; i < n; i++) {
        TreeNode leaf;
        leaf.id = i;
        leaf.name = getBaseId(refFiles[i]);
        leaf.filePath = refFiles[i];
        leaf.level = thresholds.size();
        leaf.parentId = -1;
        leaf.isLeaf = true;
        tree.push_back(std::move(leaf));
    }
    struct ActiveCluster { unsigned rep; unsigned node; };
    std::vector<ActiveCluster> active;
    for (unsigned i = 0; i < n; i++) active.push_back({i, i});
    for (int lvl = static_cast<int>(thresholds.size()) - 1; lvl >= 0; --lvl) {
        double threshold = static_cast<double>(thresholds[lvl]);
        unsigned m = static_cast<unsigned>(active.size());
        std::vector<unsigned> parent(m);
        std::iota(parent.begin(), parent.end(), 0);
        auto find = [&](unsigned x) -> unsigned {
            while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
            return x;
        };
        std::unordered_map<unsigned, unsigned> repToIdx;
        for (unsigned c = 0; c < m; c++) repToIdx[active[c].rep] = c;
        for (auto& kv : sharedCnt) {
            unsigned i = static_cast<unsigned>(kv.first >> 32);
            unsigned j = static_cast<unsigned>(kv.first & 0xffffffffu);
            auto ii = repToIdx.find(i);
            auto jj = repToIdx.find(j);
            if (ii == repToIdx.end() || jj == repToIdx.end()) continue;
            if (uniqueEst(i, j) < threshold) {
                unsigned a = find(ii->second), b = find(jj->second);
                if (a != b) parent[a] = b;
            }
        }
        std::unordered_map<unsigned, std::vector<unsigned>> groups;
        for (unsigned c = 0; c < m; c++) groups[find(c)].push_back(c);
        std::vector<ActiveCluster> next;
        for (auto& kv : groups) {
            auto& members = kv.second;
            if (members.size() == 1) { next.push_back(active[members[0]]); continue; }
            unsigned repIdx = active[members[0]].rep;
            for (unsigned c : members)
                if (kmerCount[active[c].rep] > kmerCount[repIdx]) repIdx = active[c].rep;
            TreeNode internal;
            internal.id = static_cast<unsigned>(tree.size());
            internal.name = "cluster_L" + std::to_string(lvl) + "_" + getBaseId(refFiles[repIdx]);
            internal.filePath = refFiles[repIdx];
            internal.level = static_cast<unsigned>(lvl);
            internal.parentId = -1;
            internal.isLeaf = false;
            for (unsigned c : members) {
                unsigned childNode = active[c].node;
                tree[childNode].parentId = static_cast<int>(internal.id);
                internal.children.push_back(childNode);
            }
            unsigned newNode = static_cast<unsigned>(tree.size());
            tree.push_back(std::move(internal));
            next.push_back({repIdx, newNode});
        }
        active = std::move(next);
    }
    return tree;
}

// buildHierarchicalTree collects the pairs below the largest threshold once, in
// the pair map's iteration order, and every level walks that list. The tree must
// be the one the walks of the whole map gave, node for node: ids and the order of
// the children too, which follow the order in which a level meets its pairs (the
// first member of a pair hangs its root under the second's).
//
// 112 genomes: 8 families of 14 behind a common 150-base block, so every pair is
// in the map and the pairs of different families lie above every threshold. A
// member is the family's sequence with its first steps[m] sites substituted, cut
// short by cut[m] bases, so two members lie 21 k-mers apart for every site
// between them, and the largest genome of a set of members is the one with the
// smallest cut. Members of a family are 8 apart in the list.
//
// With thresholds of 700, 400, 100, 30 and 0 k-mers a family builds, finest level
// first: six nodes at 30 (the members a site apart, the two at 34 among them,
// which lie 0 apart and do not merge at 0); two at 100, {6, 7, 11, 12} and
// {30, 31, 34, 34}; one at 400 holding the twelve; one at 700 with {61, 62}.
//
// Two of those nodes hold what the merges are, single linkage over the current
// representatives of each level. The members at 0, 1, 2 and 3 are one node at 30
// though the outer two are 63 apart: a node can be wider than its threshold. And
// the member at 6 is 63 from the one at 3 but does not join that node at 100: the
// node stands by its largest genome, the member at 0, which is 147 from the
// member at 7 that stands for {6, 7}.
void testMergeCandidates() {
    std::cerr << "START: Test merge candidates... \t";
    const unsigned k = 21, families = 8;
    const std::vector<unsigned> steps = {0, 1, 2, 3, 6, 7, 11, 12, 30, 31, 34, 34, 61, 62};
    const std::vector<unsigned> cut   = {2, 9, 5, 12, 8, 4, 1, 10, 0, 6, 3, 7, 11, 13};
    const unsigned members = static_cast<unsigned>(steps.size());
    const std::string common = randDNA(150, 700);
    std::vector<std::string> refs(families * members);
    auto leafOf = [&](unsigned family, unsigned member) { return member * families + family; };
    for (unsigned f = 0; f < families; f++) {
        const std::string base = common + randDNA(1450, 701 + f);
        for (unsigned m = 0; m < members; m++) {
            std::string s = base;
            for (unsigned t = 0; t < steps[m]; t++) { char& c = s[180 + 22 * t]; c = (c == 'A') ? 'C' : 'A'; }
            const std::string path = "mc_" + std::to_string(f) + "_" + std::to_string(m) + ".fa";
            writeFasta(path, s.substr(0, s.size() - cut[m]));
            refs[leafOf(f, m)] = path;
        }
    }
    const size_t n = refs.size();
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    auto sameTree = [](const std::vector<TreeNode>& x, const std::vector<TreeNode>& y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); i++)
            if (x[i].id != y[i].id || x[i].name != y[i].name || x[i].filePath != y[i].filePath || x[i].level != y[i].level ||
                x[i].parentId != y[i].parentId || x[i].children != y[i].children || x[i].isLeaf != y[i].isLeaf) return false;
        return true;
    };
    const std::vector<unsigned> descending = {700, 400, 100, 30, 0};   // as uniqsketch hands them over
    const std::vector<unsigned> unordered = {30, 700, 0, 100, 400};    // the largest is not the first

    // 2000: every genome is sketched whole and the estimates are the designed
    // ones. 300: sketches of 300 hashes of some 1580, estimates in steps of five
    // k-mers and other merges; only the comparison with the walks is made there.
    for (unsigned sketchSize : {MINHASH_SKETCH_SIZE, 300u}) {
        std::vector<std::vector<uint64_t>> sketches(n);
        std::vector<size_t> kmerCount(n, 0);
        for (size_t i = 0; i < n; i++) sketches[i] = clusterMinhashSketch(refs[i], k, sketchSize, kmerCount[i]);
        const std::unordered_map<uint64_t, uint32_t> shared = countSharedSketchHashes(sketches, 20000);
        assert(shared.size() == n * (n - 1) / 2);                      // every pair is in the map
        auto estimate = [&](unsigned i, unsigned j) {
            const uint32_t hashes = shared.at((static_cast<uint64_t>(std::min(i, j)) << 32) | std::max(i, j));
            return static_cast<double>(std::min(kmerCount[i], kmerCount[j])) *
                   (1.0 - static_cast<double>(hashes) / static_cast<double>(std::min(sketches[i].size(), sketches[j].size())));
        };
        for (const std::vector<unsigned>& thresholds : {descending, unordered}) {
            const std::vector<TreeNode> expected = mergeByWholeMapWalks(refs, thresholds, sketches, kmerCount, shared);
            const std::vector<TreeNode> tree = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "mc_tree.tsv", sketchSize);
            assert(sameTree(tree, expected));
            writeTreeIndex(expected, "mc_expected.tsv");
            assert(contents("mc_tree.tsv") == contents("mc_expected.tsv"));
        }
        if (sketchSize != MINHASH_SKETCH_SIZE) continue;

        // What the fixture holds: 64 pairs below the finest threshold that merges,
        // 584 below the largest, 5632 at or above it, which no level may merge.
        size_t below30 = 0, below700 = 0;
        for (unsigned i = 0; i < n; i++)
            for (unsigned j = i + 1; j < n; j++) { below30 += estimate(i, j) < 30; below700 += estimate(i, j) < 700; }
        assert(below30 == 64 && below700 == 584 && shared.size() - below700 == 5632);
        const std::vector<TreeNode> tree = buildHierarchicalTree(refs, descending, k, 1, 16, 100000, "mc_tree.tsv");
        std::vector<unsigned> nodesAt(descending.size(), 0);
        for (const TreeNode& node : tree) if (!node.isLeaf) nodesAt[node.level]++;
        assert((nodesAt == std::vector<unsigned>{8, 8, 16, 48, 0}));   // nothing merges at a threshold of 0
        // The two genomes at 34, one inside the other: 0 apart, merged at 30, not at 0.
        for (unsigned f = 0; f < families; f++) {
            assert(estimate(leafOf(f, 10), leafOf(f, 11)) == 0.0);
            assert(tree[leafOf(f, 10)].parentId == tree[leafOf(f, 11)].parentId && tree[tree[leafOf(f, 10)].parentId].level == 3);
        }

        // What the merges are, in every family.
        for (unsigned f = 0; f < families; f++) {
            const std::string family = "mc_" + std::to_string(f) + "_";
            // A node wider than its threshold: 0, 1, 2 and 3 at 30, the outer two 63 apart.
            const TreeNode& chain = tree[tree[leafOf(f, 0)].parentId];
            assert(chain.level == 3 && chain.children.size() == 4 && chain.name == "cluster_L3_" + family + "0");
            assert(tree[leafOf(f, 3)].parentId == static_cast<int>(chain.id));
            assert(estimate(leafOf(f, 0), leafOf(f, 3)) > 62 && estimate(leafOf(f, 0), leafOf(f, 3)) < 64);
            // Representatives decide the next level: 3 and 6 are 63 apart, below
            // 100, but the nodes they are in stand by 0 and 7, 147 apart, and
            // stay two nodes at 100. They meet at 400, through the member at 11.
            const TreeNode& pair = tree[tree[leafOf(f, 4)].parentId];
            assert(pair.level == 3 && pair.children.size() == 2 && pair.name == "cluster_L3_" + family + "5");
            assert(estimate(leafOf(f, 3), leafOf(f, 4)) < 64 && estimate(leafOf(f, 0), leafOf(f, 5)) > 146);
            assert(tree[pair.parentId].level == 2 && tree[pair.parentId].name == "cluster_L2_" + family + "6");
            assert(tree[chain.parentId].level == 1 && chain.parentId == tree[pair.parentId].parentId);
            // That node holds twelve members up to 714 apart at a threshold of 400.
            assert(tree[chain.parentId].name == "cluster_L1_" + family + "8" && tree[chain.parentId].children.size() == 3);
            assert(estimate(leafOf(f, 0), leafOf(f, 10)) > 713);
            assert(tree[tree[chain.parentId].parentId].level == 0 && tree[tree[chain.parentId].parentId].children.size() == 2);
        }
    }
    for (const std::string& f : refs) std::remove(f.c_str());
    std::remove("mc_tree.tsv"); std::remove("mc_expected.tsv");
    std::cerr << "PASSED: Test merge candidates\n";
}

// Node signatures with carriers (NodeCarrierUtil.hpp), on a node whose core is
// carried outside it. A is the representative, with a 60-bp repeat of [500, 560)
// appended; the members are A with one substitution (A1), A without [100, 250)
// (A2), and A without [100, 250), [300, 330) and [350, 380) (A3, A4). B is
// unrelated plus A's [100, 400), so A's k-mers starting in [100, 380) are carried
// outside the node and are never plain candidates; C is unrelated. Of the carried
// k-mers, the carried pool holds those at least half the members (3 of 5) carry:
// [250, 280) (all five) and [280, 330) (A, A1, A2), and not [100, 250) or
// [330, 380) (A and A1 only). The repeat's k-mers occur twice in A and are
// excluded whatever their carriage; the junction k-mers it creates are plain.
void testNodeCarriers() {
    std::cerr << "START: Test node signatures with carriers... \t";
    const unsigned k = 21;
    std::string base = randDNA(1200, 2026);
    // A deletion's junction must not recreate the k-mer that overlapped the deleted
    // region by one base (a[349] a[380..400) is a[379..400) when a[349] == a[379]),
    // so the bases on either side of each deletion are made to differ.
    for (auto [i, j] : {std::pair<int, int>{99, 249}, {100, 250}, {299, 329}, {300, 330}, {349, 379}, {350, 380}})
        if (base[i] == base[j]) base[j] = (base[j] == 'A') ? 'C' : 'A';
    std::string a = base + base.substr(500, 60);
    std::string a1 = a; a1[600] = (a[600] == 'A') ? 'C' : 'A';
    std::string a2 = a.substr(0, 100) + a.substr(250, 100) + a.substr(380);
    std::string a3 = a.substr(0, 100) + a.substr(250, 50) + a.substr(330, 20) + a.substr(380);
    std::string b = randDNA(1200, 7171) + a.substr(100, 300);
    std::string c = randDNA(1200, 3131);
    writeFasta("nc_A.fa", a); writeFasta("nc_A1.fa", a1); writeFasta("nc_A2.fa", a2);
    writeFasta("nc_A3.fa", a3); writeFasta("nc_A4.fa", a3);
    writeFasta("nc_B.fa", b); writeFasta("nc_C.fa", c);
    std::vector<std::string> refs = {"nc_A.fa", "nc_A1.fa", "nc_A2.fa", "nc_A3.fa", "nc_A4.fa", "nc_B.fa", "nc_C.fa"};
    std::vector<std::vector<std::string>> groups = {{refs[0], refs[1], refs[2], refs[3], refs[4]}, {refs[5]}, {refs[6]}};

    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    cfg.threads = 4;
    cfg.minMargin = 2;
    cfg.strictMargin = true;
    cfg.sketchnum = 5000;
    size_t total = 0;
    getCardinality(total, cfg.dbfSize, cfg.sbfSize, cfg.kmerLen, cfg.threads, refs);
    assert(resolveBloomSizes(total, cfg.dbfSize, cfg.sbfSize));

    // The flat hash -> index table the scans are built on: keys that land on the
    // same slot probe on, a key of 0 is an ordinary key (the empty marker is the
    // value), growth past load 0.6 keeps every entry, and an absent key is absent.
    {
        KmerTable t(4);                                   // capacity 16 at most: collisions are certain
        const size_t cap = t.capacity();
        std::vector<uint64_t> keys;
        for (uint64_t k = 0; keys.size() < 2000; k += 0x9E3779B97F4A7C15ULL) keys.push_back(k);   // includes 0
        for (uint32_t i = 0; i < keys.size(); i++) {
            bool ins = false;
            uint32_t& v = t.findOrInsert(keys[i], i, ins);
            assert(ins && v == i);
            assert(t.findOrInsert(keys[i], 999, ins) == i && !ins);        // present now: value untouched
            assert(*t.find(keys[i]) == i);
        }
        assert(t.size() == keys.size() && t.capacity() > cap && t.size() * 5 <= t.capacity() * 3);
        for (uint32_t i = 0; i < keys.size(); i++) assert(*t.find(keys[i]) == i);   // all survive the growths
        assert(t.find(1) == nullptr && t.find(~uint64_t(0)) == nullptr);
        bool ins = false;
        assert(t.findOrInsert(0, 7, ins) == 0 && !ins);  // key 0 was the first key inserted
        KmerTable e;                                      // nothing in it: every lookup misses, nothing probes forever
        assert(e.find(0) == nullptr && e.find(42) == nullptr && e.size() == 0);
    }

    // Carriage: the number of genomes containing a k-mer, exact here (no counter
    // is shared at this load), and once per genome however often it occurs there.
    assert(defaultNodeCarriers(8) == 0 && defaultNodeCarriers(120) == 12 && defaultNodeCarriers(5493) == 50);
    CarriageCounter cc(cfg.dbfSize);
    countCarriage(cfg, refs, cc);
    auto carriage = [&](const std::string& kmer) {
        ntHashIterator itr(kmer, CarriageCounter::HASHES, k);
        return cc.count(*itr);
    };
    assert(carriage(a.substr(260, k)) == 6);    // all five members and B
    assert(carriage(a.substr(300, k)) == 4);    // A, A1, A2 and B
    assert(carriage(a.substr(150, k)) == 3);    // A, A1 and B
    assert(carriage(a.substr(700, k)) == 5);    // the node only
    assert(carriage(a.substr(590, k)) == 4);    // spans A1's substitution
    assert(carriage(a.substr(510, k)) == 5);    // the repeat: once per genome
    assert(carriage(c.substr(10, k)) == 1);
    assert(carriage(randDNA(k, 4444)) == 0);

    // Candidates. A has 1240 k-mers: 80 positions hold the 40 repeated k-mers,
    // 280 (starting in [100, 380)) are carried by B. Plain: 1240 - 80 - 280 = 880,
    // in candidate files and a stat file byte for byte those of the plain scan,
    // whatever the cap. The carried pool, a second file, holds with a cap of 1
    // the 80 starting in [250, 330); with a cap of 0 there is no second file.
    auto level = [&](const std::string& dir) {
        UniqSketchConfig lvl = cfg;
        lvl.outdir = dir;
        lvl.outfile = dir + "/sketch_level_0.tsv";
        lvl.refstat = dir + "/db_uniq_count.tsv";
        lvl.numRef = groups.size();
        mkdir(dir.c_str(), 0777);
        return lvl;
    };
    auto contents = [](const std::string& p) { std::ifstream in(p); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    auto candidates = [](const std::string& p) { CandidateSet c; return readCandidates(p, c) ? c.total : 0; };
    auto counts = [](const std::string& statFile) {   // the stat file's counts, in its order
        std::vector<std::pair<int, int>> n;
        std::ifstream in(statFile);
        std::string path; int cnt, id;
        while (in >> path >> cnt >> id) n.push_back({cnt, id});
        return n;
    };
    UniqSketchConfig plain = level("nc_plain"), cap0 = level("nc_cap0"), cap1 = level("nc_cap1");
    BloomFilter dbfPlain(plain.m1(), plain.nhash1, plain.kmerLen);
    identifyGroupUniqKmers(plain, groups, dbfPlain);
    {
        BloomFilter dbf(cap0.m1(), cap0.nhash1, cap0.kmerLen);
        identifyGroupUniqKmersCarried(cap0, groups, dbf, &cc, 0);
    }
    BloomFilter dbf1(cap1.m1(), cap1.nhash1, cap1.kmerLen);
    identifyGroupUniqKmersCarried(cap1, groups, dbf1, &cc, 1);
    assert(candidates(candidatePath(plain.outdir, refs[0])) == 880);
    for (const std::string& r : {refs[0], refs[5], refs[6]}) {
        assert(contents(candidatePath(plain.outdir, r)) == contents(candidatePath(cap0.outdir, r)));
        assert(contents(candidatePath(plain.outdir, r)) == contents(candidatePath(cap1.outdir, r)));
        assert(!fileExists(carriedCandidatePath(candidatePath(cap0.outdir, r))));
    }
    assert(counts(plain.refstat).size() == 3 && counts(cap0.refstat) == counts(plain.refstat) &&
           counts(cap1.refstat) == counts(plain.refstat));
    assert(candidates(carriedCandidatePath(candidatePath(cap1.outdir, refs[0]))) == 80);
    assert(!fileExists(carriedCandidatePath(candidatePath(cap1.outdir, refs[5]))));   // singles: no pool

    // The representative chosen on the members' samples (every k-mer sampled here),
    // first on this fixture through the scan: with the decision asked for, the
    // chosen member moves to the front of its group and is the genome the candidate
    // files, the stat file and the level sketch are written for; with the decision
    // withheld the group is scanned as given. Every member of this node carries
    // nearly all of every other member's node-unique k-mers, so the fixture decides
    // nothing about *which* member; the second fixture below does.
    {
        GenomeSamples all = sampleGenomes(cfg, refs, 64);
        assert(all.byPath.size() == 7 && all.scale() == 1.0);
        assert(all.byPath.at(refs[0]).size() == 1240 && all.byPath.at(refs[3]).size() == a3.size() - k + 1);
        BloomFilter dbfC(cfg.m1(), cfg.nhash1, cfg.kmerLen), sbfC(cfg.m2(), cfg.nhash2, cfg.kmerLen);
        loadBFfaGroups(cfg, groups, dbfC, sbfC);
        RepresentativeChoice ch = chooseNodeRepresentative(cfg, groups[0], all, sbfC, &cc, 1);
        assert(ch.decided && ch.reached > 3.9 && ch.reached <= 4.0);       // every other member served
        assert(ch.poolUnique > 850 && ch.poolUnique < 1000 && ch.poolCarried > 0);
        RepresentativeChoice none = chooseNodeRepresentative(cfg, groups[1], all, sbfC, &cc, 1);
        assert(!none.decided);                                             // a single: nothing to choose
        UniqSketchConfig sel = level("nc_sel");
        BloomFilter dbfS(sel.m1(), sel.nhash1, sel.kmerLen);
        std::vector<char> decide = {1, 0, 0};
        std::vector<std::string> reps = identifyGroupUniqKmersCarried(sel, groups, dbfS, &cc, 1, &all, &decide);
        assert(reps.size() == 3 && reps[0] == groups[0][ch.member] && reps[1] == refs[5] && reps[2] == refs[6]);
        assert(fileExists(candidatePath(sel.outdir, reps[0])));
        {
            std::ifstream in(sel.refstat);
            std::string path; int cnt, id; in >> path >> cnt >> id;
            assert(path == candidatePath(sel.outdir, reps[0]) && cnt > 850 && id == 0);
        }
        decide = {0, 0, 0};
        UniqSketchConfig keep = level("nc_keep");
        BloomFilter dbfK(keep.m1(), keep.nhash1, keep.kmerLen);
        reps = identifyGroupUniqKmersCarried(keep, groups, dbfK, &cc, 1, &all, &decide);
        assert(reps[0] == refs[0]);                                        // not decided: the genome the tree named
        assert(contents(candidatePath(keep.outdir, refs[0])) == contents(candidatePath(cap1.outdir, refs[0])));
        system("rm -rf nc_sel nc_keep");
    }

    // Which member. A node of four: P is a 3000-bp core plus 2000 bp of its own
    // (the largest member, the one the tree would name), P1 the core with two
    // substitutions, P2 the core alone, P3 the core plus 300 bp of its own; O is
    // unrelated and outside. Every core k-mer is node-unique. With a quota of 500,
    // P's signatures are 60 % private, so a member carries about 300 of them and
    // P scores 3 x 0.6; P2's are all core, every member carries about 500, P2
    // scores 3; P1 scores a little less (its two substitution sites are 42 k-mers
    // of 2980 that the others lack). With the quota at 5000 every member's pool
    // is taken whole, so the 2980 core k-mers serve the members under P too and
    // all four tie on the score; the mean carriage, which counts private sequence
    // against a member, puts P2 first again. With the pool floor above every
    // pool, no one is chosen.
    {
        const std::string core = randDNA(3000, 8642);
        std::string p1 = core;
        p1[1000] = (core[1000] == 'A') ? 'C' : 'A';
        p1[2000] = (core[2000] == 'G') ? 'T' : 'G';
        writeFasta("nc_P.fa", core + randDNA(2000, 1111)); writeFasta("nc_P1.fa", p1);
        writeFasta("nc_P2.fa", core); writeFasta("nc_P3.fa", core + randDNA(300, 2222));
        writeFasta("nc_O.fa", randDNA(3000, 3333));
        std::vector<std::string> prefs = {"nc_P.fa", "nc_P1.fa", "nc_P2.fa", "nc_P3.fa", "nc_O.fa"};
        std::vector<std::vector<std::string>> pgroups = {{prefs[0], prefs[1], prefs[2], prefs[3]}, {prefs[4]}};
        UniqSketchConfig pc = cfg;
        pc.sketchnum = 500;
        getCardinality(total, pc.dbfSize, pc.sbfSize, pc.kmerLen, pc.threads, prefs);
        assert(resolveBloomSizes(total, pc.dbfSize, pc.sbfSize));
        CarriageCounter pcc(pc.dbfSize);
        countCarriage(pc, prefs, pcc);
        GenomeSamples pall = sampleGenomes(pc, prefs, 64);
        BloomFilter dbfP(pc.m1(), pc.nhash1, pc.kmerLen), sbfP(pc.m2(), pc.nhash2, pc.kmerLen);
        loadBFfaGroups(pc, pgroups, dbfP, sbfP);
        RepresentativeChoice ch = chooseNodeRepresentative(pc, pgroups[0], pall, sbfP, &pcc, 0);
        assert(ch.decided && ch.member == 2);
        assert(ch.reached > 2.9 && ch.reached <= 3.0 && ch.carriage > 0.99);
        assert(ch.poolUnique > 2900 && ch.poolUnique < 3000 && ch.poolCarried == 0);
        // P from P's own point of view: the private 2000 bp dilute what the others carry.
        std::vector<std::string> g = pgroups[0];
        std::swap(g[0], g[2]);                                             // P2 first, P third
        RepresentativeChoice ch2 = chooseNodeRepresentative(pc, g, pall, sbfP, &pcc, 0);
        assert(ch2.decided && g[ch2.member] == "nc_P2.fa");
        pc.sketchnum = 5000;
        RepresentativeChoice ch3 = chooseNodeRepresentative(pc, pgroups[0], pall, sbfP, &pcc, 0);
        assert(ch3.decided && ch3.member == 2 && ch3.reached > 2.9);
        RepresentativeChoice ch4 = chooseNodeRepresentative(pc, pgroups[0], pall, sbfP, &pcc, 0, 500.0, 10000.0);
        assert(!ch4.decided && ch4.rule == RepresentativeChoice::Rule::None);   // every pool below the floor, no carried pool
        assert(ch.rule == RepresentativeChoice::Rule::Reached && ch3.rule == RepresentativeChoice::Rule::Reached);
        for (const std::string& r : prefs) std::remove(r.c_str());
    }

    // No member reached. A node of three that share a 3000-bp core with O2, a
    // genome outside the node, so the core is in the solid filter and, with a cap of
    // 1, the carried pool; what each member has besides is its own (Q 2000 bp, Q1
    // 250, Q2 400), so no member's node-unique k-mers reach anyone and the first
    // rule chooses no one. The second takes the member that leaves the fill the most
    // room: with a quota of 500, Q and Q2 leave none and 100 (below the floor of
    // 200), Q1 leaves 250. With a quota of 5000 all three take the whole carried
    // pool and the tie goes to the smaller node-unique pool, Q1 again. With a cap of
    // 0 there is no carried pool and the node keeps Q, the genome the tree named.
    {
        const std::string core = randDNA(3000, 9753);
        writeFasta("nc_Q.fa", core + randDNA(2000, 4444)); writeFasta("nc_Q1.fa", core + randDNA(250, 5555));
        writeFasta("nc_Q2.fa", core + randDNA(400, 6666)); writeFasta("nc_O2.fa", core);
        std::vector<std::string> qrefs = {"nc_Q.fa", "nc_Q1.fa", "nc_Q2.fa", "nc_O2.fa"};
        std::vector<std::vector<std::string>> qgroups = {{qrefs[0], qrefs[1], qrefs[2]}, {qrefs[3]}};
        UniqSketchConfig qc = cfg;
        qc.sketchnum = 500;
        getCardinality(total, qc.dbfSize, qc.sbfSize, qc.kmerLen, qc.threads, qrefs);
        assert(resolveBloomSizes(total, qc.dbfSize, qc.sbfSize));
        CarriageCounter qcc(qc.dbfSize);
        countCarriage(qc, qrefs, qcc);
        GenomeSamples qall = sampleGenomes(qc, qrefs, 64);
        BloomFilter dbfQ(qc.m1(), qc.nhash1, qc.kmerLen), sbfQ(qc.m2(), qc.nhash2, qc.kmerLen);
        loadBFfaGroups(qc, qgroups, dbfQ, sbfQ);
        RepresentativeChoice ch = chooseNodeRepresentative(qc, qgroups[0], qall, sbfQ, &qcc, 1);
        assert(ch.decided && ch.rule == RepresentativeChoice::Rule::Fill && ch.member == 1);
        assert(ch.reached < 0.01 && ch.poolUnique == 250 && ch.poolCarried > 2900 && ch.fill == 250);
        qc.sketchnum = 5000;
        RepresentativeChoice ch2 = chooseNodeRepresentative(qc, qgroups[0], qall, sbfQ, &qcc, 1);
        assert(ch2.decided && ch2.rule == RepresentativeChoice::Rule::Fill && ch2.member == 1 && ch2.fill == ch2.poolCarried);
        RepresentativeChoice ch3 = chooseNodeRepresentative(qc, qgroups[0], qall, sbfQ, &qcc, 0);
        assert(!ch3.decided);                                              // no carried pool: the tree's genome
        for (const std::string& r : qrefs) std::remove(r.c_str());
    }

    // Selection: the node-unique signatures are those of the plain build, byte for
    // byte; the carried pool only fills what they leave of the quota. Each
    // signature's position is in the sketch, so the sets are compared by it.
    auto positions = [&](const std::string& sketch, const std::string& ref, bool carriedOnly) {
        std::set<unsigned> pos;
        std::ifstream in(sketch);
        std::string line;
        while (std::getline(in, line)) {
            std::vector<std::string> f;
            size_t p = 0, q;
            while ((q = line.find('\t', p)) != std::string::npos) { f.push_back(line.substr(p, q - p)); p = q + 1; }
            f.push_back(line.substr(p));
            assert(f.size() >= 6);
            if (f[2] != ref) continue;
            if (carriedOnly && (f.size() < 7 || f[6] == "-")) continue;
            pos.insert(static_cast<unsigned>(std::stoul(f[5])));
        }
        return pos;
    };
    const std::string A = getBaseId(refs[0]);
    for (int quota : {5000, 900, 700, 600}) {
        plain.sketchnum = cap1.sketchnum = quota;
        buildSketch(plain, plain.refstat, dbfPlain);
        buildSketch(cap1, cap1.refstat, dbf1);
        std::set<unsigned> pPlain = positions(plain.outfile, A, false), pCap1 = positions(cap1.outfile, A, false);
        assert(pPlain.size() <= static_cast<size_t>(quota));
        for (unsigned p : pPlain) assert(pCap1.count(p) > 0);                     // the plain selection is kept
        size_t fill = 0;
        for (unsigned p : pCap1) if (!pPlain.count(p)) { ++fill; assert(p >= 250 && p < 330); }
        assert(pCap1.size() == pPlain.size() + fill);
        // Of the 80 carried candidates two fail the strict margin: the k-mers at 280
        // and 329 are one substitution from the junction k-mers A3's deletions
        // create (a[280..300) a[330] and a[299] a[330..350)). A shortfall of 78 or
        // more takes the whole usable pool; a smaller one is filled to the quota, or
        // one short of it when a selection run holds only an unusable candidate.
        const size_t shortfall = static_cast<size_t>(quota) - pPlain.size();
        if (shortfall == 0) assert(fill == 0 && pCap1 == pPlain);
        else if (shortfall >= 78) assert(fill == 78);
        else assert(fill <= shortfall && fill + 1 >= shortfall);
        // The other references have no carried pool and are unchanged.
        for (const std::string& r : {refs[5], refs[6]})
            assert(positions(plain.outfile, getBaseId(r), false) == positions(cap1.outfile, getBaseId(r), false));
    }

    // The carriers of the selected signatures as the level sketch's seventh column
    // (the sketch from the last build, quota 800, has none; rebuild at 5000): B's
    // leaf id for every filled signature, `-` for every node-unique one.
    plain.sketchnum = cap1.sketchnum = 5000;
    buildSketch(cap1, cap1.refstat, dbf1);
    std::vector<TreeNode> t;
    auto leaf = [&](unsigned id, const std::string& p, int parent) {
        TreeNode x; x.id = id; x.name = getBaseId(p); x.filePath = p; x.level = 1; x.parentId = parent; x.isLeaf = true; t.push_back(x);
    };
    for (unsigned i = 0; i < 5; i++) leaf(i, refs[i], 7);
    leaf(5, refs[5], -1); leaf(6, refs[6], -1);
    TreeNode N; N.id = 7; N.name = "N"; N.filePath = refs[0]; N.level = 0; N.parentId = -1; N.isLeaf = false; N.children = {0, 1, 2, 3, 4}; t.push_back(N);
    UniqSketchConfig top = cfg;
    top.outdir = "nc_cap1";
    top.outfile = "nc_cap1/sketch_uniq.tsv";       // no leaf sketch here: the report counts none
    reportReachability(top, t, refs, {0}, true);
    size_t rows = 0, carried = 0, inWindow = 0;
    {
        std::ifstream in(cap1.outfile);
        std::string line;
        while (std::getline(in, line)) {
            std::vector<std::string> f;
            size_t p = 0, q;
            while ((q = line.find('\t', p)) != std::string::npos) { f.push_back(line.substr(p, q - p)); p = q + 1; }
            f.push_back(line.substr(p));
            assert(f.size() == 7);
            ++rows;
            if (f[2] != A) { assert(f[6] == "-"); continue; }
            const unsigned pos = static_cast<unsigned>(std::stoul(f[5]));
            const bool window = pos >= 250 && pos < 330;
            inWindow += window;
            if (f[6] != "-") { ++carried; assert(window && f[6] == "5"); }
            else assert(!window);
        }
    }
    assert(rows > 0 && carried == 78 && carried == inWindow);

    // Signature loci, as the query counts them for the exclusion test, from the
    // positions of a sketch's lines per reference (the query's index hands them
    // over; here they are read from the level sketch of the cap-1 build). That
    // sketch has A's signatures in position order, node-unique ones over the genome
    // and the filled ones in [250, 330), so with a gap of 500 all of A's signatures
    // on the one contig are one locus; with a gap of 0 each signature is its own
    // locus. Within-group positions are merged in: one on another contig adds a
    // locus, one next to an existing signature does not. A reference beyond the
    // leaves asked for is passed over, and one with no signatures has no locus.
    {
        std::vector<std::vector<std::pair<uint64_t, uint32_t>>> where;      // per reference id: (contig hash, position)
        std::ifstream in(cap1.outfile);
        std::string line;
        while (std::getline(in, line)) {
            std::vector<std::string> f;
            size_t p = 0, q;
            while ((q = line.find('\t', p)) != std::string::npos) { f.push_back(line.substr(p, q - p)); p = q + 1; }
            f.push_back(line.substr(p));
            const size_t ref = std::stoul(f[1]);
            if (ref >= where.size()) where.resize(ref + 1);
            where[ref].push_back({std::hash<std::string>()(f[4]), static_cast<uint32_t>(std::stoul(f[5]))});
        }
        assert(where.size() >= 3);
        std::vector<std::tuple<unsigned, std::string, unsigned>> none;
        std::vector<unsigned> l = countSignatureLoci(where, 3, none, 500);
        assert(l.size() == 3 && l[0] == 1 && l[1] == 1 && l[2] == 1);
        l = countSignatureLoci(where, 3, none, 0);
        std::set<unsigned> pA = positions(cap1.outfile, A, false);
        assert(l[0] == pA.size());
        std::vector<std::tuple<unsigned, std::string, unsigned>> extra = {
            {0, "seq", *pA.begin() + 1},          // beside a signature of A: same locus
            {0, "plasmid", 10},                   // another contig: a locus of its own
            {1, "seq", 5}, {1, "seq", 2000},      // B: 2000 bases apart with a 500 gap
            {7, "seq", 1}};                       // out of range: ignored
        l = countSignatureLoci(where, 3, extra, 500);
        assert(l[0] == 2 && l[1] == 2 && l[2] == 1);
        l = countSignatureLoci(where, 2, none, 500);               // fewer leaves than the sketch has references
        assert(l.size() == 2 && l[0] == 1 && l[1] == 1);
        l = countSignatureLoci({}, 2, none, 500);                  // no signature at all
        assert(l.size() == 2 && l[0] == 0 && l[1] == 0);
    }

    for (const std::string& r : refs) std::remove(r.c_str());
    system("rm -rf nc_plain nc_cap0 nc_cap1");
    std::cerr << "PASSED: Test node signatures with carriers (" << rows << " level signatures, " << carried << " carried)\n";
}

// chooseNodeRepresentative on nodes whose table has to grow. The function gives
// the table of a node's sampled k-mers room for one and a half times the largest
// member's sample and lets it grow from there (KmerTable grows by 5/3 when its
// load passes 0.6). The members of the first node share little: its distinct
// sampled k-mers are over 14 times that room, so the table grows six times while
// the members are entered; in the second node it grows three times. The choice and
// its figures must be those the make-up of the node gives, in whatever order
// the members come (their order is what numbers the k-mers in the table).
//
// No file is read: the samples are written here, every k-mer sampled (shift
// 64). 40 members. All hold a core of 400 k-mers; members 0 to 9 hold 300 more
// among themselves; member m holds 1500 + 150 * ((7 m + 13) mod 40) of its own,
// 1500 for member 21 and 7350 for member 38; all hold 200 k-mers that are in
// the solid filter (not node-unique: not scored) and 50 k-mers twice (not
// candidates: not scored). With a quota of 500, a member with u node-unique
// k-mers gives a member that shares c of them 500 c / u signatures, so it
// reaches the sum of c / u over the other members. Member 21 (u = 1900, 400
// shared with each of the 39) reaches 15600 / 1900 = 8.21, ahead of member 4,
// the one of the ten with the fewest of its own (u = 2350, 700 shared with the
// other nine and 400 with the thirty: 18300 / 2350 = 7.79). The ten as a node
// of their own are member 4's: 6300 / 2350 = 2.68.
void testChoiceTableGrows() {
    std::cerr << "START: Test node representative choice on a table that grows... \t";
    const unsigned N = 40, CLADE = 10, CORE = 400, SHARED = 300, SOLID = 200, TWICE = 50;
    auto own = [](unsigned m) { return 1500u + 150u * ((7u * m + 13u) % 40u); };
    uint64_t counter = 0;
    auto fresh = [&counter]() {                  // distinct keys: a bijection of a counter (splitmix64)
        uint64_t z = (counter += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    auto keys = [&](unsigned n) {
        std::vector<uint64_t> v(n);
        for (uint64_t& k : v) k = fresh();
        return v;
    };
    const std::vector<uint64_t> core = keys(CORE), shared = keys(SHARED), solid = keys(SOLID), twice = keys(TWICE);

    UniqSketchConfig cfg;
    cfg.kmerLen = 21;
    cfg.sketchnum = 500;
    BloomFilter sbFilter(size_t(1) << 24, cfg.nhash2, cfg.kmerLen);
    for (uint64_t k : solid) {
        std::vector<uint64_t> h(cfg.nhash2);
        h[0] = k;
        for (unsigned i = 1; i < cfg.nhash2; i++) h[i] = NTE64(k, cfg.kmerLen, i);
        sbFilter.insert(h.data());
    }

    GenomeSamples samples;
    samples.shift = 64;
    assert(samples.scale() == 1.0);
    std::vector<std::string> node, clade;
    size_t largest = 0, largestOfClade = 0;
    std::set<uint64_t> distinct, distinctOfClade;
    for (unsigned m = 0; m < N; m++) {
        std::vector<uint64_t> v = keys(own(m));
        v.insert(v.end(), core.begin(), core.end());
        v.insert(v.end(), solid.begin(), solid.end());
        for (int copy = 0; copy < 2; copy++) v.insert(v.end(), twice.begin(), twice.end());
        if (m < CLADE) v.insert(v.end(), shared.begin(), shared.end());
        std::sort(v.begin(), v.end());           // a sample is sorted: a k-mer held twice is a run
        const std::string name = "choice_member_" + std::to_string(m);
        node.push_back(name);
        largest = std::max(largest, v.size());
        distinct.insert(v.begin(), v.end());
        if (m < CLADE) {
            clade.push_back(name);
            largestOfClade = std::max(largestOfClade, v.size());
            distinctOfClade.insert(v.begin(), v.end());
        }
        samples.byPath.emplace(name, std::move(v));
    }
    assert(own(21) == 1500 && own(4) == 1650 && own(38) == 7350);
    assert(largest == 7350 + CORE + SOLID + 2 * TWICE && distinct.size() == 177950);

    // The table of each node as the function starts it, filled with the node's
    // k-mers: how often it grows.
    auto growths = [](size_t largestSample, const std::set<uint64_t>& kmers) {
        KmerTable t(largestSample + largestSample / 2);
        size_t grown = 0, cap = t.capacity();
        uint32_t next = 0;
        for (uint64_t k : kmers) {
            bool inserted = false;
            t.findOrInsert(k, next++, inserted);
            assert(inserted);
            if (t.capacity() != cap) { ++grown; cap = t.capacity(); }
        }
        return grown;
    };
    assert(distinct.size() > 14 * (largest + largest / 2) && growths(largest, distinct) == 6);
    assert(growths(largestOfClade, distinctOfClade) == 3);

    auto near = [](double a, double b) { return std::fabs(a - b) < 1e-9; };
    auto isMember21 = [&](const std::vector<std::string>& group) {
        const RepresentativeChoice ch = chooseNodeRepresentative(cfg, group, samples, sbFilter, nullptr, 0);
        assert(ch.decided && ch.rule == RepresentativeChoice::Rule::Reached);
        assert(group[ch.member] == "choice_member_21");
        assert(near(ch.reached, 39.0 * 400 / 1900));
        assert(near(ch.carriage, (400.0 * 40 + 1500) / (1900.0 * 40)));
        assert(ch.poolUnique == 1900 && ch.poolCarried == 0 && ch.fill == 0);
        assert(near(ch.expectedCarried, 500 * ch.carriage));
    };
    isMember21(node);
    std::vector<std::string> other(node.rbegin(), node.rend());
    isMember21(other);
    std::rotate(other.begin(), other.begin() + 17, other.end());
    isMember21(other);

    const RepresentativeChoice ch = chooseNodeRepresentative(cfg, clade, samples, sbFilter, nullptr, 0);
    assert(ch.decided && ch.rule == RepresentativeChoice::Rule::Reached && ch.member == 4);
    assert(near(ch.reached, 9.0 * 700 / 2350) && near(ch.carriage, (700.0 * 10 + 1650) / (2350.0 * 10)));
    assert(ch.poolUnique == 2350 && ch.poolCarried == 0);

    std::cerr << "PASSED: Test node representative choice on a table that grows\n";
}

// A genome's sample takes the memory of its entries and no more. The samples of
// all the genomes are held until the levels are built, and a vector filled by
// push_back keeps the capacity of its last doubling: 65536 entries for the
// 49980 of the first case here, 131072 for the 71000 to 90000 of an E. coli
// genome sampled 1 in 64. Checked on what sampleGenome returns and on what
// sampleGenomes keeps, which has to be the same entries as before: the sampled
// k-mers of the genome, every occurrence, in ascending order.
void testGenomeSampleFitted() {
    std::cerr << "START: Test genome samples hold no spare capacity... \t";
    writeFasta("gs_A.fa", randDNA(50000, 4242));
    writeFasta("gs_B.fa", randDNA(33000, 2424));
    writeFasta("gs_short.fa", randDNA(12, 99));
    UniqSketchConfig cfg;
    cfg.kmerLen = 21;
    const std::vector<uint64_t> every = sampleGenome(cfg, "gs_A.fa", 64);          // every k-mer
    assert(every.size() == 50000 - 21 + 1 && every.capacity() == every.size());
    assert(std::is_sorted(every.begin(), every.end()));
    const std::vector<uint64_t> none = sampleGenome(cfg, "gs_short.fa", 64);       // no k-mer of 21 bases
    assert(none.empty() && none.capacity() == 0);
    const std::vector<std::string> refs = {"gs_A.fa", "gs_B.fa", "gs_short.fa"};
    const GenomeSamples kept = sampleGenomes(cfg, refs);                           // 1 in 64
    assert(kept.byPath.size() == 3 && kept.scale() == 64.0);
    for (const std::string& r : refs) {
        std::vector<uint64_t> sampled;           // of the genome's k-mers taken whole, in order, the sampled ones
        for (uint64_t h : sampleGenome(cfg, r, 64))
            if (sampledHash(h, kept.shift)) sampled.push_back(h);
        const std::vector<uint64_t>& v = kept.byPath.at(r);
        assert(v == sampled && v.capacity() == v.size());
        assert((v.size() > 300) == (r != "gs_short.fa"));
    }
    for (const std::string& r : refs) std::remove(r.c_str());
    std::cerr << "PASSED: Test genome samples hold no spare capacity\n";
}

// The shared-hash counts behind the tree's merges, from dense counting
// (countSharedSketchHashes) against the original one-increment-per-visit loop:
// same pairs, same counts, and the same map iteration order, which is what the
// merges read. 40 sketches of 300 hashes drawn so that some hashes are in many
// sketches, some in two, some in one.
// Neither the popular-hash cap nor the dense limit may change the result. A hash
// over the cap was once left out of the counts, and with more references than the
// cap (20000 in the build) that is every hash most genomes share: here a cap of 20
// took the 50 common hashes, in 26 or 27 sketches each, out of every pair and left
// 35 candidate pairs of 780. The caps below put some, all and none of the shared
// hashes over the cap, on the dense path and on the loop that runs above the limit.
void testSharedSketchHashes() {
    std::cerr << "START: Test shared sketch hash counts... \t";
    std::vector<std::vector<uint64_t>> sketches(40);
    uint64_t x = 0x9E3779B97F4A7C15ull;
    auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
    std::vector<uint64_t> common(50), pairs(400);
    for (auto& h : common) h = next();
    for (auto& h : pairs) h = next();
    for (unsigned i = 0; i < 40; i++) {
        std::unordered_set<uint64_t> s;
        for (unsigned c = 0; c < 50; c++) if ((i + c) % 3) s.insert(common[c]);          // in two of three sketches
        for (unsigned p = 0; p < 400; p++) if (p % 40 == i || (p * 7) % 40 == i) s.insert(pairs[p]);   // in one or two
        while (s.size() < 300) s.insert(next());                                         // private
        sketches[i].assign(s.begin(), s.end());
        std::sort(sketches[i].begin(), sketches[i].end());
    }
    std::unordered_map<uint64_t, uint32_t> ref;   // the original loop, every hash visited
    {
        std::unordered_map<uint64_t, std::vector<unsigned>> index;
        for (unsigned i = 0; i < sketches.size(); i++) for (uint64_t h : sketches[i]) index[h].push_back(i);
        for (auto& kv : index) {
            auto& refs = kv.second;
            if (refs.size() < 2) continue;
            for (size_t a = 0; a < refs.size(); a++)
                for (size_t b = a + 1; b < refs.size(); b++) {
                    unsigned i = refs[a], j = refs[b];
                    if (i > j) std::swap(i, j);
                    ref[(static_cast<uint64_t>(i) << 32) | j]++;
                }
        }
    }
    assert(ref.size() == 780);                    // every pair shares a common hash
    const std::vector<std::pair<uint64_t, uint32_t>> expected(ref.begin(), ref.end());
    // 20000: nothing over the cap. 26: the common hashes in 27 sketches. 20: all the
    // common ones. 2: every hash in three sketches or more. 1: every shared hash.
    for (size_t cap : {size_t(20000), size_t(26), size_t(20), size_t(2), size_t(1)})
        for (unsigned denseMaxRefs : {20000u, 10u}) {            // dense counts; the fallback loop
            std::unordered_map<uint64_t, uint32_t> got = countSharedSketchHashes(sketches, cap, denseMaxRefs);
            std::vector<std::pair<uint64_t, uint32_t>> b(got.begin(), got.end());
            assert(b == expected);                               // same content in the same iteration order
        }
    std::cerr << "PASSED: Test shared sketch hash counts\n";
}

// The order buildHierarchicalTree gives the tree of a set above the dense limit
// (directPairRefs(), SketchPairsUtil.hpp), as its comment states it: the leaves in
// list order; the nodes numbered level by level from the finest, within a level by
// their first reference in the list; a node's children in that order; a node named
// after the representative of its first child among those with the most k-mers.
// `kmerCount[i]` is the k-mer count of leaf i.
static void assertTreeInListOrder(const std::vector<TreeNode>& tree, const std::vector<size_t>& kmerCount) {
    const size_t n = kmerCount.size();
    std::vector<unsigned> first(tree.size()), rep(tree.size());      // node -> its first leaf, its representative
    for (size_t i = 0; i < tree.size(); i++) {
        const TreeNode& node = tree[i];
        assert(node.id == i && node.isLeaf == (i < n));
        if (node.isLeaf) { first[i] = rep[i] = static_cast<unsigned>(i); continue; }
        assert(node.children.size() >= 2);
        for (size_t c = 0; c < node.children.size(); c++) {
            assert(node.children[c] < i && tree[node.children[c]].parentId == static_cast<int>(i));
            if (c > 0) assert(first[node.children[c - 1]] < first[node.children[c]]);
        }
        first[i] = first[node.children[0]];
        rep[i] = rep[node.children[0]];
        for (unsigned c : node.children)
            if (kmerCount[rep[c]] > kmerCount[rep[i]]) rep[i] = rep[c];
        assert(node.filePath == tree[rep[i]].filePath);
        assert(node.name == "cluster_L" + std::to_string(node.level) + "_" + tree[rep[i]].name);
        if (i > n) {
            assert(tree[i - 1].level >= node.level);
            if (tree[i - 1].level == node.level) assert(first[i - 1] < first[i]);
        }
    }
}

// The tree step above the dense limit: the merge candidates counted without the
// pair map (sketchPairsBelow, SketchPairsUtil.hpp), and the tree
// buildHierarchicalTree makes of them, sent there by lowering directPairRefs().
//
// The pairs. On the 40 sketches of testSharedSketchHashes, one without hashes, one
// cut short and one that shares no hash with any other, against the map of
// countSharedSketchHashes at the constants of a build (dense counts) and on the
// loop it runs above the dense limit with hashes over the cap: the same pairs with
// the same estimates, bit for bit, row i holding the pairs (i, j) with j ascending
// and allocated at its size, on 1, 2 and 8 threads and with four limits. The sketch
// that shares no hash is in no row, as it is in no pair of the map, though its 900
// k-mers, the estimate of a pair without a common hash, lie below three of the
// limits. More shared hashes than the lists can be numbered for are refused, and
// no row is returned.
//
// The tree, on 56 genomes with no two k-mer counts alike (4 families of the 14
// members of testMergeCandidates, with its thresholds, the finest 0: two members
// lie 0 apart and merge at 30, not at 0), sketched at 2000 and at 300 hashes: the
// pairs of the real sketches are the map's; with as many references as the limit
// the tree is the map path's file, with one more it takes the direct path; that
// tree has the map path's nodes by level, leaves and representative, is in list
// order (assertTreeInListOrder), is named as a --tree-file build would name it and
// is one file on 1, 2 and 8 threads.
//
// Ties. 12 families of five genomes, a family's members 12 apart in the list, in
// six orders. X1, X2, Y1, Y2 and Z are the family's sequence with 0, 1, 4, 5 and
// 23 sites substituted, 21 k-mers apart for every site between two of them, and
// all of one length, so of one k-mer count; in the sixth order X2 is seven bases
// shorter. With thresholds of 400, 100 and 30: {X1, X2} and {Y1, Y2} at 30, each
// standing by its first member in the list, or by X1 where X2 is shorter; the two
// nodes join at 100 unless they stand by X1 and Y2, 105 apart, and their node
// stands by the representative of the one whose first reference comes first; Z,
// 399 and 378 from Y1 and Y2 and 483 and 462 from X1 and X2, joins at 400 where
// that node stands by a Y, and joins the two nodes there where they stand by X1
// and Y2. So the list order alone decides the groups, and the sixth order tells
// the first child's representative (X1, listed fourth) from the tied
// representative listed first (Y1).
void testSketchPairsBelow() {
    std::cerr << "START: Test the tree step above the dense limit... \t";
#ifdef _OPENMP
    const int threadsBefore = omp_get_max_threads();
#else
    const int threadsBefore = 1;
#endif
    auto setThreads = [](int threads) {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#else
        (void) threads;
#endif
    };
    struct P { unsigned i, j; double est; };
    // The candidate statements of buildHierarchicalTree on a pair map, sorted by (i, j).
    auto fromMap = [](const std::unordered_map<uint64_t, uint32_t>& shared, const std::vector<std::vector<uint64_t>>& sketches,
                      const std::vector<size_t>& kmerCount, double limit) {
        std::vector<P> out;
        for (const auto& kv : shared) {
            const unsigned i = static_cast<unsigned>(kv.first >> 32), j = static_cast<unsigned>(kv.first & 0xffffffffu);
            const size_t denom = std::min(sketches[i].size(), sketches[j].size());
            if (denom == 0) continue;
            const double overlap = static_cast<double>(kv.second) / static_cast<double>(denom);
            const double est = static_cast<double>(std::min(kmerCount[i], kmerCount[j])) * (1.0 - overlap);
            if (est < limit) out.push_back({i, j, est});
        }
        std::sort(out.begin(), out.end(), [](const P& a, const P& b) { return a.i != b.i ? a.i < b.i : a.j < b.j; });
        return out;
    };
    // The rows of sketchPairsBelow are those pairs: row i the pairs (i, j), j ascending, allocated at its size.
    auto sameAsRows = [](const std::vector<P>& expected, const std::vector<std::vector<SketchPairEstimate>>& rows, size_t n) {
        if (rows.size() != n) return false;
        size_t p = 0;
        for (size_t i = 0; i < n; i++) {
            if (rows[i].capacity() != rows[i].size()) return false;
            for (const SketchPairEstimate& got : rows[i]) {
                if (p == expected.size() || got.i != i || got.i != expected[p].i || got.j != expected[p].j ||
                    std::memcmp(&got.est, &expected[p].est, sizeof(double)) != 0) return false;
                ++p;
            }
        }
        return p == expected.size();
    };
    size_t compared = 0;
    {
        std::vector<std::vector<uint64_t>> sketches(43);
        std::vector<size_t> kmerCount(43);
        uint64_t x = 0x9E3779B97F4A7C15ull;
        auto next = [&] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; };
        std::vector<uint64_t> common(50), pairs(400);
        for (auto& h : common) h = next();
        for (auto& h : pairs) h = next();
        for (unsigned i = 0; i < 40; i++) {
            std::unordered_set<uint64_t> s;
            for (unsigned c = 0; c < 50; c++) if ((i + c) % 3) s.insert(common[c]);
            for (unsigned p = 0; p < 400; p++) if (p % 40 == i || (p * 7) % 40 == i) s.insert(pairs[p]);
            while (s.size() < 300) s.insert(next());
            sketches[i].assign(s.begin(), s.end());
            std::sort(sketches[i].begin(), sketches[i].end());
            kmerCount[i] = 5000 + 37 * i;
        }
        sketches[40].clear(); kmerCount[40] = 10;                                                    // no hashes: in no pair
        sketches[41].assign(sketches[3].begin(), sketches[3].begin() + 120); kmerCount[41] = 2100;   // a short sketch
        for (unsigned h = 0; h < 150; h++) sketches[42].push_back(next());                           // hashes of its own: in no pair,
        std::sort(sketches[42].begin(), sketches[42].end()); kmerCount[42] = 900;                    // whatever the limit
        const std::unordered_map<uint64_t, uint32_t> dense = countSharedSketchHashes(sketches, 20000);
        const std::unordered_map<uint64_t, uint32_t> loop = countSharedSketchHashes(sketches, 20, 10);   // above the limit, hashes over the cap
        std::vector<std::vector<SketchPairEstimate>> rows;
        for (double limit : {1e300, 4000.0, 1500.0, 0.0}) {
            const std::vector<P> expected = fromMap(dense, sketches, kmerCount, limit);
            const std::vector<P> expectedLoop = fromMap(loop, sketches, kmerCount, limit);
            assert(expected.size() == expectedLoop.size());
            for (size_t p = 0; p < expected.size(); p++)
                assert(expectedLoop[p].i == expected[p].i && expectedLoop[p].j == expected[p].j && expectedLoop[p].est == expected[p].est);
            for (int threads : {1, 2, 8}) {
                setThreads(threads);
                assert(sketchPairsBelow(sketches, kmerCount, limit, rows).empty());
                assert(sameAsRows(expected, rows, sketches.size()));
                compared += expected.size();
            }
        }
        const std::vector<P> all = fromMap(dense, sketches, kmerCount, 1e300);
        assert(all.size() > 780 && fromMap(dense, sketches, kmerCount, 0.0).empty());   // the 780 pairs of the 40, and the short sketch's
        bool cutFrom = false;                                          // the short sketch and the one it is cut from: 0 apart
        for (const P& p : all) cutFrom = cutFrom || (p.i == 3 && p.j == 41 && p.est == 0.0);
        assert(cutFrom);
        for (const P& p : all) assert(p.i != 40 && p.j != 40);         // the sketch without hashes is in no pair
        for (const P& p : all) assert(p.i != 42 && p.j != 42);         // nor is the one that shares no hash
        // The hashes held by two sketches or more are the lists the function numbers:
        // one fewer than there are is refused, as many are counted.
        std::unordered_map<uint64_t, unsigned> held;
        for (const std::vector<uint64_t>& sketch : sketches) for (uint64_t h : sketch) ++held[h];
        size_t lists = 0;
        for (const auto& kv : held) lists += kv.second >= 2;
        assert(lists > 400);
        const std::string refused = sketchPairsBelow(sketches, kmerCount, 1e300, rows, lists - 1);
        assert(refused.find("more than " + std::to_string(lists - 1) + " sketch hashes") == 0 && rows.empty());
        assert(sketchPairsBelow(sketches, kmerCount, 1e300, rows, lists).empty() && sameAsRows(all, rows, sketches.size()));
    }

    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    // The internal nodes of a tree by level, representative and leaves.
    auto nodes = [](const std::vector<TreeNode>& tree) {
        std::set<std::string> out;
        std::function<void(unsigned, std::set<unsigned>&)> leaves = [&](unsigned id, std::set<unsigned>& acc) {
            if (tree[id].isLeaf) { acc.insert(id); return; }
            for (unsigned c : tree[id].children) leaves(c, acc);
        };
        for (const TreeNode& node : tree) {
            if (node.isLeaf) continue;
            std::set<unsigned> acc; leaves(node.id, acc);
            std::string key = std::to_string(node.level) + " " + node.name + " " + node.filePath + ":";
            for (unsigned l : acc) key += " " + std::to_string(l);
            out.insert(key);
        }
        return out;
    };
    // The tree as a --tree-file build names it: the same nodes, named again by treeFileRepresentatives.
    auto namedFromFile = [](std::vector<TreeNode> tree, const std::vector<size_t>& kmerCount) {
        for (TreeNode& node : tree) if (!node.isLeaf) { node.name.clear(); node.filePath.clear(); }
        treeFileRepresentatives(tree, kmerCount);
        return tree;
    };
    const unsigned k = 21;
    const size_t limitBefore = directPairRefs();
    assert(limitBefore == 20000);                    // the size up to which the trees are the validated ones

    // No two k-mer counts alike: the fixture of testMergeCandidates, 4 families.
    size_t nodesCompared = 0;
    {
        const unsigned families = 4;
        const std::vector<unsigned> steps = {0, 1, 2, 3, 6, 7, 11, 12, 30, 31, 34, 34, 61, 62};
        const std::vector<unsigned> cut   = {2, 9, 5, 12, 8, 4, 1, 10, 0, 6, 3, 7, 11, 13};
        std::vector<std::string> refs;
        const std::string shared = randDNA(150, 900);
        for (unsigned f = 0; f < families; f++) {
            const std::string base = shared + randDNA(1450, 901 + f);
            for (unsigned m = 0; m < steps.size(); m++) {
                std::string s = base;
                for (unsigned t = 0; t < steps[m]; t++) { char& c = s[180 + 22 * t]; c = (c == 'A') ? 'C' : 'A'; }
                const std::string path = "dp_" + std::to_string(f) + "_" + std::to_string(m) + ".fa";
                writeFasta(path, s.substr(0, s.size() - cut[m] - 20 * f));        // no two genomes of one length
                refs.push_back(path);
            }
        }
        const size_t n = refs.size();
        const std::vector<unsigned> thresholds = {700, 400, 100, 30, 0};
        for (unsigned sketchSize : {MINHASH_SKETCH_SIZE, 300u}) {
            std::vector<std::vector<uint64_t>> sketches(n);
            std::vector<size_t> kmerCount(n, 0);
            for (size_t i = 0; i < n; i++) sketches[i] = clusterMinhashSketch(refs[i], k, sketchSize, kmerCount[i]);
            for (size_t i = 0; i < n; i++)
                for (size_t j = i + 1; j < n; j++) assert(kmerCount[i] != kmerCount[j]);
            const std::vector<P> expected = fromMap(countSharedSketchHashes(sketches, 20000), sketches, kmerCount, 700.0);
            assert(expected.size() > 100);
            std::vector<std::vector<SketchPairEstimate>> rows;
            assert(sketchPairsBelow(sketches, kmerCount, 700.0, rows).empty() && sameAsRows(expected, rows, n));
            compared += expected.size();

            setThreads(threadsBefore);
            const std::vector<TreeNode> byMap = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "dp_map.tsv", sketchSize);
            assert(byMap.size() > n + 10);                                // the fixture merges at every level
            directPairRefs() = n;                                         // as many references as the limit: the map path
            buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "dp_at_limit.tsv", sketchSize);
            assert(contents("dp_at_limit.tsv") == contents("dp_map.tsv"));
            directPairRefs() = n - 1;                                     // one more than the limit: the direct path
            std::string file;
            for (int threads : {1, 2, 8}) {
                setThreads(threads);
                const std::vector<TreeNode> direct = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "dp_direct.tsv", sketchSize);
                assert(nodes(direct) == nodes(byMap));
                assertTreeInListOrder(direct, kmerCount);
                assert(nodes(namedFromFile(direct, kmerCount)) == nodes(direct));
                if (threads == 1) file = contents("dp_direct.tsv");
                assert(!file.empty() && contents("dp_direct.tsv") == file);   // one tree file whatever the thread count
                nodesCompared += direct.size() - n;
            }
            directPairRefs() = limitBefore;
        }
        for (const std::string& f : refs) std::remove(f.c_str());
        std::remove("dp_map.tsv"); std::remove("dp_at_limit.tsv"); std::remove("dp_direct.tsv");
    }

    // Ties in the k-mer count.
    {
        enum Member { X1, X2, Y1, Y2, Z };
        const unsigned sites[5] = {0, 1, 4, 5, 23};
        // What a family builds: the members X and Y stand by, the member the node of X
        // and Y at 100 stands by (-1: they do not join there) and the member the node
        // at 400 stands by (-1: none).
        struct Order { Member slot[5]; bool shortX2; Member repX, repY; int rep100, rep400; };
        const std::vector<Order> orders = {
            {{X1, X2, Y1, Y2, Z}, false, X1, Y1, X1, -1},      // X first: the node stands by X1, and Z stays out
            {{Y1, Y2, X1, X2, Z}, false, X1, Y1, Y1, Y1},      // Y first: it stands by Y1, and Z joins
            {{X1, X2, Y2, Y1, Z}, false, X1, Y2, -1, X1},      // X1 and Y2: no node at 100, one of the three at 400
            {{Z, X2, X1, Y1, Y2}, false, X2, Y1, X2, -1},      // X2 and Y1, X first
            {{Y2, X2, X1, Y1, Z}, false, X2, Y2, Y2, Y2},      // X2 and Y2, Y first
            {{X2, Y1, Y2, X1, Z}, true, X1, Y1, X1, -1},       // X stands by its larger member, and comes first
        };
        const unsigned families = 12;
        std::vector<std::string> refs(families * 5);
        auto leafOf = [&](unsigned family, Member member) {
            const Order& order = orders[family % orders.size()];
            for (unsigned s = 0; s < 5; s++) if (order.slot[s] == member) return s * families + family;
            return 0u;
        };
        const std::string shared = randDNA(150, 950);
        for (unsigned f = 0; f < families; f++) {
            const std::string base = shared + randDNA(1450, 951 + f);
            for (Member member : {X1, X2, Y1, Y2, Z}) {
                std::string s = base;
                for (unsigned t = 0; t < sites[member]; t++) { char& c = s[180 + 22 * t]; c = (c == 'A') ? 'C' : 'A'; }
                if (member == X2 && orders[f % orders.size()].shortX2) s.resize(s.size() - 7);
                const std::string path = "dt_" + std::to_string(f) + "_" + std::to_string(member) + ".fa";
                writeFasta(path, s);
                refs[leafOf(f, member)] = path;
            }
        }
        const size_t n = refs.size();
        std::vector<size_t> kmerCount(n, 0);
        for (size_t i = 0; i < n; i++) clusterMinhashSketch(refs[i], k, MINHASH_SKETCH_SIZE, kmerCount[i]);
        for (unsigned f = 0; f < families; f++)
            for (Member member : {X1, X2, Y1, Y2, Z})
                assert(kmerCount[leafOf(f, member)] == (member == X2 && orders[f % orders.size()].shortX2 ? 1573u : 1580u));
        const std::vector<unsigned> thresholds = {400, 100, 30};
        directPairRefs() = 0;
        std::string file;
        size_t internal = 0;
        for (int threads : {1, 2, 8}) {
            setThreads(threads);
            const std::vector<TreeNode> tree = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "dt_tree.tsv");
            assertTreeInListOrder(tree, kmerCount);
            assert(nodes(namedFromFile(tree, kmerCount)) == nodes(tree));
            if (threads == 1) file = contents("dt_tree.tsv");
            assert(!file.empty() && contents("dt_tree.tsv") == file);
            internal = tree.size() - n;
            size_t expectedNodes = 0;
            for (unsigned f = 0; f < families; f++) {
                const Order& order = orders[f % orders.size()];
                auto named = [&](unsigned level, int member) {
                    return "cluster_L" + std::to_string(level) + "_dt_" + std::to_string(f) + "_" + std::to_string(member);
                };
                assert(tree[leafOf(f, X1)].parentId != -1 && tree[leafOf(f, Y1)].parentId != -1);
                const TreeNode& x = tree[tree[leafOf(f, X1)].parentId];
                const TreeNode& y = tree[tree[leafOf(f, Y1)].parentId];
                assert(x.level == 2 && x.children.size() == 2 && tree[leafOf(f, X2)].parentId == static_cast<int>(x.id));
                assert(y.level == 2 && y.children.size() == 2 && tree[leafOf(f, Y2)].parentId == static_cast<int>(y.id));
                assert(x.name == named(2, order.repX) && y.name == named(2, order.repY));
                const int z = tree[leafOf(f, Z)].parentId;
                expectedNodes += 2 + (order.rep100 >= 0) + (order.rep400 >= 0);
                if (order.rep100 >= 0) {
                    assert(x.parentId != -1 && x.parentId == y.parentId);
                    const TreeNode& xy = tree[x.parentId];
                    assert(xy.level == 1 && xy.children.size() == 2 && xy.name == named(1, order.rep100));
                    if (order.rep400 >= 0) {
                        assert(xy.parentId != -1 && z == xy.parentId);
                        const TreeNode& top = tree[xy.parentId];
                        assert(top.level == 0 && top.children.size() == 2 && top.parentId == -1 && top.name == named(0, order.rep400));
                    } else {
                        assert(xy.parentId == -1 && z == -1);
                    }
                } else {
                    assert(x.parentId != -1 && x.parentId == y.parentId && z == x.parentId);
                    const TreeNode& top = tree[x.parentId];
                    assert(top.level == 0 && top.children.size() == 3 && top.parentId == -1 && top.name == named(0, order.rep400));
                }
            }
            assert(internal == expectedNodes);
        }
        directPairRefs() = limitBefore;
        for (const std::string& f : refs) std::remove(f.c_str());
        std::remove("dt_tree.tsv");
        nodesCompared += internal;
    }
    setThreads(threadsBefore);
    std::cerr << "PASSED: Test the tree step above the dense limit (" << compared << " pairs, " << nodesCompared << " nodes compared)\n";
}

// ntCard's estimate from samples is the counter table's. getCardinality samples
// every file (ntSample) and estimates from the merged samples
// (estimateCardinality); getCardinalityDense counts into the table, as
// getCardinality did, and is the reference here. The three numbers are the same
// for one genome, for unions, for a genome of 30 bases and for an empty file, on
// one thread and on several and whatever the order of the files. They are the
// same on a table of 2 x 256 counters, where k-mers share slots as they do in the
// table of 2 x 2^27 once thousands of genomes are counted: for every subset of
// the genomes, at k = 81, and where a counter wraps (a k-mer sampled 65536 times
// is a counter at zero in the table, and has to be one in the samples; a k-mer
// sampled 32768 times is a counter that is not at zero, in either). A call
// leaves ntCard's two derived globals and OpenMP's thread count as the table's
// function left them. ntSample itself neither needs nor sets the two globals: it
// runs on every thread of the sampling loops, where assigning them was a data race.
void testCardinalitySamples() {
    std::cerr << "START: Test cardinality samples... \t";
    writeFasta("card_A.fa", randDNA(60000, 1357));
    writeFasta("card_B.fa", randDNA(40000, 2468));
    std::string shared = randDNA(30000, 8642);
    writeFasta("card_C.fa", shared + randDNA(10000, 777));
    writeFasta("card_D.fa", shared + randDNA(15000, 888));
    writeFasta("card_tiny.fa", randDNA(30, 999));
    { std::ofstream o("card_empty.fa"); }
    std::vector<std::string> files = {"card_A.fa", "card_B.fa", "card_C.fa", "card_D.fa", "card_tiny.fa", "card_empty.fa"};
    std::vector<CardinalitySample> samples;
    opt::rBuck = 0; opt::sMask = 0;   // cleared here, still clear after the sampling
    for (const std::string& f : files) samples.push_back(ntSample(f, 21));
    assert(opt::rBuck == 0 && opt::sMask == 0);
    // The slots are counter indices of the table: both sample indices occur in
    // every genome's sample and nothing lies beyond the table.
    const size_t rBuck = static_cast<size_t>(1) << opt::rBits;
    for (unsigned i = 0; i < 4; i++) {
        const CardinalitySample& s = samples[i];
        assert(!s.slots.empty() && s.slots.front() / rBuck == 0 && s.slots.back() / rBuck == opt::nSamp - 1);
    }
    // The three numbers (k-mers, distinct, solid) by the table and from the samples.
    auto byTable = [](const std::vector<std::string>& in, unsigned k) {
        std::vector<size_t> r(3, 1);
        getCardinalityDense(r[0], r[1], r[2], k, 2, in);
        return r;
    };
    auto bySamples = [](const std::vector<std::string>& in, unsigned k, unsigned threads) {
        std::vector<size_t> r(3, 1);
        getCardinality(r[0], r[1], r[2], k, threads, in);
        return r;
    };
    // The table as the tools have it, 2 x 2^27 counters. Five lists and no more:
    // the reference allocates, zeroes and walks its 512 MB for each.
    auto check = [&](const std::vector<unsigned>& which) {
        std::vector<std::string> sub; std::vector<const CardinalitySample*> parts;
        for (unsigned w : which) { sub.push_back(files[w]); parts.push_back(&samples[w]); }
        const std::vector<size_t> want = byTable(sub, 21);
        std::vector<size_t> merged(3, 1);
        estimateCardinality(parts, merged[0], merged[1], merged[2]);
        assert(merged == want);
        const std::vector<std::string> reversed(sub.rbegin(), sub.rend());
        assert(bySamples(sub, 21, 1) == want && bySamples(reversed, 21, 4) == want && bySamples(sub, 21, 2) == want);
        return want;
    };
    for (const std::vector<unsigned>& genomes : {std::vector<unsigned>{0}, std::vector<unsigned>{2, 3},
                                                 std::vector<unsigned>{0, 1, 2, 3}}) {
        const std::vector<size_t> got = check(genomes);
        assert(got[0] > 0 && got[1] > 0);
    }
    assert(check({4})[0] == 10);                             // 30 bases: ten k-mers of 21
    assert(check({5}) == std::vector<size_t>(3, 0));         // no k-mer, nothing to estimate
    // What a call leaves behind: the two globals set, and the thread count it was
    // given, on which the in-process builds of this suite then run.
    opt::rBuck = 0; opt::sMask = 0;
    bySamples({files[0]}, 21, 3);
    assert(opt::rBuck == rBuck && opt::sMask == (1u << (opt::sBits - 1)) - 1);
#ifdef _OPENMP
    assert(omp_get_max_threads() == 3);
#endif

    // A table of 2 x 256 counters: opt::rBits is its size, read by both forms at
    // every call. Two unrelated genomes then hold k-mers that share a slot.
    const unsigned rBits = opt::rBits;
    opt::rBits = 8;
    {
        std::vector<uint32_t> slots = ntSample(files[0], 21).slots;
        const CardinalitySample b = ntSample(files[1], 21);
        slots.insert(slots.end(), b.slots.begin(), b.slots.end());
        std::sort(slots.begin(), slots.end());
        assert(slots.back() < 2 * 256 && std::adjacent_find(slots.begin(), slots.end()) != slots.end());
    }
    for (unsigned subset = 1; subset < 16; subset++) {
        std::vector<std::string> sub;
        for (unsigned i = 0; i < 4; i++) if ((subset >> i) & 1) sub.push_back(files[i]);
        const std::vector<size_t> want = byTable(sub, 21);
        assert(want[1] > 0 && bySamples(sub, 21, 2) == want);
    }
    assert(bySamples(files, 21, 3) == byTable(files, 21));   // the two small files among the genomes
    assert(bySamples(files, 81, 2) == byTable(files, 81));
    // A counter that wraps. A stretch of 21 + 16 n - 1 bases of a 16-base unit
    // repeated holds each k-mer of the unit n times; the unit is the first of
    // which a k-mer is sampled. At n = 65536 every counter its k-mers reach is
    // back at zero and there is nothing to estimate; one copy fewer or more, there
    // is. At n = 32768 a counter of 16 bits is not at zero and one of 15 bits or
    // fewer is: on the three other counts alone, a run length taken in 8 or in 15
    // bits gave the table's numbers.
    auto repeated = [](const std::string& unit, size_t n) {
        std::string s;
        while (s.size() < 21 + unit.size() * n - 1) s += unit;
        s.resize(21 + unit.size() * n - 1);
        return s;
    };
    std::string unit;
    for (uint64_t seed = 1; seed < 2000 && unit.empty(); seed++) {
        writeFasta("card_R.fa", repeated(randDNA(16, seed), 1));
        if (!ntSample("card_R.fa", 21).slots.empty()) unit = randDNA(16, seed);
    }
    assert(!unit.empty());
    for (size_t n : {size_t(32768), size_t(65535), size_t(65536), size_t(65537)}) {
        writeFasta("card_R.fa", repeated(unit, n));
        const CardinalitySample s = ntSample("card_R.fa", 21);
        assert(s.kmers == 16 * n && !s.slots.empty() && s.slots.size() % n == 0);
        const std::vector<size_t> want = byTable({"card_R.fa"}, 21);
        assert(want[0] == 16 * n && (want[1] == 0) == (n == 65536));
        assert(bySamples({"card_R.fa"}, 21, 2) == want);
    }
    opt::rBits = rBits;

    files.push_back("card_R.fa");
    for (const std::string& f : files) std::remove(f.c_str());
    std::cerr << "PASSED: Test cardinality samples\n";
}

// countKmerPositions is the k-mer count of the tree's sketch pass
// (clusterMinhashSketch), which decides the representative of a node, taken
// without hashing: on runs of N, a character that is neither a base nor N, lower
// case, a sequence shorter than k, an empty one, a gzip file, and from k = 1 to a
// k longer than every sequence.
void testCountKmerPositions() {
    std::cerr << "START: Test countKmerPositions... \t";
    const std::string a = randDNA(900, 31), b = randDNA(700, 32), c = randDNA(40, 33);
    std::string lower = randDNA(300, 34);
    for (char& ch : lower) ch = static_cast<char>(ch - 'A' + 'a');
    {
        std::ofstream o("kc_plain.fa");
        o << ">one\n" << a.substr(0, 400) << "NNNNN" << a.substr(400, 30) << "N" << a.substr(430) << "\n"
          << ">two a comment\n" << b.substr(0, 350) << "\n" << "R" << b.substr(350) << "N\n"
          << ">short\n" << c << "\n"
          << ">lower\n" << lower << "\n"
          << ">empty\n";
    }
    writeFasta("kc_one.fa", a);
    {
        gzFile z = gzopen("kc_zipped.fa.gz", "wb");
        const std::string text = ">z\n" + a.substr(0, 500) + "\nN" + b + "\n";
        gzwrite(z, text.data(), static_cast<unsigned>(text.size()));
        gzclose(z);
    }
    assert(countKmerPositions("kc_one.fa", 21) == 900 - 21 + 1);
    assert(countKmerPositions("kc_one.fa", 900) == 1 && countKmerPositions("kc_one.fa", 901) == 0);
    // 400, 30 and 470 bases between the N of the first sequence, 350 on either side
    // of the R in the second, then 40 and 300.
    assert(countKmerPositions("kc_plain.fa", 21) == 380 + 10 + 450 + 330 + 330 + 20 + 280);
    for (const char* f : {"kc_plain.fa", "kc_one.fa", "kc_zipped.fa.gz"})
        for (unsigned k : {1u, 21u, 31u, 81u, 351u, 2000u}) {
            size_t sketched = 0;
            clusterMinhashSketch(f, k, MINHASH_SKETCH_SIZE, sketched);
            assert(countKmerPositions(f, k) == sketched);
        }
    for (const char* f : {"kc_plain.fa", "kc_one.fa", "kc_zipped.fa.gz"}) std::remove(f);
    std::cerr << "PASSED: Test countKmerPositions\n";
}

// treeFileDefect: what --tree-file refuses in a tree whose rows parse and that
// treeDefect accepts. The tree is the shape of testTreeLevelPartition, three thresholds:
// N (level 2) = {A, B} under P (level 0) = {N, C}; O (level 1) = {D, E}, an
// orphan; F on its own. Every refusal is one change to it, to the list or to the
// number of thresholds.
void testTreeFileDefect() {
    std::cerr << "START: Test treeFileDefect... \t";
    const std::vector<std::string> refs = {"d/A.fa", "d/B.fa", "e/C.fna.gz", "d/D.fa", "d/E.fa", "d/F.fa"};
    std::vector<TreeNode> t;
    auto leaf = [&](unsigned id, const char* n, int parent) {
        TreeNode x; x.id = id; x.name = n; x.filePath = std::string("/elsewhere/") + n + ".fasta";
        x.level = 3; x.parentId = parent; x.isLeaf = true; t.push_back(x);
    };
    auto node = [&](unsigned id, unsigned level, int parent, std::vector<unsigned> children) {
        TreeNode x; x.id = id; x.name = "n" + std::to_string(id); x.level = level; x.parentId = parent;
        x.isLeaf = false; x.children = std::move(children); t.push_back(x);
    };
    leaf(0, "A", 6); leaf(1, "B", 6); leaf(2, "C", 7); leaf(3, "D", 8); leaf(4, "E", 8); leaf(5, "F", -1);
    node(6, 2, 7, {0, 1}); node(7, 0, -1, {6, 2}); node(8, 1, -1, {3, 4});
    assert(treeDefect(t).empty() && treeFileDefect(t, refs, 3).empty());
    {
        std::vector<TreeNode> rows(t.rbegin(), t.rend());                      // the order of the rows is free
        assert(treeFileDefect(rows, refs, 3).empty());
    }
    // `edit` changes a copy; the copy must still pass treeDefect, as in loadTreeFile,
    // and be refused with a message holding `what`.
    auto refused = [&](const char* what, const std::function<void(std::vector<TreeNode>&)>& edit,
                       std::vector<std::string> list = {}, size_t thresholds = 3) {
        std::vector<TreeNode> x = t;
        edit(x);
        assert(treeDefect(x).empty());
        const std::string why = treeFileDefect(x, list.empty() ? refs : list, thresholds);
        if (why.find(what) == std::string::npos) std::cerr << "\n  expected `" << what << "', got `" << why << "'\n";
        assert(why.find(what) != std::string::npos);
    };
    auto same = [](std::vector<TreeNode>&) {};
    // The leaves are the references of the list, each once, in its order.
    refused("5 leaves, the list has 6", [](std::vector<TreeNode>& x) { x.erase(x.begin() + 5); });
    refused("6 leaves, the list has 5", same, {"d/A.fa", "d/B.fa", "e/C.fna.gz", "d/D.fa", "d/E.fa"});
    refused("6 leaves, the list has 7", same, {"d/A.fa", "d/B.fa", "e/C.fna.gz", "d/D.fa", "d/E.fa", "d/F.fa", "d/G.fa"});
    refused("leaf 5 (Z) is not a reference", [](std::vector<TreeNode>& x) { x[5].name = "Z"; });
    refused("leaf 3 (E) is reference 4", [](std::vector<TreeNode>& x) { std::swap(x[3].name, x[4].name); });
    refused("leaf 1 (A) is reference 0", [](std::vector<TreeNode>& x) { x[1].name = "A"; });          // A twice, no B
    refused("leaf 9 (F) is reference 5", [](std::vector<TreeNode>& x) { x[5].id = 9; });
    refused("leaf 0 (A) is reference 1", same, {"d/B.fa", "d/A.fa", "e/C.fna.gz", "d/D.fa", "d/E.fa", "d/F.fa"});
    // The levels are those of the thresholds.
    refused("leaf 0 (A) is at level 3; with 4 threshold(s)", same, {}, 4);
    refused("leaf 0 (A) is at level 3; with 2 threshold(s)", same, {}, 2);
    refused("leaf 5 (F) is at level 2", [](std::vector<TreeNode>& x) { x[5].level = 2; });
    refused("node 6 (n6) is at level 3", [](std::vector<TreeNode>& x) { x[6].level = 3; });
    // A node groups two or more, at deeper levels, and the links agree both ways.
    refused("leaf 5 (F) has children", [](std::vector<TreeNode>& x) { x[5].children = {0}; });
    refused("node 8 (n8) has one child", [](std::vector<TreeNode>& x) { x[8].children = {3}; x[4].parentId = -1; });
    refused("node 9 (n9) has no child", [](std::vector<TreeNode>& x) {
        TreeNode e; e.id = 9; e.name = "n9"; e.level = 1; e.parentId = -1; e.isLeaf = false; x.push_back(e); });
    refused("node 8 (n8) has the child 99, which is not in the file", [](std::vector<TreeNode>& x) { x[8].children.push_back(99); });
    refused("node 8 (n8) has the child 3 (D) twice", [](std::vector<TreeNode>& x) { x[8].children = {3, 4, 3}; });
    refused("node 8 (n8) has the child 5 (F), whose parent is not given", [](std::vector<TreeNode>& x) { x[8].children.push_back(5); });
    refused("node 8 (n8) has the child 2 (C), whose parent is 7", [](std::vector<TreeNode>& x) { x[8].children.push_back(2); });
    refused("node 5 (F) names 8 (n8) as its parent and is not among its children", [](std::vector<TreeNode>& x) { x[5].parentId = 8; });
    refused("node 5 (F) has the leaf 4 (E) as its parent", [](std::vector<TreeNode>& x) { x[5].parentId = 4; });
    refused("node 7 (n7), at level 0, has the child 6 (n6) at level 0", [](std::vector<TreeNode>& x) { x[6].level = 0; });
    refused("node 7 (n7), at level 2, has the child 6 (n6) at level 2", [](std::vector<TreeNode>& x) { x[7].level = 2; });
    refused("node 7 (n7), at level 2, has the child 6 (n6) at level 1", [](std::vector<TreeNode>& x) { x[7].level = 2; x[6].level = 1; });
    std::cerr << "PASSED: Test treeFileDefect\n";
}

// loadTreeFile: what cannot be read as a tree is said, with its line where it is
// one line, and what can comes back in the layout of a tree the tool built,
// whatever the order of the rows, the line endings and the number of columns
// after the fifth, and whatever the file says of paths and node names.
void testLoadTreeFile() {
    std::cerr << "START: Test loadTreeFile... \t";
    const std::vector<std::string> refs = {"d/A.fa", "d/B.fa", "e/C.fna.gz", "d/D.fa"};
    const char* tf = "tree_file_test.tsv";
    const std::string header = "node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n";
    auto load = [&](const std::string& text, std::vector<TreeNode>& out) {
        { std::ofstream o(tf); o << text; }
        return loadTreeFile(tf, refs, 2, out);
    };
    std::vector<TreeNode> out;
    std::remove(tf);
    assert(loadTreeFile(tf, refs, 2, out).find("cannot be read") != std::string::npos);
    assert(loadTreeFile(".", refs, 2, out).find("cannot be read") != std::string::npos);      // a directory
    assert(load("", out).find("cannot be read, or is empty") != std::string::npos);
    const std::string rows =
        "9\tcluster_L0_C\t0\t-1\tno\t7,3\t/old/C.fa\n"          // rows in no order, ids with a gap
        "3\tD\t2\t9\tyes\t\t/old/D.fa\n"
        "0\tA\t2\t7\tyes\t\t/old/A.fa\n"
        "7\tsome name\t1\t9\tno\t1,0\t\n"
        "2\tC\t2\t-1\tyes\t\t\n"
        "\n"
        "1\tB\t2\t7\tyes\t\t/old/B.fa\n";
    assert(load(rows, out).find("not the header") != std::string::npos);           // the first node would be lost
    assert(load(header + rows + "4\tE\t2\n", out).find("line 9: 3 tab-separated column(s)") != std::string::npos);
    assert(load(header + rows + "3\tD\t2\t9\tyes\t\t\n", out).find("appears twice") != std::string::npos);   // treeDefect
    assert(load(header + rows + "4\tE\t2\t-1\tyes\t\t\n", out).find("5 leaves, the list has 4") != std::string::npos);
    assert(out.empty());                                                           // nothing comes back from a refusal
    assert(load(header + rows, out).empty());
    assert(out.size() == 6);
    for (unsigned i = 0; i < 4; i++) {                                             // the leaves, in list order, with the list's paths
        assert(out[i].isLeaf && out[i].id == i && out[i].level == 2 && out[i].children.empty());
        assert(out[i].filePath == refs[i] && out[i].name == getBaseId(refs[i]));
    }
    assert(out[0].parentId == 7 && out[1].parentId == 7 && out[2].parentId == -1 && out[3].parentId == 9);
    assert(!out[4].isLeaf && out[4].id == 7 && out[4].level == 1 && out[4].parentId == 9);
    assert(out[4].children == std::vector<unsigned>({1, 0}));                      // in the order given
    assert(!out[5].isLeaf && out[5].id == 9 && out[5].level == 0 && out[5].parentId == -1);
    assert(out[5].children == std::vector<unsigned>({7, 3}));
    for (unsigned i = 4; i < 6; i++) assert(out[i].name.empty() && out[i].filePath.empty());   // not read
    assert(treeDefect(out).empty() && treeLevelPartition(out).size() == 2);
    // The same tree from CRLF line endings, with the path column, without it and
    // without the children column of the leaves: a carriage return is part of the
    // line ending whichever column it follows.
    auto sameTree = [&](const std::string& text) {
        std::vector<TreeNode> other;
        if (!load(text, other).empty() || other.size() != out.size()) return false;
        for (size_t i = 0; i < out.size(); i++)
            if (other[i].id != out[i].id || other[i].name != out[i].name || other[i].filePath != out[i].filePath ||
                other[i].level != out[i].level || other[i].parentId != out[i].parentId ||
                other[i].children != out[i].children || other[i].isLeaf != out[i].isLeaf) return false;
        return true;
    };
    auto crlf = [](std::string text) {
        for (size_t p = 0; (p = text.find('\n', p)) != std::string::npos; p += 2) text.insert(p, "\r");
        return text;
    };
    const std::string fewer =
        "9\tx\t0\t-1\tno\t7,3\n" "3\tD\t2\t9\tyes\n" "0\tA\t2\t7\tyes\t\n" "7\tx\t1\t9\tno\t1,0\n"
        "2\tC\t2\t-1\tyes\t-\n" "1\tB\t2\t7\tyes\n";
    assert(sameTree(crlf(header + rows)) && sameTree(header + fewer) && sameTree(crlf(header + fewer)));
    assert(sameTree(crlf(header + rows) + "\r\n"));                               // an empty line at the end
    // A column that is not what it takes is named with its line; nothing is read as
    // the number its leading digits make, wrapped into the type, or taken for no.
    auto refusedAt = [&](const char* what, std::string text) {
        std::vector<TreeNode> none;
        const std::string why = load(header + text, none);
        if (why.find(what) == std::string::npos) std::cerr << "\n  expected `" << what << "', got `" << why << "'\n";
        return why.find(what) != std::string::npos && none.empty();
    };
    auto with = [&](const std::string& was, const std::string& now) {
        std::string text = rows;
        const size_t p = text.find(was);
        assert(p != std::string::npos);
        return text.replace(p, was.size(), now);
    };
    assert(refusedAt("line 3: node_id `3x' is not a plain integer", with("3\tD\t2", "3x\tD\t2")));
    assert(refusedAt("line 3: node_id `4294967299' is not a plain integer", with("3\tD\t2", "4294967299\tD\t2")));
    assert(refusedAt("line 3: node_id `-3' is not a plain integer", with("3\tD\t2", "-3\tD\t2")));
    assert(refusedAt("line 3: node_id ` 3' is not a plain integer", with("3\tD\t2", " 3\tD\t2")));
    assert(refusedAt("line 3: level `2.0' is not a plain integer", with("3\tD\t2", "3\tD\t2.0")));
    assert(refusedAt("line 2: level `1e0' is not a plain integer", with("cluster_L0_C\t0", "cluster_L0_C\t1e0")));
    assert(refusedAt("line 3: parent_id `' is neither a node id nor -1", with("3\tD\t2\t9", "3\tD\t2\t")));
    assert(refusedAt("line 3: parent_id `-2' is neither a node id nor -1", with("3\tD\t2\t9", "3\tD\t2\t-2")));
    assert(refusedAt("line 3: is_leaf `Yes' is neither yes nor no", with("3\tD\t2\t9\tyes", "3\tD\t2\t9\tYes")));
    assert(refusedAt("line 5: is_leaf `0' is neither yes nor no", with("1\t9\tno", "1\t9\t0")));
    assert(refusedAt("line 5: children `1;0' is not a comma-separated list", with("no\t1,0", "no\t1;0")));
    assert(refusedAt("line 5: children `1,,0' is not a comma-separated list", with("no\t1,0", "no\t1,,0")));
    assert(refusedAt("line 5: children `1, 0' is not a comma-separated list", with("no\t1,0", "no\t1, 0")));
    {
        std::string blanks = rows;                                                 // blanks where the tabs are
        for (char& c : blanks) if (c == '\t') c = ' ';
        assert(refusedAt("line 2: 1 tab-separated column(s)", blanks));
    }
    assert(refusedAt("line 4: node_id `node_id' is not a plain integer", with("0\tA\t2", header + "0\tA\t2")));   // the header twice
    // 2147483647 is the largest id, as a node, as a parent and as a child, and the
    // next number is refused in each of the three columns.
    auto numbered = [](const std::string& node, const std::string& parent, const std::string& child) {
        return "0\tA\t2\t" + parent + "\tyes\n" "1\tB\t2\t2147483647\tyes\n" "2\tC\t2\t-1\tyes\n" "3\tD\t2\t-1\tyes\n" +
               node + "\tx\t1\t-1\tno\t" + child + ",1\n";
    };
    {
        std::vector<TreeNode> big;
        assert(load(header + numbered("2147483647", "2147483647", "0"), big).empty() && big.size() == 5);
        assert(big[4].id == 2147483647u && big[0].parentId == 2147483647 && big[4].children == std::vector<unsigned>({0, 1}));
    }
    assert(refusedAt("line 6: node_id `2147483648' is not a plain integer (at most 2147483647)", numbered("2147483648", "2147483647", "0")));
    assert(refusedAt("line 2: parent_id `2147483648' is neither a node id nor -1", numbered("2147483647", "2147483648", "0")));
    assert(refusedAt("line 6: children `2147483648,1' is not a comma-separated list", numbered("2147483647", "2147483647", "2147483648")));
    std::remove(tf);
    std::cerr << "PASSED: Test loadTreeFile\n";
}

// The representatives of a tree read from a file are those the merges give the
// tree they build. First the rule on given counts, then a tree built from seven
// genomes, written, read back and named again: B is A plus a tail and D is in E,
// so each pair merges at the finest threshold; C is A with five substitutions and
// a longer tail, G is D with five, so each joins its pair's node one level up,
// where C, a leaf, is the largest of {A, B, C} and E, the pair's representative,
// the largest of {D, E, G}.
void testTreeFileRepresentatives() {
    std::cerr << "START: Test treeFileRepresentatives... \t";
    {
        std::vector<TreeNode> t;
        auto leaf = [&](unsigned id, const char* n, int parent) {
            TreeNode x; x.id = id; x.name = n; x.filePath = std::string("d/") + n + ".fa";
            x.level = 3; x.parentId = parent; x.isLeaf = true; t.push_back(x);
        };
        auto node = [&](unsigned id, unsigned level, int parent, std::vector<unsigned> children) {
            TreeNode x; x.id = id; x.level = level; x.parentId = parent; x.isLeaf = false;
            x.children = std::move(children); t.push_back(x);
        };
        leaf(0, "A", 5); leaf(1, "B", 5); leaf(2, "C", 6); leaf(3, "D", 7); leaf(4, "E", 7);
        node(6, 0, -1, {2, 5}); node(5, 2, 6, {1, 0}); node(7, 1, -1, {4, 3});      // node 6 listed before its child 5
        auto named = [&](std::vector<size_t> counts) {
            std::vector<TreeNode> x = t;
            treeFileRepresentatives(x, counts);
            return x[6].name + " " + x[5].name + " " + x[7].name + " " + x[6].filePath + " " + x[5].filePath;   // nodes 5, 6, 7
        };
        assert(named({10, 30, 20, 5, 5}) == "cluster_L2_B cluster_L0_B cluster_L1_E d/B.fa d/B.fa");   // through the child node
        assert(named({30, 10, 40, 5, 6}) == "cluster_L2_A cluster_L0_C cluster_L1_E d/A.fa d/C.fa");   // a leaf beside it
        // Equal counts: the first in the order of the children column, not the smaller id.
        assert(named({30, 30, 30, 7, 7}) == "cluster_L2_B cluster_L0_C cluster_L1_E d/B.fa d/C.fa");
        // A leaf and a child node's representative of the same size: the first child again.
        assert(named({30, 10, 30, 5, 5}) == "cluster_L2_A cluster_L0_C cluster_L1_E d/A.fa d/C.fa");
    }

    const unsigned k = 21;
    const std::string a = randDNA(1200, 501), d = randDNA(1000, 502);
    auto substituted = [](std::string s) {
        for (size_t p : {150, 350, 550, 750, 950}) s[p] = (s[p] == 'A') ? 'C' : 'A';
        return s;
    };
    writeFasta("tf_A.fa", a);
    writeFasta("tf_B.fa", a + randDNA(300, 503));
    writeFasta("tf_C.fa", substituted(a) + randDNA(600, 504));
    writeFasta("tf_D.fa", d);
    writeFasta("tf_E.fa", d + randDNA(200, 505));
    writeFasta("tf_G.fa", substituted(d).substr(0, 990));
    writeFasta("tf_F.fa", randDNA(900, 506));
    const std::vector<std::string> refs = {"tf_A.fa", "tf_B.fa", "tf_C.fa", "tf_D.fa", "tf_E.fa", "tf_G.fa", "tf_F.fa"};
    const std::vector<unsigned> thresholds = {5000, 600, 20};
    const std::vector<TreeNode> built = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "tf_built.tsv");
    {
        std::set<std::string> names;
        for (const TreeNode& n : built) if (!n.isLeaf) names.insert(n.name);
        assert(names == std::set<std::string>({"cluster_L2_tf_B", "cluster_L2_tf_E", "cluster_L1_tf_C", "cluster_L1_tf_E"}));
    }
    auto equal = [](const std::vector<TreeNode>& x, const std::vector<TreeNode>& y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); i++)
            if (x[i].id != y[i].id || x[i].name != y[i].name || x[i].filePath != y[i].filePath || x[i].level != y[i].level ||
                x[i].parentId != y[i].parentId || x[i].children != y[i].children || x[i].isLeaf != y[i].isLeaf) return false;
        return true;
    };
    std::vector<TreeNode> fromFile;
    assert(loadTreeFile("tf_built.tsv", refs, thresholds.size(), fromFile).empty());
    assert(!equal(fromFile, built));                       // the nodes have no name yet
    treeFileRepresentatives(fromFile, k);
    assert(equal(fromFile, built));
    // The file of a finished index: nodes renamed after the member the level builds
    // chose, the leaves' paths those of another machine. The same tree comes back.
    {
        std::vector<TreeNode> renamed = built;
        for (TreeNode& n : renamed) {
            if (n.isLeaf) { n.filePath = "/elsewhere/" + n.name + ".fasta"; continue; }
            n.name = "cluster_L" + std::to_string(n.level) + "_tf_A";
            n.filePath = "tf_A.fa";
        }
        writeTreeIndex(renamed, "tf_renamed.tsv");
        std::vector<TreeNode> again;
        assert(loadTreeFile("tf_renamed.tsv", refs, thresholds.size(), again).empty());
        treeFileRepresentatives(again, k);
        assert(equal(again, built));
    }
    for (const std::string& f : refs) std::remove(f.c_str());
    std::remove("tf_built.tsv"); std::remove("tf_renamed.tsv");
    std::cerr << "PASSED: Test treeFileRepresentatives\n";
}

// recordTreeFile adds its line to a build_params.tsv and takes nothing from it:
// the file is the one writeTreeBuildParams wrote plus that line, and it loads to
// the same record.
void testRecordTreeFile() {
    std::cerr << "START: Test recordTreeFile... \t";
    const std::string path = treeBuildParamsPath(".");
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.groupSignatures = true;
    p.thresholds = "10000,1000,100"; p.bloomFilter = bloomFilterName(); p.nodeCarriers = 12; p.centralRepresentative = true;
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    writeTreeBuildParams(path, p);
    const std::string plain = contents(path);
    assert(plain.find("tree_file") == std::string::npos);
    recordTreeFile(path, "some/dir/tree_index.tsv");
    assert(contents(path) == plain + "tree_file\tsome/dir/tree_index.tsv\n");
    const TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.loaded && q.kmerLen == 81 && q.sketchnum == 500 && q.minMargin == 2 && q.strictMargin && q.groupSignatures);
    assert(q.thresholds == "10000,1000,100" && q.bloomFilter == bloomFilterName() && q.nodeCarriers == 12 && q.centralRepresentative);
    std::remove(path.c_str());
    std::cerr << "PASSED: Test recordTreeFile\n";
}

// parseMinhashSize: what --minhash-size accepts, a plain positive integer up to the
// range of the unsigned size. Read as the other numeric options are, by a stream
// extraction into the unsigned, -1 and 4294967296 would both be taken as
// 4294967295, +5 as 5 and 0 as it stands.
void testParseMinhashSize() {
    std::cerr << "START: Test parseMinhashSize... \t";
    unsigned s = 7;
    assert(parseMinhashSize("2000", s).empty() && s == 2000);
    assert(parseMinhashSize("20000", s).empty() && s == 20000);
    assert(parseMinhashSize("1", s).empty() && s == 1);
    assert(parseMinhashSize("4294967295", s).empty() && s == 4294967295u);
    assert(parseMinhashSize("000000020000", s).empty() && s == 20000);          // leading zeros: twelve characters, not a large number
    // What is refused, and that the answer says why.
    const std::vector<std::pair<const char*, const char*>> refused = {
        {"", "no number"}, {"0", "at least one hash"}, {"000", "at least one hash"},
        {"-1", "not a plain integer"}, {"+5", "not a plain integer"}, {"2e4", "not a plain integer"},
        {"20k", "not a plain integer"}, {"20 000", "not a plain integer"}, {"20,000", "not a plain integer"},
        {"2000,", "not a plain integer"}, {"1.5", "not a plain integer"}, {"0x10", "not a plain integer"},
        {"abc", "not a plain integer"}, {"-c500", "not a plain integer"},
        {"4294967296", "too large"}, {"99999999999", "too large"}, {"18446744073709553616", "too large"}};
    for (const auto& [value, why] : refused) {
        s = 7;
        assert(parseMinhashSize(value, s).find(why) != std::string::npos);
        assert(s == 7);                                                         // a refused value leaves the size as it was
    }
    std::cerr << "PASSED: Test parseMinhashSize\n";
}

// The sketch size of --minhash-size reaches the sketch pass of both functions that
// have one, buildHierarchicalTree and clusterReferencesMinHash (and clusterReferences,
// through which --cluster calls it), and without it nothing changes.
//
// A is a 3000-base genome, B is A followed by 2000 other bases, C is unrelated, D
// is A with two substitutions. For a size s the estimate of the pair (A, B) is
// recomputed here from clusterMinhashSketch at that size, and both functions are
// called with the two thresholds on either side of it: they merge the pair under
// the upper one and not under the lower. The four sizes give estimates with
// different integer parts, so a function that sketched with another size than the
// one it was given would fail one of the two.
//
// The sizes also hold what the option's text says of a genome with fewer distinct
// k-mers than the sketch. A has 2980 and B 4980. At 500 and at 2000 both
// sketches are full and the estimate is about 1200: the k-mers B has and A lacks,
// 2000, scaled by the sizes (2980 / 4980). At 4000 A is sketched whole and the
// estimate is half of that. At 10000 both are, and the estimate is the k-mers A
// has and B lacks: none.
//
// Both functions say on stderr how many references a size sketches whole, and
// say nothing at the default size, whatever the references are: the stderr of a
// default build is what it was.
void testMinhashSketchSize() {
    std::cerr << "START: Test MinHash sketch size... \t";
    assert(MINHASH_SKETCH_SIZE == 2000);                   // the size the validated indexes were built with
    const unsigned k = 21;
    const std::string a = randDNA(3000, 601);
    std::string d = a;
    for (size_t p : {700, 2100}) d[p] = (d[p] == 'A') ? 'C' : 'A';
    writeFasta("ms_A.fa", a);
    writeFasta("ms_B.fa", a + randDNA(2000, 602));
    writeFasta("ms_C.fa", randDNA(2600, 603));
    writeFasta("ms_D.fa", d);
    const std::vector<std::string> abc = {"ms_A.fa", "ms_B.fa", "ms_C.fa"};
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };

    // The estimate of (A, B) at sketch size s, by the formula of the two functions.
    auto estimate = [&](unsigned s, size_t& sizeA, size_t& sizeB) {
        size_t countA = 0, countB = 0;
        const std::vector<std::vector<uint64_t>> sk = {clusterMinhashSketch("ms_A.fa", k, s, countA),
                                                       clusterMinhashSketch("ms_B.fa", k, s, countB)};
        assert(countA == 2980 && countB == 4980);
        sizeA = sk[0].size(); sizeB = sk[1].size();
        const std::unordered_map<uint64_t, uint32_t> shared = countSharedSketchHashes(sk, 20000);
        assert(shared.size() == 1);
        const double overlap = static_cast<double>(shared.begin()->second) / static_cast<double>(std::min(sizeA, sizeB));
        return static_cast<double>(std::min(countA, countB)) * (1.0 - overlap);
    };
    // Is the pair (A, B) one node of the tree, one cluster of the clustering, under `threshold`?
    auto treeMerges = [&](unsigned threshold, unsigned s, bool sizeGiven) {
        const std::vector<TreeNode> tree = sizeGiven
            ? buildHierarchicalTree(abc, {threshold}, k, 1, 16, 100000, "ms_tree.tsv", s)
            : buildHierarchicalTree(abc, {threshold}, k, 1, 16, 100000, "ms_tree.tsv");
        assert(tree.size() == 3 || tree.size() == 4);
        if (tree.size() == 4) assert(!tree[3].isLeaf && tree[3].children.size() == 2 && tree[0].parentId == 3 && tree[1].parentId == 3);
        return tree.size() == 4;
    };
    auto clusterMerges = [&](unsigned threshold, unsigned s, bool sizeGiven, bool dispatcher) {
        const std::vector<std::string> reps = dispatcher
            ? (sizeGiven ? clusterReferences(abc, threshold, k, 1, 16, 100000, "ms_clusters.tsv", false, s)
                         : clusterReferences(abc, threshold, k, 1, 16, 100000, "ms_clusters.tsv"))
            : (sizeGiven ? clusterReferencesMinHash(abc, threshold, k, "ms_clusters.tsv", s)
                         : clusterReferencesMinHash(abc, threshold, k, "ms_clusters.tsv"));
        assert(reps.size() == 2 || reps.size() == 3);
        return reps.size() == 2;
    };

    std::vector<double> integerPart;
    for (unsigned s : {500u, 2000u, 4000u, 10000u}) {
        size_t sizeA = 0, sizeB = 0;
        const double est = estimate(s, sizeA, sizeB);
        assert(sizeA == std::min<size_t>(s, 2980) && sizeB == std::min<size_t>(s, 4980));   // sketched whole below s
        const unsigned lower = static_cast<unsigned>(std::floor(est)), upper = lower + 1;   // lower <= est < upper
        assert(treeMerges(upper, s, true) && !treeMerges(lower, s, true));
        assert(clusterMerges(upper, s, true, false) && !clusterMerges(lower, s, true, false));
        assert(clusterMerges(upper, s, true, true) && !clusterMerges(lower, s, true, true));
        if (s == MINHASH_SKETCH_SIZE) {                    // without a size: the default's estimate
            assert(treeMerges(upper, s, false) && !treeMerges(lower, s, false));
            assert(clusterMerges(upper, s, false, false) && !clusterMerges(lower, s, false, false));
            assert(clusterMerges(upper, s, false, true) && !clusterMerges(lower, s, false, true));
        }
        if (s <= 2000) assert(est > 1100 && est < 1300);
        if (s == 4000) assert(est > 550 && est < 650);
        if (s == 10000) assert(est == 0.0);
        integerPart.push_back(std::floor(est));
    }
    for (size_t i = 0; i < integerPart.size(); i++)
        for (size_t j = i + 1; j < integerPart.size(); j++) assert(integerPart[i] != integerPart[j]);

    // The default is untouched: the four genomes at three thresholds give the same
    // tree file and the same clusters.tsv without a size and with 2000 spelled out
    // (D joins A at the finest level, B joins them at the next), and another tree
    // with every genome sketched whole (A, B and D in one node at the finest level).
    const std::vector<std::string> abcd = {"ms_A.fa", "ms_B.fa", "ms_C.fa", "ms_D.fa"};
    const std::vector<unsigned> thresholds = {4000, 1500, 100};
    auto nodes = [](const std::vector<TreeNode>& tree) {
        std::string levels;
        for (const TreeNode& n : tree) if (!n.isLeaf) levels += std::to_string(n.level) + ":" + std::to_string(n.children.size()) + " ";
        return levels;
    };
    assert(nodes(buildHierarchicalTree(abcd, thresholds, k, 1, 16, 100000, "ms_tree_default.tsv")) == "2:2 1:2 ");
    assert(nodes(buildHierarchicalTree(abcd, thresholds, k, 1, 16, 100000, "ms_tree_2000.tsv", 2000)) == "2:2 1:2 ");
    assert(nodes(buildHierarchicalTree(abcd, thresholds, k, 1, 16, 100000, "ms_tree_10000.tsv", 10000)) == "2:3 ");
    assert(contents("ms_tree_default.tsv") == contents("ms_tree_2000.tsv"));
    assert(contents("ms_tree_default.tsv") != contents("ms_tree_10000.tsv"));
    assert(clusterReferencesMinHash(abcd, 1500, k, "ms_clusters_default.tsv") ==
           clusterReferencesMinHash(abcd, 1500, k, "ms_clusters_2000.tsv", 2000));
    assert(clusterReferences(abcd, 1500, k, 1, 16, 100000, "ms_clusters_dispatch.tsv").size() == 2);
    assert(contents("ms_clusters_default.tsv") == contents("ms_clusters_2000.tsv"));
    assert(contents("ms_clusters_default.tsv") == contents("ms_clusters_dispatch.tsv"));
    assert(contents("ms_clusters_default.tsv").find("ms_D") != std::string::npos);

    // The notice. What the two functions print is taken from std::cerr and given
    // back to it, so the log of the suite keeps their lines. C has fewer distinct
    // k-mers than A, and A, with exactly 2980, is not sketched whole at 2980. E
    // and F have 980 each, fewer than the default size, which says nothing of them.
    writeFasta("ms_E.fa", randDNA(1000, 604));
    writeFasta("ms_F.fa", randDNA(1000, 605));
    const std::vector<std::string> ef = {"ms_E.fa", "ms_F.fa"};
    auto printed = [&](const std::vector<std::string>& files, unsigned s, bool sizeGiven, bool tree) {
        std::ostringstream captured;
        std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
        if (tree && sizeGiven) buildHierarchicalTree(files, {100}, k, 1, 16, 100000, "ms_tree.tsv", s);
        else if (tree) buildHierarchicalTree(files, {100}, k, 1, 16, 100000, "ms_tree.tsv");
        else if (sizeGiven) clusterReferencesMinHash(files, 100, k, "ms_clusters.tsv", s);
        else clusterReferencesMinHash(files, 100, k, "ms_clusters.tsv");
        std::cerr.rdbuf(was);
        std::cerr << captured.str();
        return captured.str();
    };
    auto times = [](const std::string& text, const std::string& what) {
        size_t found = 0;
        for (size_t p = text.find(what); p != std::string::npos; p = text.find(what, p + 1)) ++found;
        return found;
    };
    auto notice = [](unsigned whole, unsigned of, unsigned s) {
        return "Warning: " + std::to_string(whole) + " of " + std::to_string(of) + " references have fewer than " +
               std::to_string(s) + " distinct k-mers and are sketched whole (--minhash-size)";
    };
    size_t positionsC = 0;
    assert(clusterMinhashSketch("ms_C.fa", k, 100000, positionsC).size() < 2980);
    for (bool tree : {true, false}) {
        assert(times(printed(abc, 500, true, tree), "sketched whole") == 0);        // every sketch is full
        assert(times(printed(abc, 2980, true, tree), notice(1, 3, 2980)) == 1);     // C
        assert(times(printed(abc, 2981, true, tree), notice(2, 3, 2981)) == 1);     // C and A
        const std::string all = printed(abc, 10000, true, tree);
        assert(times(all, notice(3, 3, 10000)) == 1 && times(all, "sketched whole") == 1);   // said once
        assert(times(printed(ef, 2000, false, tree), "sketched whole") == 0);       // the default size, not given
        assert(times(printed(ef, 2000, true, tree), "sketched whole") == 0);        // and spelled out
        assert(times(printed(ef, 2001, true, tree), notice(2, 2, 2001)) == 1);
        assert(times(printed(ef, 900, true, tree), "sketched whole") == 0);         // 980 each: full at 900
        assert(times(printed(ef, 1500, true, tree), notice(2, 2, 1500)) == 1);      // a size below the default
    }

    for (const char* f : {"ms_A.fa", "ms_B.fa", "ms_C.fa", "ms_D.fa", "ms_E.fa", "ms_F.fa", "ms_tree.tsv", "ms_clusters.tsv",
                          "ms_tree_default.tsv", "ms_tree_2000.tsv", "ms_tree_10000.tsv", "ms_clusters_default.tsv",
                          "ms_clusters_2000.tsv", "ms_clusters_dispatch.tsv"}) std::remove(f);
    std::cerr << "PASSED: Test MinHash sketch size\n";
}

// A tree build warns of references that are smaller than a threshold
// (smallReferencesWarning). A threshold is a number of k-mers and the estimate of a
// pair on one common sketch hash is the k-mer positions of its smaller genome less
// one part in the hashes of the smaller sketch, so a reference for which that is
// below a threshold is below it from every reference it shares one sketch hash
// with. A and C are unrelated genomes of 1000 bases, 980 k-mers of 21; B is
// unrelated but for its first 21 bases, which are A's: one k-mer in common of 980,
// and since a genome of fewer than 2000 distinct k-mers is sketched whole, one
// sketch hash of 980. The estimate of A and B is 979. Under a threshold of 980,
// which is their k-mer positions, they are one node and the build says once how
// many references are below each threshold; C shares no hash and stays alone.
// Under a threshold of 979 nothing merges and nothing is said: the stderr of the
// tree step is its one line, as for every set that holds no such reference. So
// the line is written exactly where the merge is made, and it is on stderr when
// the tree is made, before the tree file is written.
void testSmallReferencesWarning() {
    std::cerr << "START: Test the tree step warns of references smaller than a threshold... \t";
    const std::string what = "), a reference being taken at its k-mer positions less one part in the hashes of its MinHash "
                             "sketch, the most it is estimated at from another: at such a level a reference is merged with "
                             "every reference that shares one hash of its sketch, however little else the two share, so its "
                             "node need not be a group of relatives; thresholds below the smallest reference by more than "
                             "one part in the sketch size, or a tree given with --tree-file, avoid it";
    const std::vector<unsigned> validated = {1000000, 300000, 100000, 10000};
    const std::vector<size_t> full3(3, 2000), full4(4, 2000);                               // sketches of the default size
    // With 2000 hashes a reference is below a threshold up to one part in 1999 above it: 1000500 positions
    // are estimated at 999999.75 on one common hash and 1000501 at 1000000.7495.
    assert(smallReferencesWarning({5000000, 4600000, 1000501}, full3, validated).empty());
    assert(smallReferencesWarning({5000000, 4600000, 1000500}, full3, validated) ==
           "Warning: 1 of 3 references are smaller than a --tree threshold (1 below 1000000" + what);
    assert(smallReferencesWarning({5000000, 4600000, 1000000}, full3, validated) ==          // at a threshold is below it
           "Warning: 1 of 3 references are smaller than a --tree threshold (1 below 1000000" + what);
    assert(smallReferencesWarning({300150, 300151, 100000}, full3, validated) ==              // and at a finer one
           "Warning: 3 of 3 references are smaller than a --tree threshold (3 below 1000000, 2 below 300000, 1 below "
           "100000" + what);
    assert(smallReferencesWarning({987412, 190577, 4000000, 999999}, full4, validated) ==
           "Warning: 3 of 4 references are smaller than a --tree threshold (3 below 1000000, 1 below 300000" + what);
    assert(smallReferencesWarning({50, 5000, 1}, {50, 2000, 1}, validated) ==
           "Warning: 3 of 3 references are smaller than a --tree threshold (3 below 1000000, 3 below 300000, 3 below "
           "100000, 3 below 10000" + what);
    // The part is one in the hashes of the reference's own sketch: 10100 positions are below 10000 with a
    // sketch of 100 hashes (9999) and are not with one of 101 (10000) or of 2000 (10094.95).
    assert(smallReferencesWarning({10100, 5000000}, {100, 2000}, validated) ==
           "Warning: 1 of 2 references are smaller than a --tree threshold (1 below 1000000, 1 below 300000, 1 below "
           "100000, 1 below 10000" + what);
    assert(smallReferencesWarning({10100, 5000000}, {101, 2000}, validated) ==
           "Warning: 1 of 2 references are smaller than a --tree threshold (1 below 1000000, 1 below 300000, 1 below "
           "100000" + what);
    assert(smallReferencesWarning({10100, 5000000}, {2000, 2000}, {10000}).empty());
    // A sketch of one hash: every pair that shares it is estimated at 0, below every threshold but 0.
    assert(smallReferencesWarning({5000000, 5000000}, {1, 2000}, {300}) ==
           "Warning: 1 of 2 references are smaller than a --tree threshold (1 below 300" + what);
    // A reference without a k-mer shares no sketch hash with any other and is not one of them.
    assert(smallReferencesWarning({0, 5000000, 0}, {0, 2000, 0}, validated).empty());
    assert(smallReferencesWarning({0, 5000, 4600000}, {0, 2000, 2000}, validated) ==
           "Warning: 1 of 3 references are smaller than a --tree threshold (1 below 1000000, 1 below 300000, 1 below "
           "100000, 1 below 10000" + what);
    assert(smallReferencesWarning({50, 5000}, {50, 2000}, {100, 10000}) ==                    // in the order of the list
           "Warning: 2 of 2 references are smaller than a --tree threshold (1 below 100, 2 below 10000" + what);
    assert(smallReferencesWarning({50, 5000}, {50, 2000}, {}).empty() && smallReferencesWarning({}, {}, validated).empty());
    assert(smallReferencesWarning({50}, {50}, {0}).empty());                                 // nothing is below no k-mer
    // Neither a reference without a position nor one without a hash is counted, whatever the other number says:
    // not beside two references that are above every threshold, and not as the second one that a merge takes.
    assert(smallReferencesWarning({0, 50}, {5, 0}, validated).empty());
    assert(smallReferencesWarning({0, 50, 5000000, 4600000}, {5, 0, 2000, 2000}, validated).empty());
    assert(smallReferencesWarning({0, 5000}, {5, 2000}, validated).empty() && smallReferencesWarning({50, 5000}, {0, 2000}, validated).empty());
    // A merge takes two references that have a sketch hash each. Nothing is said of a single reference, however
    // small, nor of one whose only companions have no k-mer; with a second one it is said of the same numbers.
    assert(smallReferencesWarning({50}, {50}, validated).empty() && smallReferencesWarning({5000000}, {1}, {300}).empty());
    assert(smallReferencesWarning({0, 50, 0}, {0, 50, 0}, validated).empty());
    assert(smallReferencesWarning({0, 50, 5000000}, {0, 50, 2000}, {300}) ==
           "Warning: 1 of 3 references are smaller than a --tree threshold (1 below 300" + what);
    // A threshold that the list holds more than once is named once, where it comes first.
    assert(smallReferencesWarning({50, 5000}, {50, 2000}, {10000, 10000}) ==
           "Warning: 2 of 2 references are smaller than a --tree threshold (2 below 10000" + what);
    assert(smallReferencesWarning({50, 5000}, {50, 2000}, {10000, 100, 10000, 100, 100}) ==
           "Warning: 2 of 2 references are smaller than a --tree threshold (2 below 10000, 1 below 100" + what);

    const unsigned k = 21;
    const std::string a = randDNA(1000, 4711);
    writeFasta("sm_A.fa", a);
    // B: A's first k bases, then a base that is not A's next one, so that the two have one k-mer in common and
    // not two, then bases of its own.
    writeFasta("sm_B.fa", a.substr(0, k) + (a[k] == 'A' ? 'C' : 'A') + randDNA(1000 - k - 1, 4712));
    writeFasta("sm_C.fa", randDNA(1000, 4713));
    std::vector<std::string> refs = {"sm_A.fa", "sm_B.fa", "sm_C.fa"};
    // The tree's nodes as their members' names, and what the tree step wrote to stderr, given back to it. When
    // the tree is made, before its file is written: what stderr holds by then, and whether the file is there.
    std::string saidBeforeTree;
    bool fileBeforeTree = true;
    auto built = [&](const std::vector<unsigned>& thresholds, std::string& said) {
        std::ostringstream captured;
        std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
        std::remove("sm_tree.tsv");
        const std::vector<TreeNode> tree = buildHierarchicalTree(refs, thresholds, k, 1, 16, 100000, "sm_tree.tsv",
                                                                 MINHASH_SKETCH_SIZE, [&] {
            saidBeforeTree = captured.str();
            fileBeforeTree = fileExists("sm_tree.tsv");
        });
        std::cerr.rdbuf(was);
        std::cerr << captured.str();
        said = captured.str();
        std::string nodes;
        for (const TreeNode& n : tree) {
            if (n.isLeaf) continue;
            nodes += "(";
            for (unsigned c : n.children) nodes += tree[c].name + " ";
            nodes += ")";
        }
        return nodes;
    };
    std::string said;
    const std::string line = "Warning: 3 of 3 references are smaller than a --tree threshold (3 below 2000" + what + "\n";
    const std::string nodes = built({2000}, said);
    assert(nodes == "(sm_A sm_B )" || nodes == "(sm_B sm_A )");
    assert(said == line + "Hierarchical tree built: 3 leaves, 1 internal nodes, 1 levels\n");
    assert(saidBeforeTree == line && !fileBeforeTree && fileExists("sm_tree.tsv"));           // said before the tree is written
    assert(built({900}, said).empty());
    assert(said == "Hierarchical tree built: 3 leaves, 0 internal nodes, 1 levels\n");
    assert(!built({2000, 900}, said).empty());                                                // said once for the build
    assert(said == line + "Hierarchical tree built: 3 leaves, 1 internal nodes, 2 levels\n");
    assert(!built({2000, 990}, said).empty());                                                // with every threshold of the build
    assert(said == "Warning: 3 of 3 references are smaller than a --tree threshold (3 below 2000, 3 below 990" + what +
                   "\nHierarchical tree built: 3 leaves, 1 internal nodes, 2 levels\n");
    // The boundary is the merge's: at 980, the genomes' k-mer positions, A and B are estimated at 979 and are
    // one node, and the three are named; at 979 nothing merges and nothing is said.
    assert(!built({980}, said).empty());
    assert(said == "Warning: 3 of 3 references are smaller than a --tree threshold (3 below 980" + what +
                   "\nHierarchical tree built: 3 leaves, 1 internal nodes, 1 levels\n");
    assert(built({979}, said).empty());
    assert(said == "Hierarchical tree built: 3 leaves, 0 internal nodes, 1 levels\n");
    // A threshold given twice is two levels and one count in the line.
    assert(!built({2000, 2000}, said).empty());
    assert(said == line + "Hierarchical tree built: 3 leaves, 1 internal nodes, 2 levels\n");
    // One reference has none to be merged with: its tree step says nothing of its size, under any threshold.
    refs = {"sm_A.fa"};
    assert(built({2000}, said).empty());
    assert(said == "Hierarchical tree built: 1 leaves, 0 internal nodes, 1 levels\n");

    // The part is one in the hashes of the reference's own sketch, which the tree step hands over. R is 500
    // bases seven times over: 3480 k-mer positions and 500 distinct k-mers, so a sketch of 500 hashes. Q has
    // R's first k-mer and is unrelated otherwise: 3480 positions, a sketch of 2000 hashes, that k-mer's among
    // them. The pair is estimated at 3480 x (1 - 1/500) = 3473.04. Under a threshold of 3474 the two are one
    // node and R alone is named: Q, taken at 3480 x (1 - 1/2000) = 3478.26, is not below it. Under 3473
    // nothing merges and nothing is said.
    std::string r;
    for (int i = 0; i < 7; i++) r += randDNA(500, 4714);
    writeFasta("sm_R.fa", r);
    writeFasta("sm_Q.fa", r.substr(0, k) + (r[k] == 'A' ? 'C' : 'A') + randDNA(3500 - k - 1, 4715));
    refs = {"sm_R.fa", "sm_Q.fa"};
    assert(built({3474}, said) == "(sm_R sm_Q )" || built({3474}, said) == "(sm_Q sm_R )");
    assert(said == "Warning: 1 of 2 references are smaller than a --tree threshold (1 below 3474" + what +
                   "\nHierarchical tree built: 2 leaves, 1 internal nodes, 1 levels\n");
    assert(built({3473}, said).empty());
    assert(said == "Hierarchical tree built: 2 leaves, 0 internal nodes, 1 levels\n");

    for (const char* f : {"sm_A.fa", "sm_B.fa", "sm_C.fa", "sm_R.fa", "sm_Q.fa", "sm_tree.tsv"}) std::remove(f);
    std::cerr << "PASSED: Test the tree step warns of references smaller than a threshold\n";
}

// recordMinhashSize adds its line to a build_params.tsv and takes nothing from it:
// the file is the one writeTreeBuildParams wrote plus that line, and it loads to
// the same record.
void testRecordMinhashSize() {
    std::cerr << "START: Test recordMinhashSize... \t";
    const std::string path = treeBuildParamsPath(".");
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.groupSignatures = true;
    p.thresholds = "10000,1000,100"; p.bloomFilter = bloomFilterName(); p.nodeCarriers = 12; p.centralRepresentative = true;
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    writeTreeBuildParams(path, p);
    const std::string plain = contents(path);
    assert(plain.find("minhash") == std::string::npos);    // the file of a default build names no sketch size
    recordMinhashSize(path, 20000);
    assert(contents(path) == plain + "minhash_size\t20000\n");
    const TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.loaded && q.kmerLen == 81 && q.sketchnum == 500 && q.minMargin == 2 && q.strictMargin && q.groupSignatures);
    assert(q.thresholds == "10000,1000,100" && q.bloomFilter == bloomFilterName() && q.nodeCarriers == 12 && q.centralRepresentative);
    std::remove(path.c_str());
    std::cerr << "PASSED: Test recordMinhashSize\n";
}

// recordEntropyThreshold adds its line to a build_params.tsv and takes nothing from
// it; the threshold is written as shortestNumber gives it, a text that reads back
// as itself (a whole number of magnitude below 1e15 written out, zero as 0), and
// loadTreeBuildParams gives it back. A file without the line records none.
void testRecordEntropyThreshold() {
    std::cerr << "START: Test recordEntropyThreshold... \t";
    const std::string path = treeBuildParamsPath(".");
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.groupSignatures = true;
    p.thresholds = "10000,1000,100"; p.bloomFilter = bloomFilterName(); p.nodeCarriers = 12; p.centralRepresentative = true;
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    writeTreeBuildParams(path, p);
    const std::string plain = contents(path);
    assert(plain.find("entropy") == std::string::npos);     // the file of a default build names no threshold
    const TreeBuildParams none = loadTreeBuildParams(path);
    assert(none.loaded && !none.entropyRecorded);
    for (const auto& [threshold, text] : std::vector<std::pair<double, std::string>>{
             {0.8, "0.8"}, {0.9, "0.9"}, {0.9968, "0.9968"}, {0.0, "0"}, {-1.0, "-1"}, {0.1 + 0.2, "0.30000000000000004"},
             {1e-320, "1e-320"}, {0.65, "0.65"}, {1.0 / 3.0, "0.3333333333333333"}, {-10.0, "-10"}, {-100.0, "-100"},
             {-123456789012345.0, "-123456789012345"}, {-1e15, "-1e+15"}, {-1e300, "-1e+300"}, {-2.5, "-2.5"},
             {-0.0, "0"}}) {
        assert(shortestNumber(threshold) == text && std::strtod(text.c_str(), nullptr) == threshold);
        writeTreeBuildParams(path, p);
        recordEntropyThreshold(path, threshold);
        assert(contents(path) == plain + "entropy\t" + text + "\n");
        const TreeBuildParams q = loadTreeBuildParams(path);
        assert(q.entropyRecorded && q.entropyThreshold == threshold);
        assert(q.loaded && q.kmerLen == 81 && q.sketchnum == 500 && q.minMargin == 2 && q.strictMargin && q.groupSignatures);
        assert(q.thresholds == "10000,1000,100" && q.bloomFilter == bloomFilterName() && q.nodeCarriers == 12 && q.centralRepresentative);
    }
    // The numbers of a message, which no build records: a whole number of magnitude
    // below 1e15 is written out, where one digit of %g gives 1e+01 for 10.
    assert(shortestNumber(10.0) == "10" && shortestNumber(100.0) == "100" && shortestNumber(1.0) == "1");
    assert(shortestNumber(999999999999999.0) == "999999999999999" && shortestNumber(1e15) == "1e+15");
    assert(shortestNumber(1e300) == "1e+300" && shortestNumber(0.5) == "0.5" && shortestNumber(1e-5) == "1e-05");
    // With CRLF line endings the line is read as its number. A value that is not
    // the number as a build writes it records no threshold and stops nothing: text
    // that is no number, and text that strtod reads as one and shortestNumber never
    // gives (0.5 as a hexadecimal number, the 0 that 1e-999 is read as, 0.8 with a
    // digit more, a sign or a digit less, or its 17 digits, a zero with a sign, 10
    // with an exponent or a decimal point).
    { std::ofstream out(path); out << "kmer\t81\r\nentropy\t0.8\r\nstrict_margin\t1\r\n"; }
    TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.entropyRecorded && q.entropyThreshold == 0.8 && q.kmerLen == 81 && q.strictMargin);
    for (const char* bad : {"", "abc", "0.8x", "0.8 ", " 0.8", "nan", "inf", "-inf", "1e999", "0,8", "--1",
                            "0x1p-1", "1e-999", "0.80", "+0.8", ".8", "8e-1", "0.80000000000000004",
                            "-0", "-0.0", "1e+01", "-1e+01", "1e1", "10.0", "-1e+02"}) {
        { std::ofstream out(path); out << "kmer\t81\nentropy\t" << bad << "\nstrict_margin\t1\n"; }
        q = loadTreeBuildParams(path);
        assert(q.loaded && !q.entropyRecorded && q.kmerLen == 81 && q.strictMargin);
    }
    // Of two lines the later one counts, as for every key (a build writes one); a
    // later line that is no such number leaves the earlier one standing.
    { std::ofstream out(path); out << "kmer\t31\nentropy\t0.3\nkmer\t81\nentropy\t0.9\nstrict_margin\t1\n"; }
    q = loadTreeBuildParams(path);
    assert(q.entropyRecorded && q.entropyThreshold == 0.9 && q.kmerLen == 81 && q.strictMargin);
    { std::ofstream out(path); out << "kmer\t81\nentropy\t0.3\nentropy\t0.90\nstrict_margin\t1\n"; }
    q = loadTreeBuildParams(path);
    assert(q.entropyRecorded && q.entropyThreshold == 0.3 && q.kmerLen == 81 && q.strictMargin);
    std::remove(path.c_str());
    std::cerr << "PASSED: Test recordEntropyThreshold\n";
}

// recordRunMargin adds its line to a build_params.tsv and takes nothing from it: the
// file is the one writeTreeBuildParams wrote plus that line. The line is read back
// (TreeBuildParams::runMargin), with LF and with CRLF line endings; a file without
// it, that of a build without the option, loads to 0.
void testRecordRunMargin() {
    std::cerr << "START: Test recordRunMargin... \t";
    const std::string path = treeBuildParamsPath(".");
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.groupSignatures = true;
    p.thresholds = "10000,1000,100"; p.bloomFilter = bloomFilterName(); p.nodeCarriers = 12; p.centralRepresentative = true;
    p.runMargin = 9;                                        // not written by writeTreeBuildParams: the line is the option's
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    writeTreeBuildParams(path, p);
    const std::string plain = contents(path);
    assert(plain.find("run_margin") == std::string::npos);  // the file of a build without the option names no run margin
    assert(loadTreeBuildParams(path).loaded && loadTreeBuildParams(path).runMargin == 0);
    recordRunMargin(path, 5);
    assert(contents(path) == plain + "run_margin\t5\n");
    const TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.runMargin == 5);
    assert(q.loaded && q.kmerLen == 81 && q.sketchnum == 500 && q.minMargin == 2 && q.strictMargin && q.groupSignatures);
    assert(q.thresholds == "10000,1000,100" && q.bloomFilter == bloomFilterName() && q.nodeCarriers == 12 && q.centralRepresentative);
    { std::ofstream out(path, std::ios::binary); out << "kmer\t81\r\nrun_margin\t7\r\n"; }
    assert(loadTreeBuildParams(path).runMargin == 7 && loadTreeBuildParams(path).kmerLen == 81);
    std::remove(path.c_str());
    std::cerr << "PASSED: Test recordRunMargin\n";
}

// A build_params.tsv with CRLF line endings loads to the record of its LF copy:
// a carriage return before the line end is part of the line ending, for every
// key. Left in the value, it made `1\r`, `central\r` and `blocked\r` of 1,
// central and blocked: an index with such a file was read as one built without a
// strict margin, with the largest member as node representative and with another
// Bloom filter.
void testBuildParamsLineEndings() {
    std::cerr << "START: Test build params line endings... \t";
    const std::string path = treeBuildParamsPath(".");
    // Every field at another value than its default, so that a value that was not read shows.
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.maxHomopolymer = 6; p.circular = true;
    p.nodeCarriers = 12; p.centralRepresentative = true; p.groupSignatures = true; p.thresholds = "10000,1000,100";
    p.bloomFilter = bloomFilterName(); p.loaded = true;
    auto same = [](const TreeBuildParams& a, const TreeBuildParams& b) {
        return a.loaded == b.loaded && a.kmerLen == b.kmerLen && a.sketchnum == b.sketchnum && a.minMargin == b.minMargin &&
               a.strictMargin == b.strictMargin && a.maxHomopolymer == b.maxHomopolymer && a.circular == b.circular &&
               a.nodeCarriers == b.nodeCarriers && a.centralRepresentative == b.centralRepresentative &&
               a.groupSignatures == b.groupSignatures && a.thresholds == b.thresholds && a.bloomFilter == b.bloomFilter;
    };
    // The record of a file that holds `text`.
    auto loaded = [&](const std::string& text) {
        { std::ofstream out(path, std::ios::binary); out << text; }
        return loadTreeBuildParams(path);
    };
    writeTreeBuildParams(path, p);
    std::string lf, crlf;
    { std::ifstream in(path, std::ios::binary); lf.assign((std::istreambuf_iterator<char>(in)), {}); }
    for (const char c : lf) { if (c == '\n') crlf += '\r'; crlf += c; }
    assert(same(loaded(lf), p));
    assert(crlf.size() > lf.size() && same(loaded(crlf), p));
    // The last line without its line feed, with its carriage return and without.
    assert(same(loaded(crlf.substr(0, crlf.size() - 1)), p));
    assert(same(loaded(crlf.substr(0, crlf.size() - 2)), p));
    // Only the carriage return before the line end is the line ending: one more
    // before it, or one inside a value, is part of the value, as it was.
    assert(loaded("bloom_filter\tblocked\r\r\n").bloomFilter == "blocked\r");
    assert(loaded("tree\t10000,\r1000\r\n").thresholds == "10000,\r1000");
    assert(loaded("strict_margin\t1\r\n").strictMargin && !loaded("strict_margin\t1\r\r\n").strictMargin);
    std::remove(path.c_str());
    std::cerr << "PASSED: Test build params line endings\n";
}

// The format of a tree index (TREE_INDEX_FORMAT). build_params.tsv names it in an
// index_format line, a file without the line is format 1, and indexFormatDefect
// says which files keep this binary from reading the index: one that names a
// format it does not read, and one that is there and cannot be read. Without the
// check a querysketch reads an index of a later layout as far as it understands
// it and returns 0; with the value read as the file's other numbers are, 1.0, x
// and 4294967297 would all be format 1.
void testIndexFormat() {
    std::cerr << "START: Test index format... \t";
    assert(TREE_INDEX_FORMAT == 1);                        // the layout of every index built so far; the cases below are written for it
    const std::string path = treeBuildParamsPath(".");
    TreeBuildParams p;
    p.kmerLen = 81; p.sketchnum = 500; p.minMargin = 2; p.strictMargin = true; p.groupSignatures = true;
    p.thresholds = "10000,1000,100"; p.bloomFilter = bloomFilterName(); p.nodeCarriers = 12; p.centralRepresentative = true;
    auto contents = [](const std::string& f) { std::ifstream in(f); return std::string((std::istreambuf_iterator<char>(in)), {}); };
    // What the check says of the file writeTreeBuildParams writes with `lines` after it.
    auto defect = [&](const std::string& lines) {
        writeTreeBuildParams(path, p);
        { std::ofstream out(path, std::ios::app); out << lines; }
        return indexFormatDefect(path);
    };
    const std::string highest = "this binary reads index formats up to 1";

    // Format 1: no file (an index older than build_params.tsv), the file as a build
    // writes it, which has no such line, and the line with 1 in it.
    std::remove(path.c_str());
    assert(indexFormatDefect(path).empty());
    assert(defect("").empty());
    assert(contents(path).find("index_format") == std::string::npos);
    assert(defect("index_format\t1\n").empty());
    assert(defect("index_format\t01\n").empty());
    assert(defect("index_format\t000000000001\n").empty());                  // leading zeros: twelve characters, not a large number
    // Other keys are passed over, known or not: one that begins like this one, one
    // that ends like it, this one after a blank, and this one as another key's value.
    assert(defect("tree_file\tsome/dir/tree_index.tsv\nminhash_size\t20000\nlater_key\t2\nindex_format_note\t2\n").empty());
    assert(defect("old_index_format\t2\n index_format\t2\nnote\tindex_format\t2\n").empty());
    // Nor is it this key in capitals, with a blank for its tab, or alone on its line.
    assert(defect("Index_Format\t2\nINDEX_FORMAT\t2\nindex_format 2\nindex_format\n").empty());

    // A format above the one this binary reads. The answer begins with the value as
    // the file has it and names the highest format read. 4294967296 and 4294967297
    // are 0 and 1 in 32 bits, 18446744073709551617 is 1 in 64.
    for (const char* value : {"2", "3", "10", "0002", "4294967295", "4294967296", "4294967297", "18446744073709551617",
                              "99999999999999999999999999999999"})
        assert(defect(std::string("index_format\t") + value + "\n").find(std::string("index_format ") + value + ": " + highest) == 0);
    // The whole answer, once; and the line is read where it is the file's last
    // without a line end, and after empty lines.
    const std::string later = "index_format 2: " + highest + " (use the querysketch of the uniqsketch version that built the index)";
    assert(defect("index_format\t2\n") == later);
    assert(defect("index_format\t2") == later);
    assert(defect("\n\nindex_format\t2\n") == later);
    // And in a file longer than the check reads at a time (4096 bytes): with a read
    // ending before the line, inside it and after it, and with the line far beyond.
    defect("");
    const size_t built = contents(path).size();
    for (size_t before = 4096 - 17; before <= 4096 + 1; before++)             // the bytes of the file before the line
        assert(defect(std::string(before - built - 1, 'x') + "\nindex_format\t2\n") == later);
    assert(defect(std::string(3 * 4096, 'x') + "\nindex_format\t2\n") == later);
    // Not a plain positive integer: no digit that counts, or anything beside digits.
    for (const char* value : {"0", "00", "", "1.0", "x", "1x", "one", "+1", "-1", " 1", "1 ", "1e0", "0x1"}) {
        const std::string said = defect(std::string("index_format\t") + value + "\n");
        assert(said.find(std::string("index_format `") + value + "' is not a plain positive integer") == 0);
        assert(said.find(highest) != std::string::npos);
    }

    // A carriage return before the line end is part of the line ending, as for the
    // file's other keys: the line of a file with CRLF line endings is read as its
    // number, also where it is the last line and has lost its line feed, and in
    // the CRLF copy of a whole file.
    assert(defect("index_format\t1\r\n").empty());
    assert(defect("index_format\t2\r\n") == later);
    assert(defect("index_format\t2\r") == later);
    for (const char* value : {"1", "2"}) {
        writeTreeBuildParams(path, p);
        std::string crlf;
        for (const char c : contents(path) + "index_format\t" + value + "\n") { if (c == '\n') crlf += '\r'; crlf += c; }
        { std::ofstream out(path, std::ios::binary); out << crlf; }
        assert(indexFormatDefect(path) == (value[0] == '1' ? std::string() : later));
    }
    // Only that carriage return: one more before it, or one inside the value, is
    // part of the value, which is then not a number; nor is an empty value before it.
    const std::string notPlain = "' is not a plain positive integer (" + highest + "; damaged index?)";
    assert(defect("index_format\t2\r\r\n") == "index_format `2\\r" + notPlain);
    assert(defect("index_format\t1\r2\n") == "index_format `1\\r2" + notPlain);
    assert(defect("index_format\t\r\n") == "index_format `" + notPlain);
    // In such a value every byte that is not a printing ASCII character is shown as
    // an escape and a backslash is doubled: the value is printing ASCII whatever
    // the file holds. As it is in the file, a carriage return had a terminal write
    // the rest of the message over the file name and the value, and the bytes from
    // 0x80 on hold control characters of their own.
    assert(defect("index_format\t1\t2\n") == "index_format `1\\t2" + notPlain);
    const char controls[] = "index_format\t1\0002\x1b[2K\x7f\\r\n";       // 1, NUL, 2, ESC, [2K, DEL, a backslash, r
    assert(defect(std::string(controls, sizeof controls - 1)) == "index_format `1\\x002\\x1b[2K\\x7f\\\\r" + notPlain);
    assert(defect("index_format\t\xc3\xa9\x80\x9b\xff 1~\n") == "index_format `\\xc3\\xa9\\x80\\x9b\\xff 1~" + notPlain);

    // The key twice: every line is held to the rule, wherever it stands, and the
    // first that this binary does not read is the one named.
    assert(defect("index_format\t1\nindex_format\t1\n").empty());
    assert(defect("index_format\t1\nindex_format\t2\n").find("index_format 2: ") == 0);
    assert(defect("index_format\t2\nindex_format\t1\n").find("index_format 2: ") == 0);
    assert(defect("index_format\t1\nkmer\t81\nindex_format\tx\n").find("index_format `x' ") == 0);
    assert(defect("index_format\t3\nindex_format\t2\n").find("index_format 3: ") == 0);

    // A build_params.tsv that is there and cannot be read is refused, whatever it
    // holds, with the system's reason: taken as no file, it made an index of any
    // format one of format 1. A file without read permission, with the lines of a
    // build and with index_format 2 (root reads it all the same, and gets the
    // answer of the file); a link to nothing; and a directory in the file's place,
    // which opens and cannot be read.
    const std::string needed = "; the index's format is read from it";
    auto notOpened = [&](int why) { return std::string("the file is there and cannot be opened (") + std::strerror(why) + ")" + needed; };
    for (const std::string& lines : {std::string(), std::string("index_format\t2\n")}) {
        const std::string answer = defect(lines);
        assert(answer == (lines.empty() ? std::string() : later));
        chmod(path.c_str(), 0);
        const bool readable = static_cast<bool>(std::ifstream(path));
        const std::string unread = indexFormatDefect(path);
        chmod(path.c_str(), 0644);
        assert(unread == (readable ? answer : notOpened(EACCES)));
    }
    std::remove("ixf_link");
    assert(symlink("ixf_no_such_file", "ixf_link") == 0);
    assert(indexFormatDefect("ixf_link") == notOpened(ENOENT));
    std::remove("ixf_link");
    assert(indexFormatDefect(".") == std::string("the file cannot be read to its end (") + std::strerror(EISDIR) + ")" + needed);
    // A link to a file is that file. And no file is still format 1: no directory,
    // and a file where the directory is named.
    assert(defect("index_format\t2\n") == later);
    assert(symlink("build_params.tsv", "ixf_link") == 0);
    assert(indexFormatDefect("ixf_link") == later);
    std::remove("ixf_link");
    assert(indexFormatDefect(treeBuildParamsPath("ixf_no_such_directory")).empty());
    assert(indexFormatDefect(treeBuildParamsPath(path)).empty());

    // The writer, for the first layout after this one: the file is the one
    // writeTreeBuildParams wrote plus the line, it loads to the same record (the
    // line is not one loadTreeBuildParams reads), and this binary refuses it.
    writeTreeBuildParams(path, p);
    const std::string plain = contents(path);
    recordIndexFormat(path, 2);
    assert(contents(path) == plain + "index_format\t2\n");
    const TreeBuildParams q = loadTreeBuildParams(path);
    assert(q.loaded && q.kmerLen == 81 && q.sketchnum == 500 && q.minMargin == 2 && q.strictMargin && q.groupSignatures);
    assert(q.thresholds == "10000,1000,100" && q.bloomFilter == bloomFilterName() && q.nodeCarriers == 12 && q.centralRepresentative);
    assert(indexFormatDefect(path).find("index_format 2: " + highest) == 0);
    // Writer and check go by one constant: the line of this binary's own format
    // is read, that of the next is not.
    writeTreeBuildParams(path, p);
    recordIndexFormat(path, TREE_INDEX_FORMAT);
    assert(indexFormatDefect(path).empty());
    recordIndexFormat(path, TREE_INDEX_FORMAT + 1);
    assert(!indexFormatDefect(path).empty());
    // The line is appendIndexFormat's, which says whether it was written. Not
    // written: a file in a directory that is not there, a directory in the file's
    // place, and a file that opens and takes no byte, as one on a full disk
    // (/dev/full, where there is one), whose line is lost at the close.
    writeTreeBuildParams(path, p);
    assert(appendIndexFormat(path, 2) && contents(path) == plain + "index_format\t2\n");
    std::remove(path.c_str());
    const std::string noDir = treeBuildParamsPath("ixf_no_such_directory");
    assert(!appendIndexFormat(noDir, 2));
    assert(!appendIndexFormat(".", 2));
    struct stat full;
    if (stat("/dev/full", &full) == 0 && S_ISCHR(full.st_mode)) assert(!appendIndexFormat("/dev/full", 2));
    std::cerr << "PASSED: Test index format\n";
}

// Where the line was not written, recordIndexFormat ends the build: exit status 1
// and one line on stderr that names the file. Asked of a child process, whose
// end is not the suite's; what this process has yet to write is written first,
// so that the child does not write it again when it ends.
//
// main() runs this before every other test, while the process has one thread.
// The child of a process with more (the OpenMP team that a later test starts
// stays) ends without them, and a leak checker that looks at the child then
// (-fsanitize=address with detect_leaks=1, the CI's sanitizer job) cannot stop
// them: the runtimes of GCC 9.3 and 11.2 write "Running thread N was not
// suspended. False leaks are possible." to the child's stderr, which is then
// not the one line (that of g++ 7.3.1 does not), and what only those threads
// held may be counted as leaked, which changes the exit status.
void testRecordIndexFormatExit() {
    std::cerr << "START: Test recordIndexFormat exit... \t";
    const std::string noDir = treeBuildParamsPath("ixf_no_such_directory");
    assert(exitStatusOf([&] { recordIndexFormat(noDir, 2); }, "ixf_stderr.txt") == EXIT_FAILURE);
    std::ifstream said("ixf_stderr.txt");
    assert(std::string((std::istreambuf_iterator<char>(said)), {}) ==
           "Error: could not write the index's format (index_format) to " + noDir + "\n");
    std::remove("ixf_stderr.txt");
    std::cerr << "PASSED: Test recordIndexFormat exit\n";
}

// A request for memory that fails ends a build or a comparison with one line and
// exit status 1 (MemoryUtil.hpp), where it ended them with an abort, "terminate
// called after throwing an instance of 'std::bad_alloc'" and exit status 134. Each
// ending is taken in a child process (exitStatusOf), so main() runs this test
// before any that leaves an OpenMP team behind, as it does the one above.
//
// First the general ending, std::terminate's handler once a tool has called
// endOnMemoryFailure: std::bad_alloc that nothing catches, thrown on the calling
// thread, thrown by the four threads of an OpenMP region at once (no exception can
// leave a region, and the region is where most requests are made), and
// std::length_error beside it. What the tool takes back is taken back once, before
// the line, and the line is written once. Another exception is not an ending for
// want of memory: it goes on to the handler that was there before the tool's, and
// the process ends by a signal, as before. Then endForMemory called
// by four threads at once, as the threads of a comparison call it for their
// filters: one line. Then the two requests of a build that name themselves, in a
// process that may have 768 MB of address space (left out where that limit cannot
// be had, addressSpaceCanBeLimited): the carriage counter of 3000000000 distinct k-mers,
// 131072 MB, and a filter of 4294967295 bits for each of a million k-mers; the
// filter of the repeated k-mers of a level, which the level scan asks for and names
// itself. Last the requests that are not made through operator new, in the same
// 768 MB: the buffers of the files' reader (GzInput, which asks for them as zlib's
// gzread did, and the line calls them zlib's) behind a GzLineReader, which end the
// run with their name and size where the line reader took "out of memory" for a
// defect of the file; the same buffers under kseq, where kseq_read gave -3 and the
// readers took the file to have ended; and a string of kseq that has to grow, where
// kseq wrote through the null pointer realloc gave it. The last two are
// std::bad_alloc now and get the general line (vendor/kseq_gz.h).
//
// Then the exception that std::terminate's handler is not given in hand
// (terminateForMemory): one that is still on its way when std::terminate is
// called, which is what the code of a region does with an exception that cannot
// leave it once it has destroyed what was alive there, and how a request refused
// inside the parallel loop of sampleGenomes ended a tree build by an abort with
// nothing taken back. Here a destructor calls std::terminate on the way of the
// exception (EndsOnTheWay), which is the same to the handler and which every
// compiler does alike; and a region does it (inRegionPastADestructor). The
// exception is thrown by operator new's handler, as operator new calls it, and,
// under the limit, by the requests that call it: operator new, a Bloom filter, a
// string of kseq. Each ends the run with the general line. What is not a refusal
// is still not one: another exception on the same way, and a std::terminate
// without any exception on a thread that was refused before.
//
// Last the files' reader that is refused its record of a file it is to open, which
// gives no file: a GzLineReader, with nothing left, ends the run with the file's
// name where it read the file as one without a line; kseq_init given no file and
// ENOMEM is std::bad_alloc, and given no file for another reason it is the reader
// of a file without a record that it was.
//
// And uncompressedSize, which sizes a filter or a batch by a reference before the
// reference is read, of a gzip file whose trailer it does not take: one in two
// members, the second empty, as bgzip ends its files. Refused the memory to open or
// to count that file with, it gave the file's compressed bytes and nothing was
// said. Each of its three requests that are no exception is refused in a child
// that has used up 64 MB, and each ends the run: the C library's for the stream,
// with nothing left (the general line); the reader's for its record of the file,
// with nothing left but what a stream gives back when it is closed; the reader's
// for its buffers, with nothing left but that, the record of a file it has opened
// and 2 MB, which hold the megabyte the function reads into and not the reader's
// three (the lines of a line reader). What is no refusal is the size it was: a
// stream or a file of the reader's that cannot be opened because the process may
// open no more files, and a member that zlib cannot inflate.
static void memoryTakenBack() { std::cerr << "taken back\n"; }
static void memoryTakenBackInVain() { endForMemory("what the take-back asked for"); }

// What addressSpaceUsedUp leaves. The C library keeps freed blocks of up to 1032
// bytes in lists of their exact size (its per-thread cache) and gives them to no
// request of another size, so a block that this process freed before it forked can
// still be had by a request of that very size: the record of a stream, the
// reader's record of a file. Every such size is asked for until nothing comes.
static void exactSizesUsedUp() {
    static void* volatile kept;         // volatile: the requests are made whether their blocks are used or not
    for (size_t size = 1032; size >= 24; size -= 16)
        while ((kept = std::malloc(size)) != nullptr) {}
}

// std::terminate, called while an exception is on its way: by the destructor of an
// object the exception passes, when a handler further up has made the runtime
// unwind towards it.
struct EndsOnTheWay {
    ~EndsOnTheWay() {
        if (std::uncaught_exceptions() > 0) std::terminate();
    }
};

// The same in a region, as the loop of sampleGenomes has it: an object with a
// destructor alive across a call of `fails`, in a function of its own that the
// compiler puts into the body of the region, which is its one caller. Its
// destructor is run by code of the region, and since the exception cannot go on
// from there that code calls std::terminate (GCC; a compiler that ends the run
// before it destroys anything has the exception in hand, and the ending is the
// same). The region is reached through a pointer the compiler cannot see through:
// one that sees nothing but a region in a try block drops the handler, and with no
// handler anywhere the runtime does not unwind.
static volatile int regionObjectsEnded = 0;
struct AliveInRegion {
    ~AliveInRegion() { regionObjectsEnded = regionObjectsEnded + 1; }
};
static void pastADestructor(const std::function<void()>& fails) {
    AliveInRegion alive;
    fails();
}
static void inRegionPastADestructor(const std::function<void()>& fails) {
    #pragma omp parallel num_threads(1)
    { pastADestructor(fails); }
}
static void (*volatile regionPastADestructor)(const std::function<void()>&) = inRegionPastADestructor;

void testNoMemoryEnding() {
    std::cerr << "START: Test a request for memory that fails ends the run with one line... \t";
    const std::string err = "mem_stderr.txt";
    auto said = [&] {
        std::ifstream in(err);
        return std::string((std::istreambuf_iterator<char>(in)), {});
    };
    const std::string general = "taken back\nError: not enough memory for the test; nothing would need less\n";
    auto handled = [&](const std::function<void()>& fails) {
        return exitStatusOf([&] {
            endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
            fails();
        }, err);
    };

    assert(megabytes(0) == "0 MB" && megabytes(1) == "1 MB" && megabytes(size_t(1) << 20) == "1 MB");
    assert(megabytes((size_t(1) << 20) + 1) == "2 MB" && megabytes(size_t(32) << 30) == "32768 MB");
    assert(CarriageCounter::bytesFor(0) == 32 && CarriageCounter::bytesFor(1) == 32 && CarriageCounter::bytesFor(2) == 64);
    assert(CarriageCounter::bytesFor(1038819878) == size_t(32) << 30);         // 300 genomes of 300 species
    assert(CarriageCounter::bytesFor(size_t(1) << 30) == size_t(32) << 30 && CarriageCounter::bytesFor((size_t(1) << 30) + 1) == size_t(64) << 30);

    assert(handled([] { throw std::bad_alloc(); }) == EXIT_FAILURE && said() == general);
    // The status is taken outside the assert: a #pragma among the arguments of a macro is not portable.
    const int inRegion = handled([] {
        #pragma omp parallel num_threads(4)
        { throw std::bad_alloc(); }
    });
    assert(inRegion == EXIT_FAILURE && said() == general);
    assert(handled([] { throw std::length_error("a container that long"); }) == EXIT_FAILURE && said() == general);
    assert(handled([] { throw std::runtime_error("not a request for memory"); }) == -1);
    assert(said().find("not enough memory") == std::string::npos && said().find("taken back") == std::string::npos);
    // It is handed to the handler that was there before the tool's. The runtime's, here: stderr holds what it
    // holds when the same exception ends a process that has no handler of a tool (the exception's name and
    // what() from a libstdc++ that is built to say them, nothing from one that is not).
    const std::string withTheTools = said();
    assert(exitStatusOf([] { throw std::runtime_error("not a request for memory"); }, err) == -1);
    assert(said() == withTheTools);
    // And a handler of the test's own, set before the tool's, which says that it was called.
    const int handedOn = exitStatusOf([] {
        std::set_terminate([] {
            std::cerr << "the handler before\n";
            std::abort();
        });
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        throw std::runtime_error("not a request for memory");
    }, err);
    assert(handedOn == -1 && said() == "the handler before\n");
    // Without the handler a std::bad_alloc that nothing catches is the abort it was.
    assert(exitStatusOf([] { throw std::bad_alloc(); }, err) == -1 && said().find("not enough memory") == std::string::npos);

    const int named = handled([] {
        #pragma omp parallel num_threads(4)
        { endForMemory("a thing that is named; a smaller one needs less"); }
    });
    assert(named == EXIT_FAILURE);
    assert(said() == "taken back\nError: not enough memory for a thing that is named; a smaller one needs less\n");
    // A request that fails in what the tool takes back brings the thread that is ending the run to endForMemory
    // a second time. That is an abort and not a wait for its own end: the child has set an alarm, and it is not
    // the alarm that ends it. No line is written, the take-back being called before the line.
    const int twice = endingSignalOf([] {
        alarm(10);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBackInVain);
        throw std::bad_alloc();
    }, err);
    assert(twice == SIGABRT && said().find("not enough memory") == std::string::npos);

    const int counter = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        makeCarriageCounter(3000000000);
    }, err);
    const bool limited = addressSpaceCanBeLimited();
    assert(counter == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited ||
           said() == "Error: not enough memory for the count of the genomes that hold each k-mer, which carried node "
                     "signatures need (131072 MB: 16 counters of 16 bits for each of 3000000000 distinct k-mers, rounded "
                     "up to a power of two); --node-carriers=0 builds without it and without those signatures, and fewer "
                     "references need less\n");
    UniqSketchConfig level;
    level.bits = 4294967295u;
    level.dbfSize = 1000000;
    level.levelLabel = "Tree level 2";
    assert(filterOfBuild(level, "distinct", level.dbfSize) ==
           "the Bloom filter of the distinct k-mers of tree level 2 (512000000 MB: 4294967295 bits, -b, for each of 1000000 "
           "k-mers); fewer bits per element (-b) or fewer references need less");
    level.levelLabel.clear();
    level.bits = 128;
    assert(filterOfBuild(level, "repeated", 3) == "the Bloom filter of the repeated k-mers (1 MB: 128 bits, -b, for each of 3 "
                                                  "k-mers); fewer bits per element (-b) or fewer references need less");
    const int filter = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        BloomFilter none = filterOrEnd<BloomFilter>(size_t(4294967295u) * 1000000, 5, 81, "a filter that is named");
        (void)none;
    }, err);
    assert(filter == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || said() == "Error: not enough memory for a filter that is named\n");
    // A filter the process has room for is the filter: the same bits as one constructed.
    BloomFilter made = filterOrEnd<BloomFilter>(100000, 5, 21, "a small filter"), plain(100000, 5, 21);
    assert(made.sizeBytes() == plain.sizeBytes() && made.getHashNum() == 5 && made.getKmerSize() == 21);
    assert(std::equal(made.getFilter(), made.getFilter() + made.sizeBytes(), plain.getFilter()));

    // The level scan asks for the filter of the repeated k-mers itself, first of all, and names it.
    writeFasta("mem_ref.fa", randDNA(300, 7171));
    const int repeated = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        UniqSketchConfig scan;
        scan.kmerLen = 21;
        scan.bits = 128;
        scan.sbfSize = size_t(1) << 36;
        scan.levelLabel = "Tree level 1";
        BloomFilter distinct(1024, scan.nhash1, scan.kmerLen);
        identifyGroupUniqKmersCarried(scan, {{"mem_ref.fa"}}, distinct, nullptr, 0);
    }, err);
    assert(repeated == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited ||
           said() == "taken back\nError: not enough memory for the Bloom filter of the repeated k-mers of tree level 1 "
                     "(1048576 MB: 128 bits, -b, for each of 68719476736 k-mers); fewer bits per element (-b) or fewer "
                     "references need less\n");

    // GzInput behind a GzLineReader: buffers of 256 MB and of twice that, which the process has no room for. The
    // line reader gave "out of memory" as the file's error, which scanFasta wrote as "(truncated or corrupt file?)".
    const int reader = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        GzLineReader lines("mem_ref.fa", 256u << 20);
        std::string line;
        lines.getline(line);
        _exit(lines.failed() ? 97 : 96);
    }, err);
    assert(reader == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || said() == "taken back\nError: not enough memory for zlib's buffers for reading mem_ref.fa "
                                 "(786432 kB), in the test; nothing would need less\n");
    // GzInput under kseq, with the same buffers: kseq_read gave -3, "error reading stream", and a reader that loops
    // while records come took the file to have ended.
    const int kseqZlib = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        GzInput* fp = GzInput::open("mem_ref.fa");
        if (!fp) _exit(98);
        fp->buffer(256u << 20);
        kseq_t* record = kseq_init(fp);
        _exit(kseq_read(record) == -3 ? 97 : 96);
    }, err);
    assert(kseqZlib == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || said() == general);
    // kseq's own requests: a string of 512 MB that has to take one more line asks realloc for 1024 MB. kseq
    // wrote the line through the null pointer it got. The 512 MB are asked for and not written to.
    const int kseqGrows = exitStatusOf([] {
        if (!addressSpaceLimited(768)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        GzInput* fp = GzInput::open("mem_ref.fa");
        kstring_t text;
        text.l = text.m = size_t(512) << 20;
        text.s = static_cast<char*>(std::malloc(text.m));
        if (!fp || !text.s) _exit(98);
        kseq_checked::ks_getuntil2(kseq_checked::ks_init(fp), KS_SEP_LINE, &text, nullptr, 1);
        _exit(97);
    }, err);
    assert(kseqGrows == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || said() == general);
    // kseq's first requests, with nothing left. Every block from 1 MB down to `least` bytes that the process can
    // have is taken and not written to; then kseq asks for its record (calloc, with not 16 bytes to be had) or
    // for the 16 kB of its stream's buffer (malloc, with not 4 kB to be had). kseq wrote through the null pointer.
    // The ending asks for nothing itself: the take-back's line and the tool's are written, the status is 1.
    for (const size_t least : {size_t(16), size_t(4096)}) {
        const int usedUp = exitStatusOf([least] {
            if (!addressSpaceLimited(64)) _exit(CHECK_LEFT_OUT);
            endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
            GzInput* fp = GzInput::open("mem_ref.fa");
            if (!fp) _exit(98);
            if (!addressSpaceUsedUp(64, least)) _exit(98);
            kseq_init(fp);
            _exit(97);
        }, err);
        assert(usedUp == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
        assert(!limited || said() == general);
    }

    // The exception that is on its way and not in hand when std::terminate is called. The run ended by an abort,
    // "terminate called without an active exception", with nothing taken back. A handler further up is what
    // makes the runtime unwind; it throws the exception on, should it come there.
    auto onItsWay = [&](const std::function<void()>& fails, size_t megabytes = 0) {
        return waitStatusOf([&] {
            if (megabytes && !addressSpaceLimited(megabytes)) _exit(CHECK_LEFT_OUT);
            endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
            try {
                EndsOnTheWay ends;
                fails();
            } catch (...) {
                throw;
            }
            _exit(97);
        }, err);
    };
    auto exited = [](int status, int with) { return WIFEXITED(status) && WEXITSTATUS(status) == with; };
    auto aborted = [](int status) { return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT; };
    // Thrown by operator new's handler, as operator new calls it when it is refused.
    auto refusedByHandler = [] {
        if (const std::new_handler handler = std::get_new_handler()) handler();
    };
    assert(exited(onItsWay(refusedByHandler), EXIT_FAILURE) && said() == general);
    // And in a region, past an object with a destructor.
    const int inRegionOnItsWay = waitStatusOf([&] {
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        try {
            regionPastADestructor(refusedByHandler);
        } catch (...) {
            throw;
        }
        _exit(97);
    }, err);
    assert(exited(inRegionOnItsWay, EXIT_FAILURE) && said() == general);
    // Another exception on the same way is no refusal: the abort it was, nothing taken back.
    assert(aborted(onItsWay([] { throw std::runtime_error("not a request for memory"); })));
    assert(said().find("not enough memory") == std::string::npos && said().find("taken back") == std::string::npos);
    // Neither is a std::terminate that has no exception at all, on a thread that was refused before and went on.
    const int noException = waitStatusOf([&] {
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        try {
            refusedByHandler();
        } catch (const std::bad_alloc&) {
        }
        std::terminate();
    }, err);
    assert(aborted(noException) && said().find("not enough memory") == std::string::npos);
    // The requests that call the handler, each refused by the limit: operator new, the Bloom filter (the
    // blocked one asks posix_memalign and throws itself), and kseq, whose string of 512 MB asks realloc.
    const int byNew = onItsWay([] {
        static void* volatile kept;
        kept = ::operator new(size_t(2) << 30);
    }, 768);
    assert(limited ? exited(byNew, EXIT_FAILURE) && said() == general : exited(byNew, CHECK_LEFT_OUT));
    const int byFilter = onItsWay([] {
        BloomFilter none(size_t(4294967295u) * 1000000, 5, 81);
        (void)none;
    }, 768);
    assert(limited ? exited(byFilter, EXIT_FAILURE) && said() == general : exited(byFilter, CHECK_LEFT_OUT));
    const int byKseq = onItsWay([] {
        GzInput* fp = GzInput::open("mem_ref.fa");
        kstring_t text;
        text.l = text.m = size_t(512) << 20;
        text.s = static_cast<char*>(std::malloc(text.m));
        if (!fp || !text.s) _exit(98);
        kseq_checked::ks_getuntil2(kseq_checked::ks_init(fp), KS_SEP_LINE, &text, nullptr, 1);
    }, 768);
    assert(limited ? exited(byKseq, EXIT_FAILURE) && said() == general : exited(byKseq, CHECK_LEFT_OUT));

    // The reader refused its record of the file it is to open: GzInput::open gives no file and errno is ENOMEM.
    // With nothing left, that is the first request of a GzLineReader, which read the file as one without a line.
    const int unopened = exitStatusOf([] {
        if (!addressSpaceLimited(64)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        const std::string path = "mem_ref.fa";
        if (!addressSpaceUsedUp(64, 16)) _exit(98);
        GzLineReader lines(path);
        _exit(lines ? 97 : 96);
    }, err);
    assert(unopened == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || said() == "taken back\nError: not enough memory for zlib to open mem_ref.fa, in the test; nothing "
                                 "would need less\n");
    // kseq is given the file by its reader. No file and ENOMEM, as GzInput::open leaves them: std::bad_alloc, the
    // general line. No file for any other reason is the reader's to tell: kseq reads no record from it.
    const int noFile = handled([] {
        errno = ENOMEM;
        kseq_init(nullptr);
        _exit(97);
    });
    assert(noFile == EXIT_FAILURE && said() == general);
    const int notOpened = handled([] {
        GzInput* fp = GzInput::open("mem_no_such_file.fa");
        if (fp || errno == ENOMEM) _exit(98);
        kseq_t* record = kseq_init(fp);
        _exit(kseq_read(record) < 0 ? 0 : 97);
    });
    assert(notOpened == 0 && said().empty());
    // So it is with a line reader: a path that cannot be opened is a reader without a file, which gives no
    // line and no error, and the run goes on.
    const int lineNotOpened = handled([] {
        GzLineReader lines("mem_no_such_file.fa");
        std::string line;
        _exit(!lines && !lines.getline(line) && !lines.failed() ? 0 : 97);
    });
    assert(lineNotOpened == 0 && said().empty());

    // uncompressedSize of a gzip file in two members, the second empty: its last four bytes state 0, which is
    // not taken, and the file is counted through GzInput. With room for it the count is its text.
    const std::string members = "mem_members.fa.gz", membersText = ">seq\n" + randDNA(300, 7171) + "\n";
    {
        gzFile z = gzopen(members.c_str(), "wb");
        assert(z && gzwrite(z, membersText.data(), static_cast<unsigned>(membersText.size())) == static_cast<int>(membersText.size()));
        assert(gzclose(z) == Z_OK);
        const char emptyMember[20] = {0x1f, static_cast<char>(0x8b), 8, 0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        std::ofstream more(members, std::ios::binary | std::ios::app);
        more.write(emptyMember, sizeof emptyMember);
    }
    struct stat membersFile;
    assert(stat(members.c_str(), &membersFile) == 0);
    const size_t membersBytes = static_cast<size_t>(membersFile.st_size);
    assert(membersBytes > 20 && membersBytes < membersText.size() && uncompressedSize(members) == membersText.size());
    // So it is with an errno that an earlier request has left at ENOMEM: the file is opened, and counted.
    const int staleErrno = handled([&] {
        errno = ENOMEM;
        _exit(uncompressedSize(members) == membersText.size() ? 0 : 97);
    });
    assert(staleErrno == 0 && said().empty());
    // The function's three requests, each refused in turn with the address space used up: the C library's
    // record of the stream the first and the last bytes are read through, the reader's record of the file
    // (GzInput::open), and the reader's buffers at the first read. Each has its line, after the take-back
    // (the reader's two keep the words they had while zlib made those requests), and each case below leaves
    // the function what the request before it needs and no more. Which request the function's run reaches
    // before one is refused depends on the heap the toolchain leaves it (the suite's own allocations, the
    // C++ library's): with g++ 7.3.1 and GCC 10.5 each case ends with the line of its request. While zlib
    // made the last two requests it was so with GCC 11.2 as well, and with Clang (11.1 here, 18 on the CI)
    // the third ended with the first's line, the stream's record being refused there before the buffers
    // were asked for; those two compilers have not run the case since. So every case takes any of the three
    // lines, and what each holds is that a refusal inside the function ends the run with one of its lines,
    // after the take-back, and not with the size it gave before (its compressed bytes, exit 96) or a count (97).
    const std::string zlibOpen = "taken back\nError: not enough memory for zlib to open mem_members.fa.gz, in the test; "
                                 "nothing would need less\n";
    const std::string zlibBuffers = "taken back\nError: not enough memory for zlib's buffers for reading mem_members.fa.gz "
                                    "(3072 kB), in the test; nothing would need less\n";
    auto sizingEnded = [&] {
        const std::string line = said();
        return line == general || line == zlibOpen || line == zlibBuffers;
    };
    // With nothing left that is the function's first request. The stream was one that is not open, the file
    // one that is not gzip, and its size its compressed bytes.
    const int unsizedStream = exitStatusOf([&] {
        if (!addressSpaceLimited(64)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        if (!addressSpaceUsedUp(64, 16)) _exit(98);
        exactSizesUsedUp();
        _exit(uncompressedSize(members) == membersBytes ? 97 : 96);
    }, err);
    assert(unsizedStream == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || sizingEnded());
    // The reader refused its record of the file. A stream that is open while the rest is used up, and closed then,
    // gives back what the function's stream takes, and no more: GzInput::open is the next to ask.
    const int unsizedOpen = exitStatusOf([&] {
        std::ifstream held(members, std::ios::binary);
        if (!addressSpaceLimited(64)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        if (!held.is_open() || !addressSpaceUsedUp(64, 16)) _exit(98);
        exactSizesUsedUp();
        held.close();
        _exit(uncompressedSize(members) == membersBytes ? 97 : 96);
    }, err);
    assert(unsizedOpen == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || sizingEnded());
    // The reader refused its buffers, a megabyte and two, at the first read. Given back before the call: a stream,
    // a file the reader has opened and not read, and 2 MB, in which the function has its own megabyte to read into
    // and the reader has not its three. Nothing was counted, and the size was the compressed bytes again.
    const int unsizedRead = exitStatusOf([&] {
        std::ifstream held(members, std::ios::binary);
        GzInput* const opened = GzInput::open(members.c_str());
        void* const megabytes = std::malloc(size_t(2) << 20);
        if (!addressSpaceLimited(64)) _exit(CHECK_LEFT_OUT);
        endOnMemoryFailure("the test; nothing would need less", memoryTakenBack);
        if (!held.is_open() || !opened || !megabytes || !addressSpaceUsedUp(64, 16)) _exit(98);
        exactSizesUsedUp();
        held.close();
        GzInput::close(opened);
        std::free(megabytes);
        _exit(uncompressedSize(members) == membersBytes ? 97 : 96);
    }, err);
    assert(unsizedRead == (limited ? EXIT_FAILURE : CHECK_LEFT_OUT));
    assert(!limited || sizingEnded());
    // What is not a refusal is the size it was, and the run goes on. A process that may open no more files:
    // the stream is not opened, and with one more to open, the reader's file is not (too many open files, both).
    for (const int more : {0, 1}) {
        const int noMoreFiles = handled([&members, membersBytes, more] {
            const int next = dup(STDERR_FILENO);
            struct rlimit files;
            if (next < 0 || close(next) != 0 || getrlimit(RLIMIT_NOFILE, &files) != 0) _exit(98);
            files.rlim_cur = static_cast<rlim_t>(next + more);
            if (setrlimit(RLIMIT_NOFILE, &files) != 0) _exit(98);
            _exit(uncompressedSize(members) == membersBytes ? 0 : 97);
        });
        assert(noMoreFiles == 0 && said().empty());
    }
    // And a member that zlib cannot inflate: an error of the file's, at the first read as well.
    {
        std::ofstream broken("mem_broken.fa.gz", std::ios::binary);
        broken << "\x1f\x8b\x08" << std::string(64, '\x55') << std::string(4, '\0');
    }
    const int notInflated = handled([] { _exit(uncompressedSize("mem_broken.fa.gz") == 71 ? 0 : 97); });
    assert(notInflated == 0 && said().empty());
    std::remove("mem_broken.fa.gz");
    std::remove(members.c_str());

    // With room for them the readers are the readers: the record of the file, by both.
    {
        GzLineReader lines("mem_ref.fa");
        std::string header, sequence, line;
        lines.getline(header);
        while (lines.getline(line)) sequence += line;
        GzInput* fp = GzInput::open("mem_ref.fa");
        kseq_t* record = kseq_init(fp);
        assert(!lines.failed() && header == ">seq" && sequence == randDNA(300, 7171));
        assert(kseq_read(record) == 300 && sequence == record->seq.s && std::string(record->name.s) == "seq");
        assert(kseq_read(record) == -1);
        kseq_destroy(record);
        GzInput::close(fp);
    }
    std::remove("mem_ref.fa");

    std::remove(err.c_str());
    std::cerr << "PASSED: Test a request for memory that fails ends the run with one line"
              << (limited ? "" : " (the requests under a limit of address space were left out)") << "\n";
}

// What a build that ends for want of memory takes back (leaveNoPartialIndex,
// MemoryUtil.hpp): the sketch under -o, when a query would read it as a whole index
// and it is not one. Each state the sketch can be in when the ending comes, with
// what main() tells the ending as the build goes (buildMayWrite once it may write,
// the flag once a tree build has made its tree), and what the ending says: std::cerr
// is taken for the call and given back. Then what is under -o and is not this
// build's to remove, or cannot be removed: a symbolic link, of which the name
// goes and the file stays, as the line now says; and a sketch in a directory that
// cannot be written, of which the ending said nothing. (A file the build reads is
// not among them: an -o that names one is refused before the build may write,
// sketchFileDefect, which uniqsketchtest holds.)
void testLeaveNoPartialIndex() {
    std::cerr << "START: Test what a build that ends for want of memory takes back... \t";
    const std::string sketch = "pi_sketch.tsv", dir = "pi_outdir";
    auto there = [](const std::string& path) {
        struct stat st;
        return lstat(path.c_str(), &st) == 0;
    };
    auto put = [](const std::string& path, const std::string& text) {
        std::ofstream out(path);
        out << text;
    };
    auto setTime = [](const std::string& path, time_t when) {
        struct utimbuf times;
        times.actime = times.modtime = when;
        const bool set = utime(path.c_str(), &times) == 0;
        assert(set);
        (void)set;
    };
    auto ending = [] {
        std::ostringstream captured;
        std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
        leaveNoPartialIndex();
        std::cerr.rdbuf(was);
        return captured.str();
    };
    const std::string flat = "uniqsketch: removed pi_sketch.tsv (-o): the build ended before the sketch was whole\n";
    const std::string tree = "uniqsketch: removed pi_sketch.tsv (-o): the tree this build made in pi_outdir (-f) is not a "
                             "whole index, and a query given that directory with this sketch would have read the two as "
                             "one\n";
    std::remove(sketch.c_str());
    buildOutputs() = BuildOutputs();

    // Before the build may write, the ending knows no sketch: what is there stays, whatever the flag.
    put(sketch, "of another run\n");
    buildOutputs().treeMade = true;
    assert(ending().empty() && there(sketch));
    buildOutputs().treeMade = false;

    // A flat build makes no tree. An earlier sketch that it has not touched is a whole index and stays.
    put(sketch, "earlier\n");
    buildMayWrite(sketch, dir);
    assert(buildOutputs().sketch == sketch && buildOutputs().outdir == dir && buildOutputs().sketchWasThere);
    assert(ending().empty() && there(sketch));
    // The earlier sketch written again, as far as the build came (another size): removed.
    put(sketch, "half of a new sketch\n");
    assert(ending() == flat && !there(sketch));
    // No sketch before, one begun: removed.
    buildMayWrite(sketch, dir);
    assert(!buildOutputs().sketchWasThere);
    put(sketch, "begun\n");
    assert(ending() == flat && !there(sketch));
    // No sketch before and none begun: nothing to remove, nothing said.
    buildMayWrite(sketch, dir);
    assert(ending().empty() && !there(sketch));
    // Written again with the size it had, at another time: removed. The times are set, not waited for.
    put(sketch, "earlier\n");
    setTime(sketch, 1700000000);
    buildMayWrite(sketch, dir);
    put(sketch, "EARLIER\n");
    setTime(sketch, 1700000001);
    assert(ending() == flat && !there(sketch));

    // A tree build that has made its tree: an earlier leaf sketch that it has not touched is removed, since
    // beside the new tree a query would read it as an index, and the line names the tree's directory.
    put(sketch, "earlier\n");
    buildMayWrite(sketch, dir);
    buildOutputs().treeMade = true;
    assert(ending() == tree && !there(sketch));
    // Its own leaf sketch, written after the tree and before the sketches that follow it: removed as well.
    buildMayWrite(sketch, dir);
    buildOutputs().treeMade = true;
    put(sketch, "this build's\n");
    assert(ending() == tree && !there(sketch));
    // A tree build before its tree has touched nothing: the earlier index is whole and its sketch stays. The
    // flag is put down when a build begins.
    put(sketch, "earlier\n");
    buildOutputs().treeMade = true;
    buildMayWrite(sketch, dir);
    assert(!buildOutputs().treeMade && ending().empty() && there(sketch));
    std::remove(sketch.c_str());

    // What is under -o and is not a regular file stays, tree or no tree: /dev/null, a directory.
    for (const bool made : {false, true}) {
        buildMayWrite("/dev/null", dir);
        buildOutputs().treeMade = made;
        assert(ending().empty() && there("/dev/null"));
        const int madeDir = mkdir("pi_dir", 0777);
        assert(madeDir == 0);
        (void)madeDir;
        buildMayWrite("pi_dir", dir);
        buildOutputs().treeMade = made;
        assert(ending().empty() && there("pi_dir"));
        rmdir("pi_dir");
    }

    // A symbolic link under -o: the name is removed and the file it named stays, as the earlier sketch it was or
    // with as much of the new one as the build wrote through the link. The line said "removed" and no more.
    const std::string target = "pi_target.tsv";
    auto bytes = [](const std::string& path) {
        std::ifstream in(path);
        return std::string((std::istreambuf_iterator<char>(in)), {});
    };
    auto linkTo = [&](const std::string& to) {
        const int linked = symlink(to.c_str(), sketch.c_str());
        assert(linked == 0);
        (void)linked;
    };
    put(target, "earlier\n");
    linkTo(target);
    buildMayWrite(sketch, dir);
    buildOutputs().treeMade = true;
    assert(ending() == "uniqsketch: removed pi_sketch.tsv (-o), a symbolic link, and not the file it named: the tree this "
                       "build made in pi_outdir (-f) is not a whole index, and a query given that directory with that "
                       "file, which stays, would read the two as one\n");
    assert(!there(sketch) && bytes(target) == "earlier\n");
    linkTo(target);
    buildMayWrite(sketch, dir);
    put(sketch, "half of a new sketch\n");
    assert(ending() == "uniqsketch: removed pi_sketch.tsv (-o), a symbolic link, and not the file it named: the build "
                       "ended before the sketch was whole, and that file, which stays, holds as much of it as was written\n");
    assert(!there(sketch) && bytes(target) == "half of a new sketch\n");
    std::remove(target.c_str());
    // A link that names nothing is no sketch: it stays, tree or no tree.
    linkTo("pi_no_such_file.tsv");
    buildMayWrite(sketch, dir);
    buildOutputs().treeMade = true;
    assert(ending().empty() && there(sketch));
    std::remove(sketch.c_str());

    // A removal that fails is said, with the reason, and that the sketch is still there: the directory it is
    // in cannot be written. Nothing was said. (Left out for the superuser, who can write it.)
    if (geteuid() != 0) {
        const std::string locked = "pi_locked", inside = locked + "/sketch.tsv", why = std::strerror(EACCES);
        chmod(locked.c_str(), 0777);                // what a run that ended in here has left: a directory that
        std::remove(inside.c_str());                // cannot be written, which no later run could make again
        rmdir(locked.c_str());
        const int made = mkdir(locked.c_str(), 0777);
        assert(made == 0);
        (void)made;
        put(inside, "earlier\n");
        chmod(locked.c_str(), 0555);
        buildMayWrite(inside, dir);
        buildOutputs().treeMade = true;
        assert(ending() == "uniqsketch: could not remove pi_locked/sketch.tsv (-o), " + why + ": the tree this build made in "
                           "pi_outdir (-f) is not a whole index, and a query given that directory with this sketch, which "
                           "is still there, would read the two as one\n");
        assert(bytes(inside) == "earlier\n");
        buildMayWrite(inside, dir);
        put(inside, "half of a new sketch\n");
        assert(ending() == "uniqsketch: could not remove pi_locked/sketch.tsv (-o), " + why + ": the build ended before the "
                           "sketch was whole, and this sketch, which is still there, holds as much of it as was written\n");
        assert(there(inside));
        chmod(locked.c_str(), 0777);
        std::remove(inside.c_str());
        rmdir(locked.c_str());
    }

    buildOutputs() = BuildOutputs();
    std::cerr << "PASSED: Test what a build that ends for want of memory takes back\n";
}

// The carried pool of a node of two (checkRefCarried). A k-mer of the
// representative that genomes outside the node carry enters the pool when at least
// half the members carry it, the representative included, and at least one member
// besides it. For a node of two, half the members is the representative alone, and
// without the second condition its private sequence with a carrier outside would
// become node signatures (the plasmid k-mers of a two-leaf node that a gut
// metagenome without Escherichia hit; see checkRefCarried).
//
// R is the representative, M is R without [100, 250), B is unrelated sequence
// followed by R's [100, 400), C is unrelated. Of R's 1180 k-mers the 280 starting
// in [100, 380) are carried by B, so they are no plain candidates. M carries those
// starting in [250, 380) and none of those starting in [100, 250), which reach
// into the deletion. With one outside carrier allowed the pool is the 130 that M
// carries too, and not the 150 that R alone holds in the node; with none allowed
// there is no pool.
void testCarriedPoolNodeOfTwo() {
    std::cerr << "START: Test carried pool of a node of two... \t";
    const unsigned k = 21;
    std::string r = randDNA(1200, 6161);
    // The junction of the deletion must not recreate a k-mer of R that overlapped
    // the deleted region by one base, so the bases on either side are made to differ.
    for (auto [i, j] : {std::pair<int, int>{99, 249}, {100, 250}})
        if (r[i] == r[j]) r[j] = (r[j] == 'A') ? 'C' : 'A';
    writeFasta("two_R.fa", r);
    writeFasta("two_M.fa", r.substr(0, 100) + r.substr(250));
    writeFasta("two_B.fa", randDNA(1200, 7272) + r.substr(100, 300));
    writeFasta("two_C.fa", randDNA(1200, 8383));
    const std::vector<std::string> refs = {"two_R.fa", "two_M.fa", "two_B.fa", "two_C.fa"};
    const std::vector<std::vector<std::string>> groups = {{refs[0], refs[1]}, {refs[2]}, {refs[3]}};

    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    cfg.threads = 4;
    cfg.numRef = groups.size();
    size_t total = 0;
    getCardinality(total, cfg.dbfSize, cfg.sbfSize, cfg.kmerLen, cfg.threads, refs);
    assert(resolveBloomSizes(total, cfg.dbfSize, cfg.sbfSize));
    CarriageCounter cc(cfg.dbfSize);
    countCarriage(cfg, refs, cc);
    auto carriage = [&](size_t pos) {
        const std::string kmer = r.substr(pos, k);
        ntHashIterator itr(kmer, CarriageCounter::HASHES, k);
        return cc.count(*itr);
    };
    assert(carriage(50) == 2 && carriage(700) == 2);        // R and M
    assert(carriage(150) == 2 && carriage(240) == 2);       // R and B: no member besides R
    assert(carriage(250) == 3 && carriage(379) == 3);       // R, M and B

    // The node's two candidate files with `cap` outside carriers allowed: the number
    // of plain candidates and the positions of the carried ones.
    auto scan = [&](const std::string& dir, unsigned cap, size_t& plain) {
        UniqSketchConfig lvl = cfg;
        lvl.outdir = dir;
        lvl.refstat = dir + "/db_uniq_count.tsv";
        mkdir(dir.c_str(), 0777);
        BloomFilter dbf(lvl.m1(), lvl.nhash1, lvl.kmerLen);
        identifyGroupUniqKmersCarried(lvl, groups, dbf, &cc, cap);
        CandidateSet cand, carried;
        const bool candOk = readCandidates(candidatePath(dir, refs[0]), cand);
        assert(candOk);
        plain = cand.total;
        std::vector<uint32_t> pool;
        const std::string carriedPath = carriedCandidatePath(candidatePath(dir, refs[0]));
        if (fileExists(carriedPath)) {
            const bool carriedOk = readCandidates(carriedPath, carried);
            assert(carriedOk && carried.runs.size() == 1);
            pool = carried.runs[0].pos;
        }
        const int removed = system(("rm -rf " + dir).c_str());
        assert(removed == 0);
        return pool;
    };
    size_t plain = 0;
    std::vector<uint32_t> expected(130);
    std::iota(expected.begin(), expected.end(), 250u);
    assert(scan("two_cap1", 1, plain) == expected);
    assert(plain == 900);                                   // 1180 less the 280 that B carries
    assert(scan("two_cap0", 0, plain).empty());
    assert(plain == 900);

    for (const std::string& f : refs) std::remove(f.c_str());
    std::cerr << "PASSED: Test carried pool of a node of two\n";
}

// A carriage count at the counter's ceiling is not a count. The counter holds the
// number of genomes that contain a k-mer in 16 bits and stops at 65535, so a count
// that reads 65535 says that many genomes or more, and no k-mer enters a carried
// pool on it (carriedByFewOutside). Taken for 65535 it passed "at most cap genomes
// outside the node" for every node of 65535 - cap members or more, 65485 at the
// default cap of 50: in an index of more than 65535 references such a node took the
// k-mers that more genomes hold than the counter counts, whatever the number
// outside it.
//
// No index of that size is built here. The rule is asked at that boundary; then the
// two scans that apply it are given a counter in which k-mers have been counted up
// to the ceiling, with a cap that puts a node of two or three members at the same
// boundary (65535 - 2 = 65533, 65535 - 3 = 65532). The node of two is that of the
// test above: of R's k-mers that B carries outside the node, M carries those
// starting in [250, 380), three genomes each. The ten starting in [250, 260) are
// counted up to 65535 and the ten in [260, 270) up to 65534.
void testSaturatedCarriage() {
    std::cerr << "START: Test a carriage count at the counter's ceiling is not a count... \t";
    const unsigned k = 21;
    const unsigned ceiling = CarriageCounter::SATURATED;
    assert(ceiling == 65535);

    // The rule, for a node of 65485 members and for one of 65484, at the default cap.
    const unsigned half = 32743, cap = 50;
    assert(carriedByFewOutside(65484, 65534, half, cap));                  // 50 genomes outside
    assert(!carriedByFewOutside(65483, 65534, half, cap));                 // 51
    assert(!carriedByFewOutside(65485, ceiling, half, cap));               // 65535 or more: not "50 outside"
    assert(!carriedByFewOutside(65535, ceiling, half, cap));               // and not "none outside"
    assert(!carriedByFewOutside(65485, ceiling, half, 4000000000u));       // whatever the cap
    assert(!carriedByFewOutside(65484, ceiling, half, cap));               // 51 at the least, as before
    assert(carriageUncounted(65485, ceiling, half, cap) && carriageUncounted(65535, ceiling, half, cap));
    assert(!carriageUncounted(65484, ceiling, half, cap));                 // the cap keeps it out, not the ceiling
    assert(!carriageUncounted(65484, 65534, half, cap) && !carriageUncounted(65483, 65534, half, cap));
    assert(!carriageUncounted(100, ceiling, half, 4000000000u));           // too few of the members hold it
    // Below the ceiling the rule is the one it was: half the members, no more than the cap outside, and a count
    // below the members' (a genome's seen filter took the k-mer for one already counted) admits nothing.
    assert(carriedByFewOutside(3, 4, 3, 1) && carriedByFewOutside(3, 3, 3, 0));
    assert(!carriedByFewOutside(2, 3, 3, 1) && !carriedByFewOutside(3, 5, 3, 1) && !carriedByFewOutside(3, 2, 3, 1));

    std::string r = randDNA(1200, 6161);                                   // the genomes of the test above
    for (auto [i, j] : {std::pair<int, int>{99, 249}, {100, 250}})
        if (r[i] == r[j]) r[j] = (r[j] == 'A') ? 'C' : 'A';
    writeFasta("sat_R.fa", r);
    writeFasta("sat_M.fa", r.substr(0, 100) + r.substr(250));
    writeFasta("sat_B.fa", randDNA(1200, 7272) + r.substr(100, 300));
    writeFasta("sat_C.fa", randDNA(1200, 8383));
    const std::vector<std::string> refs = {"sat_R.fa", "sat_M.fa", "sat_B.fa", "sat_C.fa"};
    const std::vector<std::vector<std::string>> groups = {{refs[0], refs[1]}, {refs[2]}, {refs[3]}};

    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    cfg.threads = 4;
    cfg.numRef = groups.size();
    size_t total = 0;
    getCardinality(total, cfg.dbfSize, cfg.sbfSize, cfg.kmerLen, cfg.threads, refs);
    assert(resolveBloomSizes(total, cfg.dbfSize, cfg.sbfSize));
    CarriageCounter cc(cfg.dbfSize);
    assert(cc.bytes() == CarriageCounter::bytesFor(cfg.dbfSize));
    countCarriage(cfg, refs, cc);
    // The hash values of R's k-mer at `pos`, as the scans have them.
    auto hashes = [&](size_t pos) {
        const std::string kmer = r.substr(pos, k);
        ntHashIterator itr(kmer, std::max<unsigned>(cfg.nhash2, CarriageCounter::HASHES), k);
        return std::vector<uint64_t>(*itr, *itr + std::max<unsigned>(cfg.nhash2, CarriageCounter::HASHES));
    };
    auto carriage = [&](size_t pos) { return cc.count(hashes(pos).data()); };
    assert(carriage(250) == 3 && carriage(269) == 3 && carriage(379) == 3);

    // The counter: 65534 genomes are a count, the next one is the ceiling, and it stays there.
    for (size_t pos = 250; pos < 270; pos++) {
        const std::vector<uint64_t> h = hashes(pos);
        for (unsigned genome = 3; genome < 65534; genome++) cc.add(h.data());
        assert(cc.count(h.data()) == 65534);
        if (pos >= 260) continue;
        cc.add(h.data());
        assert(cc.count(h.data()) == ceiling);
        for (unsigned more = 0; more < 5000; more++) cc.add(h.data());
        assert(cc.count(h.data()) == ceiling);
    }
    assert(carriage(259) == ceiling && carriage(260) == 65534 && carriage(270) == 3 && carriage(249) == 2);

    // The level scan (identifyGroupUniqKmersCarried, checkRefCarried) with `cap` outside carriers allowed: the
    // positions of the node's carried candidates, and what the scan says, taken from std::cerr and given back
    // to it. The scan's line is for the k-mers that the ceiling alone kept out.
    auto scan = [&](const std::string& dir, unsigned allowed, std::string& said) {
        UniqSketchConfig lvl = cfg;
        lvl.outdir = dir;
        lvl.refstat = dir + "/db_uniq_count.tsv";
        mkdir(dir.c_str(), 0777);
        BloomFilter dbf(lvl.m1(), lvl.nhash1, lvl.kmerLen);
        std::ostringstream captured;
        std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
        identifyGroupUniqKmersCarried(lvl, groups, dbf, &cc, allowed);
        std::cerr.rdbuf(was);
        std::cerr << captured.str();
        said = captured.str();
        CandidateSet cand, carried;
        const bool candOk = readCandidates(candidatePath(dir, refs[0]), cand);
        assert(candOk && cand.total == 900);                    // 1180 less the 280 that B carries, whatever the cap
        std::vector<uint32_t> pool;
        const std::string carriedPath = carriedCandidatePath(candidatePath(dir, refs[0]));
        if (fileExists(carriedPath)) {
            const bool carriedOk = readCandidates(carriedPath, carried);
            assert(carriedOk && carried.runs.size() == 1);
            pool = carried.runs[0].pos;
        }
        const int removed = system(("rm -rf " + dir).c_str());
        assert(removed == 0);
        return pool;
    };
    auto from = [](uint32_t first, uint32_t end) {
        std::vector<uint32_t> positions(end - first);
        std::iota(positions.begin(), positions.end(), first);
        return positions;
    };
    const std::string line = "Node carriers: 10 k-mer(s) of 1 node(s) are held by 65535 genomes or more, where the count of "
                             "the genomes that hold a k-mer stops; how many of them are outside the node is not known, so "
                             "the k-mers are left out of its carried pool\n";
    std::string said;
    // 65533 allowed outside a node of two: the count of 65534 is 65532 outside and is taken; the ceiling would be
    // 65533 and is not. The ten k-mers are named.
    assert(scan("sat_boundary", 65533, said) == from(260, 380));
    assert(said.find(line) != std::string::npos && said.find(line) == said.rfind(line));
    // 65532 allowed: the ceiling is above the cap as the number it reads, the pool is the same and nothing is
    // said, as in every index without a node of 65535 - cap members.
    assert(scan("sat_below", 65532, said) == from(260, 380));
    assert(said.find("genomes or more") == std::string::npos);
    assert(scan("sat_cap1", 1, said) == from(270, 380));
    assert(said.find("genomes or more") == std::string::npos);

    // Three nodes in one level, two of them with k-mers at the ceiling: the line gives the k-mers of both and
    // the number of nodes that have any, which is not the number of nodes of the level. A second and a third
    // pair are made as R and M are, and one genome outside them holds of each what B holds of R. In a counter
    // of their own, wide enough that no two k-mers of the test share four counters, the ten k-mers starting in
    // [250, 260) are counted up to the ceiling for the first and the second pair and to 65534 for the third,
    // whose pool is therefore whole. The scan is run with the three nodes in one batch and in a batch each.
    {
        auto pairOf = [&](uint64_t seed, const std::string& rep, const std::string& member) {
            std::string g = randDNA(1200, seed);
            for (auto [i, j] : {std::pair<int, int>{99, 249}, {100, 250}})
                if (g[i] == g[j]) g[j] = (g[j] == 'A') ? 'C' : 'A';
            writeFasta(rep, g);
            writeFasta(member, g.substr(0, 100) + g.substr(250));
            return g;
        };
        const std::string r2 = pairOf(9494, "sat_R2.fa", "sat_M2.fa"), r3 = pairOf(5151, "sat_R3.fa", "sat_M3.fa");
        writeFasta("sat_B2.fa", randDNA(1200, 2727) + r2.substr(100, 300) + r3.substr(100, 300));
        const std::vector<std::string> all = {refs[0], refs[1], "sat_R2.fa", "sat_M2.fa", "sat_R3.fa", "sat_M3.fa",
                                              refs[2], "sat_B2.fa", refs[3]};
        const std::vector<std::vector<std::string>> three = {{all[0], all[1]}, {all[2], all[3]}, {all[4], all[5]},
                                                             {all[6]}, {all[7]}, {all[8]}};
        UniqSketchConfig lvl = cfg;
        lvl.numRef = three.size();
        size_t kmers = 0;
        getCardinality(kmers, lvl.dbfSize, lvl.sbfSize, lvl.kmerLen, lvl.threads, all);
        assert(resolveBloomSizes(kmers, lvl.dbfSize, lvl.sbfSize));
        CarriageCounter wide(size_t(1) << 18);
        countCarriage(lvl, all, wide);
        auto countUp = [&](const std::string& genome, unsigned to) {
            for (size_t pos = 250; pos < 260; pos++) {
                const std::string kmer = genome.substr(pos, k);
                ntHashIterator itr(kmer, CarriageCounter::HASHES, k);
                assert(wide.count(*itr) == 3);
                for (unsigned held = 3; held < to; held++) wide.add(*itr);
                assert(wide.count(*itr) == to);
            }
        };
        countUp(r, ceiling);
        countUp(r2, ceiling);
        countUp(r3, 65534);
        const std::string both = "Node carriers: 20 k-mer(s) of 2 node(s) are held by 65535 genomes or more, where the "
                                 "count of the genomes that hold a k-mer stops; how many of them are outside the node "
                                 "is not known, so the k-mers are left out of its carried pool\n";
        for (const size_t budget : {size_t(150) * 1000 * 1000, size_t(1)}) {
            lvl.outdir = "sat_three";
            lvl.refstat = lvl.outdir + "/db_uniq_count.tsv";
            mkdir(lvl.outdir.c_str(), 0777);
            BloomFilter dbf(lvl.m1(), lvl.nhash1, lvl.kmerLen);
            std::ostringstream captured;
            std::streambuf* const was = std::cerr.rdbuf(captured.rdbuf());
            identifyGroupUniqKmersCarried(lvl, three, dbf, &wide, 65533, nullptr, nullptr, nullptr, budget);
            std::cerr.rdbuf(was);
            std::cerr << captured.str();
            said = captured.str();
            assert(said.find(both) != std::string::npos && said.find(both) == said.rfind(both));
            assert(said.find("Node carriers: ") == said.rfind("Node carriers: "));           // and no other count
            auto pool = [&](const std::string& rep) {
                CandidateSet carried;
                const bool carriedOk = readCandidates(carriedCandidatePath(candidatePath(lvl.outdir, rep)), carried);
                assert(carriedOk && carried.runs.size() == 1);
                return carried.runs[0].pos;
            };
            assert(pool(all[0]) == from(260, 380) && pool(all[2]) == from(260, 380) && pool(all[4]) == from(250, 380));
            const int removed = system("rm -rf sat_three");
            assert(removed == 0);
        }
        for (const char* f : {"sat_R2.fa", "sat_M2.fa", "sat_R3.fa", "sat_M3.fa", "sat_B2.fa"}) std::remove(f);
    }

    // The choice of a representative (chooseNodeRepresentative) on the samples of a node of three, 65532 allowed
    // outside it. The three members hold the same four sampled k-mers, all of them in other groups as well, so
    // no member has a node-unique k-mer and the choice is by the carried pool: 4 x 64 candidates, above the
    // floor of 200, when the four are counted, and none, so no choice, when their count is the ceiling.
    {
        UniqSketchConfig choice = cfg;
        choice.sketchnum = 5000;
        BloomFilter solid(size_t(1) << 16, choice.nhash2, k);
        const std::vector<std::string> trio = {"sat_m0", "sat_m1", "sat_m2"};
        auto sampled = [&](size_t first) {
            GenomeSamples samples;
            std::vector<uint64_t> sample;
            for (size_t pos = first; pos < first + 4; pos++) {
                const std::vector<uint64_t> h = hashes(pos);
                solid.insert(h.data());
                sample.push_back(h[0]);
            }
            std::sort(sample.begin(), sample.end());
            for (const std::string& member : trio) samples.byPath.emplace(member, sample);
            return samples;
        };
        assert(sampled(250).scale() == 64.0);
        const RepresentativeChoice counted = chooseNodeRepresentative(choice, trio, sampled(260), solid, &cc, 65532);
        assert(counted.decided && counted.rule == RepresentativeChoice::Rule::Fill);
        assert(counted.poolUnique == 0 && counted.poolCarried == 256 && counted.fill == 256);
        const RepresentativeChoice atCeiling = chooseNodeRepresentative(choice, trio, sampled(250), solid, &cc, 65532);
        assert(!atCeiling.decided && atCeiling.rule == RepresentativeChoice::Rule::None);
    }

    for (const std::string& f : refs) std::remove(f.c_str());
    std::cerr << "PASSED: Test a carriage count at the counter's ceiling is not a count\n";
}

// findCarriers lists the carriers of a signature in leaf order, whatever order the
// genome scans end in. The scans run side by side, a genome a thread, and the lists
// go into the index (the last column but one of sketch_group.tsv), which is the same
// file on any number of threads. Three k-mers of A are carried by a genome of
// 400 kb and by one of 600 bases listed after it. The scans are given four threads
// here, so the short genome's is over long before the long one's, and every list
// still names the long genome first. OMP_DYNAMIC is set aside for the three runs:
// with it the runtime sizes the team by the machine's load, and on a busy machine
// the four threads asked for are one. In a suite built without OpenMP, and under
// OMP_THREAD_LIMIT=1, the scans end in leaf order and the test cannot tell.
void testCarrierListOrder() {
    std::cerr << "START: Test carrier lists are in leaf order, not in the order the scans end... \t";
    const unsigned k = 21;
    const std::string a = randDNA(1200, 4242);
    const std::string locus = a.substr(340, 120);
    writeFasta("ord_A.fa", a);
    writeFasta("ord_long.fa", locus + randDNA(400000, 2323));
    writeFasta("ord_short.fa", randDNA(480, 1313) + locus);
    const std::vector<std::string> refs = {"ord_A.fa", "ord_long.fa", "ord_short.fa"};
    UniqSketchConfig cfg;
    cfg.kmerLen = k;
    std::vector<GroupSignature> sigs;
    for (size_t pos : {350u, 390u, 430u}) {
        GroupSignature s;
        s.seq = get_canonical(a.substr(pos, k)); s.refId = 0; s.refName = "A";
        s.contig = "seq"; s.pos = static_cast<unsigned>(pos); s.node = "N";
        sigs.push_back(s);
    }
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads(), savedDynamic = omp_get_dynamic();
    omp_set_dynamic(0);
    omp_set_num_threads(4);
#endif
    for (int round = 0; round < 3; round++) {
        for (GroupSignature& s : sigs) s.carriers.clear();
        findCarriers(cfg, sigs, refs);
        for (const GroupSignature& s : sigs) assert(s.carriers == std::vector<unsigned>({1, 2}));
    }
#ifdef _OPENMP
    omp_set_num_threads(savedThreads);
    omp_set_dynamic(savedDynamic);
#endif
    for (const std::string& f : refs) std::remove(f.c_str());
    std::cerr << "PASSED: Test carrier lists are in leaf order, not in the order the scans end\n";
}

// --cluster --exact (clusterReferencesExact, which no suite called): two references
// are one cluster when the one listed later has fewer than `threshold` k-mers that
// the one listed earlier lacks, and clusters join through any such pair. The count
// is taken that way round only, so the list order is part of the rule, recorded
// here as it is:
//   A, then Ain (a part of A)       Ain has no k-mer of its own: one cluster from
//                                   a threshold of 1 up
//   B, then Bsub (B with four       84 k-mers of Bsub are not in B (21 over each
//   substitutions), then Bsub2      substitution) and 84 of Bsub2 not in Bsub, 168
//   (Bsub with four more)           not in B: three clusters at 84, one at 85,
//                                   Bsub2 joining B through Bsub
//   Cin (a part of C), then C       C has 500 k-mers that Cin lacks: two clusters
//                                   up to 500 and one at 501, though Cin has no
//                                   k-mer of its own; with C listed first they
//                                   are one from 1 up
//   D                               unrelated, alone
//   AD (a part of A and a part      1480 k-mers that A lacks and 1480 that D
//   of D, two records)              lacks, none that the two together lack: alone
//                                   at every threshold. A count is taken against
//                                   one reference, in a filter emptied for it; a
//                                   filter that kept the references a thread had
//                                   before would join AD to D from 1 up
//   E (two blocks), then F (E's     F has 2000 k-mers that E lacks, and E and F
//   second block and one of its     are still one cluster from 1 up: G has no
//   own), G (the block they         k-mer that either lacks, H none that E lacks,
//   share), H (a part of E's        and F joins the cluster that E, G and H have
//   first block)                    become by then. H is the last of the list
//                                   and has to be counted like the others
// A cluster is named after its member with the most k-mers, the first of them in
// list order when several have as many. The thresholds stay below the k-mers of the
// shortest reference (980): a reference with fewer k-mers than the threshold
// joins every reference listed before it. The pairs are counted side by side, a
// reference a thread, and the unions are made as the counts come in: the clusters
// and their representatives are the same on 1, 2, 4 and 8 threads. The cluster ids
// and the order of the rows in clusters.tsv follow the unions and are not compared.
void testClusterReferencesExact() {
    std::cerr << "START: Test exact clustering... \t";
    const unsigned k = 21;
    const std::string a = randDNA(3000, 811), b = randDNA(3000, 812), c = randDNA(3000, 813);
    std::string bsub = b;
    for (size_t p : {400u, 1100u, 1800u, 2500u}) bsub[p] = (b[p] == 'A') ? 'C' : 'A';
    std::string bsub2 = bsub;
    for (size_t p : {700u, 1400u, 2100u, 2800u}) bsub2[p] = (b[p] == 'A') ? 'C' : 'A';
    writeFasta("ex_A.fa", a);
    writeFasta("ex_Ain.fa", a.substr(500, 1500));
    writeFasta("ex_B.fa", b);
    writeFasta("ex_Bsub.fa", bsub);
    writeFasta("ex_Bsub2.fa", bsub2);
    writeFasta("ex_Cin.fa", c.substr(0, 2500));
    writeFasta("ex_C.fa", c);
    const std::string d = randDNA(2000, 814);
    writeFasta("ex_D.fa", d);
    {
        std::ofstream o("ex_AD.fa");                        // two records: no k-mer spans the two parts
        o << ">part_of_A\n" << a.substr(1000, 1500) << "\n>part_of_D\n" << d.substr(250, 1500) << "\n";
    }
    const std::string first = randDNA(2000, 815), shared = randDNA(1000, 816);
    writeFasta("ex_E.fa", first + shared);
    writeFasta("ex_F.fa", shared + randDNA(2000, 817));
    writeFasta("ex_G.fa", shared);
    writeFasta("ex_H.fa", first.substr(0, 1500));
    const std::vector<std::string> refs = {"ex_A.fa", "ex_Ain.fa", "ex_B.fa", "ex_Bsub.fa", "ex_Bsub2.fa", "ex_Cin.fa",
                                           "ex_C.fa", "ex_D.fa", "ex_AD.fa", "ex_E.fa", "ex_F.fa", "ex_G.fa", "ex_H.fa"};
    std::vector<std::string> cFirst = refs;
    std::swap(cFirst[5], cFirst[6]);
    const std::map<std::string, unsigned> kmers = {{"ex_A", 2980}, {"ex_Ain", 1480}, {"ex_B", 2980}, {"ex_Bsub", 2980},
                                                   {"ex_Bsub2", 2980}, {"ex_Cin", 2480}, {"ex_C", 2980}, {"ex_D", 1980},
                                                   {"ex_AD", 2960}, {"ex_E", 2980}, {"ex_F", 2980}, {"ex_G", 980},
                                                   {"ex_H", 1480}};

    // The clusters as {representative: members}, read from clusters.tsv, which has to
    // agree with the representatives the function returns and with the k-mer counts.
    // The filter of a count is 128 bits for each of 20000 k-mers: no false positive.
    using Clusters = std::map<std::string, std::set<std::string>>;
    auto cluster = [&](const std::vector<std::string>& files, unsigned threshold, bool dispatcher) {
        std::remove("ex_clusters.tsv");
        const std::vector<std::string> reps = dispatcher
            ? clusterReferences(files, threshold, k, 5, 128, 20000, "ex_clusters.tsv", true)
            : clusterReferencesExact(files, threshold, k, 5, 128, 20000, "ex_clusters.tsv");
        Clusters clusters;
        std::set<std::string> ids, members;
        std::ifstream in("ex_clusters.tsv");
        std::string line, id, rep, member;
        unsigned n = 0;
        std::getline(in, line);
        assert(line == "cluster_id\trepresentative\tmember\tnum_kmers");
        while (in >> id >> rep >> member >> n) {
            assert(kmers.at(member) == n && members.insert(member).second);    // every reference once
            clusters[rep].insert(member);
            ids.insert(id);
        }
        assert(members.size() == files.size() && ids.size() == clusters.size());
        std::set<std::string> returned;
        for (const std::string& r : reps) returned.insert(getBaseId(r));
        assert(returned.size() == reps.size() && returned.size() == clusters.size());
        for (const auto& cl : clusters) assert(returned.count(cl.first) && cl.second.count(cl.first));
        return clusters;
    };
    const Clusters apart = {{"ex_A", {"ex_A", "ex_Ain"}}, {"ex_B", {"ex_B"}}, {"ex_Bsub", {"ex_Bsub"}},
                            {"ex_Bsub2", {"ex_Bsub2"}}, {"ex_Cin", {"ex_Cin"}}, {"ex_C", {"ex_C"}}, {"ex_D", {"ex_D"}},
                            {"ex_AD", {"ex_AD"}}, {"ex_E", {"ex_E", "ex_F", "ex_G", "ex_H"}}};
    Clusters bJoined = apart, cJoined, cFirstJoined = apart;
    bJoined.erase("ex_Bsub");
    bJoined.erase("ex_Bsub2");
    bJoined["ex_B"] = {"ex_B", "ex_Bsub", "ex_Bsub2"};      // as many k-mers each: B is listed first
    cJoined = bJoined;
    cJoined.erase("ex_Cin");
    cJoined["ex_C"].insert("ex_Cin");                       // C has more k-mers than Cin, which is listed first
    cFirstJoined.erase("ex_Cin");
    cFirstJoined["ex_C"].insert("ex_Cin");
    auto check = [&]() {
        assert(cluster(refs, 1, false) == apart);           // a reference joins where it has no k-mer of its own
        assert(cluster(refs, 84, false) == apart);
        assert(cluster(refs, 85, false) == bJoined);
        assert(cluster(refs, 85, true) == bJoined);         // through clusterReferences, as --cluster --exact
        assert(cluster(refs, 500, false) == bJoined);
        assert(cluster(refs, 501, false) == cJoined);
        assert(cluster(cFirst, 1, false) == cFirstJoined);
    };
#ifdef _OPENMP
    const int savedThreads = omp_get_max_threads();
    for (int threads : {1, 2, 4, 8}) {
        omp_set_num_threads(threads);
        check();
    }
    omp_set_num_threads(savedThreads);
#else
    check();
#endif
    // One reference is its own cluster, and no file is written for it.
    std::remove("ex_clusters.tsv");
    assert(clusterReferencesExact({refs[0]}, 85, k, 5, 128, 20000, "ex_clusters.tsv") == std::vector<std::string>({refs[0]}));
    assert(!fileExists("ex_clusters.tsv"));
    for (const std::string& f : refs) std::remove(f.c_str());
    std::cerr << "PASSED: Test exact clustering\n";
}

// The two readers of the clustering (clusterMinhashSketch, clusterLoadKmerHashes)
// loop while kseq gives them records, and kseq ends a gzip file that is cut short
// or corrupt like a complete one. A reference that --cluster puts under another is
// read by them and by nothing after them: cut to half its bytes it was clustered by
// what was left of it, and the build ended with exit status 0 and nothing said,
// whatever zlib was loaded. Each hands back how the file ended, in scanFasta's
// words (unreadToEnd), and nothing for a whole file, a plain one and a path that
// cannot be opened. The clustering ends the build for the first such reference
// that stands for no cluster, when clusters.tsv is written (refuseUnreadMembers):
// by MinHash and exactly, exit status 1 and that one line, the table with the
// reference under the genome it is a part of. A cut file that stands for its
// cluster is left to the scan of the representatives, and so is every leaf of a
// tree build, which sketches its references without that question
// (buildHierarchicalTree) and counts their k-mers through kseq: the scan of the
// leaves that every tree build makes ends it, with the same line. The endings are
// taken in child processes, so main() runs this test before any that leaves an
// OpenMP team behind.
void testClusteringNamesCutMember() {
    std::cerr << "START: Test the clustering names a gzip reference that is cut short and stands for no cluster... \t";
    const unsigned k = 21;
    const std::string err = "clcut_stderr.txt", table = "clcut_clusters.tsv";
    const std::string cutLine = "clcut_part.fa.gz: unexpected end of file (truncated or corrupt file?)";
    const auto slurp = [](const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(in)), {});
    };
    writeFasta("clcut_A.fa", randDNA(6000, 901));
    writeFasta("clcut_B.fa", randDNA(6000, 902));
    const std::string text = slurp("clcut_A.fa");
    {
        gzFile z = gzopen("clcut_whole.fa.gz", "wb");
        assert(z && gzwrite(z, text.data(), static_cast<unsigned>(text.size())) == static_cast<int>(text.size()));
        assert(gzclose(z) == Z_OK);
    }
    const std::string bytes = slurp("clcut_whole.fa.gz");
    assert(bytes.size() > 1000 && bytes.size() < text.size());
    const auto firstBytes = [&bytes](size_t n) {
        std::ofstream o("clcut_part.fa.gz", std::ios::binary);
        o.write(bytes.data(), static_cast<std::streamsize>(n));
    };
    {
        std::string bad = bytes;                            // the whole member with another CRC-32
        bad[bad.size() - 8] = static_cast<char>(bad[bad.size() - 8] ^ 1);
        std::ofstream o("clcut_bad.fa.gz", std::ios::binary);
        o << bad;
    }

    // What the readers hand back.
    const auto reason = [k](const std::string& path, bool minhash) {
        std::string why = "not asked";
        size_t positions = 0;
        if (minhash) clusterMinhashSketch(path, k, 2000, positions, &why);
        else clusterLoadKmerHashes(path, 1, k, &why);
        return why;
    };
    for (const bool minhash : {true, false}) {
        for (const char* whole : {"clcut_A.fa", "clcut_whole.fa.gz", "clcut_no_such_file.fa.gz"}) assert(reason(whole, minhash).empty());
        assert(reason("clcut_bad.fa.gz", minhash) == "clcut_bad.fa.gz: incorrect data check (truncated or corrupt file?)");
        for (const size_t n : {bytes.size() - 1, bytes.size() - 8, bytes.size() / 2, size_t(11)}) {
            firstBytes(n);
            assert(reason("clcut_part.fa.gz", minhash) == cutLine);
        }
    }

    // The ending: for the first reference that has a reason and stands for no cluster, and for no other.
    const std::vector<std::string> reasons = {"", "x.fa.gz: why", "y.fa.gz: why", "z.fa.gz: why"};
    assert(exitStatusOf([&] { refuseUnreadMembers(reasons, {0, 1, 0, 0}); }, err) == EXIT_FAILURE);
    assert(slurp(err) == "Error: y.fa.gz: why\n");
    assert(exitStatusOf([&] { refuseUnreadMembers(reasons, {1, 1, 1, 1}); }, err) == 0 && slurp(err).empty());

    // The clustering, with sketches that hold every k-mer of these references: half of A's gzip bytes are a
    // part of A and no k-mer of B's.
    firstBytes(bytes.size() / 2);
    const auto clustered = [&](const std::vector<std::string>& files, bool exact) {
        std::remove(table.c_str());
        return exitStatusOf([&] {
            if (exact) clusterReferencesExact(files, 100, k, 5, 128, 20000, table);
            else clusterReferencesMinHash(files, 100, k, table, 100000);
            std::cerr << "clustered\n";
        }, err);
    };
    const auto endsWith = [](const std::string& all, const std::string& end) {
        return all.size() >= end.size() && all.compare(all.size() - end.size(), end.size(), end) == 0;
    };
    const auto errorLines = [](const std::string& all) {
        size_t lines = 0;
        for (size_t at = all.find("Error"); at != std::string::npos; at = all.find("Error", at + 1)) ++lines;
        return lines;
    };
    for (const bool exact : {false, true}) {
        // Between A, under which it is clustered, and B.
        assert(clustered({"clcut_A.fa", "clcut_part.fa.gz", "clcut_B.fa"}, exact) == EXIT_FAILURE);
        assert(endsWith(slurp(err), "Error: " + cutLine + "\n") && errorLines(slurp(err)) == 1);
        assert(slurp(err).find("clustered") == std::string::npos && slurp(err).find("Clustering complete") == std::string::npos);
        assert(slurp(table).find("\tclcut_A\tclcut_part\t") != std::string::npos);
        // The whole file in its place.
        assert(clustered({"clcut_A.fa", "clcut_whole.fa.gz", "clcut_B.fa"}, exact) == 0);
        assert(endsWith(slurp(err), "clusters\nclustered\n") && errorLines(slurp(err)) == 0);
        assert(slurp(table).find("\tclcut_A\tclcut_whole\t") != std::string::npos);
        // The cut file as the one member of its cluster: the function returns, and the scan is the next to read it.
        assert(clustered({"clcut_part.fa.gz", "clcut_B.fa"}, exact) == 0);
        assert(endsWith(slurp(err), "clusters\nclustered\n") && errorLines(slurp(err)) == 0);
        assert(slurp(table).find("\tclcut_part\tclcut_part\t") != std::string::npos);
    }

    // A tree build of the three: the tree is made and the k-mers are counted, and the scan of the leaves ends it.
    const std::vector<std::string> leaves = {"clcut_A.fa", "clcut_part.fa.gz", "clcut_B.fa"};
    mkdir("clcut_idx", 0777);
    const int treeBuild = exitStatusOf([&] {
        const std::vector<TreeNode> tree = buildHierarchicalTree(leaves, {100}, k, 1, 16, 100000, "clcut_idx/tree_index.tsv", 100000);
        std::cerr << "tree of " << tree.size() << " nodes\n";
        UniqSketchConfig cfg;
        cfg.kmerLen = k;
        cfg.outdir = "clcut_idx";
        cfg.outfile = "clcut_idx/sketch_uniq.tsv";
        cfg.refstat = "clcut_idx/db_uniq_count.tsv";
        cfg.numRef = static_cast<unsigned>(leaves.size());
        size_t total = 0;
        getCardinality(total, cfg.dbfSize, cfg.sbfSize, cfg.kmerLen, cfg.threads, leaves);
        if (!resolveBloomSizes(total, cfg.dbfSize, cfg.sbfSize)) _exit(98);
        std::cerr << "counted\n";
        BloomFilter dbf(cfg.m1(), cfg.nhash1, cfg.kmerLen);
        identifyUniqKmers(cfg, leaves, dbf);
        std::cerr << "scanned\n";
    }, err);
    assert(treeBuild == EXIT_FAILURE);
    assert(endsWith(slurp(err), "Error: " + cutLine + "\n") && errorLines(slurp(err)) == 1);
    assert(slurp(err).find("\ntree of ") != std::string::npos && slurp(err).find("\ncounted\n") != std::string::npos);
    assert(slurp(err).find("scanned") == std::string::npos);

    const int removed = system("rm -rf clcut_idx");
    assert(removed == 0);
    for (const std::string& f : {std::string("clcut_A.fa"), std::string("clcut_B.fa"), std::string("clcut_whole.fa.gz"),
                                 std::string("clcut_part.fa.gz"), std::string("clcut_bad.fa.gz"), table, err})
        std::remove(f.c_str());
    std::cerr << "PASSED: Test the clustering names a gzip reference that is cut short and stands for no cluster\n";
}

int main() {
    testRecordIndexFormatExit();     // first: it forks, and has to while the process has one thread
    testNoMemoryEnding();            // and this one, whose endings are taken in child processes
    testClusteringNamesCutMember();  // and this one
    testLeaveNoPartialIndex();
    testLoadTree();
    testTreeDefect();
    testParseTreeThresholds();
    testLeafSketchIdentity();
    testBuildParamsRoundTrip();
    testTreeLeavesRoundTrip();
    testGetTreeLevelRefs();
    testTreeLevelPartition();
    testGroupSignatures();
    testSignatureIndex();
    testBuildGroupSketch();
    testRemoveEarlierTreeFiles();
    testTreeWrittenAfterCallback();
    testNodeCarriers();
    testChoiceTableGrows();
    testGenomeSampleFitted();
    testBuildHierarchicalTree();
    testMergeCandidates();
    testSharedSketchHashes();
    testSketchPairsBelow();
    testCardinalitySamples();
    testCountKmerPositions();
    testTreeFileDefect();
    testLoadTreeFile();
    testTreeFileRepresentatives();
    testRecordTreeFile();
    testParseMinhashSize();
    testMinhashSketchSize();
    testSmallReferencesWarning();
    testRecordMinhashSize();
    testRecordEntropyThreshold();
    testRecordRunMargin();
    testBuildParamsLineEndings();
    testIndexFormat();
    testCarriedPoolNodeOfTwo();
    testSaturatedCarriage();
    testCarrierListOrder();
    testClusterReferencesExact();
    std::cerr << "TreeSketch: All tests PASSED!\n\n";
    return 0;
}
