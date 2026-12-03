#ifndef TREESKETCHUTIL_HPP_
#define TREESKETCHUTIL_HPP_

#include <sys/stat.h>

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "SequenceUtil.hpp"
#include "FileUtil.hpp"
#include "BloomFilter.hpp"
#include "ntHashIterator.hpp"
#include "ClusterUtil.hpp"
#include "kseq_gz.h"

/**
 * A node in the hierarchical sketch tree.
 * Internal nodes represent clusters; leaves represent individual references.
 */
struct TreeNode {
    unsigned id;                            // node id
    std::string name;                       // reference or cluster name
    std::string filePath;                   // file path (leaf nodes only)
    unsigned level;                         // depth in tree (0 = root level)
    int parentId;                           // parent node id (-1 for roots)
    std::vector<unsigned> children;         // child node ids
    bool isLeaf;                            // true if this is an individual reference
};

/**
 * Write the tree to tree_index.tsv (one row per node; loadTree reads it back).
 *
 * A tree that cannot be written ends the build (closeWritten). So do the other
 * files a tree build writes whatever its tree: build_params.tsv, leaves.tsv, the
 * table of representatives, ancestor_signatures.tsv and reachability.tsv. None of
 * them was looked at when it was closed, and the build went on to exit status 0
 * with an earlier build's file, or none, in its place. The query reads the tree
 * first: with a write-protected tree_index.tsv in the directory of the
 * three-level index of test/tree_rules, a rebuild with two thresholds left the
 * earlier tree over its own sketches, and 2 of 6 samples queried there gave
 * another table than on the same build into an empty directory.
 */
inline void writeTreeIndex(const std::vector<TreeNode>& tree, const std::string& treeFile) {
    std::ofstream treeOut(treeFile);
    treeOut << "node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n";
    for (const auto& node : tree) {
        treeOut << node.id << "\t" << node.name << "\t" << node.level << "\t"
                << node.parentId << "\t" << (node.isLeaf ? "yes" : "no") << "\t";
        for (size_t c = 0; c < node.children.size(); c++) {
            if (c > 0) treeOut << ",";
            treeOut << node.children[c];
        }
        treeOut << "\t" << node.filePath << "\n";
    }
    closeWritten(treeOut, treeFile);
}

/**
 * What a tree build says of references that are smaller than its thresholds: one
 * line, or an empty string when no reference is.
 *
 * A threshold is a number of k-mers, the same for every genome, and the estimate
 * of a pair is the k-mer positions of its smaller genome times the share of the
 * sketch hashes the two do not have in common, the common ones counted against
 * the smaller of the two sketches (buildHierarchicalTree). A reference of p k-mer
 * positions whose sketch holds s hashes is therefore estimated at p x (1 - 1/s)
 * from a reference that is no smaller and shares one hash with it, and at no more
 * than that from any reference it shares a hash with. Where that number is below
 * a threshold the level joins the reference with all of them: the threshold says
 * nothing for it. That is every reference with fewer positions than the threshold
 * and those with up to one part in s more: with 2000 hashes a reference of
 * 1000000 positions is estimated at 999500, and one of 1000500 is the largest
 * below a threshold of 1000000. A pair without a common hash is not compared, so
 * such a reference stays alone where it shares none. On 300 genomes of 300 species
 * with the thresholds validated on E. coli (1000000, 300000, 100000, 10000) eight
 * genomes are below the first and one of them below the second, and four of the
 * eight are in nodes that join different species, one node three families.
 *
 * The line is a warning and changes nothing: the tree is the one it was. It
 * gives the number of such references, then for each threshold that has any how
 * many are below it, in the order of `thresholds`, a threshold that the list holds
 * more than once where it comes first. The test is the arithmetic of the merge on
 * one common hash, so a reference is counted at a threshold exactly when a
 * reference that is no smaller, with no smaller a sketch, is merged with it there
 * on one common hash. A reference without a k-mer is not counted: it has no sketch
 * hash to share, merges with nothing, and the build names it when it comes to scan
 * it. And where fewer than two references have a sketch hash nothing is said: a
 * single reference, or one beside references without a k-mer, has none to be
 * merged with.
 *
 * @param kmerCount     K-mer positions of every reference (clusterMinhashSketch).
 * @param sketchHashes  The hashes in the sketch of every reference, in that order.
 * @param thresholds    The thresholds of --tree.
 */
inline std::string smallReferencesWarning(const std::vector<size_t>& kmerCount, const std::vector<size_t>& sketchHashes,
                                          const std::vector<unsigned>& thresholds) {
    const size_t references = std::min(kmerCount.size(), sketchHashes.size());
    // A merge takes two references that have a sketch hash each.
    size_t sketched = 0;
    for (size_t i = 0; i < references; i++) sketched += kmerCount[i] != 0 && sketchHashes[i] != 0;
    if (sketched < 2) return std::string();
    // Is reference i below t on one common hash? The estimate as the merge candidates compute it.
    auto below = [&](size_t i, unsigned t) {
        if (kmerCount[i] == 0 || sketchHashes[i] == 0) return false;
        const double overlap = 1.0 / static_cast<double>(sketchHashes[i]);
        return static_cast<double>(kmerCount[i]) * (1.0 - overlap) < static_cast<double>(t);
    };
    unsigned largest = 0;
    for (unsigned t : thresholds) largest = std::max(largest, t);
    size_t small = 0;
    for (size_t i = 0; i < references; i++) small += below(i, largest);
    if (small == 0) return std::string();
    std::string each;
    for (size_t j = 0; j < thresholds.size(); j++) {
        const unsigned t = thresholds[j];
        if (std::find(thresholds.begin(), thresholds.begin() + j, t) != thresholds.begin() + j) continue;   // named above
        size_t count = 0;
        for (size_t i = 0; i < references; i++) count += below(i, t);
        if (count) each += (each.empty() ? "" : ", ") + std::to_string(count) + " below " + std::to_string(t);
    }
    return "Warning: " + std::to_string(small) + " of " + std::to_string(references) + " references are smaller than a --tree "
           "threshold (" + each + "), a reference being taken at its k-mer positions less one part in the hashes of its "
           "MinHash sketch, the most it is estimated at from another: at such a level a reference is merged with every "
           "reference that shares one hash of its sketch, however little else the two share, so its node need not be a "
           "group of relatives; thresholds below the smallest reference by more than one part in the sketch size, or a "
           "tree given with --tree-file, avoid it";
}

/**
 * Build a hierarchical clustering tree from reference files.
 * Uses multiple thresholds to create levels of increasing resolution.
 *
 * @param refFiles  All reference file paths.
 * @param thresholds  Descending list of unique k-mer thresholds for each level.
 * @param kmerLen  K-mer length.
 * @param nhash  Number of hash functions.
 * @param bits  Bits per element in Bloom filter.
 * @param dbfSize  Approximate genome size for BF sizing.
 * @param treeFile  Output TSV path for the tree structure.
 * @param sketchSize  Hashes in a reference's sketch (--minhash-size; see MINHASH_SKETCH_SIZE).
 * @param beforeWrite  Called once, when the tree is made and before treeFile is
 *                     written, the first file a tree build writes. uniqsketch removes
 *                     there what an earlier build left in the output directory
 *                     (removeEarlierTreeFiles), so that a build which stops while it
 *                     sketches and clusters the references has touched nothing.
 * @return Vector of TreeNode describing the full hierarchy.
 */
inline std::vector<TreeNode> buildHierarchicalTree(
        const std::vector<std::string>& refFiles,
        const std::vector<unsigned>& thresholds,
        unsigned kmerLen, unsigned nhash, unsigned bits, size_t dbfSize,
        const std::string& treeFile,
        unsigned sketchSize = MINHASH_SKETCH_SIZE,
        const std::function<void()>& beforeWrite = nullptr) {

    size_t n = refFiles.size();
    (void) nhash; (void) bits; (void) dbfSize;  // sizing is internal to the MinHash sketch

    // MinHash sketch (bottom-s) + exact k-mer count per reference (near-linear;
    // replaces the previous all-pairs O(n^2 * genome) unique-k-mer computation).
    std::vector<std::vector<uint64_t>> sketches(n);
    std::vector<size_t> kmerCount(n, 0);
    std::vector<std::string> names(n);

    #pragma omp parallel for schedule(dynamic)
    for (unsigned i = 0; i < n; i++) {
        sketches[i] = clusterMinhashSketch(refFiles[i], kmerLen, sketchSize, kmerCount[i]);
        names[i] = getBaseId(refFiles[i]);
    }
    // A reference with fewer distinct k-mers than the sketch is sketched whole and its
    // estimates mean something else (see MINHASH_SKETCH_SIZE). Said for another size
    // than the default only, so that the stderr of a default build is what it was.
    if (sketchSize != MINHASH_SKETCH_SIZE) {
        size_t whole = 0;
        for (const std::vector<uint64_t>& sketch : sketches) whole += sketch.size() < sketchSize;
        if (whole)
            std::cerr << "Warning: " << whole << " of " << n << " references have fewer than " << sketchSize
                      << " distinct k-mers and are sketched whole (--minhash-size); the distance "
                         "estimates of their pairs mean something else (see README)\n";
    }
    // References smaller than a threshold, which the levels will join with whatever
    // shares a sketch hash with them (smallReferencesWarning). Nothing is said when
    // there is none, so the stderr of a build of the validated sets is what it was.
    // Said here, before the tree is made: a build that stops later has said it.
    {
        std::vector<size_t> sketchHashes(n);
        for (size_t i = 0; i < n; i++) sketchHashes[i] = sketches[i].size();
        const std::string small = smallReferencesWarning(kmerCount, sketchHashes, thresholds);
        if (!small.empty()) std::cerr << small << "\n";
    }

    // Candidate distinguishing-k-mer estimates: only pairs that share sketch hashes
    // are scored (via an inverted index), rather than all O(n^2) pairs
    // (countSharedSketchHashes; 458 s of the 5 493-genome build as map increments,
    // the same map in the same order from dense counts now).
    const size_t POPULAR_CAP = 20000;  // hashes in more references are counted by bit sets, not pair by pair
#ifdef SKETCHPAIRSUTIL_HPP_
    // In uniqsketch, which includes SketchPairsUtil.hpp: above directPairRefs()
    // references, 20 000, the map is not built and the pairs are counted directly
    // (sketchPairsBelow, below). querysketch compiles the line after #else, as before.
    const bool direct = n > directPairRefs();
    std::unordered_map<uint64_t, uint32_t> sharedCnt;
    if (!direct) sharedCnt = countSharedSketchHashes(sketches, POPULAR_CAP);
#else
    std::unordered_map<uint64_t, uint32_t> sharedCnt = countSharedSketchHashes(sketches, POPULAR_CAP);
#endif

    // The merge candidates: the pairs whose estimate is below the largest threshold,
    // each with its estimate, in the map's iteration order. No other pair can merge
    // at any level (a pair that shares no sketch hash is not in the map at all), so
    // the levels below walk this list. Each of them walked the whole map, looking
    // both members up among the current representatives and the pair up again for
    // its estimate: on 5 493 E. coli four walks of 15 083 778 pairs, 1.2 to 1.4 s
    // each, where 380 992 pairs are below the largest threshold of that index,
    // 1 000 000. On 1 000 genomes, 12 136 of 499 500 pairs, the merge stage took
    // 39 ms and takes 7, the one walk that is left. The list keeps the map's order
    // because a level makes its unions in the order it meets the pairs, hanging the
    // root of the first member under the root of the second: the order decides
    // which member ends as a root, the groups below are keyed by root, and the node
    // ids and the order of the children follow from them. The tree is the same
    // file byte for byte. The list takes 16 bytes a pair; where the largest
    // threshold lies above every estimate it holds every pair, beside the map, and
    // the tree step peaks here: on 1 000 genomes with thresholds of 1 000 000 000
    // and more at 88.8 to 89.0 MB, where it peaked at 86.8 to 87.3 MB before, in
    // the pair counting.
    //
    // The estimate is the uniqueEst of clusterReferencesMinHash (ClusterUtil.hpp),
    // whose comment says what it estimates: between two full sketches, the larger
    // of the pair's two one-sided differences, scaled by the smaller genome's k-mer
    // positions over the larger's distinct k-mers.
    struct MergeCandidate { unsigned i, j; double est; };
    std::vector<MergeCandidate> candidates;
    double maxThreshold = 0.0;
    for (unsigned t : thresholds) maxThreshold = std::max(maxThreshold, static_cast<double>(t));
    for (const auto& kv : sharedCnt) {
        const unsigned i = static_cast<unsigned>(kv.first >> 32);
        const unsigned j = static_cast<unsigned>(kv.first & 0xffffffffu);
        const size_t denom = std::min(sketches[i].size(), sketches[j].size());
        if (denom == 0) continue;
        const double overlap = static_cast<double>(kv.second) / static_cast<double>(denom);
        const double uniqueEst = static_cast<double>(std::min(kmerCount[i], kmerCount[j])) * (1.0 - overlap);
        if (uniqueEst < maxThreshold) candidates.push_back({i, j, uniqueEst});
    }
#ifdef SKETCHPAIRSUTIL_HPP_
    // Above the limit, where no map was built: the same pairs with the same
    // estimates, row i holding the pairs (i, j), each pair once. The levels walk
    // the list and then the rows: above the limit the list is empty, up to it the
    // rows are.
    std::vector<std::vector<SketchPairEstimate>> directRows;
    if (direct) {
        const std::string problem = sketchPairsBelow(sketches, kmerCount, maxThreshold, directRows);
        if (!problem.empty()) {
            std::cerr << "Error: " << problem << "\n";
            exit(EXIT_FAILURE);
        }
    }
#endif

    // Build tree nodes: start with leaf nodes for each reference
    std::vector<TreeNode> tree;
    tree.reserve(n * 2);

    for (unsigned i = 0; i < n; i++) {
        TreeNode leaf;
        leaf.id = i;
        leaf.name = names[i];
        leaf.filePath = refFiles[i];
        leaf.level = thresholds.size(); // leaves are at the deepest level
        leaf.parentId = -1;
        leaf.isLeaf = true;
        tree.push_back(std::move(leaf));
    }

    // Bottom-up agglomerative nesting. Thresholds are processed finest-first so that
    // coarser levels are unions of finer clusters (a proper nested hierarchy, rather
    // than re-clustering from scratch per level). A level joins the clusters whose
    // representatives form a candidate pair below its threshold, and joins them
    // transitively (union-find over the sparse candidate graph: near-linear); the
    // largest genome among the joined representatives stands for the new cluster
    // from then on. That is single linkage over the current representatives of
    // each level, and it does not avoid chaining: a run of representatives, each
    // below the threshold from the next, becomes one node, and the genomes behind
    // a representative are not compared at that level, so a node can be wider
    // than its threshold. On the tree of the 5 493-genome E. coli index
    // (thresholds 1 000 000, 300 000, 100 000 and 10 000) the nodes, counted at
    // each level they span, 1 533 in all, are in 1 485 cases the groups that plain
    // single linkage over all genomes makes of the same estimates (284 of 284 at
    // the finest level, 240 of 256 at the coarsest), and 266 of the 1 143 nodes
    // hold two genomes estimated at their level's threshold or more apart, the
    // widest at 4.0 thresholds (331 nodes and 4.4 thresholds by the larger
    // one-sided difference counted on one k-mer in 50). Level numbering is
    // unchanged (0 = coarsest, thresholds.size() = leaves).
    struct ActiveCluster { unsigned rep; unsigned node; };
    std::vector<ActiveCluster> active;
    active.reserve(n);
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

        // Map each current cluster's representative ref to its active-cluster index.
        std::unordered_map<unsigned, unsigned> repToIdx;
        for (unsigned c = 0; c < m; c++) repToIdx[active[c].rep] = c;

        // Merge clusters whose representatives form a candidate pair below threshold.
        for (const MergeCandidate& c : candidates) {
            if (!(c.est < threshold)) continue;
            auto ii = repToIdx.find(c.i);
            auto jj = repToIdx.find(c.j);
            if (ii == repToIdx.end() || jj == repToIdx.end()) continue;
            unsigned a = find(ii->second), b = find(jj->second);
            if (a != b) parent[a] = b;
        }
#ifdef SKETCHPAIRSUTIL_HPP_
        // The rows of the direct pass, by the statements of the loop above.
        for (const std::vector<SketchPairEstimate>& row : directRows)
            for (const SketchPairEstimate& c : row) {
                if (!(c.est < threshold)) continue;
                auto ii = repToIdx.find(c.i);
                auto jj = repToIdx.find(c.j);
                if (ii == repToIdx.end() || jj == repToIdx.end()) continue;
                unsigned a = find(ii->second), b = find(jj->second);
                if (a != b) parent[a] = b;
            }
#endif

        std::unordered_map<unsigned, std::vector<unsigned>> groups;
        for (unsigned c = 0; c < m; c++) groups[find(c)].push_back(c);

        std::vector<ActiveCluster> next;
        next.reserve(groups.size());
#ifdef SKETCHPAIRSUTIL_HPP_
        // The order in which a level takes its groups reaches the file. It numbers
        // the level's nodes, and it is the order of the clusters at the next level:
        // that of the children of every node above, and the one in which the first
        // of several representatives with the same k-mer count comes to stand for a
        // node, which decides what that node merges with from there on. The map
        // hands the groups out in the order of its hash table, which belongs to the
        // C++ runtime. With the groups of 21 000 synthetic references taken in that
        // order, 7 938 of 7 940 nodes have another id under the libstdc++ of GCC
        // 10.5 than under that of g++ 7.3.1, and where k-mer counts tie the two
        // trees have 7 903 and 7 825 nodes, 7 598 of them in common. Up to
        // directPairRefs() references that order is kept, because the validated
        // trees are written in it. Above, the groups are taken in the order of
        // their first member. The clusters start in list order, so at every level
        // they stand in the order of their first reference in the list: the nodes
        // are numbered level by level from the finest, within a level by their
        // first reference; a node's children are listed in that order; and where
        // representatives tie for the most k-mers, the one of the first child
        // stands for the node, as for a tree read from a file
        // (treeFileRepresentatives). The tree file of such a set is then a function
        // of the references, their order in the list and the thresholds: the thread
        // count, the order of the candidate pairs, the root a union ends on and the
        // hash table have no part in it.
        std::vector<std::vector<unsigned>*> walk;
        walk.reserve(groups.size());
        if (direct) {
            for (unsigned c = 0; c < m; c++) {
                std::vector<unsigned>& group = groups.find(find(c))->second;
                if (group.front() == c) walk.push_back(&group);
            }
        } else {
            for (auto& kv : groups) walk.push_back(&kv.second);
        }
        for (std::vector<unsigned>* group : walk) {
            auto& members = *group;
#else
        for (auto& kv : groups) {
            auto& members = kv.second;
#endif
            if (members.size() == 1) {
                next.push_back(active[members[0]]);   // no merge at this level; carry up
                continue;
            }
            // Representative = largest genome among the merged clusters' representatives.
            // It stands for the node in the next level's merges, and, until the level
            // scan chooses otherwise (chooseNodeRepresentative, NodeCarrierUtil.hpp),
            // for the node's signatures.
            unsigned repIdx = active[members[0]].rep;
            for (unsigned c : members)
                if (kmerCount[active[c].rep] > kmerCount[repIdx]) repIdx = active[c].rep;

            TreeNode internal;
            internal.id = static_cast<unsigned>(tree.size());
            internal.name = "cluster_L" + std::to_string(lvl) + "_" + names[repIdx];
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

    if (beforeWrite) beforeWrite();
    writeTreeIndex(tree, treeFile);

    // Report tree stats
    unsigned numLeaves = 0, numInternal = 0;
    for (const auto& node : tree) {
        if (node.isLeaf) ++numLeaves;
        else ++numInternal;
    }
    std::cerr << "Hierarchical tree built: " << numLeaves << " leaves, "
              << numInternal << " internal nodes, " << thresholds.size() << " levels\n";

    return tree;
}

/**
 * One entry of a level's partition: the reference whose genome stands for a set
 * of leaves at that level.
 */
struct LevelEntry {
    std::string repPath;                 // genome file used as the representative
    std::string name;                    // node name (cluster_L..) or the leaf's name
    std::vector<std::string> leafPaths;  // leaves represented (one path for a leaf standing for itself)
    bool isNode;                         // true for an internal node, false for a self-represented leaf
};

/**
 * Partition of the leaves at every internal level of the tree.
 *
 * buildHierarchicalTree creates a node only at the level where a merge happens,
 * so a node whose parent sits two levels up is implicitly present at the level in
 * between, an orphan node (no parent) is present at every coarser level, and a
 * leaf that never merged is present, as itself, at every level. A node therefore
 * spans the levels from just below its parent down to its own; a leaf is
 * represented at level L by the ancestor spanning L, or by itself if none does.
 *
 * Every leaf appears in exactly one entry at every level. That is what both the
 * index build and the query need: the build makes each level's signatures unique
 * against the complete set of genomes present at that level rather than against
 * whichever nodes happen to be numbered with it, and the query can narrow
 * candidates level by level knowing that a leaf absent from a level's entries
 * cannot exist. Both sides call this function so they cannot disagree.
 *
 * @return (level, entries) pairs, coarsest first, for levels 0..leafLevel-1.
 */
inline std::vector<std::pair<unsigned, std::vector<LevelEntry>>>
treeLevelPartition(const std::vector<TreeNode>& tree) {
    std::unordered_map<unsigned, size_t> byId;
    unsigned leafLevel = 0;
    for (size_t i = 0; i < tree.size(); i++) {
        byId[tree[i].id] = i;
        if (tree[i].isLeaf) leafLevel = std::max(leafLevel, tree[i].level);
    }

    std::vector<std::pair<unsigned, std::vector<LevelEntry>>> result;
    for (unsigned L = 0; L < leafLevel; L++) {
        // representative node id (or leaf id) -> entry
        std::map<unsigned, LevelEntry> entries;
        for (const TreeNode& leaf : tree) {
            if (!leaf.isLeaf) continue;
            // Walk up: the ancestor spanning L has level >= L and a parent with
            // level < L (or no parent). Ancestors are visited finest-first, so the
            // first one with level >= L whose parent is above L is the answer.
            const TreeNode* rep = nullptr;
            int pid = leaf.parentId;
            while (pid != -1) {
                const TreeNode& anc = tree[byId.at(static_cast<unsigned>(pid))];
                if (anc.level >= L) {
                    bool parentAbove = (anc.parentId == -1) ||
                                       tree[byId.at(static_cast<unsigned>(anc.parentId))].level < L;
                    if (parentAbove) { rep = &anc; break; }
                }
                pid = anc.parentId;
            }
            unsigned key = rep ? rep->id : leaf.id;
            auto it = entries.find(key);
            if (it == entries.end()) {
                LevelEntry e;
                e.repPath = rep ? rep->filePath : leaf.filePath;
                e.name = rep ? rep->name : leaf.name;
                e.isNode = (rep != nullptr);
                it = entries.emplace(key, std::move(e)).first;
            }
            it->second.leafPaths.push_back(leaf.filePath);
        }
        std::vector<LevelEntry> list;
        for (auto& kv : entries) list.push_back(std::move(kv.second));
        result.emplace_back(L, std::move(list));
    }
    return result;
}

/**
 * True when two levels partition the leaves identically (same representatives
 * standing for the same leaves). Such levels would produce the same sketch, so
 * the build writes only one and the query scores it once.
 */
inline bool samePartition(const std::vector<LevelEntry>& a, const std::vector<LevelEntry>& b) {
    if (a.size() != b.size()) return false;
    auto key = [](const std::vector<LevelEntry>& v) {
        std::vector<std::pair<std::string, std::vector<std::string>>> k;
        for (const auto& e : v) {
            std::vector<std::string> leaves = e.leafPaths;
            std::sort(leaves.begin(), leaves.end());
            k.emplace_back(e.repPath, std::move(leaves));
        }
        std::sort(k.begin(), k.end());
        return k;
    };
    return key(a) == key(b);
}

/**
 * Representative genome files per level, coarsest first, for hierarchical sketch
 * building. Thin wrapper over treeLevelPartition kept for callers that only need
 * the file lists.
 */
inline std::vector<std::pair<unsigned, std::vector<std::string>>>
getTreeLevelRefs(const std::vector<TreeNode>& tree) {
    std::vector<std::pair<unsigned, std::vector<std::string>>> result;
    for (const auto& [lvl, entries] : treeLevelPartition(tree)) {
        std::vector<std::string> refs;
        for (const auto& e : entries) refs.push_back(e.repPath);
        result.emplace_back(lvl, std::move(refs));
    }
    return result;
}

/**
 * Parse the list given to --tree: comma-separated thresholds, each a count of
 * distinguishing k-mers written as a plain non-negative integer, appended to
 * `out` in the order given. Returns an empty string, or what is wrong.
 *
 * The tokens used to go through std::stoi, which converts the leading digits and
 * stops: 1e6 was 1, 1,000,000 was 1,0,0, 10k was 10 and -5 became 4294967291 in
 * the unsigned list, each building a tree nobody asked for with exit status 0.
 * abc, a value above 2^31 and --tree given without a list (it then takes the next
 * argument as its list) threw, and the tool died on the uncaught exception. An
 * empty list switched the tree off without a word and left a flat index.
 */
inline std::string parseTreeThresholds(const std::string& arg, std::vector<unsigned>& out) {
    std::istringstream ts(arg);
    std::string token;
    size_t parsed = 0;
    while (std::getline(ts, token, ',')) {
        if (token.empty()) continue;        // a doubled or trailing comma, as before
        if (token.find_first_not_of("0123456789") != std::string::npos)
            return "`" + token + "' is not a plain integer";
        if (token.size() > 10 || std::stoull(token) > UINT_MAX)
            return "`" + token + "' is too large (at most " + std::to_string(UINT_MAX) + ")";
        out.push_back(static_cast<unsigned>(std::stoull(token)));
        ++parsed;
    }
    if (parsed == 0) return "no threshold given";
    return std::string();
}

/**
 * Parse the value given to --minhash-size, the number of hashes in a reference's
 * MinHash sketch (MINHASH_SKETCH_SIZE, ClusterUtil.hpp): a plain positive integer,
 * stored in `out`. Returns an empty string, or what is wrong, and then leaves `out`
 * as it was.
 *
 * The function is here, after parseTreeThresholds, and not beside the constant in
 * ClusterUtil.hpp: placed there it changed the querysketch binary (g++ 7.3.1),
 * which compiles both headers and calls neither parser; here it does not.
 */
inline std::string parseMinhashSize(const std::string& arg, unsigned& out) {
    if (arg.empty()) return "no number given";
    if (arg.find_first_not_of("0123456789") != std::string::npos)
        return "`" + arg + "' is not a plain integer";
    const size_t first = arg.find_first_not_of('0');       // leading zeros do not make a number large
    if (first == std::string::npos) return "a sketch holds at least one hash";
    if (arg.size() - first > 10 || std::stoull(arg) > UINT_MAX)
        return "`" + arg + "' is too large (at most " + std::to_string(UINT_MAX) + ")";
    out = static_cast<unsigned>(std::stoull(arg));
    return std::string();
}

/**
 * Signature-selection parameters recorded next to a tree index
 * (<outdir>/build_params.tsv, one `key<TAB>value` per line).
 *
 * The query tool reads these to choose reporting defaults that match how the
 * signatures were selected. The one that matters today is the margin: with
 * --min-margin=2 --strict-margin every signature is at Hamming distance >= 2 from
 * every k-mer of every other reference, so a read from an abundant relative needs
 * two coincident sequencing errors to hit it and a single supporting read is
 * credible evidence. With margin-1 signatures one error suffices, and at high
 * coverage of a relative such reads outnumber the true ones, so the read cutoff
 * has to stay up. querysketch cannot tell the two indexes apart from the sketch
 * file alone; this record is how it knows.
 */
struct TreeBuildParams {
    unsigned kmerLen = 0;
    int sketchnum = 0;
    unsigned minMargin = 1;
    bool strictMargin = false;
    unsigned maxHomopolymer = 0;
    unsigned runMargin = 0;      // --run-margin of the build; 0 when the file has no run_margin line (recordRunMargin)
    bool circular = false;
    unsigned nodeCarriers = 0;   // node signatures may be carried by up to this many outside genomes (NodeCarrierUtil.hpp)
    bool centralRepresentative = false;   // node signatures from the member the others carry most (chooseNodeRepresentative)
    bool groupSignatures = false; // within-group leaf signatures built (sketch_group.tsv)
    std::string thresholds;      // comma-separated, coarsest first
    std::string bloomFilter;     // filter layout the index was built with (see bloomFilterName)
    bool entropyRecorded = false; // the file has a line for the entropy threshold (recordEntropyThreshold)
    double entropyThreshold = 0;  // the threshold of that line (-e); a file without it: the default, or an older build
    bool loaded = false;         // false when the file is absent (pre-2.0 index)
};

/**
 * Name of the Bloom filter layout this binary was compiled with. The blocked and
 * standard filters draw different signatures from the same candidate pool (their
 * false positives fall on different k-mers), so an index should be queried by a
 * binary using the layout that built it. The build records this name and the
 * query compares it; a mismatch is a warning, not an error, since the signatures
 * in the sketch file are what they are and the query reads them verbatim. The
 * only query-side filter is the --solid read filter, which is sample-local.
 */
inline const char* bloomFilterName() {
#ifdef UNIQSKETCH_STANDARD_BF
    return "standard";
#else
    return "blocked";
#endif
}

inline std::string treeBuildParamsPath(const std::string& treeDir) {
    return treeDir + "/build_params.tsv";
}

inline void writeTreeBuildParams(const std::string& path, const TreeBuildParams& p) {
    std::ofstream out(path);
    out << "kmer\t" << p.kmerLen << "\n"
        << "cov\t" << p.sketchnum << "\n"
        << "min_margin\t" << p.minMargin << "\n"
        << "strict_margin\t" << (p.strictMargin ? 1 : 0) << "\n"
        << "max_homopolymer\t" << p.maxHomopolymer << "\n"
        << "circular\t" << (p.circular ? 1 : 0) << "\n"
        << "node_carriers\t" << p.nodeCarriers << "\n"
        << "node_representative\t" << (p.centralRepresentative ? "central" : "largest") << "\n"
        << "group_signatures\t" << (p.groupSignatures ? 1 : 0) << "\n"
        << "tree\t" << p.thresholds << "\n"
        << "bloom_filter\t" << p.bloomFilter << "\n";
    // The query takes its reporting defaults from this file, and those of an index
    // without one when it is not there: a file that could not be written ends the
    // build (closeWritten), where it left an earlier build's or none.
    closeWritten(out, path);
}

/**
 * Record in build_params.tsv that the tree was clustered from MinHash sketches of
 * `sketchSize` hashes: one line, `minhash_size<TAB>N`, after those
 * writeTreeBuildParams wrote. The build calls this only for a size that is not the
 * default (--minhash-size), so the file of a default build is the one it always
 * was. The line has no reader: loadTreeBuildParams passes over a key it does not
 * know, so it changes nothing for querysketch, this one or an earlier one. A
 * line that cannot be added ends the build, as the file's other lines do.
 */
inline void recordMinhashSize(const std::string& buildParamsPath, unsigned sketchSize) {
    std::ofstream out(buildParamsPath, std::ios::app);
    out << "minhash_size\t" << sketchSize << "\n";
    closeWritten(out, buildParamsPath);
}

/**
 * Record in build_params.tsv the entropy threshold the signatures were selected
 * with (-e): one line, `entropy<TAB>F`, after those writeTreeBuildParams wrote, F
 * being the threshold as shortestNumber gives it. The build calls this only for a
 * threshold that is not the default 0.65, so the file of a default build is the
 * one it always was. Until this line the file said nothing of the threshold: that
 * of a build with -e 1 was the file of the default build, byte for byte.
 *
 * So a file without the line is that of a build with the default threshold, or of
 * a uniqsketch older than the line, with whatever threshold it was given.
 * loadTreeBuildParams reads the line into entropyRecorded and entropyThreshold
 * when its value is a number as this function writes it, and passes over it
 * otherwise; querysketch says the threshold of an index that records one. A
 * querysketch older than the line passes over it, as over every key it does not
 * know. A line that cannot be added ends the build, as the file's other lines do.
 */
inline void recordEntropyThreshold(const std::string& buildParamsPath, double threshold) {
    std::ofstream out(buildParamsPath, std::ios::app);
    out << "entropy\t" << shortestNumber(threshold) << "\n";
    closeWritten(out, buildParamsPath);
}

/**
 * Record in build_params.tsv that the signatures of the index were selected with
 * --run-margin=N (hasRunNeighbour, UniqSketchUtil.hpp): one line, `run_margin<TAB>N`,
 * after those writeTreeBuildParams wrote. The build calls this only when the option
 * is on, so the file of a build without it is the one it always was.
 * loadTreeBuildParams reads the line into TreeBuildParams::runMargin, and a
 * querysketch older than the key passes over it; no query rule depends on it. A line
 * that cannot be added ends the build, as the file's other lines do.
 */
inline void recordRunMargin(const std::string& buildParamsPath, unsigned runMargin) {
    std::ofstream out(buildParamsPath, std::ios::app);
    out << "run_margin\t" << runMargin << "\n";
    closeWritten(out, buildParamsPath);
}

/**
 * The format of a tree index: the number of the layout that uniqsketch --tree
 * writes (the leaf sketch and the files of <outdir>) and the highest one that
 * querysketch --tree reads. build_params.tsv names it in a line
 * `index_format<TAB>N`, and a file without that line is format 1, the present
 * layout: every index built so far is format 1 as it stands, and the file of a
 * build is the one it always was (recordIndexFormat).
 *
 * The number is here so that a change of layout can be refused by a querysketch
 * that does not know it. Without it nothing could: build_params.tsv had no such
 * key and loadTreeBuildParams passes over a key it does not know, so a query
 * reads of a later layout what it understands and returns 0. Measured in review
 * with the querysketch of b7a7892 on copies of two stored indexes from which the
 * level-sketch lines that repeat a leaf signature of the same reference were
 * taken out, as a layout that keeps such a signature once would have them: on
 * the 1 000-genome index 19 of 20 tables changed, 27 strain rows by up to 60.7 %
 * of their hits and 77.7 % of their reads, with no row gained or lost and no
 * message; on the 5 493-genome index a strain row went from 2 257 hits on 245
 * reads to 1 718 on 87.
 *
 * A change of layout that a querysketch of the format before would misread takes
 * the next number: uniqsketch then writes the line, and a querysketch that asks
 * (indexFormatDefect) refuses the index unless it reads that format. One older
 * than the key passes over the line like any other it does not know.
 */
static constexpr unsigned TREE_INDEX_FORMAT = 1;

/**
 * Append to build_params.tsv the line that names the index's format,
 * `index_format<TAB>N`, after those writeTreeBuildParams wrote. Returns whether
 * the line was written: the file opened, and the write and the close went
 * through (a full disk may show only at the close).
 */
inline bool appendIndexFormat(const std::string& buildParamsPath, unsigned format) {
    std::ofstream out(buildParamsPath, std::ios::app);
    out << "index_format\t" << format << "\n";
    out.close();
    return !out.fail();
}

/**
 * Record in build_params.tsv that the index is of format `format`
 * (appendIndexFormat). The build calls this only for a format above 1. Format 1
 * is the file without the line, so the build_params.tsv of a build, which is
 * compared byte for byte with those of earlier builds (cmp_index.sh), is the one
 * it always was.
 *
 * A line that cannot be written ends the build, with exit status 1 and a message
 * naming the file, as a line that the file's other writers cannot write does
 * (closeWritten in writeTreeBuildParams, recordMinhashSize and recordTreeFile):
 * an index of a later layout that lacks this one is read as format 1 by every
 * querysketch, with exit status 0.
 */
inline void recordIndexFormat(const std::string& buildParamsPath, unsigned format) {
    if (appendIndexFormat(buildParamsPath, format)) return;
    std::cerr << "Error: could not write the index's format (index_format) to " << buildParamsPath << "\n";
    exit(EXIT_FAILURE);
}

/**
 * Is the tree index whose build_params.tsv is `buildParamsPath` of a format this
 * binary reads? Returns an empty string, or why it is not or cannot be said to
 * be: the value in the file that says so, with the highest format read
 * (TREE_INDEX_FORMAT), or what kept the file from being read. The query asks
 * this before it reads any other file of the index and stops with the answer.
 *
 * A directory without the file (an index older than build_params.tsv) and a
 * file without an `index_format` line are format 1. The value of such a line,
 * the text after the tab, must be a plain integer from 1 to TREE_INDEX_FORMAT,
 * digits and nothing else. Read as the other numbers of the file are, by
 * std::stoul into an unsigned, `1.0` and `1x` would be format 1, 4294967297
 * would be format 1 as well, and `x` would leave the default. Every such line
 * is held to this, so a file that names two formats is refused for the one this
 * binary does not read, wherever it stands. A carriage return before the line
 * end is part of the line ending, as it is for the other keys of the file
 * (loadTreeBuildParams): in a file saved with CRLF line endings the line is
 * read as its number.
 *
 * A file that is there and cannot be opened, or cannot be read to its end, is
 * refused with the system's reason: its index may be of any format. Taken as no
 * file, which is how the query took it before, it made an index of a later
 * layout one of format 1. "There" is a name in the directory (lstat), so a link
 * to nothing is refused as well, and a directory whose names cannot be looked
 * up is left to the query's next file. The file is read through a C stream,
 * whose error flag tells a read that failed from the end of the file; a
 * std::ifstream may give both as the end of the file.
 *
 * This is apart from loadTreeBuildParams, whose record is advisory: there a
 * malformed value leaves a default and a key that is not known is passed over,
 * `index_format` among them. The format is not advisory: it decides whether the
 * rest of the index means what this binary takes it to mean.
 */
inline std::string indexFormatDefect(const std::string& buildParamsPath) {
    const std::string key = "index_format\t";
    const std::string highest = "this binary reads index formats up to " + std::to_string(TREE_INDEX_FORMAT);
    const std::string needed = "; the index's format is read from it";
    std::FILE* in = std::fopen(buildParamsPath.c_str(), "rb");
    if (!in) {
        const int why = errno;
        struct stat entry;
        if (lstat(buildParamsPath.c_str(), &entry) != 0) return std::string();       // no such file: format 1
        return std::string("the file is there and cannot be opened (") + std::strerror(why) + ")" + needed;
    }
    // The whole file. A read that gives less than was asked for is the last: the
    // end of the file, or a read that failed, and then errno is its reason.
    std::string text;
    char buf[4096];
    size_t got;
    int why;
    do {
        got = std::fread(buf, 1, sizeof buf, in);
        why = errno;
        text.append(buf, got);
    } while (got == sizeof buf);
    const bool failed = std::ferror(in) != 0;
    std::fclose(in);
    if (failed) return std::string("the file cannot be read to its end (") + std::strerror(why) + ")" + needed;

    std::istringstream lines(text);
    std::string line;
    while (std::getline(lines, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.compare(0, key.size(), key) != 0) continue;
        const std::string value = line.substr(key.size());
        // The first digit that counts: none in an empty value, none in zeros.
        const size_t first = value.find_first_not_of('0');
        if (first == std::string::npos || value.find_first_not_of("0123456789") != std::string::npos) {
            // The value as the message shows it: every byte that is not a printing
            // ASCII character as an escape, and a backslash doubled, so that the
            // value is printing ASCII whatever the file holds. Shown as it is, a
            // carriage return in the value sends a terminal back to the start of
            // the line, where the rest of the message overwrites the file name and
            // the value; a byte from 0x80 on can be a control character to a
            // terminal as well (0x9b, or c2 9b in UTF-8).
            std::string shown;
            for (const char c : value) {
                const unsigned char u = static_cast<unsigned char>(c);
                if (c == '\\') shown += "\\\\";
                else if (c == '\r') shown += "\\r";
                else if (c == '\t') shown += "\\t";
                else if (u >= 0x20 && u < 0x7f) shown += c;
                else {
                    shown += "\\x";
                    shown += "0123456789abcdef"[u >> 4];
                    shown += "0123456789abcdef"[u & 15];
                }
            }
            return "index_format `" + shown + "' is not a plain positive integer (" + highest + "; damaged index?)";
        }
        // More than ten digits is above any unsigned, and too long for std::stoull from twenty on.
        if (value.size() - first > 10 || std::stoull(value) > TREE_INDEX_FORMAT)
            return "index_format " + value + ": " + highest +
                   " (use the querysketch of the uniqsketch version that built the index)";
    }
    return std::string();
}

/**
 * Does the sketch given as --ref number the leaves of this tree? `leafRef` is
 * refId -> name as the query's index has it (empty for a leaf without signatures),
 * `recorded` the names in leaves.tsv (empty for an index older than that file).
 * Returns an empty string, or what does not fit.
 *
 * The within-group sketch, its carriers and the query's leaf bookkeeping all go
 * by the leaf sketch's refIds. A sketch with another numbering (a level sketch of
 * the same index, a flat sketch of the same genomes, whose order is the command
 * line's) used to be accepted with at most "ignoring it" for leaves.tsv, and the
 * rows that followed carried one reference's name with another's signatures.
 */
inline std::string leafSketchMismatch(const std::vector<std::string>& leafRef,
                                      const std::vector<std::string>& recorded,
                                      const std::vector<TreeNode>& tree) {
    if (leafRef.empty()) return std::string();        // no leaf has a signature of its own
    if (!recorded.empty()) {
        if (leafRef.size() != recorded.size())
            return "it numbers " + std::to_string(leafRef.size()) + " references, the tree has " +
                   std::to_string(recorded.size()) + " leaves (leaves.tsv)";
        for (size_t i = 0; i < leafRef.size(); i++)
            if (!leafRef[i].empty() && leafRef[i] != recorded[i])
                return "its reference " + std::to_string(i) + " is " + leafRef[i] + ", leaf " +
                       std::to_string(i) + " of the tree is " + recorded[i] + " (leaves.tsv)";
        return std::string();
    }
    std::unordered_set<std::string> leaves;
    for (const TreeNode& n : tree)
        if (n.isLeaf) leaves.insert(getBaseId(n.filePath));
    for (const std::string& name : leafRef)
        if (!name.empty() && !leaves.count(name)) return "its reference " + name + " is not a leaf of the tree";
    return std::string();
}

/**
 * The leaf numbering of a tree index: `<outdir>/leaves.tsv`, one row per leaf
 * reference in refId order (`ref_id`, `name`, `file_path`).
 *
 * The leaf sketch, the within-group sketch and its carriers column all refer to
 * leaves by this refId, but a leaf with no signatures of its own has no line in
 * either sketch, so until this file existed the query could not name it: it
 * could neither report it nor recognise it as the carrier of a within-group
 * signature. On a 5 493-genome E. coli index 416 leaves were in that position,
 * and one of them (a K-12 derivative at 90 % abundance) put 5 667 of its reads
 * into a relative's within-group signatures because the carrier mask could not
 * see it. Written by uniqsketch; loadTreeLeaves returns an empty vector for an
 * index that predates it, and the query then falls back to the names the
 * sketches carry.
 */
inline std::string treeLeavesPath(const std::string& treeDir) {
    return treeDir + "/leaves.tsv";
}

inline void writeTreeLeaves(const std::string& path, const std::vector<std::string>& refFiles) {
    std::ofstream out(path);
    out << "ref_id\tname\tfile_path\n";
    for (size_t i = 0; i < refFiles.size(); i++)
        out << i << "\t" << getBaseId(refFiles[i]) << "\t" << refFiles[i] << "\n";
    // Without this file, or with an earlier build's, the query names the leaves
    // that have no signature of their own wrongly or not at all: a file that
    // could not be written ends the build (closeWritten).
    closeWritten(out, path);
}

/** refId -> leaf name, or an empty vector when the file is absent. */
inline std::vector<std::string> loadTreeLeaves(const std::string& path) {
    std::vector<std::string> names;
    std::ifstream in(path);
    if (!in) return names;
    std::string line;
    std::getline(in, line);                       // header
    while (std::getline(in, line)) {
        size_t a = line.find('\t');
        if (a == std::string::npos) continue;
        size_t b = line.find('\t', a + 1);
        unsigned id = 0;
        try { id = static_cast<unsigned>(std::stoul(line.substr(0, a))); } catch (const std::exception&) { continue; }
        if (id >= names.size()) names.resize(id + 1);
        names[id] = line.substr(a + 1, (b == std::string::npos ? line.size() : b) - a - 1);
    }
    return names;
}

inline TreeBuildParams loadTreeBuildParams(const std::string& path) {
    TreeBuildParams p;
    std::ifstream in(path);
    if (!in) return p;
    std::string line;
    while (std::getline(in, line)) {
        // A carriage return before the line feed is part of the line ending, as in
        // a list file, for every key. Left in the value, the `1\r`, `central\r` and
        // `blocked\r` of a file saved with CRLF line endings were not 1, central or
        // blocked: the index was read as one built without a strict margin, with
        // the largest member as node representative and with another Bloom filter,
        // and the query returned 0 (on the index of test/tree_rules, another table
        // for four of seven samples).
        if (!line.empty() && line.back() == '\r') line.pop_back();
        size_t tab = line.find('\t');
        if (tab == std::string::npos) continue;
        std::string key = line.substr(0, tab), val = line.substr(tab + 1);
        try {
            if (key == "kmer") p.kmerLen = static_cast<unsigned>(std::stoul(val));
            else if (key == "cov") p.sketchnum = std::stoi(val);
            else if (key == "min_margin") p.minMargin = static_cast<unsigned>(std::stoul(val));
            else if (key == "strict_margin") p.strictMargin = (val == "1");
            else if (key == "max_homopolymer") p.maxHomopolymer = static_cast<unsigned>(std::stoul(val));
            else if (key == "run_margin") p.runMargin = static_cast<unsigned>(std::stoul(val));
            else if (key == "circular") p.circular = (val == "1");
            else if (key == "node_carriers") p.nodeCarriers = static_cast<unsigned>(std::stoul(val));
            else if (key == "node_representative") p.centralRepresentative = (val == "central");
            else if (key == "group_signatures") p.groupSignatures = (val == "1");
            else if (key == "tree") p.thresholds = val;
            else if (key == "bloom_filter") p.bloomFilter = val;
            else if (key == "entropy") {
                // The number as the build writes it (shortestNumber of a finite
                // threshold) and nothing else; any other value leaves the threshold
                // unrecorded: text that is no number, and text that strtod reads as
                // one and no build writes, as 0x1p-1 (0.5), 1e-999 (0), 0.80, +0.8,
                // -0 or 1e+01 (10). Read with strtod, not std::stod, which throws on
                // 1e-320, a threshold -e takes. Of two such lines the later one
                // counts, as for every key of the file; a build writes one.
                const double threshold = std::strtod(val.c_str(), nullptr);
                if (std::isfinite(threshold) && shortestNumber(threshold) == val) {
                    p.entropyThreshold = threshold;
                    p.entropyRecorded = true;
                }
            }
        } catch (const std::exception&) {
            // A malformed value leaves that field at its default; the record is
            // advisory, so this must never take the query down.
        }
    }
    p.loaded = true;
    return p;
}

/**
 * Load a hierarchical tree from a tree TSV file.
 *
 * @param treeFile  Path to the tree TSV file.
 * @return Vector of TreeNode.
 */
inline std::vector<TreeNode> loadTree(const std::string& treeFile) {
    std::vector<TreeNode> tree;
    std::ifstream in(treeFile);
    std::string line;
    std::getline(in, line); // skip header

    while (std::getline(in, line)) {
        if (line.empty()) continue;

        // Split on tabs explicitly: the children column (index 5) is empty for leaf
        // nodes, and stream (>>) extraction would silently skip that empty field and
        // shift every later column left (reading the file path as the children list).
        std::vector<std::string> col;
        std::string field;
        std::istringstream ls(line);
        while (std::getline(ls, field, '\t')) {
            col.push_back(field);
        }
        if (col.size() < 5) continue;  // malformed row

        TreeNode node;
        try {
            node.id = static_cast<unsigned>(std::stoul(col[0]));
            node.name = col[1];
            node.level = static_cast<unsigned>(std::stoul(col[2]));
            node.parentId = std::stoi(col[3]);
            node.isLeaf = (col[4] == "yes");
            std::string childrenStr = (col.size() > 5) ? col[5] : "";
            node.filePath = (col.size() > 6) ? col[6] : "";

            if (!childrenStr.empty() && childrenStr != "-") {
                std::istringstream cs(childrenStr);
                std::string token;
                while (std::getline(cs, token, ',')) {
                    if (!token.empty()) {
                        node.children.push_back(std::stoi(token));
                    }
                }
            }
        } catch (const std::exception&) {
            // A number that is not one: the conversions threw and the query died
            // on an uncaught exception.
            std::cerr << "Error: " << treeFile << ": cannot parse the row (damaged index?):\n" << line << "\n";
            exit(EXIT_FAILURE);
        }
        tree.push_back(std::move(node));
    }
    return tree;
}

/**
 * What is wrong with the structure of a loaded tree, or an empty string.
 *
 * treeLevelPartition walks from every leaf up its parents. It took a parent id
 * that is not in the file with unordered_map::at (an uncaught exception: a
 * tree_index.tsv cut short loses its internal nodes first, they are written
 * last), followed a cycle of parents for ever, and from a file with no rows
 * made a tree without leaves, for which the query took the coarsest level
 * sketch for the leaf sketch and reported a node's hits as a strain. The query
 * asks this once after loadTree and stops with the answer.
 */
inline std::string treeDefect(const std::vector<TreeNode>& tree) {
    std::unordered_map<unsigned, size_t> byId;
    size_t leaves = 0;
    for (size_t i = 0; i < tree.size(); i++) {
        if (!byId.emplace(tree[i].id, i).second)
            return "node id " + std::to_string(tree[i].id) + " appears twice";
        leaves += tree[i].isLeaf;
    }
    if (leaves == 0) return "no leaf node";
    for (const TreeNode& n : tree) {
        size_t steps = 0;
        for (int pid = n.parentId; pid != -1; ++steps) {
            auto it = pid < 0 ? byId.end() : byId.find(static_cast<unsigned>(pid));
            if (it == byId.end())
                return "node " + std::to_string(n.id) + " (" + n.name + ") has an ancestor with id " +
                       std::to_string(pid) + ", which is not in the file";
            if (steps > tree.size())
                return "node " + std::to_string(n.id) + " (" + n.name + ") is its own ancestor";
            pid = tree[it->second].parentId;
        }
    }
    return std::string();
}

#endif // TREESKETCHUTIL_HPP_