#ifndef SKETCHPAIRSUTIL_HPP_
#define SKETCHPAIRSUTIL_HPP_

// buildHierarchicalTree (TreeSketchUtil.hpp) takes the path of this header only where
// this header's guard is defined when it is compiled. Included after it, the header
// would leave a build above directPairRefs() references on the pair map without a word.
#ifdef TREESKETCHUTIL_HPP_
#error "SketchPairsUtil.hpp must be included before TreeSketchUtil.hpp"
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

/**
 * The merge candidates of a --tree build above the size countSharedSketchHashes
 * (ClusterUtil.hpp) counts in dense arrays, 20 000 references.
 *
 * uniqsketch includes this header, before TreeSketchUtil.hpp, and so do the tree
 * test and the headers test; nothing querysketch compiles does.
 * buildHierarchicalTree takes the path below only where this header's guard is
 * defined, so the translation unit of querysketch, which compiles
 * TreeSketchUtil.hpp and builds no tree, is the one it was, token for token, and
 * its binary the same file. With sketchPairsBelow in ClusterUtil.hpp, which
 * querysketch compiles too, the binary was another (g++ 7.3.1: two instantiations
 * of scanFasta that no query calls changed size).
 */

/**
 * The largest reference set buildHierarchicalTree hands to countSharedSketchHashes.
 * That function counts sets up to 20 000 references in dense arrays, and the trees
 * of those sets are the validated ones: they stay the same files. A larger set
 * takes sketchPairsBelow. A reference to the number, so that the tree test can send
 * a small set down that path.
 */
inline size_t& directPairRefs() {
    static size_t refs = 20000;
    return refs;
}

/**
 * A pair of references, i < j, and the estimate of the k-mers that separate them
 * (the uniqueEst of clusterReferencesMinHash, ClusterUtil.hpp).
 */
struct SketchPairEstimate { unsigned i, j; double est; };

/**
 * The pairs of references that share a sketch hash and whose estimate is below
 * `limit`, without the pair map: row i of `rows` receives the pairs (i, j) with j
 * ascending. A pair that shares no hash is in no row, whatever its estimate, as it
 * is not in the map. For sets above the size countSharedSketchHashes counts in
 * dense arrays. That function then makes one map increment per (hash, pair) visit
 * of every hash held by `cap` references or fewer, on one thread, and keeps every
 * pair that shares a hash in the map; where a hash is held by more than `cap`
 * references the pairs go from a first map into a sorted list and from there into
 * the map. On synthetic references of one species (the sketches of 5 493 E. coli
 * and near-copies of them): at 55 000 references 2.5e11 increments of 450 to
 * 630 ns, 30 to 43 hours extrapolated, and about 90 GB estimated for 1.5 billion
 * pairs.
 *
 * Here the inverted index is two sorted arrays (the references of every hash held
 * by two or more, ascending), a thread takes a reference i and counts, in an array
 * of its own, the shared hashes of i with every j > i by walking the lists of i's
 * hashes from i on, and keeps the pairs below the limit. Every (hash, pair) visit is
 * one array increment and the rows are independent. The counts are those of
 * countSharedSketchHashes and the estimate is formed by the same expression, so the
 * pairs and estimates are the ones the map gives (at the real constants, on 21 000
 * synthetic references: no difference in 220 489 500 pairs), and they are the same
 * whatever the thread count: a row is written by the one thread that counts it and
 * depends on nothing another thread does. At 55 000 references, with the pairs
 * gathered in one list: 305 s on 4 threads and 3.4 GB.
 *
 * A pair is held once, in its row, and a row is allocated at its size: a thread
 * collects a row in a list it reuses and copies it out. Gathered into one list and
 * copied from there into the list of the merges, each list growing by doubling, the
 * pairs were held three times over: with every pair of 21 000 references below the
 * limit the tree step peaked at 11.6 GB, and peaks at 3.4 GB with the rows, 16
 * bytes a pair.
 *
 * Returns an empty string, or what is wrong, and then leaves `rows` empty. While
 * the index is sorted it takes 24 bytes per sketch hash beside the sketches, and it
 * names the list of a hash by a 32-bit number: more than `mostLists` hashes held by
 * two references or more (4 294 967 295; the tree test lowers it) are refused,
 * because the numbers would wrap and the pairs would then be counted on the lists
 * of other hashes without a word.
 */
inline std::string sketchPairsBelow(const std::vector<std::vector<uint64_t>>& sketches,
                                    const std::vector<size_t>& kmerCount, double limit,
                                    std::vector<std::vector<SketchPairEstimate>>& rows,
                                    size_t mostLists = UINT32_MAX) {
    const size_t n = sketches.size();
    const size_t most = std::min<size_t>(mostLists, UINT32_MAX);
    rows.clear();
    struct Post { uint64_t h; uint32_t ref, pos; };
    std::vector<size_t> start(n + 1, 0);
    for (size_t i = 0; i < n; i++) start[i + 1] = start[i] + sketches[i].size();
    const size_t total = start[n];
    std::vector<Post> posts(total);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; i++)
        for (size_t k = 0; k < sketches[i].size(); k++)
            posts[start[i] + k] = {sketches[i][k], static_cast<uint32_t>(i), static_cast<uint32_t>(k)};
    // By hash, then by reference. A sketch holds a hash once, so no two entries
    // compare equal and there is one sorted order, whatever std::sort does with
    // equal elements.
    std::sort(posts.begin(), posts.end(), [](const Post& a, const Post& b) { return a.h != b.h ? a.h < b.h : a.ref < b.ref; });
    std::vector<uint32_t> refs;                     // the lists, one after the other
    std::vector<size_t> listStart;                  // list id -> its first element in refs
    std::vector<uint32_t> listOf(total, UINT32_MAX);   // sketch entry -> the list of its hash, or none
    refs.reserve(total);
    for (size_t a = 0; a < total;) {
        size_t b = a;
        while (b < total && posts[b].h == posts[a].h) ++b;
        if (b - a >= 2) {
            if (listStart.size() >= most)
                return "more than " + std::to_string(most) + " sketch hashes are held by two references or more, "
                       "and the tree step numbers them in 32 bits (a smaller --minhash-size leaves fewer)";
            const uint32_t id = static_cast<uint32_t>(listStart.size());
            listStart.push_back(refs.size());
            for (size_t x = a; x < b; x++) {
                refs.push_back(posts[x].ref);
                listOf[start[posts[x].ref] + posts[x].pos] = id;
            }
        }
        a = b;
    }
    listStart.push_back(refs.size());
    posts = {}; posts.shrink_to_fit();
    rows.resize(n);
    #pragma omp parallel
    {
        std::vector<uint32_t> shared(n, 0);
        std::vector<SketchPairEstimate> row;
        #pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < n; i++) {
            for (size_t k = start[i]; k < start[i + 1]; k++) {
                const uint32_t id = listOf[k];
                if (id == UINT32_MAX) continue;
                const uint32_t* lo = refs.data() + listStart[id];
                const uint32_t* hi = refs.data() + listStart[id + 1];
                for (const uint32_t* p = std::upper_bound(lo, hi, static_cast<uint32_t>(i)); p < hi; ++p) ++shared[*p];
            }
            row.clear();
            for (size_t j = i + 1; j < n; j++) {
                const uint32_t c = shared[j];
                if (!c) continue;                   // no hash in common: not a pair, as in the map
                shared[j] = 0;
                // The two share a hash, so neither sketch is empty and denom is not 0.
                const size_t denom = std::min(sketches[i].size(), sketches[j].size());
                const double overlap = static_cast<double>(c) / static_cast<double>(denom);
                const double uniqueEst = static_cast<double>(std::min(kmerCount[i], kmerCount[j])) * (1.0 - overlap);
                if (uniqueEst < limit) row.push_back({static_cast<unsigned>(i), static_cast<unsigned>(j), uniqueEst});
            }
            rows[i].assign(row.begin(), row.end());
        }
    }
    return std::string();
}

#endif // SKETCHPAIRSUTIL_HPP_
