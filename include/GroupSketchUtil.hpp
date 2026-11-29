#ifndef GROUPSKETCHUTIL_HPP_
#define GROUPSKETCHUTIL_HPP_

#include <dirent.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "UniqSketchUtil.hpp"
#include "QuerySketchUtil.hpp"
#include "TreeSketchUtil.hpp"
#include "FileUtil.hpp"
#include "NodeCarrierUtil.hpp"
#include "ntcard.hpp"

/**
 * Within-group leaf signatures.
 *
 * A leaf's ordinary signatures are its k-mers that occur in no other genome of
 * the index. For a strain with close relatives that pool is small, and it is
 * small for a reason that has nothing to do with the relatives: most of what the
 * strain does not share with its siblings it does share with some unrelated
 * genome elsewhere in the index, so global uniqueness throws it away. On 120
 * E. coli genomes the k-mers of a strain absent from its siblings but present
 * somewhere else outnumbered its globally unique k-mers by a median 3.2x, and by
 * 26x for the strain with the smallest global pool.
 *
 * Those k-mers can still separate the strain from its siblings, provided the
 * genomes that carry them are not in the sample. This header builds them as a
 * second signature set: for each leaf, k-mers unique within its group (the
 * leaves under its direct parent node), selected like ordinary signatures, each
 * recorded with the list of other genomes in the index that contain it (its
 * carriers). The query uses a within-group signature only when none of its
 * carriers is a candidate for the sample; see runTreeQuery. Global signatures
 * stay in use throughout, so the extra set can add evidence but never remove it.
 *
 * The residual risk is a carrier present below the candidate floor: its reads
 * then land on the shared signatures at that level. The floor is one hit at any
 * coarse level, so this needs a genome too rare for a single read to reach one
 * of its group's several thousand coarse signatures.
 */

/** A leaf's within-group signature with its provenance and carriers. */
struct GroupSignature {
    std::string seq;                 // canonical k-mer
    unsigned refId;                  // leaf it belongs to (leaf sketch numbering)
    std::string refName;
    std::string contig;
    unsigned pos;
    std::string node;                // group node the uniqueness was computed within
    std::vector<unsigned> carriers;  // other leaves (refIds) containing this k-mer
};

/**
 * Groups for within-group selection: one per internal node that has at least
 * one leaf as a direct child. The node's members are all its descendant leaves;
 * candidates are computed for its direct leaf children only (deeper leaves get
 * theirs from the finer node they hang off).
 */
struct SignatureGroup {
    std::string nodeName;
    std::vector<unsigned> members;      // all descendant leaves (refIds)
    std::vector<unsigned> directLeaves; // members whose parent is this node
};

inline std::vector<SignatureGroup> signatureGroups(const std::vector<TreeNode>& tree,
                                                   const std::vector<std::string>& refFiles) {
    std::unordered_map<std::string, unsigned> idOf;
    for (unsigned i = 0; i < refFiles.size(); i++) idOf[refFiles[i]] = i;
    std::unordered_map<unsigned, size_t> byId;
    for (size_t i = 0; i < tree.size(); i++) byId[tree[i].id] = i;

    // Descendant leaves per node.
    std::function<void(size_t, std::vector<unsigned>&)> collect =
        [&](size_t idx, std::vector<unsigned>& out) {
            const TreeNode& n = tree[idx];
            if (n.isLeaf) {
                auto it = idOf.find(n.filePath);
                if (it != idOf.end()) out.push_back(it->second);
                return;
            }
            for (unsigned c : n.children) {
                auto ci = byId.find(c);
                if (ci != byId.end()) collect(ci->second, out);
            }
        };

    std::map<unsigned, SignatureGroup> groups;   // by node id, for a stable order
    for (size_t i = 0; i < tree.size(); i++) {
        const TreeNode& n = tree[i];
        if (!n.isLeaf || n.parentId == -1) continue;
        auto pit = byId.find(static_cast<unsigned>(n.parentId));
        auto lit = idOf.find(n.filePath);
        if (pit == byId.end() || lit == idOf.end()) continue;
        SignatureGroup& g = groups[static_cast<unsigned>(n.parentId)];
        if (g.members.empty()) {
            g.nodeName = tree[pit->second].name;
            collect(pit->second, g.members);
            std::sort(g.members.begin(), g.members.end());
        }
        g.directLeaves.push_back(lit->second);
    }
    std::vector<SignatureGroup> out;
    for (auto& kv : groups)
        if (kv.second.members.size() >= 2) out.push_back(std::move(kv.second));
    return out;
}

/**
 * Signatures by canonical hash, for the passes that ask of every k-mer of every
 * genome whether it is a signature (findCarriers, reportReachability): one flat
 * table from the hash to a run of signature indices, ascending, where there was an
 * unordered_map of vectors. A probe is one cache line instead of a bucket, a node
 * and a vector's storage, and its address is known from the hash alone, so it can
 * be asked for ahead of its use (scanSignatures).
 */
class SignatureIndex {
public:
    /** @param seqOf  seqOf(i) is the sequence of signature i, for i < n. */
    template <typename SeqOf>
    SignatureIndex(size_t n, unsigned k, SeqOf seqOf) : table_(n) {
        std::vector<uint32_t> runOf(n);               // signature -> its run (one per distinct hash)
        std::vector<uint32_t> count;                  // run -> signatures in it
        for (size_t i = 0; i < n; i++) {
            bool inserted = false;
            runOf[i] = table_.findOrInsert(NTC64(seqOf(i).c_str(), k), static_cast<uint32_t>(count.size()), inserted);
            if (inserted) count.push_back(0);
            count[runOf[i]]++;
        }
        start_.assign(count.size() + 1, 0);
        for (size_t r = 0; r < count.size(); r++) start_[r + 1] = start_[r] + count[r];
        members_.resize(n);
        std::vector<uint32_t> next(start_.begin(), start_.end() - 1);
        for (size_t i = 0; i < n; i++) members_[next[runOf[i]]++] = static_cast<uint32_t>(i);
    }
    /** Ask for the slot find(h) will look at (a hint, see forEachKmerAhead). */
    void prefetch(uint64_t h) const { table_.prefetch(h); }
    /** The signatures whose hash is h, as [first, last), ascending; empty when there are none. */
    std::pair<const uint32_t*, const uint32_t*> find(uint64_t h) const {
        const uint32_t* run = table_.find(h);
        if (!run) return {nullptr, nullptr};
        return {members_.data() + start_[*run], members_.data() + start_[*run + 1]};
    }
private:
    KmerTable table_;                                 // hash -> run
    std::vector<uint32_t> start_, members_;           // run r is members_[start_[r] .. start_[r + 1])
};

/**
 * fn(signature index, pointer to the k-mer in the genome) for every k-mer of the
 * genome at `path` whose hash is a signature's, in genome order and, for one k-mer,
 * in signature order: the loop findCarriers and reportReachability each had, with the
 * table slot asked for when the k-mer is hashed and probed sixteen k-mers later
 * (forEachKmerAhead). The caller confirms the sequence (kmerMatches), as before.
 */
template <typename Fn>
inline void scanSignatures(const UniqSketchConfig& cfg, const std::string& path, const SignatureIndex& index, Fn fn) {
    scanFasta(path, [&](const std::string&, const std::string& seq, size_t) {
        if (seq.size() < cfg.kmerLen) return;
        forEachKmerAhead(seq, 1, cfg.kmerLen,
            [&](const uint64_t* hVal) { index.prefetch(hVal[0]); },
            [&](const uint64_t* hVal, size_t pos) {
                const auto run = index.find(hVal[0]);
                for (const uint32_t* q = run.first; q != run.second; ++q) fn(*q, seq.c_str() + pos);
            });
    }, wrapPad(cfg));
}

/**
 * Fill in the carriers of every signature: each genome of the index other than
 * the signature's own leaf that contains the k-mer. One pass over each genome,
 * probing a hash-keyed view of the signatures and confirming the sequence on a
 * probe hit, exactly as the query does with reads.
 */
inline void findCarriers(const UniqSketchConfig& cfg, std::vector<GroupSignature>& sigs,
                         const std::vector<std::string>& refFiles) {
    if (sigs.empty()) return;
    const SignatureIndex index(sigs.size(), cfg.kmerLen, [&](size_t i) -> const std::string& { return sigs[i].seq; });

    // Per genome, the signatures it carries, as a list. This was a bit per (genome,
    // signature), held for every genome to the end and then walked on one thread:
    // genomes x signatures bits and as many tests (3.84 GB and 3.1e10 on 5 493 E. coli,
    // both growing as the power 1.75 to 1.96 of the index), where the lists hold the
    // carriers found (3.1e8 there). `mark` stays, private to the genome's thread, so
    // that a k-mer the genome has twice is listed once.
    std::vector<std::vector<uint32_t>> hit(refFiles.size());
    #pragma omp parallel for schedule(dynamic)
    for (unsigned g = 0; g < refFiles.size(); g++) {
        std::vector<bool> mark(sigs.size(), false);
        std::vector<uint32_t> mine;
        scanSignatures(cfg, refFiles[g], index, [&](uint32_t idx, const char* kp) {
            if (sigs[idx].refId != g && !mark[idx] && kmerMatches(kp, sigs[idx].seq)) {
                mark[idx] = true;
                mine.push_back(idx);
            }
        });
        std::sort(mine.begin(), mine.end());      // signature order, for the walk below
        hit[g] = std::move(mine);
    }
    // Genome by genome in id order, so every signature's carriers are ascending, as
    // they were.
    for (unsigned g = 0; g < refFiles.size(); g++) {
        for (uint32_t i : hit[g]) sigs[i].carriers.push_back(g);
        std::vector<uint32_t>().swap(hit[g]);
    }
}

inline std::string groupSketchPath(const std::string& outdir) {
    return outdir + "/sketch_group.tsv";
}

inline void writeGroupSketch(const std::string& path, const std::vector<GroupSignature>& sigs,
                             unsigned numRef) {
    std::ofstream out(path);
    for (const GroupSignature& s : sigs) {
        out << s.seq << "\t" << s.refId << "\t" << s.refName << "\t" << numRef
            << "\t" << s.contig << "\t" << s.pos << "\t";
        if (s.carriers.empty()) out << "-";
        for (size_t i = 0; i < s.carriers.size(); i++) out << (i ? "," : "") << s.carriers[i];
        out << "\t" << s.node << "\n";
    }
    closeWritten(out, path);
}

/**
 * Build the within-group signature set for a tree index.
 *
 * Must run after the leaf sketch, with the same `refFiles` order (it defines the
 * refIds) and the universe distinct filter from that build (for the margin
 * check). Signatures already present in the leaf sketch are not repeated.
 *
 * The work is laid out so that a many-core machine stays busy on many small
 * groups. Filter sizes come from ntCard's estimate per group, computed from one
 * sampling pass over the genomes (ntSample, estimateCardinality). Candidate identification is
 * the ordinary distinct/solid filter pass: each group's members go into its
 * filters with every thread on that group (GroupScanner, so the result does not
 * depend on the thread count), then the direct leaves of a whole batch of groups
 * are scanned for candidates as one flat list of (group, leaf) jobs with the
 * batch's filters live at once, so a group of two genomes does not leave the
 * rest of the machine idle; a batch takes as many groups as fit in the memory
 * the main build's own filters already used, so peak memory does not grow with
 * the number of groups. Candidates are written only for the direct leaves, the
 * only ones selected from here.
 * Selection is one flat list of (group, leaf) jobs, each writing to its own
 * buffer, so the output order is fixed regardless of scheduling. The sequential
 * form of this (one group after another, one leaf after another) took 23
 * minutes on 120 E. coli genomes, most of it in the single-threaded margin
 * checks over 21 million candidates.
 *
 * @return Number of signatures written.
 */
inline size_t buildGroupSketch(const UniqSketchConfig& cfg, const std::vector<TreeNode>& tree,
                               const std::vector<std::string>& refFiles,
                               const BloomFilter& universeDbf) {
    using Clock = std::chrono::steady_clock;
    auto since = [](Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now() - t).count();
    };

    std::vector<SignatureGroup> groups = signatureGroups(tree, refFiles);
    if (groups.empty()) return 0;

    // Global signatures per leaf, so the within-group set holds only the extra ones.
    std::vector<std::unordered_set<std::string>> globalSigs(refFiles.size());
    {
        std::ifstream in(cfg.outfile);
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream ls(line);
            std::string seq; unsigned refId;
            if (ls >> seq >> refId && refId < globalSigs.size()) globalSigs[refId].insert(seq);
        }
    }

    std::string groupRoot = cfg.outdir + "/groups";
    mkdir(groupRoot.c_str(), 0777);

    // Per-group configuration: the ordinary pipeline's settings over the group's
    // genomes alone, output under groups/g<i>. The leaf numbering stays the
    // index-wide one; only the filter sizes are the group's.
    // Filter sizes: ntCard's estimate for each group's members. ntCard's sample of
    // a genome set is the union of its samples of the genomes (ntSample,
    // estimateCardinality), so every genome is sampled once, in parallel, and each
    // group's estimate is a merge; the estimates, and so the filters and the
    // index, are the ones getCardinality gave group by group when it counted into
    // a table (419 s on 5 493 genomes, 512 MB allocated, zeroed and walked per call).
    Clock::time_point t = Clock::now();
    std::vector<CardinalitySample> card(refFiles.size());
    {
        std::vector<char> needed(refFiles.size(), 0);
        for (const SignatureGroup& g : groups) for (unsigned m : g.members) needed[m] = 1;
        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < refFiles.size(); i++)
            if (needed[i]) card[i] = ntSample(refFiles[i], cfg.kmerLen);
    }
    std::vector<UniqSketchConfig> gcfg(groups.size(), cfg);
    std::vector<bool> usable(groups.size(), false);
    for (size_t gi = 0; gi < groups.size(); gi++) {
        UniqSketchConfig& c = gcfg[gi];
        c.outdir = groupRoot + "/g" + std::to_string(gi);
        c.refstat = c.outdir + "/db_uniq_count.tsv";
        c.numRef = groups[gi].members.size();
        mkdir(c.outdir.c_str(), 0777);
        std::vector<const CardinalitySample*> parts;
        for (unsigned m : groups[gi].members) parts.push_back(&card[m]);
        size_t total = 0;
        estimateCardinality(parts, total, c.dbfSize, c.sbfSize);
        usable[gi] = resolveBloomSizes(total, c.dbfSize, c.sbfSize);
    }
    card = {};
    const double secCardinality = since(t);

    // Candidates unique within each group. Every member genome goes into the
    // group's distinct/solid filter pair; every direct leaf is then scanned
    // against the solid filter (a k-mer distinct but not solid within the group
    // is in exactly one member). Same filters and sizes as identifyUniqKmers
    // would build for the group, so the candidate files are the ones it would
    // write, minus the members that are not direct leaves.
    t = Clock::now();
    std::vector<std::vector<int>> candCount(groups.size());   // per direct leaf
    const size_t budgetBits = cfg.m1() + cfg.m2();
    GroupScanner scanner(cfg);                                 // scratch shared by every group
    for (size_t batchStart = 0; batchStart < groups.size();) {
        size_t batchEnd = batchStart;
        for (size_t bits = 0; batchEnd < groups.size(); batchEnd++) {
            size_t need = usable[batchEnd] ? gcfg[batchEnd].m1() + gcfg[batchEnd].m2() : 0;
            if (batchEnd > batchStart && bits + need > budgetBits) break;
            bits += need;
        }

        std::vector<std::unique_ptr<BloomFilter>> dbf(groups.size()), sbf(groups.size());
        std::vector<std::pair<unsigned, unsigned>> scanJobs;   // (group, refId)
        for (size_t gi = batchStart; gi < batchEnd; gi++) {
            if (!usable[gi]) continue;
            dbf[gi].reset(new BloomFilter(gcfg[gi].m1(), gcfg[gi].nhash1, gcfg[gi].kmerLen));
            sbf[gi].reset(new BloomFilter(gcfg[gi].m2(), gcfg[gi].nhash2, gcfg[gi].kmerLen));
            for (unsigned l : groups[gi].directLeaves) scanJobs.emplace_back(gi, l);
            candCount[gi].assign(groups[gi].directLeaves.size(), 0);
        }

        // Each group's members into its filters, one group at a time with every
        // thread on it (GroupScanner): the same filters on any thread count, and
        // a group of twenty genomes no longer waits on one thread. Members went
        // into the filters one per thread before, over a flat list of (group,
        // member) jobs, which was order-dependent in the same way as the level
        // scans.
        for (size_t gi = batchStart; gi < batchEnd; gi++) {
            if (!usable[gi]) continue;
            std::vector<std::vector<std::string>> singles;
            for (unsigned m : groups[gi].members) singles.push_back({refFiles[m]});
            scanner.load(singles, *dbf[gi], *sbf[gi]);
        }
        #pragma omp parallel for schedule(dynamic)
        for (size_t j = 0; j < scanJobs.size(); j++) {
            unsigned gi = scanJobs[j].first, leaf = scanJobs[j].second;
            const auto& dl = groups[gi].directLeaves;
            int slot = static_cast<int>(std::find(dl.begin(), dl.end(), leaf) - dl.begin());
            checkRef(gcfg[gi], refFiles[leaf], slot, *sbf[gi], candCount[gi]);
        }

        // The group's stat file, as identifyUniqKmers writes it: candidate path,
        // count, and the leaf's index-wide refId.
        for (size_t gi = batchStart; gi < batchEnd; gi++) {
            if (!usable[gi]) continue;
            std::ofstream stat(gcfg[gi].refstat);
            const auto& dl = groups[gi].directLeaves;
            for (size_t i = 0; i < dl.size(); i++)
                stat << candidatePath(gcfg[gi].outdir, refFiles[dl[i]]) << "\t"
                     << candCount[gi][i] << "\t" << dl[i] << "\n";
            closeWritten(stat, gcfg[gi].refstat);
        }
        batchStart = batchEnd;
    }
    const double secCandidates = since(t);

    // Select for every direct leaf, with the leaf sketch's numbering and the
    // universe margin. Candidates are unique within their group by construction
    // (and across groups by the leaf-sketch exclusion below), so no claim filter
    // is needed between leaves; see getUniqSet.
    t = Clock::now();
    struct SelectJob { unsigned group, leaf; };
    std::vector<SelectJob> selectJobs;
    for (size_t gi = 0; gi < groups.size(); gi++) {
        if (!usable[gi]) continue;
        for (unsigned l : groups[gi].directLeaves)
            selectJobs.push_back({static_cast<unsigned>(gi), l});
    }
    std::vector<std::ostringstream> picked(selectJobs.size());
    size_t totalSelected = 0;
    #pragma omp parallel for schedule(dynamic) reduction(+:totalSelected)
    for (size_t j = 0; j < selectJobs.size(); j++) {
        const SelectJob& sj = selectJobs[j];
        std::string candPath = candidatePath(gcfg[sj.group].outdir, refFiles[sj.leaf]);
        totalSelected += getUniqSet(cfg, candPath, sj.leaf, picked[j], universeDbf).selected;
        if (!cfg.keepCandidates) std::remove(candPath.c_str());   // scratch from here on (buildSketch)
    }

    std::vector<GroupSignature> all;
    for (size_t j = 0; j < selectJobs.size(); j++) {
        std::istringstream lines(picked[j].str());
        std::string line;
        while (std::getline(lines, line)) {
            std::istringstream ls(line);
            GroupSignature s;
            unsigned numRef;
            ls >> s.seq >> s.refId >> s.refName >> numRef >> s.contig >> s.pos;
            if (ls.fail()) continue;
            if (globalSigs[s.refId].count(s.seq)) continue;
            s.node = groups[selectJobs[j].group].nodeName;
            all.push_back(std::move(s));
        }
    }
    const double secSelection = since(t);

    t = Clock::now();
    findCarriers(cfg, all, refFiles);
    writeGroupSketch(groupSketchPath(cfg.outdir), all, static_cast<unsigned>(refFiles.size()));
    const double secCarriers = since(t);

    size_t totalCandidates = 0, withCarriers = 0;
    for (const auto& counts : candCount)
        for (int n : counts) totalCandidates += static_cast<size_t>(n);
    for (const auto& s : all) withCarriers += !s.carriers.empty();
    std::cerr << "Within-group signatures: " << groups.size() << " groups, "
              << totalCandidates << " candidates, " << totalSelected << " selected, "
              << all.size() << " written (" << totalSelected - all.size()
              << " already in the leaf sketch), " << withCarriers << " with at least one carrier\n"
              << "Within-group build time (s): cardinality " << std::setprecision(1) << std::fixed
              << secCardinality << ", candidates " << secCandidates << ", selection "
              << secSelection << ", carriers " << secCarriers << "\n";
    return all.size();
}

/**
 * Load sketch_group.tsv. Returns an empty vector when the file is absent. Lines
 * with fewer than the eight fields are skipped, as the stream-based parser this
 * replaced skipped them (an istringstream per line cost 0.4 s on 200 k lines).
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
        std::vector<std::pair<size_t, size_t>> f(8);
        while (pos < end && std::getline(in, line)) {
            pos += line.size() + 1;
            size_t n = 0, i = 0;
            while (n < 8) {
                while (i < line.size() && (line[i] == '\t' || line[i] == ' ')) ++i;
                if (i >= line.size()) break;
                size_t b = i;
                while (i < line.size() && line[i] != '\t' && line[i] != ' ') ++i;
                f[n++] = {b, i - b};
            }
            if (n < 8) continue;
            GroupSignature g;
            g.seq.assign(line, f[0].first, f[0].second);
            g.refId = static_cast<unsigned>(std::strtoul(line.c_str() + f[1].first, nullptr, 10));
            g.refName.assign(line, f[2].first, f[2].second);
            g.contig.assign(line, f[4].first, f[4].second);
            g.pos = static_cast<unsigned>(std::strtoul(line.c_str() + f[5].first, nullptr, 10));
            if (line[f[6].first] != '-') {
                const char* p = line.c_str() + f[6].first;
                const char* e = p + f[6].second;
                while (p < e) {
                    char* q = nullptr;
                    unsigned long v = std::strtoul(p, &q, 10);
                    if (q == p) break;
                    g.carriers.push_back(static_cast<unsigned>(v));
                    p = (q < e && *q == ',') ? q + 1 : q;
                }
            }
            g.node.assign(line, f[7].first, f[7].second);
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
 * What each leaf of a tree index can be reported through, and which leaves no
 * query can report at all.
 *
 * A leaf is reported as a strain through its own signatures (the leaf sketch) or
 * its within-group signatures, and as a member of a family through the signatures
 * of an ancestor node that its genome carries. A node's signatures are its
 * representative's k-mers absent from every genome outside the node, which in a
 * dense set is often the representative's private sequence, so a member may carry
 * none of them (on 5 493 E. coli genomes, 2 408 leaves had at least one such
 * ancestor). A leaf with no signatures of its own, none within its group and none
 * of any ancestor's carried cannot be reported by any query at any threshold: a
 * sample that is only that genome yields an empty table. 56 of the 5 493 were in
 * that position, 42 of them the K-12 core (MG1655, BW25113 and their derivatives),
 * whose lineage the clustering had split across nodes so that nothing of the core
 * was unique to any node.
 *
 * One pass over every genome against a hash-keyed view of all level signatures,
 * confirming the sequence on a probe hit as findCarriers does. Writes
 * <outdir>/ancestor_signatures.tsv, one row per (leaf, ancestor node) with the
 * node's signature count and how many the leaf carries, and
 * <outdir>/reachability.tsv, one row per leaf with its own and within-group
 * counts, its ancestors, and a status: own, group, family or none. The stderr
 * summary names the leaves with status none (the first 20).
 *
 * @param levels  Tree levels whose sketch files exist (sketch_level_<L>.tsv).
 */
inline std::string ancestorSignaturesPath(const std::string& outdir) {
    return outdir + "/ancestor_signatures.tsv";
}
/** Key of a node at a level in the ancestor-signature table: "<node>@<level>". A node
 *  spanning several levels has a different signature draw at each. */
inline std::string ancestorKey(const std::string& node, unsigned level) {
    return node + "@" + std::to_string(level);
}
/**
 * Load ancestor_signatures.tsv: leaf -> (node@level -> signatures of that node the leaf
 * genome carries). Empty when the file is absent (an index built before the table).
 */
inline std::unordered_map<std::string, std::unordered_map<std::string, size_t>>
loadAncestorSignatures(const std::string& path) {
    std::unordered_map<std::string, std::unordered_map<std::string, size_t>> out;
    std::ifstream in(path);
    if (!in.good()) return out;
    std::string line;
    std::getline(in, line);   // header
    while (std::getline(in, line)) {
        std::vector<std::string> f;
        size_t b = 0;
        for (size_t e; (e = line.find('\t', b)) != std::string::npos; b = e + 1) f.push_back(line.substr(b, e - b));
        f.push_back(line.substr(b));
        if (f.size() < 5) continue;
        out[f[0]][ancestorKey(f[2], static_cast<unsigned>(std::strtoul(f[1].c_str(), nullptr, 10)))] =
            std::strtoul(f[4].c_str(), nullptr, 10);
    }
    return out;
}
inline std::string reachabilityPath(const std::string& outdir) {
    return outdir + "/reachability.tsv";
}
inline void reportReachability(const UniqSketchConfig& cfg, const std::vector<TreeNode>& tree,
                               const std::vector<std::string>& refFiles,
                               const std::vector<unsigned>& levels, bool writeCarriers = false) {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    const size_t numRef = refFiles.size();

    // Own and within-group signatures per leaf, counted from the files as written.
    auto countByRef = [&](const std::string& path) {
        std::vector<size_t> n(numRef, 0);
        std::ifstream in(path);
        std::string line;
        while (std::getline(in, line)) {
            size_t a = line.find('\t');
            if (a == std::string::npos) continue;
            size_t b = line.find('\t', a + 1);
            unsigned long id = std::strtoul(line.c_str() + a + 1, nullptr, 10);
            if (b != std::string::npos && id < numRef) n[id]++;
        }
        return n;
    };
    const std::vector<size_t> leafSigs = countByRef(cfg.outfile);
    const std::vector<size_t> groupSigs = countByRef(groupSketchPath(cfg.outdir));

    // The partition of the leaves at every level, and each leaf's entry there.
    std::vector<std::vector<LevelEntry>> entries;                      // per level, in `levels` order
    std::vector<std::unordered_map<std::string, unsigned>> repEntry;   // per level: rep basename -> entry
    std::vector<std::vector<int>> leafEntry;                           // per level: refId -> entry, -1 if none
    {
        std::unordered_map<std::string, unsigned> leafId;
        for (unsigned g = 0; g < numRef; g++) leafId[getBaseId(refFiles[g])] = g;
        std::map<unsigned, std::vector<LevelEntry>> byLevel;
        for (auto& [lvl, ents] : treeLevelPartition(tree)) byLevel[lvl] = std::move(ents);
        for (unsigned lvl : levels) {
            entries.push_back(byLevel.count(lvl) ? byLevel[lvl] : std::vector<LevelEntry>());
            std::unordered_map<std::string, unsigned> re;
            std::vector<int> le(numRef, -1);
            for (unsigned e = 0; e < entries.back().size(); e++) {
                re[getBaseId(entries.back()[e].repPath)] = e;
                for (const std::string& p : entries.back()[e].leafPaths) {
                    auto it = leafId.find(getBaseId(p));
                    if (it != leafId.end()) le[it->second] = static_cast<int>(e);
                }
            }
            repEntry.push_back(std::move(re));
            leafEntry.push_back(std::move(le));
        }
    }

    // Every level signature: sequence, level index, entry index; and per (level,
    // entry) the number of signatures.
    std::vector<std::string> sigSeq;
    std::vector<unsigned> sigLevel, sigEntry;
    std::vector<std::vector<size_t>> nodeTotal(levels.size());
    std::vector<std::vector<int>> lineSig(levels.size());   // per level: file line -> signature, -1 if none
    for (size_t li = 0; li < levels.size(); li++) {
        nodeTotal[li].assign(entries[li].size(), 0);
        std::ifstream in(cfg.outdir + "/sketch_level_" + std::to_string(levels[li]) + ".tsv");
        std::string line;
        while (std::getline(in, line)) {
            lineSig[li].push_back(-1);
            size_t a = line.find('\t');
            if (a == std::string::npos) continue;
            size_t b = line.find('\t', a + 1);
            if (b == std::string::npos) continue;
            size_t c = line.find('\t', b + 1);
            if (c == std::string::npos) continue;
            auto it = repEntry[li].find(line.substr(b + 1, c - b - 1));
            if (it == repEntry[li].end()) continue;
            lineSig[li].back() = static_cast<int>(sigSeq.size());
            sigSeq.push_back(line.substr(0, a));
            sigLevel.push_back(static_cast<unsigned>(li));
            sigEntry.push_back(it->second);
            nodeTotal[li][it->second]++;
        }
    }
    const SignatureIndex index(sigSeq.size(), cfg.kmerLen, [&](size_t i) -> const std::string& { return sigSeq[i]; });

    // One pass per genome: distinct signatures of each ancestor that the genome carries,
    // and, when asked, the genomes outside a signature's node that contain it (its
    // carriers, NodeCarrierUtil.hpp), recorded in the level sketch afterwards.
    std::vector<std::vector<size_t>> carried(numRef, std::vector<size_t>(levels.size(), 0));
    std::vector<std::vector<unsigned>> sigCarriers(writeCarriers ? sigSeq.size() : 0);
    #pragma omp parallel for schedule(dynamic)
    for (unsigned g = 0; g < numRef; g++) {
        std::vector<bool> seen(sigSeq.size(), false);
        std::vector<unsigned> outside;                    // signatures of other nodes this genome carries
        scanSignatures(cfg, refFiles[g], index, [&](uint32_t idx, const char* kp) {
            if (seen[idx] || !kmerMatches(kp, sigSeq[idx])) return;
            seen[idx] = true;
            const unsigned li = sigLevel[idx];
            if (leafEntry[li][g] == static_cast<int>(sigEntry[idx])) carried[g][li]++;
            else if (writeCarriers) outside.push_back(idx);
        });
        if (writeCarriers && !outside.empty()) {
            #pragma omp critical(sigCarriers)
            for (unsigned idx : outside) sigCarriers[idx].push_back(g);
        }
    }
    if (writeCarriers) {
        // Rewrite each level sketch with the carriers as a seventh column (comma-separated
        // leaf ids, `-` for none), in leaf order so the file does not depend on scheduling.
        size_t withCarriers = 0, carrierEntries = 0;
        for (auto& v : sigCarriers) {
            std::sort(v.begin(), v.end());
            if (!v.empty()) { ++withCarriers; carrierEntries += v.size(); }
        }
        for (size_t li = 0; li < levels.size(); li++) {
            const std::string path = cfg.outdir + "/sketch_level_" + std::to_string(levels[li]) + ".tsv";
            const std::string tmp = path + ".carriers.tmp";
            std::ifstream in(path);
            std::ofstream out(tmp);
            std::string line;
            size_t ln = 0;
            while (std::getline(in, line)) {
                // keep the six documented fields; a seventh from an earlier pass is replaced
                size_t p = 0;
                for (int f = 0; f < 6 && p != std::string::npos; f++) p = line.find('\t', p + (f ? 1 : 0));
                if (p != std::string::npos) line.erase(p);
                out << line << "\t";
                const int idx = ln < lineSig[li].size() ? lineSig[li][ln] : -1;
                if (idx < 0 || sigCarriers[idx].empty()) out << "-";
                else for (size_t i = 0; i < sigCarriers[idx].size(); i++) out << (i ? "," : "") << sigCarriers[idx][i];
                out << "\n";
                ++ln;
            }
            in.close();
            // The copy takes the sketch's place only if it is whole and the rename
            // succeeds. Neither was looked at: where the copy could not be written
            // the sketch kept its six columns, in which the query reads every
            // signature as the node's own, and the build ended with exit status 0.
            closeWritten(out, tmp);
            if (std::rename(tmp.c_str(), path.c_str()) != 0) {
                std::cerr << "Error: could not replace " + path + " with " + tmp + ", its copy with the carriers column\n";
                exit(EXIT_FAILURE);
            }
        }
        std::cerr << "Node carriers: " << withCarriers << " of " << sigSeq.size()
                  << " level signatures have carriers (" << carrierEntries << " carrier entries); "
                     "recorded in the level sketches\n";
    }

    // Tables and summary.
    std::ofstream anc(ancestorSignaturesPath(cfg.outdir));
    anc << "leaf\tlevel\tnode\tnode_signatures\tcarried\n";
    std::ofstream reach(reachabilityPath(cfg.outdir));
    reach << "ref_id\tname\tleaf_signatures\tgroup_signatures\tancestors\tstatus\n";
    size_t own = 0, group = 0, family = 0, none = 0;
    std::vector<std::string> unreachable;
    for (unsigned g = 0; g < numRef; g++) {
        const std::string name = getBaseId(refFiles[g]);
        std::string ancestors;
        size_t familySigs = 0;
        for (size_t li = 0; li < levels.size(); li++) {
            const int e = leafEntry[li][g];
            if (!ancestors.empty()) ancestors += ";";
            ancestors += "L" + std::to_string(levels[li]) + ":";
            if (e < 0 || !entries[li][e].isNode) { ancestors += "-"; continue; }
            const LevelEntry& ent = entries[li][e];
            ancestors += ent.name + ":" + std::to_string(carried[g][li]) + "/" + std::to_string(nodeTotal[li][e]);
            familySigs += carried[g][li];
            anc << name << "\t" << levels[li] << "\t" << ent.name << "\t" << nodeTotal[li][e]
                << "\t" << carried[g][li] << "\n";
        }
        const char* status;
        if (leafSigs[g] > 0) { status = "own"; ++own; }
        else if (groupSigs[g] > 0) { status = "group"; ++group; }
        else if (familySigs > 0) { status = "family"; ++family; }
        else { status = "none"; ++none; unreachable.push_back(name); }
        reach << g << "\t" << name << "\t" << leafSigs[g] << "\t" << groupSigs[g] << "\t"
              << ancestors << "\t" << status << "\n";
    }
    // Both tables are the build's last files, and the summary below names one of
    // them. The query takes from ancestor_signatures.tsv how much of a node each
    // member carries, and where the table could not be written it took an earlier
    // build's, left in its place. Either ends the build if it is not whole
    // (closeWritten), before the summary is given.
    closeWritten(anc, ancestorSignaturesPath(cfg.outdir));
    closeWritten(reach, reachabilityPath(cfg.outdir));
    std::cerr << "Reachability: " << own << " references have leaf signatures, " << group
              << " only within-group signatures, " << family
              << " only a family row (an ancestor's signatures carried), " << none
              << " nothing at any level";
    if (none) {
        std::cerr << " and cannot be reported by any query:";
        const size_t show = std::min<size_t>(unreachable.size(), 20);
        for (size_t i = 0; i < show; i++) std::cerr << (i ? ", " : " ") << unreachable[i];
        if (unreachable.size() > show) std::cerr << " and " << unreachable.size() - show << " more";
    }
    std::cerr << " (" << reachabilityPath(cfg.outdir) << ")\n";
    std::cerr << "Reachability scan time (s): " << std::setprecision(1) << std::fixed
              << std::chrono::duration<double>(Clock::now() - t0).count() << "\n";
}

/** Per node, the member its signatures come from and why: <outdir>/node_representatives.tsv. */
inline std::string nodeRepresentativesPath(const std::string& outdir) {
    return outdir + "/node_representatives.tsv";
}

/**
 * Remove from `outdir` what an earlier tree build may have left there under the
 * names a tree build does not write every time: sketch_level_<L>.tsv for every L
 * (a level gets a sketch when the tree has clusters there that the next level
 * does not repeat), sketch_group.tsv (written when within-group signatures are
 * built and the tree has a group) and node_representatives.tsv (when a
 * representative is chosen). A build with other thresholds, other references,
 * another tree file or --no-group-signatures left those of the earlier build
 * among its own, and they are read as part of the index: the query loads
 * sketch_group.tsv and, for every level of the tree, the level sketch it finds,
 * and the build's reachability pass counts both. Before this, on the 16 genomes
 * of test/tree_rules, nine rebuilds into the directory of the three-level index,
 * the 40 samples queried on each and on the same build into an empty directory:
 * 15 of 360 queries gave another table (the within-group signatures of the
 * earlier build, in 12 of them under another leaf numbering) and 40 were refused
 * (a level sketch of the earlier build taken for --ref); every rebuild ended
 * with exit status 0, five with another reachability.tsv.
 *
 * Nothing else is removed. The other files a tree build writes at the top of the
 * directory it writes every time. The candidate files of the earlier build
 * (<name>.cand and <name>.carried there, under level_<L>/ and under groups/), the
 * stat files beside them and the sketch_level_<L>.tsv.carriers.tmp of a build
 * that stopped while it copied a level sketch are scratch that no query opens.
 *
 * The files go together or not at all: an index that has lost some of them is
 * still read by the query, as another index (the index of test/tree_rules
 * without the three kinds of file: 39 of 39 samples end with exit status 0, 19
 * with another table). So what is under the names is looked at first, and
 * nothing is removed when one of them is not a file this build may take away:
 * - a regular file that is write-protected. Removing a file asks leave of the
 *   directory, not of the file, but no build could write over such a file: one
 *   that came to a level sketch it could not write stopped there, with the index
 *   as it was;
 * - a symbolic link: someone keeps that sketch elsewhere. Removed as a link, the
 *   file it points at would keep the earlier build's bytes while the directory
 *   gets this build's file. Written through, as it was before there was a
 *   removal, that file got this build's bytes, and of a level sketch with
 *   carriers only its first form, six columns: the copy with the carriers column
 *   took the link's place. The build does neither;
 * - anything else that is not a regular file, a directory for one. No build
 *   left it.
 * The same when the directory cannot be listed: the level sketches in it cannot
 * be found.
 *
 * @param removed  Receives the names removed: the level sketches by level, then
 *                 the other two.
 * @return Empty, or why the build cannot go on, worded to follow the directory's
 *         name: nothing was removed, or `removed` holds what was before a removal
 *         failed.
 */
inline std::string removeEarlierTreeFiles(const std::string& outdir, std::vector<std::string>& removed) {
    removed.clear();
    const std::string prefix = "sketch_level_", suffix = ".tsv";
    std::vector<std::pair<unsigned long, std::string>> levels;      // (L, sketch_level_<L>.tsv) found in the directory
    DIR* dir = opendir(outdir.c_str());
    if (!dir) return "cannot be listed, so what an earlier tree build left in it cannot be removed";
    while (const struct dirent* entry = readdir(dir)) {
        const std::string name = entry->d_name;
        if (name.size() <= prefix.size() + suffix.size() || name.compare(0, prefix.size(), prefix) != 0 ||
            name.compare(name.size() - suffix.size(), suffix.size(), suffix) != 0) continue;
        // A level as the build spells it: decimal digits, no leading zero.
        const std::string level = name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
        if (level.size() > 9 || level.find_first_not_of("0123456789") != std::string::npos ||
            (level.size() > 1 && level[0] == '0')) continue;
        levels.emplace_back(std::stoul(level), name);
    }
    closedir(dir);
    std::sort(levels.begin(), levels.end());
    std::vector<std::string> paths;
    for (const auto& level : levels) paths.push_back(outdir + "/" + level.second);
    paths.push_back(groupSketchPath(outdir));
    paths.push_back(nodeRepresentativesPath(outdir));
    auto nameOf = [&](const std::string& path) { return path.substr(outdir.size() + 1); };

    std::vector<std::string> there;
    std::string inTheWay;
    for (const std::string& path : paths) {
        struct stat st;
        if (lstat(path.c_str(), &st) != 0) continue;                        // not there
        there.push_back(path);
        // lstat, so that a link is seen as one; access would ask the file it points at.
        const char* why = S_ISLNK(st.st_mode) ? "a symbolic link" : !S_ISREG(st.st_mode) ? "not a file" :
                          access(path.c_str(), W_OK) != 0 ? "write-protected" : nullptr;
        if (why) inTheWay += (inTheWay.empty() ? "" : ", ") + nameOf(path) + " (" + why + ")";
    }
    if (!inTheWay.empty())
        return "cannot remove " + inTheWay + ", which a tree build removes before it writes its own; "
               "nothing was removed";
    for (const std::string& path : there) {
        if (std::remove(path.c_str()) != 0)
            return "cannot remove " + nameOf(path) + ", which a tree build removes before it writes its own";
        removed.push_back(nameOf(path));
    }
    return std::string();
}

#endif // GROUPSKETCHUTIL_HPP_
