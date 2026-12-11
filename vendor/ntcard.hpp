/*
 * Copyright Hamid Mohamadi.
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License. See the LICENSE accompanying this file
 * for the specific language governing permissions and limitations under
 * the License.
 */

// Adapted from ntCard https://github.com/bcgsc/ntCard

#ifndef NTCARD_HPP_
#define NTCARD_HPP_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "ntHashIterator.hpp"
#include "kseq_gz.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace opt {
size_t rBuck;
unsigned rBits(27);
unsigned sBits(11);
unsigned sMask;
unsigned covMax(65536);
size_t nSamp(2);
size_t nK(1);
bool samH(true);
}

/**
 * Classify a hash value into a sampling bucket and increment the counter.
 *
 * @param hVal  Hash value to classify.
 * @param t_Counter  Counter array for sampling buckets.
 */
inline void ntComp(uint64_t hVal, uint16_t* t_Counter) {
    uint64_t indBit = opt::nSamp;
    if (hVal >> (64 - opt::sBits) == 1) {
        indBit = 0;
    }
    if (hVal >> (64 - opt::sBits) == opt::sMask) {
        indBit = 1;
    }
    if (indBit < opt::nSamp) {
        size_t shVal = hVal & (opt::rBuck - 1);
        #pragma omp atomic
        ++t_Counter[indBit * opt::rBuck + shVal];
    }
}

/**
 * Hash all k-mers in a sequence and update sampling counters.
 *
 * @param seq  DNA sequence.
 * @param kList  List of k-mer sizes.
 * @param t_Counter  Counter array for sampling buckets.
 * @param totKmer  Per-k total k-mer counts (output).
 */
inline void ntRead(const std::string& seq, const std::vector<unsigned>& kList,
                   uint16_t* t_Counter, size_t totKmer[]) {
    for (unsigned k = 0; k < kList.size(); k++) {
        ntHashIterator itr(seq, 1, kList[k]);
        while (itr != itr.end()) {
            ntComp((*itr)[0], t_Counter + k * opt::nSamp * opt::rBuck);
            ++itr;
            ++totKmer[k];
        }
    }
}

/**
 * Compute cardinality estimates from sampling counters.
 *
 * Estimates F0 (distinct k-mers) and f1 (k-mers seen once), which is all
 * getCardinality reports: the Bloom filters are sized from F0 and F0 - f1.
 * Upstream ntCard continues from here to the whole frequency spectrum
 * f2..f_covMax with an O(covMax^2) recurrence. With covMax = 65536 that took
 * about 1.9 s per call, for output no caller read, on every index build and
 * every query, and once per group in the within-group signature build (60 s of
 * a 100 s phase on 120 E. coli genomes). F0 and f1 are computed exactly as
 * before, so filter sizes, and with them every index and result, are unchanged.
 *
 * @param t_Counter  Counter array from sampling.
 * @param F0Mean  Estimated number of distinct k-mers (output).
 * @param fMean  Frequency estimates (output); only fMean[1] is filled in.
 */
void compEst(const uint16_t* t_Counter, double& F0Mean, std::vector<double>& fMean) {
    std::vector<std::vector<unsigned>> p(opt::nSamp, std::vector<unsigned>(opt::covMax, 0));
    for (size_t i = 0; i < opt::nSamp; i++) {
        for (size_t j = 0; j < opt::rBuck; j++) {
            ++p[i][t_Counter[i * opt::rBuck + j]];
        }
    }

    // pMean[i]: mean over samples of the number of counters holding value i.
    double pMean0 = 0.0, pMean1 = 0.0;
    for (size_t j = 0; j < opt::nSamp; j++) {
        pMean0 += p[j][0];
        pMean1 += p[j][1];
    }
    pMean0 /= static_cast<double>(opt::nSamp);
    pMean1 /= static_cast<double>(opt::nSamp);

    // No sampled k-mer (an empty sample, or one too small to reach the sample):
    // every counter is zero, the estimate below is 0 * NaN cast to an integer,
    // which is undefined. Nothing to estimate; the callers fall back to the exact
    // k-mer count (resolveBloomSizes) or report an input without k-mers.
    if (pMean0 >= static_cast<double>(opt::rBuck)) {
        F0Mean = 0.0;
        fMean[1] = 0.0;
        return;
    }

    F0Mean = static_cast<double>(
        (opt::rBits * std::log(2) - std::log(pMean0)) *
        (static_cast<size_t>(1) << (opt::sBits + opt::rBits)));

    fMean[1] = -1.0 * pMean1 / (pMean0 * (std::log(pMean0) - opt::rBits * std::log(2)));
    fMean[1] = std::abs(static_cast<ssize_t>(fMean[1] * F0Mean));
}

/**
 * The cardinality estimate counted into ntCard's table, as getCardinality made it
 * before it took its numbers from the samples (below): every sampled k-mer
 * increments one of 2 x 2^27 16-bit counters, and compEst reads F0 and f1 off the
 * table. The table is 512 MB, allocated, zeroed and walked on every call whatever
 * the input holds: 0.36-0.37 s of serial work and about 527 MB resident. No tool
 * calls this function. It is the reference the unit test holds getCardinality to
 * (testCardinalitySamples in treesketchtest), which would otherwise compare the
 * estimate from the samples with itself.
 *
 * Parameters and return value as getCardinality.
 */
inline bool getCardinalityDense(size_t& kmerNum, size_t& dbsize, size_t& sbsize,
                                unsigned kmer_len, unsigned num_thread,
                                const std::vector<std::string>& inFiles) {
    std::vector<unsigned> kList = {kmer_len};
    std::vector<size_t> totalKmers(kList.size(), 0);
    opt::rBuck = static_cast<size_t>(1) << opt::rBits;
    opt::sMask = (static_cast<size_t>(1) << (opt::sBits - 1)) - 1;
    uint16_t* t_Counter = new uint16_t[opt::nK * opt::nSamp * opt::rBuck]();

#ifdef _OPENMP
    omp_set_num_threads(num_thread);
#endif

    #pragma omp parallel for schedule(dynamic)
    for (unsigned file_i = 0; file_i < inFiles.size(); ++file_i) {
        size_t totKmer[kList.size()];
        for (unsigned k = 0; k < kList.size(); k++) {
            totKmer[k] = 0;
        }
        GzInput* fp = GzInput::open(inFiles[file_i].c_str());
        kseq_t* record = kseq_init(fp);
        while (kseq_read(record) >= 0) {
            std::string seq(record->seq.s, record->seq.l);
            ntRead(seq, kList, t_Counter, totKmer);
        }
        kseq_destroy(record);
        GzInput::close(fp);
        for (unsigned k = 0; k < kList.size(); k++) {
            #pragma omp atomic
            totalKmers[k] += totKmer[k];
        }
    }

    double F0Mean = 0.0;
    std::vector<double> fMean(opt::covMax, 0.0);
    compEst(t_Counter, F0Mean, fMean);

    kmerNum = totalKmers[0];
    dbsize = static_cast<size_t>(F0Mean);
    sbsize = dbsize - static_cast<size_t>(fMean[1]);

    delete[] t_Counter;
    return false;
}

/**
 * The sample ntCard draws from one file, kept instead of counted: the counter
 * slots (indBit * rBuck + shVal, as ntComp indexes them) its sampled k-mers fall
 * into, with multiplicity, sorted, and the file's k-mer count. The counter table is
 * additive over files, so the sample of a set of files is the concatenation of
 * their samples, and the estimate getCardinality would compute for the set
 * (estimateCardinality) comes from the merged slots alone. About one k-mer in a
 * thousand is sampled (two of 2^sBits top-bit patterns), 5 k slots for a 5 Mb
 * genome.
 */
struct CardinalitySample {
    std::vector<uint32_t> slots;
    size_t kmers = 0;
};

inline CardinalitySample ntSample(const std::string& file, unsigned kmerLen) {
    // The values getCardinality gives opt::rBuck and opt::sMask, as locals: ntSample
    // runs on every thread of the within-group sampling loop, and assigning the two
    // globals here was a data race (the same constants from every thread).
    const size_t rBuck = static_cast<size_t>(1) << opt::rBits;
    const unsigned sMask = (static_cast<size_t>(1) << (opt::sBits - 1)) - 1;
    CardinalitySample out;
    GzInput* fp = GzInput::open(file.c_str());
    kseq_t* record = kseq_init(fp);
    while (kseq_read(record) >= 0) {
        std::string seq(record->seq.s, record->seq.l);
        ntHashIterator itr(seq, 1, kmerLen);
        while (itr != itr.end()) {
            const uint64_t hVal = (*itr)[0];
            uint64_t indBit = opt::nSamp;
            if (hVal >> (64 - opt::sBits) == 1) indBit = 0;
            if (hVal >> (64 - opt::sBits) == sMask) indBit = 1;
            if (indBit < opt::nSamp)
                out.slots.push_back(static_cast<uint32_t>(indBit * rBuck + (hVal & (rBuck - 1))));
            ++itr;
            ++out.kmers;
        }
    }
    kseq_destroy(record);
    GzInput::close(fp);
    std::sort(out.slots.begin(), out.slots.end());
    return out;
}

/**
 * getCardinality's estimate for the union of the files behind `parts`, from their
 * samples: the same F0 and f1 as compEst reads off the counter table (a slot's
 * count taken as the uint16 the table would hold), so the same filter sizes.
 * Linear in the samples rather than in the 2^28-entry table, which
 * getCardinalityDense allocates, zeroes and walks on every call: the within-group
 * build on 5493 genomes made 1125 such calls, 419 s, now one pass over the
 * genomes and a merge per group.
 */
inline void estimateCardinality(const std::vector<const CardinalitySample*>& parts,
                                size_t& kmerNum, size_t& dbsize, size_t& sbsize) {
    opt::rBuck = static_cast<size_t>(1) << opt::rBits;
    std::vector<uint32_t> slots;
    size_t total = 0;
    kmerNum = 0;
    for (const CardinalitySample* p : parts) { total += p->slots.size(); kmerNum += p->kmers; }
    slots.reserve(total);
    for (const CardinalitySample* p : parts) slots.insert(slots.end(), p->slots.begin(), p->slots.end());
    std::sort(slots.begin(), slots.end());
    // Per sample index: counters at zero (every slot not seen, and any whose uint16
    // count wrapped to zero) and counters at one.
    std::vector<size_t> zeros(opt::nSamp, opt::rBuck), ones(opt::nSamp, 0);
    for (size_t i = 0; i < slots.size();) {
        size_t j = i + 1;
        while (j < slots.size() && slots[j] == slots[i]) ++j;
        const size_t s = slots[i] / opt::rBuck;
        const uint16_t c = static_cast<uint16_t>(j - i);
        if (c != 0) --zeros[s];
        if (c == 1) ++ones[s];
        i = j;
    }
    double pMean0 = 0.0, pMean1 = 0.0;
    for (size_t j = 0; j < opt::nSamp; j++) {
        pMean0 += static_cast<unsigned>(zeros[j]);
        pMean1 += static_cast<unsigned>(ones[j]);
    }
    pMean0 /= static_cast<double>(opt::nSamp);
    pMean1 /= static_cast<double>(opt::nSamp);
    if (pMean0 >= static_cast<double>(opt::rBuck)) {   // nothing sampled: see compEst
        dbsize = 0;
        sbsize = 0;
        return;
    }
    const double F0Mean = static_cast<double>(
        (opt::rBits * std::log(2) - std::log(pMean0)) *
        (static_cast<size_t>(1) << (opt::sBits + opt::rBits)));
    double f1 = -1.0 * pMean1 / (pMean0 * (std::log(pMean0) - opt::rBits * std::log(2)));
    f1 = std::abs(static_cast<ssize_t>(f1 * F0Mean));
    dbsize = static_cast<size_t>(F0Mean);
    sbsize = dbsize - static_cast<size_t>(f1);
}

/**
 * Estimate k-mer cardinality from input sequence files.
 *
 * The files are sampled in parallel (ntSample) and the estimate is computed from
 * the merged samples (estimateCardinality): the three numbers the counter table
 * gives (getCardinalityDense), the wrap of its 16-bit counters included, so the
 * same filter sizes and the same index. The table cost 0.36-0.37 s and about
 * 527 MB on every call, in every build and every --solid query, whatever they
 * read: the 8-phage tree build took 1.20-1.25 s and 532 MB at one thread and takes
 * 0.36-0.37 s and 33 MB.
 *
 * The samples grow with the input, where the table did not: 4 bytes for each
 * sampled k-mer, about one k-mer in a thousand, held a second time while they are
 * merged. On 5493 E. coli genomes at 32 threads the call raises the resident set
 * by 971-973 MB, where the call with the table raised it by 1013-1022 MB, and
 * takes 7.0 s for 9.0-9.2 s; it holds 34 kB more for every genome there, so from
 * about 7000 such genomes on it holds more than the table did.
 *
 * @param kmerNum  Total number of k-mers processed (output).
 * @param dbsize  Estimated number of distinct k-mers (output).
 * @param sbsize  Estimated number of solid k-mers (output).
 * @param kmer_len  K-mer length.
 * @param num_thread  Number of threads.
 * @param inFiles  Input sequence file paths.
 * @return Always returns false.
 */
bool getCardinality(size_t& kmerNum, size_t& dbsize, size_t& sbsize,
                    unsigned kmer_len, unsigned num_thread,
                    const std::vector<std::string>& inFiles) {
    // ntCard's two derived globals, as this function has always left them. Nothing
    // below reads them (ntSample has them as locals, estimateCardinality sets the
    // one it reads); ntComp and compEst do.
    opt::rBuck = static_cast<size_t>(1) << opt::rBits;
    opt::sMask = (static_cast<size_t>(1) << (opt::sBits - 1)) - 1;

    // The thread count of the loop below. It stays set after the call, as it always
    // has: the tools set the same count in main(), and the in-process builds of
    // treesketchtest and e2etest run on the count those suites gave here. Without
    // OpenMP (headerstest is compiled so) there is no count to set, and the cast
    // keeps the compiler from reporting a parameter without a use.
#ifdef _OPENMP
    omp_set_num_threads(num_thread);
#else
    (void)num_thread;
#endif

    std::vector<CardinalitySample> samples(inFiles.size());
    #pragma omp parallel for schedule(dynamic)
    for (unsigned file_i = 0; file_i < inFiles.size(); ++file_i) {
        samples[file_i] = ntSample(inFiles[file_i], kmer_len);
    }

    std::vector<const CardinalitySample*> parts;
    parts.reserve(samples.size());
    for (const CardinalitySample& sample : samples) {
        parts.push_back(&sample);
    }
    estimateCardinality(parts, kmerNum, dbsize, sbsize);
    return false;
}
#endif // NTCARD_HPP_
