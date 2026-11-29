/*
 * Copyright Hamid Mohamadi.
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License. See the LICENSE accompanying this file
 * for the specific language governing permissions and limitations under
 * the License.
 */

// Adapted from ntHash https://github.com/bcgsc/ntHash

#ifndef BLOOMFILTER_HPP_
#define BLOOMFILTER_HPP_

#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <mutex>

#include "nthash.hpp"

// The class below is the standard Bloom filter: one random cache line per hash.
// Since 2.0 the name BloomFilter refers to the cache-line-blocked filter in
// BlockedBloomFilter.hpp (one line per insert or hit; index builds 1.4-1.5x
// faster on bacterial sets, identical sweep results; see CHANGELOG). The
// standard class stays available as StandardBloomFilter, and
// -DUNIQSKETCH_STANDARD_BF makes it the default again for comparison.
#ifndef UNIQSKETCH_STANDARD_BF
#define BloomFilter StandardBloomFilter
#endif

/**
 * Count the number of set bits in a byte.
 *
 * @param x  Input byte.
 * @return Number of bits set to 1.
 */
inline unsigned popCount(uint8_t x) {
    return ((0x876543210 >>
             (((0x4332322132212110 >> ((x & 0xF) << 2)) & 0xF) << 2)) >>
            ((0x4332322132212110 >> (((x & 0xF0) >> 2)) & 0xF) << 2))
           & 0xf;
}

class BloomFilter {
public:
    /**
     * Load a Bloom filter from an existing file.
     *
     * @param filterSize  Bit size of the Bloom filter.
     * @param hashNum  Number of hash functions.
     * @param kmerSize  K-mer size used to build the filter.
     * @param fPath  Path to the stored Bloom filter file.
     */
    BloomFilter(size_t filterSize, unsigned hashNum, unsigned kmerSize, const char* fPath)
        : m_filter(nullptr), m_size(filterSize), m_heldBytes(0), m_hashNum(hashNum), m_kmerSize(kmerSize) {
        size_t bytes = (m_size + CHAR_BIT - 1) / CHAR_BIT;
        m_filter = new unsigned char[bytes];
        m_heldBytes = bytes;
        std::ifstream file(fPath, std::ios::in | std::ios::binary);
        file.seekg(0, std::ios::beg);
        file.read(reinterpret_cast<char*>(m_filter), bytes);
        file.close();
    }

    /**
     * Construct an empty Bloom filter.
     *
     * @param filterSize  Bit size of the Bloom filter.
     * @param hashNum  Number of hash functions.
     * @param kmerSize  K-mer size used to build the filter.
     */
    BloomFilter(size_t filterSize, unsigned hashNum, unsigned kmerSize)
        : m_filter(nullptr), m_size(filterSize), m_heldBytes(0), m_hashNum(hashNum), m_kmerSize(kmerSize) {
        size_t bytes = (m_size + CHAR_BIT - 1) / CHAR_BIT;
        m_filter = new unsigned char[bytes]();
        m_heldBytes = bytes;
    }

    /**
     * Make this the empty filter of filterSize bits, with the hash count and k-mer
     * size it has: the blocked filter's reset() for this layout, so that a caller
     * which keeps a filter and resets it (GroupScanner's group-private pair)
     * compiles against either class. A hash value's bit is hVal % filterSize, so
     * with the size of a constructed filter and every bit of it cleared this is
     * bit for bit that filter. The array is kept when the new filter fits in it
     * and replaced only to grow, the old one released first.
     *
     * @param filterSize  Bit size of the Bloom filter.
     */
    void reset(size_t filterSize) {
        const size_t bytes = (filterSize + CHAR_BIT - 1) / CHAR_BIT;
        if (bytes > m_heldBytes) {
            delete[] m_filter;
            m_filter = nullptr;
            m_size = m_heldBytes = 0;
            m_filter = new unsigned char[bytes];
            m_heldBytes = bytes;
        }
        m_size = filterSize;
        std::memset(m_filter, 0, bytes);
    }

    // Non-copyable
    BloomFilter(const BloomFilter&) = delete;
    BloomFilter& operator=(const BloomFilter&) = delete;

    ~BloomFilter() {
        delete[] m_filter;
    }

    /**
     * Insert a k-mer using precomputed hash values and report if it was new.
     *
     * @param hVal  Array of hash values for the k-mer.
     * @return True if the k-mer was inserted for the first time.
     */
    bool insert_make_change(const uint64_t* hVal) {
        // Callers rely on exactly one caller observing true for any given k-mer:
        // the cascading distinct/solid filter pair, signature claiming, and the
        // solid read filter all use the return value to decide "am I the first to
        // see this k-mer?".
        //
        // Setting each bit with __sync_fetch_and_or is individually atomic, but
        // the composite answer is not. Two threads inserting the same k-mer can
        // each win a subset of the m_hashNum bits and both report true, which
        // breaks that contract and makes the result depend on thread timing.
        //
        // Serialise the test-then-insert sequence on a lock striped by the first
        // hash. The same k-mer always maps to the same stripe, so concurrent
        // inserts of it are ordered; unrelated k-mers almost always land on
        // different stripes and stay parallel. The lock is only taken when the
        // k-mer looks absent, so its cost is per distinct k-mer rather than per
        // occurrence.
        if (contains(hVal)) {
            return false;
        }
        std::lock_guard<std::mutex> lock(stripe_lock(hVal[0]));
        if (contains(hVal)) {
            return false;   // another thread inserted it while we waited
        }
        insert(hVal);
        return true;
    }

    /**
     * Insert a k-mer using precomputed hash values.
     *
     * @param hVal  Array of hash values for the k-mer.
     */
    void insert(const uint64_t* hVal) {
        for (unsigned i = 0; i < m_hashNum; i++) {
            size_t hLoc = hVal[i] % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / CHAR_BIT],
                                1 << (CHAR_BIT - 1 - hLoc % CHAR_BIT));
        }
    }

    /**
     * Insert a k-mer by its sequence string.
     *
     * @param kmer  The k-mer sequence.
     */
    void insert(const char* kmer) {
        uint64_t hVal[m_hashNum];
        NTMC64(kmer, m_kmerSize, m_hashNum, hVal);
        insert(hVal);
    }

    /**
     * Query a k-mer using precomputed hash values.
     *
     * @param hVal  Array of hash values for the k-mer.
     * @return True if all hash positions are set.
     */
    bool contains(const uint64_t* hVal) const {
        for (unsigned i = 0; i < m_hashNum; i++) {
            size_t hLoc = hVal[i] % m_size;
            if ((m_filter[hLoc / CHAR_BIT] & (1 << (CHAR_BIT - 1 - hLoc % CHAR_BIT))) == 0) {
                return false;
            }
        }
        return true;
    }

    /**
     * Query a k-mer by its sequence string.
     *
     * @param kmer  The k-mer sequence.
     * @return True if the k-mer is in the Bloom filter.
     */
    bool contains(const char* kmer) const {
        uint64_t hVal[m_hashNum];
        NTMC64(kmer, m_kmerSize, m_hashNum, hVal);
        return contains(hVal);
    }

    /**
     * How many of n k-mers the filter does not hold, each k-mer given by its
     * leading hash; the blocked filter's countAbsent() for this layout. The other
     * hash values are derived from the leading one as ntHashIterator derives
     * them (NTE64), each only when the bits before it are set.
     *
     * The exit on the first unset bit stays here: a k-mer's bits are anywhere in
     * the filter, a line of memory and a 64-bit modulo each, and an absent k-mer
     * mostly ends at its first. comparesketch leaves the k-mers in genome order
     * for this layout: ascending leading hashes are no order of this filter.
     * For the k-mers of a 5 Mb E. coli genome in the filter of another (16 bits
     * for each of 5 000 000 elements, three hashes, one thread): 37.2 ms in
     * genome order, where contains() on all three values of every k-mer stored,
     * as comparesketch kept them before, took 36.6 ms, and 62.4 ms with the
     * leading hashes ascending.
     *
     * Three hashes are passed as a constant, as in the blocked filter: 37.2 ms
     * against 42.6 ms (g++ 7.3.1; 37 to 38 ms against 45 ms with GCC 10.5).
     * Other numbers take the general loop, which costs more than the stored
     * values did: 71 ms against 56 ms with five hashes.
     *
     * @param h0  Leading hash values of the k-mers.
     * @param n  Number of k-mers.
     * @return Number of k-mers for which contains() is false.
     */
    size_t countAbsent(const uint64_t* h0, size_t n) const {
        const auto count = [&](const unsigned hashNum) {
            size_t absent = 0;
            for (size_t x = 0; x < n; x++) {
                for (unsigned i = 0; i < hashNum; i++) {
                    const size_t hLoc = (i == 0 ? h0[x] : NTE64(h0[x], m_kmerSize, i)) % m_size;
                    if ((m_filter[hLoc / CHAR_BIT] & (1 << (CHAR_BIT - 1 - hLoc % CHAR_BIT))) == 0) {
                        ++absent;
                        break;
                    }
                }
            }
            return absent;
        };
        return m_hashNum == 3 ? count(3) : count(m_hashNum);
    }

    /**
     * Store the Bloom filter to a binary file.
     *
     * @param fPath  Output file path.
     */
    void storeFilter(const char* fPath) const {
        size_t bytes = (m_size + CHAR_BIT - 1) / CHAR_BIT;
        std::ofstream file(fPath, std::ios::out | std::ios::binary);
        file.write(reinterpret_cast<char*>(m_filter), bytes);
        file.close();
    }

    /**
     * Compute the population count (number of set bits) in the filter.
     *
     * @return Number of set bits.
     */
    size_t get_pop() const {
        size_t bytes = (m_size + CHAR_BIT - 1) / CHAR_BIT;
        size_t popBF = 0;
        #pragma omp parallel for reduction(+:popBF)
        for (size_t i = 0; i < bytes; i++) {
            popBF += popCount(m_filter[i]);
        }
        return popBF;
    }

    unsigned getHashNum() const { return m_hashNum; }
    unsigned getKmerSize() const { return m_kmerSize; }
    unsigned char* getFilter() { return m_filter; }
    size_t sizeBits() const { return m_size; }
    size_t sizeBytes() const { return (m_size + CHAR_BIT - 1) / CHAR_BIT; }
    size_t heldBytes() const { return m_heldBytes; }   // the array: sizeBytes(), or more after a reset() to a smaller filter

    // Same partition interface as the blocked filter, so callers compile against
    // either class. A k-mer's bits are spread over the whole filter here, so
    // partitions do not isolate memory: kPartitioned is false and
    // loadBFfaGroupParallel keeps to the serial scan with this class. The
    // exclusive variants are the locked ones; nothing here can be exclusive.
    static constexpr unsigned PARTITION_BITS = 8;
    static constexpr unsigned PARTITIONS = 1u << PARTITION_BITS;
    static constexpr bool kPartitioned = false;
    static unsigned partition(uint64_t h0) {
        return static_cast<unsigned>(h0 >> (64 - PARTITION_BITS));
    }
    bool insert_make_change_exclusive(const uint64_t* hVal) { return insert_make_change(hVal); }
    void insert_exclusive(const uint64_t* hVal) { insert(hVal); }
    // The blocked filter's look-ahead hint. A k-mer's bits are one line per hash
    // here, so there is no single block to ask for; callers compile against either.
    void prefetch(uint64_t) const {}

private:
    /**
     * Lock guarding first-insertion of k-mers whose leading hash falls in one
     * stripe. Shared across instances, which keeps BloomFilter copyable (a
     * std::mutex member would not be) and costs nothing in practice, since the
     * lock is only contended by concurrent first-insertions of the same k-mer.
     *
     * @param h  Leading hash value of the k-mer.
     * @return The stripe lock for that hash.
     */
    static std::mutex& stripe_lock(uint64_t h) {
        static constexpr size_t STRIPES = 4096;   // power of two, for masking
        static std::mutex locks[STRIPES];
        return locks[h & (STRIPES - 1)];
    }

    unsigned char* m_filter;
    size_t m_size;
    size_t m_heldBytes;         // bytes of the array: those of m_size bits, or more after a reset() to a smaller filter
    unsigned m_hashNum;
    unsigned m_kmerSize;
};

#ifndef UNIQSKETCH_STANDARD_BF
#undef BloomFilter
#include "BlockedBloomFilter.hpp"
using BloomFilter = BlockedBloomFilter;
#else
using StandardBloomFilter = BloomFilter;
#endif

#endif // BLOOMFILTER_HPP_