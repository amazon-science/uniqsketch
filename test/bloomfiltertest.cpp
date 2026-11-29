// The suites check with assert(); with NDEBUG defined (CMake's RelWithDebInfo and
// MinSizeRel, a packager's CPPFLAGS) every check compiled away, calls made inside
// an assert were not made at all, and the suite still printed PASSED and exited 0.
#undef NDEBUG
#include <iostream>
#include <algorithm>
#include <cstdio>
#include <string>
#include <cassert>
#include <atomic>
#include <thread>
#include <vector>
#ifdef __linux__
#include <sched.h>
#endif

#include "BloomFilter.hpp"
#include "BlockedBloomFilter.hpp"

namespace opt {
size_t size;
unsigned hash;
unsigned k;
}

void initialize() {
    opt::size = 65536;
    opt::hash = 3;
    opt::k = 32;
}

void testInsertContain() {
    std::cerr << "START: Test insert, contain... \t";

    BloomFilter bFilter(opt::size, opt::hash, opt::k);
    uint64_t hVec1[] = {1, 3000, 50000000};
    uint64_t hVec2[] = {2000000, 700000000, 4000000000};

    bFilter.insert(hVec1);
    assert(bFilter.contains(hVec1) == true);
    assert(bFilter.contains(hVec2) == false);

    // k-mers of opt::k = 32 bases: the filter hashes k characters from the pointer
    // (at 29 it read past the end of the strings).
    std::string kmer1("GCCTAGCTAGCTTTTAGCTGGGATTTTTTACG");
    std::string kmer2("ATTTAGCTAGCGCTAAGCTGGGACCCTGCTTA");
    assert(kmer1.size() == opt::k && kmer2.size() == opt::k);

    bFilter.insert(kmer1.c_str());
    assert(bFilter.contains(kmer1.c_str()) == true);
    assert(bFilter.contains(kmer2.c_str()) == false);

    std::cerr << "PASSED: Test insert, contain\n";
}

void testInsertMakeChange() {
    std::cerr << "START: Test insert_make_change... \t";

    BloomFilter bFilter(opt::size, opt::hash, opt::k);
    uint64_t hVec1[] = {34987645632, 89, 37692833};
    uint64_t hVec2[] = {34359738368, 4398046511238, 678};

    bFilter.insert(hVec1);
    assert(bFilter.insert_make_change(hVec1) == false);
    assert(bFilter.insert_make_change(hVec2) == true);

    std::cerr << "PASSED: Test insert_make_change\n";
}

// The CPUs this process may run on: on Linux those of its affinity mask, fewer than
// the machine has under taskset, in a cpuset and in most containers; elsewhere, and
// where the C library has no CPU_COUNT, the machine's, or one where the C++ library
// cannot tell.
static unsigned usableCpus() {
    unsigned cpus = std::max(1u, std::thread::hardware_concurrency());
#if defined(__linux__) && defined(CPU_COUNT)
    cpu_set_t allowed;
    if (sched_getaffinity(0, sizeof allowed, &allowed) == 0 && CPU_COUNT(&allowed) > 0)
        cpus = static_cast<unsigned>(CPU_COUNT(&allowed));
#endif
    return cpus;
}

// insert_make_change must report true to exactly one caller for a given k-mer,
// whatever the thread scheduling. uniqsketch's cascading distinct/solid filter
// pair depends on this: a k-mer shared by two references has to be seen as
// already present by the second caller, so it is recorded as a repeat and
// excluded from both references' signatures. Setting the individual bits
// atomically is not sufficient on its own, because two threads inserting the
// same k-mer can each win a subset of the bits and both conclude they inserted
// it -- which silently turns a shared k-mer into a signature for both
// references, and makes the index depend on thread timing.
void testInsertMakeChangeConcurrent() {
    std::cerr << "START: Test insert_make_change concurrency... \t";

    // One racing thread fewer than the CPUs the process may use, 16 at most and 2 at
    // least. The threads wait for the start flag in a yield loop, which is what lets
    // them collide inside one call, and that loop is cheap only while every racing
    // thread and this one, which releases them, have a CPU each. Sixteen threads
    // whatever the machine, as it was, took 8.5 to 9.0 s for the 300 trials on 4 CPUs
    // and four took 2.4 to 2.7 s, where three take 0.04 to 0.1 s, and 1.3 to 2.5 s
    // when another job runs on those CPUs. With three threads an insert without the
    // lock was caught in 9 to 198 of the 300 trials of every run (in 158 or more of
    // those that had the CPUs to themselves), with two threads on 4 CPUs in 65 to
    // 126, with sixteen in 256 to 290; one trial is enough. Sixteen threads behind a
    // start gate that blocks (a barrier, a condition variable, a shared mutex) took
    // 0.2 to 2.0 s and caught it in 1 to 61 trials, so the loop stays. On 2 CPUs of
    // its own the test does not see the race, with two threads (0 trials of 300 in
    // each of ten runs) or with sixteen (0 to 2): the thread that releases the
    // others holds a CPU while it does.
    const unsigned NTHREADS = std::min(16u, std::max(2u, usableCpus() - 1));
    const unsigned NTRIALS = 300;
    // Many hash functions widen the window between setting the first and last
    // bit, which is the interval in which the unfixed implementation lets two
    // threads each claim a subset of the bits.
    const unsigned NHASH = 64;

    for (unsigned trial = 0; trial < NTRIALS; trial++) {
        BloomFilter bFilter(opt::size, NHASH, opt::k);
        std::vector<uint64_t> hVec(NHASH);
        for (unsigned i = 0; i < NHASH; i++) {
            hVec[i] = (trial + 1) * 1299709ULL + i * 7919ULL;
        }

        // Release all threads at once so they collide inside the same call,
        // rather than each finishing before the next is spawned.
        std::atomic<unsigned> arrived(0);
        std::atomic<bool> go(false);
        std::vector<unsigned> won(NTHREADS, 0);
        std::vector<std::thread> pool;
        pool.reserve(NTHREADS);

        for (unsigned t = 0; t < NTHREADS; t++) {
            pool.emplace_back([&bFilter, &won, &hVec, &arrived, &go, t]() {
                arrived.fetch_add(1);
                while (!go.load()) {
                    std::this_thread::yield();
                }
                if (bFilter.insert_make_change(hVec.data())) {
                    won[t] = 1;
                }
            });
        }
        while (arrived.load() < NTHREADS) {
            std::this_thread::yield();
        }
        go.store(true);
        for (auto& th : pool) {
            th.join();
        }

        unsigned winners = 0;
        for (unsigned t = 0; t < NTHREADS; t++) {
            winners += won[t];
        }
        assert(winners == 1);
        assert(bFilter.contains(hVec.data()) == true);
    }

    std::cerr << "PASSED: Test insert_make_change concurrency (" << NTHREADS << " threads)\n";
}

// Test that an empty Bloom filter contains nothing
void testEmptyFilter() {
    std::cerr << "START: Test empty filter... \t";

    BloomFilter bFilter(opt::size, opt::hash, opt::k);
    uint64_t hVec[] = {42, 100, 999};
    assert(bFilter.contains(hVec) == false);
    assert(bFilter.get_pop() == 0);

    std::cerr << "PASSED: Test empty filter\n";
}

// Test get_pop returns correct population count
void testGetPop() {
    std::cerr << "START: Test get_pop... \t";

    BloomFilter bFilter(opt::size, opt::hash, opt::k);
    assert(bFilter.get_pop() == 0);

    uint64_t hVec1[] = {1, 3000, 50000000};
    bFilter.insert(hVec1);
    size_t pop1 = bFilter.get_pop();
    assert(pop1 > 0);
    // With 3 hash functions, at most 3 bits set (could be fewer if collisions)
    assert(pop1 <= opt::hash);

    // Inserting the same element again should not change population
    bFilter.insert(hVec1);
    assert(bFilter.get_pop() == pop1);

    // Inserting a new element should increase population
    uint64_t hVec2[] = {2000000, 700000000, 4000000000};
    bFilter.insert(hVec2);
    assert(bFilter.get_pop() >= pop1);

    std::cerr << "PASSED: Test get_pop\n";
}

// Test store and load roundtrip
void testStoreLoad() {
    std::cerr << "START: Test store/load... \t";

    BloomFilter bFilter(opt::size, opt::hash, opt::k);
    uint64_t hVec1[] = {1, 3000, 50000000};
    uint64_t hVec2[] = {2000000, 700000000, 4000000000};

    bFilter.insert(hVec1);
    bFilter.insert(hVec2);

    const char* tmpPath = "test_bf_roundtrip.bin";
    bFilter.storeFilter(tmpPath);

    // Load into a new filter and verify contents match
    BloomFilter loaded(opt::size, opt::hash, opt::k, tmpPath);
    assert(loaded.contains(hVec1) == true);
    assert(loaded.contains(hVec2) == true);

    uint64_t hVec3[] = {999999, 888888, 777777};
    assert(loaded.contains(hVec3) == false);

    assert(loaded.get_pop() == bFilter.get_pop());

    std::remove(tmpPath);

    std::cerr << "PASSED: Test store/load\n";
}

// The blocked filter's own invariants, independent of which class BloomFilter
// names. Block locality is the point of the design; exact sizing is what makes
// it free in memory; recall must be perfect for either filter to be usable.
void testBlockedLocalityAndSizing() {
    std::cerr << "START: Test blocked filter locality, sizing, recall... \t";

    // Sizing: a request is rounded up to whole 512-bit blocks and then to a
    // multiple of PARTITIONS blocks (at most 16 KB over), never to a power of two.
    constexpr size_t P = BlockedBloomFilter::PARTITIONS;
    assert(P == 256);
    BlockedBloomFilter f1(1000, 5, 32);
    assert(f1.blockCount() == P && f1.sizeBits() == P * 512);
    BlockedBloomFilter f2(512 * 1000, 5, 32);
    assert(f2.blockCount() == 1024 && f2.sizeBits() == 512 * 1024);
    BlockedBloomFilter f3(512 * 100000 + 1, 5, 32);
    assert(f3.blockCount() == 100096 && f3.blockCount() % P == 0);   // not 131072
    assert(f3.sizeBytes() == f3.blockCount() * 64);
    // Partition isolation: a block never straddles two partitions, whatever the
    // filter size, so one thread per partition gives every block one writer.
    // Checked on the hashes nearest each partition boundary of a filter whose
    // block count is not a power of two.
    for (unsigned p = 1; p < P; p++) {
        const uint64_t edge = static_cast<uint64_t>(p) << (64 - BlockedBloomFilter::PARTITION_BITS);
        for (uint64_t d = 1; d <= 3; d++) {
            const uint64_t below = edge - d, above = edge + d - 1;
            auto blockOf = [&](uint64_t h0) {
                return static_cast<size_t>((static_cast<unsigned __int128>(h0) * f3.blockCount()) >> 64);
            };
            assert(BlockedBloomFilter::partition(below) == p - 1);
            assert(BlockedBloomFilter::partition(above) == p);
            assert(blockOf(below) / (f3.blockCount() / P) == p - 1);
            assert(blockOf(above) / (f3.blockCount() / P) == p);
        }
    }

    // Locality: every bit a k-mer sets lies in the one block its leading hash
    // chose. Insert one k-mer into an empty filter and read the words back.
    BlockedBloomFilter f(512 * 4096, 5, 32);
    uint64_t h[5] = {0x9E3779B97F4A7C15ull, 0xD1B54A32D192ED03ull, 0x8CB92BA72F3D8DD7ull,
                     0x5851F42D4C957F2Dull, 0x14057B7EF767814Full};
    f.insert(h);
    const uint64_t* w = reinterpret_cast<const uint64_t*>(f.getFilter());
    size_t nonZeroWords = 0, firstBlock = SIZE_MAX, lastBlock = 0;
    for (size_t i = 0; i < f.sizeBits() / 64; i++) {
        if (w[i]) {
            ++nonZeroWords;
            firstBlock = std::min(firstBlock, i / BlockedBloomFilter::BLOCK_WORDS);
            lastBlock = std::max(lastBlock, i / BlockedBloomFilter::BLOCK_WORDS);
        }
    }
    assert(nonZeroWords >= 1 && nonZeroWords <= 5);
    assert(firstBlock == lastBlock);                 // all set bits in one block
    assert(f.get_pop() <= 5 && f.get_pop() >= 1);
    assert(f.contains(h));

    // Recall: everything inserted is found, at a realistic load.
    BlockedBloomFilter g(static_cast<size_t>(100000) * 128, 5, 81);
    uint64_t x[5];
    uint64_t s = 42;
    auto next = [&s]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; };
    std::vector<uint64_t> saved;
    for (int i = 0; i < 100000; i++) {
        for (auto& v : x) v = next();
        saved.insert(saved.end(), x, x + 5);
        g.insert(x);
    }
    for (int i = 0; i < 100000; i++) assert(g.contains(&saved[5 * i]));

    // insert_make_change contract on the blocked class specifically.
    BlockedBloomFilter c(65536, 3, 32);
    uint64_t a[] = {34987645632ull, 89ull, 37692833ull};
    assert(c.insert_make_change(a) == true);
    assert(c.insert_make_change(a) == false);

    std::cerr << "PASSED: Test blocked filter locality, sizing, recall\n";
}

// reset(): the empty filter of a size, in the memory the object already holds.
// GroupScanner keeps one pair of group-private filters and resets it for every
// group at that group's sizes, where it constructed a pair per group, so a reset
// filter has to be the constructed one of the same size: the same size, every
// bit clear, and under the same inserts the same answer to every
// insert_make_change and contains and the same bits at the end.
//
// The filters are thin (six bits per element, five hashes), so that many inserts
// are answered "already there" by bits other k-mers set. The answers then depend
// on which bits are set: a filter that kept a bit of what it held before, or put
// a k-mer in another block or on another bit than the constructed one does,
// would answer differently. The object is full of bits before every reset. The
// sizes go down to another block count, back to the first, to one bit over a
// whole number of bytes, up beyond the memory first taken (the object has to
// take more), down again, to the smallest filter there is, up within the memory
// held, over blocks that the reset before did not clear, and to the whole of
// the memory held.
//
// The memory is checked too, being what the keeping is for (a filter constructed
// per group was a munmap of the old one and a page fault for every page of the
// new): the object holds the bytes of the largest filter it has been, at one
// address for as long as the filters fit, and a reset clears the bytes of the
// new filter and no others, so that a small group after a large one does not pay
// for the large one's filter. The bytes it has to leave alone hold bits each time.
template <typename Filter>
static void checkResetIsConstructed() {
    const unsigned NHASH = 5, K = 32;
    uint64_t s = 0x2545F4914F6CDD1Dull;
    auto next = [&s]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; };
    Filter reused(300000, NHASH, K);
    {
        uint64_t h[NHASH];
        for (int i = 0; i < 50000; i++) {
            for (auto& v : h) v = next();
            reused.insert(h);
        }
    }
    for (size_t bits : {size_t(200000), size_t(300000), size_t(131073), size_t(2000000), size_t(700001),
                        size_t(1), size_t(300000), size_t(2000000)}) {
        assert(reused.get_pop() > 0);                     // what the reset has to clear
        Filter built(bits, NHASH, K);
        assert(built.heldBytes() == built.sizeBytes());
        const size_t heldBefore = reused.heldBytes();
        const unsigned char* const at = reused.getFilter();
        const bool fits = built.sizeBytes() <= heldBefore;
        // The bytes held beyond the new filter (none when it takes all of them or more).
        const std::vector<unsigned char> beyond(at + std::min(built.sizeBytes(), heldBefore), at + heldBefore);
        reused.reset(bits);
        assert(reused.heldBytes() == std::max(heldBefore, built.sizeBytes()));
        if (fits) {
            assert(reused.getFilter() == at);
            assert(std::equal(beyond.begin(), beyond.end(), at + built.sizeBytes()));
            assert(beyond.empty() || std::any_of(beyond.begin(), beyond.end(), [](unsigned char b) { return b != 0; }));
        }
        assert(reused.sizeBits() == built.sizeBits() && reused.sizeBytes() == built.sizeBytes());
        assert(reused.getHashNum() == NHASH && reused.getKmerSize() == K);
        assert(reused.get_pop() == 0);
        const unsigned char* bytes = reused.getFilter();
        assert(std::all_of(bytes, bytes + reused.sizeBytes(), [](unsigned char b) { return b == 0; }));

        const size_t n = std::max<size_t>(built.sizeBits() / 6, 64);
        std::vector<uint64_t> hashes(n * NHASH);
        for (auto& v : hashes) v = next();
        size_t alreadyThere = 0;
        for (size_t i = 0; i < n; i++) {
            const uint64_t* h = &hashes[i * NHASH];
            // Both forms of the insert: the scanner's replay uses the exclusive one.
            const bool a = i % 2 ? reused.insert_make_change_exclusive(h) : reused.insert_make_change(h);
            const bool b = i % 2 ? built.insert_make_change_exclusive(h) : built.insert_make_change(h);
            assert(a == b);
            alreadyThere += !a;
        }
        assert(alreadyThere > 0);                         // answers that came from other k-mers' bits
        size_t found = 0;
        uint64_t h[NHASH];
        for (size_t i = 0; i < n; i++) {                  // k-mers that were not inserted
            for (auto& v : h) v = next();
            const bool a = reused.contains(h);
            assert(a == built.contains(h));
            found += a;
        }
        assert(found > 0);
        for (size_t i = 0; i < n; i++) assert(reused.contains(&hashes[i * NHASH]));
        assert(reused.get_pop() == built.get_pop());
        assert(std::equal(bytes, bytes + reused.sizeBytes(), built.getFilter()));
    }

    // A filter read from a file holds its bytes as a constructed one does.
    const char* path = "test_bf_reset.bin";
    reused.storeFilter(path);
    Filter loaded(reused.sizeBits(), NHASH, K, path);
    std::remove(path);
    assert(loaded.heldBytes() == loaded.sizeBytes() && loaded.get_pop() == reused.get_pop());
}

void testResetIsConstructed() {
    std::cerr << "START: Test reset filter is the constructed one... \t";

    checkResetIsConstructed<BlockedBloomFilter>();
    checkResetIsConstructed<StandardBloomFilter>();

    // The blocked filter's block count, which maps a k-mer to its block, is the
    // constructed filter's at every size, not the one of the memory held, which
    // stays the 6.4 MB first taken, where it was.
    BlockedBloomFilter f(512 * 100000 + 1, 5, 32);
    assert(f.blockCount() == 100096);
    const unsigned char* const at = f.getFilter();
    f.reset(1000);
    assert(f.blockCount() == BlockedBloomFilter::PARTITIONS && f.sizeBits() == BlockedBloomFilter::PARTITIONS * 512);
    f.reset(512 * 1000);
    assert(f.blockCount() == 1024 && f.sizeBytes() == 1024 * 64);
    f.reset(512 * 100000 + 1);
    assert(f.blockCount() == 100096);
    f.reset(0);
    assert(f.blockCount() == BlockedBloomFilter::PARTITIONS);
    assert(f.heldBytes() == 100096 * 64 && f.getFilter() == at);

    std::cerr << "PASSED: Test reset filter is the constructed one\n";
}

int main() {
    initialize();
    testInsertContain();
    testInsertMakeChange();
    testInsertMakeChangeConcurrent();
    testEmptyFilter();
    testGetPop();
    testStoreLoad();
    testBlockedLocalityAndSizing();
    testResetIsConstructed();

    std::cerr << "BloomFilter: All tests PASSED!\n\n";
    return 0;
}
