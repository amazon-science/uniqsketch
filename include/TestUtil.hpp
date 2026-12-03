#ifndef TESTUTIL_HPP_
#define TESTUTIL_HPP_

#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "FileUtil.hpp"

/**
 * The exit status of `call` run in a child process, what it writes to stderr going
 * to the file `errPath`: for a check that ends the process, as scanFasta does on a
 * reference it refuses, queryReads on a read file it refuses, a load of the index on
 * a sketch it refuses and recordIndexFormat on a line it cannot write. Nothing the
 * child does reaches this process. It starts on one thread and with OpenMP set to
 * one: the threads of an OpenMP team of this process would not exist in it. A team
 * that the child asks for by its number of threads, as a load of the index on four
 * does, is its own. -1 when the child did not end by itself (a signal;
 * endingSignalOf says which).
 *
 * A test that asks this has to run before any test that starts an OpenMP team, and
 * to keep the process on one thread itself, so that the process has one thread when
 * it forks. The child of a process with a team ends without the team's threads, and
 * a leak checker that looks at the child then (-fsanitize=address with
 * detect_leaks=1, the CI's sanitizer job) cannot stop them: the runtimes of GCC 9.3
 * and 11.2 write "Running thread N was not suspended. False leaks are possible." to
 * the child's stderr, which is then not the lines it is compared with (that of g++
 * 7.3.1 writes nothing), and what only those threads held may be counted as leaked,
 * which changes the exit status. What this process has yet to write is written
 * first, so that the child does not write it again when it ends.
 */
template <typename Call>
inline int waitStatusOf(Call call, const std::string& errPath) {
    std::cout.flush();
    std::fflush(nullptr);
    const pid_t child = fork();
    assert(child >= 0);
    if (child == 0) {
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
        if (!std::freopen(errPath.c_str(), "w", stderr)) _exit(99);
        // As stderr is: a stream that has been opened again is buffered, and what the C++ runtime writes
        // before it aborts ("terminate called after throwing an instance of ...") stayed in the buffer.
        std::setvbuf(stderr, nullptr, _IONBF, 0);
        call();
        _exit(0);
    }
    int status = 0;
    const pid_t waited = waitpid(child, &status, 0);
    assert(waited == child);
    (void)waited;
    return status;
}

template <typename Call>
inline int exitStatusOf(Call call, const std::string& errPath) {
    const int status = waitStatusOf(call, errPath);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

/**
 * The signal that ended `call` in a child process, as exitStatusOf runs it; 0 when
 * the child ended by itself. For a check of which signal it was: an abort that the
 * code under test is to make (SIGABRT) is told from the alarm that ends a child
 * which waits without end (SIGALRM, when the call has set one).
 */
template <typename Call>
inline int endingSignalOf(Call call, const std::string& errPath) {
    const int status = waitStatusOf(call, errPath);
    return WIFSIGNALED(status) ? WTERMSIG(status) : 0;
}

/**
 * Is this a build in which a limit on the address space can hold at all? On Linux,
 * which is what keeps RLIMIT_AS, in a build without AddressSanitizer or
 * ThreadSanitizer: those runtimes have reserved their address space when the
 * process starts and end the process themselves on a request they cannot meet,
 * where the code under test gets std::bad_alloc.
 */
inline bool addressSpaceLimitInBuild() {
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    return false;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
    return false;
#endif
#endif
#if defined(__linux__)
    return true;
#else
    return false;
#endif
}

/**
 * Give this process at most `megabytes` MB of address space: for a child process
 * (exitStatusOf). True when the limit is in force: taken, and kept, which is
 * asked and not assumed: a request for more than the whole of it has to be
 * refused. A system that takes the limit and does not keep it would let the test
 * that follows ask the machine itself for what the limit was to refuse. False
 * there and where no limit can hold (addressSpaceLimitInBuild); the child then
 * ends with CHECK_LEFT_OUT.
 */
inline bool addressSpaceLimited(size_t megabytes) {
    if (!addressSpaceLimitInBuild()) return false;
    struct rlimit most;
    if (getrlimit(RLIMIT_AS, &most) != 0) return false;
    most.rlim_cur = std::min<rlim_t>(most.rlim_cur, static_cast<rlim_t>(megabytes) << 20);
    if (setrlimit(RLIMIT_AS, &most) != 0) return false;
    static void* volatile above;        // volatile: the request is made, and its answer looked at
    above = std::malloc((megabytes + 1) << 20);
    const bool kept = above == nullptr;
    std::free(above);
    return kept;
}

/**
 * Can the address space of a process be limited here, so that a request for memory
 * fails in it whatever memory the machine has (addressSpaceLimited)? Asked once, of
 * a child process that takes a limit of 64 MB; like exitStatusOf, by a process that
 * is on one thread. Where it cannot, a test of such a request leaves its check
 * out, says so in its PASSED line, and it has to be left out there and nowhere
 * else.
 */
inline bool addressSpaceCanBeLimited() {
    if (!addressSpaceLimitInBuild()) return false;
    static const bool can = [] {
        std::fflush(nullptr);
        const pid_t child = fork();
        if (child < 0) return false;
        if (child == 0) _exit(addressSpaceLimited(64) ? 0 : 1);
        int status = 0;
        return waitpid(child, &status, 0) == child && WIFEXITED(status) && WEXITSTATUS(status) == 0;
    }();
    return can;
}

/**
 * Use up the address space of this process, which addressSpaceLimited has given
 * `megabytes` MB: every block from 1 MB down to `least` bytes that the process can
 * have is taken and not written to, so that its next request for `least` bytes or
 * more is refused. False when more came than the limit holds: the limit is not
 * kept after all, and the caller does not go on asking; its child ends with a
 * status that fails the test, addressSpaceLimited having asked before.
 */
inline bool addressSpaceUsedUp(size_t megabytes, size_t least) {
    static void* volatile kept;         // volatile: the requests are made whether their blocks are used or not
    size_t taken = 0;
    for (size_t size = size_t(1) << 20; size >= least; size >>= 2)
        while ((kept = std::malloc(size)) != nullptr)
            if ((taken += size) > (megabytes << 20)) return false;
    return true;
}

/** The exit status of a child process whose check was left out (addressSpaceLimited gave false). */
static constexpr int CHECK_LEFT_OUT = 77;

/**
 * Compare two files byte-by-byte for equality.
 *
 * Both files are opened in binary mode and read whole. The comparison used to be
 * the three-iterator std::equal, which stops at the end of the first file: a first
 * file that was missing, empty or a prefix of the second compared equal to it, and
 * the first file is the one the code under test has just written.
 *
 * @param path1  Path to the first file.
 * @param path2  Path to the second file.
 * @return True if both files can be opened and hold the same bytes, false otherwise.
 */
bool compareFiles(const std::string& path1, const std::string& path2) {
    std::ifstream file1(path1, std::ios::binary);
    std::ifstream file2(path2, std::ios::binary);
    if (!file1 || !file2) return false;
    const std::string bytes1((std::istreambuf_iterator<char>(file1)), std::istreambuf_iterator<char>());
    const std::string bytes2((std::istreambuf_iterator<char>(file2)), std::istreambuf_iterator<char>());
    return bytes1 == bytes2;
}

/**
 * Does zlib say that the gzip file open as `fp` is cut short, to a reader that
 * takes `len` bytes a read behind gzbuffer(zbuf) (0: zlib's own size), asks
 * gzerror after every read, as zlib.h has it, and gzErrorAtEnd where the reads
 * end? What a reader of the tools has to say of the same file read the same way.
 * The file is closed.
 */
inline bool zlibReportsCut(gzFile fp, unsigned zbuf, unsigned len) {
    if (!fp) return false;
    if (zbuf) gzbuffer(fp, zbuf);
    std::vector<char> text(len);
    int code = Z_OK;
    while (code == Z_OK && gzread(fp, text.data(), len) > 0) gzerror(fp, &code);
    if (code == Z_OK) gzErrorAtEnd(fp, &code);
    gzclose(fp);
    return code != Z_OK;
}

/**
 * Can this zlib tell a gzip stream cut where its buffer is full from a whole one?
 * `whole` is a complete gzip file: read to its end and asked again, with the
 * end-of-file mark cleared, zlib up to 1.3.1 and zlib-ng say nothing of it, and
 * "unexpected end of file" of a stream cut there. zlib 1.3.2 says that of both,
 * so the tests that sweep the cut points expect nothing of a cut file with it.
 */
inline bool zlibTellsCutAtFullBuffer(const std::string& whole) {
    gzFile fp = gzopen(whole.c_str(), "rb");
    if (!fp) return false;
    char text[4096];
    while (gzread(fp, text, sizeof text) > 0) {}
    gzclearerr(fp);
    gzread(fp, text, 1);
    int code = Z_OK;
    gzerror(fp, &code);
    gzclose(fp);
    return code == Z_OK;
}

/**
 * Where to cut the gzip file `path` of `size` bytes to meet a reader that fills
 * buffers of `fill` bytes of text behind gzbuffer(zbuf) (0: zlib's own size): the
 * length at which zlib has taken the bytes for each of the first `fills` buffers,
 * which is where the file, cut, ends as a buffer is full, the `around` lengths on
 * either side of each, and the file's last `around` lengths. From the longest to
 * the shortest, each once, so that one copy of the file can be shortened from
 * cut to cut. A zlib whose own buffer is larger has taken the whole file for the
 * first buffer; the cuts are then those at the end.
 */
inline std::vector<size_t> cutsAtFullBuffers(const std::string& path, size_t size, unsigned zbuf, unsigned fill,
                                             size_t fills, size_t around) {
    std::vector<size_t> cuts;
    for (size_t n = size > around ? size - around : 0; n < size; n++) cuts.push_back(n);
    gzFile fp = gzopen(path.c_str(), "rb");
    if (fp) {
        if (zbuf) gzbuffer(fp, zbuf);
        std::vector<char> text(fill);
        for (size_t i = 0; i < fills && gzread(fp, text.data(), fill) == static_cast<int>(fill); i++) {
            const size_t full = static_cast<size_t>(gzoffset(fp));
            for (size_t n = full > around ? full - around : 0; n <= full + around && n < size; n++) cuts.push_back(n);
        }
        gzclose(fp);
    }
    std::sort(cuts.begin(), cuts.end(), [](size_t a, size_t b) { return a > b; });
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    while (!cuts.empty() && cuts.back() < 4) cuts.pop_back();       // from its fourth byte on the file is gzip to every zlib
    return cuts;
}

#endif // TESTUTIL_HPP_
