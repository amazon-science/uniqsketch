#ifndef TESTUTIL_HPP_
#define TESTUTIL_HPP_

#include <algorithm>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "FileUtil.hpp"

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

inline bool zlibReportsCut(const std::string& path, unsigned zbuf, unsigned len) {
    return zlibReportsCut(gzopen(path.c_str(), "rb"), zbuf, len);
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
