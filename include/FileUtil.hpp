#ifndef FILEUTIL_HPP_
#define FILEUTIL_HPP_

#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// A translation unit that defines UNIQSKETCH_READERS_END_FOR_MEMORY before its
// includes, as uniqsketch and comparesketch do, has a GzLineReader that ends the
// run when zlib is refused the memory to open its file with or the memory of its
// buffers, and an uncompressedSize that ends it when the file cannot be opened or
// counted for want of memory (MemoryUtil.hpp says why and what else that name
// changes). Without it this header is what it was, token for token: querysketch
// does not define it and is the same binary.
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
#include <cerrno>
#include "MemoryUtil.hpp"
#endif

/**
 * gzerror for a file that has been read until gzread returned 0: zlib's error code
 * into *code and its message, the question asked again where zlib did not look.
 *
 * zlib inflates until the buffer it fills is full, and goes back to the file only
 * for a buffer that is not. A gzip stream cut where its bytes run out as that
 * buffer becomes full is therefore not seen to be incomplete: the next gzread
 * finds the file at its end, returns 0, and gzerror says Z_OK, as for a complete
 * file that is shorter. The buffer is zlib's own when the read is smaller than it
 * (twice the gzbuffer size: every 2 MB of text behind gzbuffer(1 << 20)) and the
 * reader's otherwise (kseq's 16 384 bytes), and the stream has such a cut point,
 * or up to four neighbouring ones, at each multiple: 2 of the 12 910 bytes a 40 kb
 * genome compresses to and, of the 1.4 MB of an E. coli genome, 377 read through
 * kseq and 2 through the 2 MB buffer. With the end-of-file mark cleared one more
 * gzread sends zlib back to the stream, which is then "unexpected end of file"
 * (Z_BUF_ERROR) when it is cut and nothing when it is complete.
 *
 * zlib 1.3.2 gives that answer for a complete file as well (it begins the next
 * gzip stream before it looks for input) and drops it at the next gzread, where
 * zlib up to 1.3.1 and zlib-ng keep it. So the answer counts only when it is
 * still there after one more gzread. With zlib 1.3.2 the cut at a full buffer is
 * not recognised: nothing that library says tells it from a complete file.
 * That look has one test only: a run of the suites with zlib 1.3.2 preloaded.
 *
 * The first answer is taken as zlib gives it, and with zlib 1.3.2 it is wrong
 * both ways. That library has dropped the error of a cut by the read after the
 * one that met it, so a file cut short is read as complete unless that read
 * handed over no text: 12 706 of the 12 755 lengths the gzip of 40 000 bytes of
 * FASTA can be cut to, where zlib 1.2.7 and 1.3.1 leave none. And it gives the
 * error unasked, on the read that returns 0, for a complete file whose bytes end
 * where zlib's input buffer is full and whose text ends where the buffer zlib
 * fills is (24 576 bytes of gzip with 65 536 of text through kseq; 2 MiB with
 * 4 MiB behind gzbuffer(1 << 20)): every reader that asks here refuses that file
 * as cut, comparesketch among them since it asks. Counting this answer, too,
 * only when it outlasts one more gzread takes that file, and with it the 49
 * cuts that are still refused. What tells the two apart is the stream's own
 * end (inflate, or the trailer), which no gz function hands out.
 */
inline const char* gzErrorAtEnd(gzFile fp, int* code) {
    const char* said = gzerror(fp, code);
    if (*code != Z_OK) return said;
    char more;
    gzclearerr(fp);
    gzread(fp, &more, 1);
    said = gzerror(fp, code);
    if (*code != Z_BUF_ERROR) return said;
    gzread(fp, &more, 1);
    return gzerror(fp, code);
}

/**
 * Line reader over a plain or gzip-compressed file, with std::getline's
 * contract: a line is the bytes up to a '\n' (not included), the last line
 * needs no newline, an empty line is a line, and getline() is false only at
 * the end of the file with nothing read. zlib reads a file that is not gzip
 * as it is, so one code path serves both.
 *
 * Every reference scanner reads through this. Before, they read with
 * std::ifstream, and a gzipped FASTA given as a reference was scanned as
 * compressed bytes: the k-mer counts (ntCard, which did read gzip) sized the
 * filters correctly, the genome contributed no k-mers and got no candidates,
 * every k-mer it shared with another genome became that genome's "unique"
 * k-mer, and the build exited 0 without a word.
 */
class GzLineReader {
public:
    /**
     * `zbuf` is zlib's buffer, which it fills from the file before the first line
     * comes back: a megabyte for a file that is read to its end, less for one of
     * which only the first lines are wanted (headerLineDefect).
     */
#ifndef UNIQSKETCH_READERS_END_FOR_MEMORY
    explicit GzLineReader(const std::string& path, unsigned zbuf = 1 << 20) : fp_(gzopen(path.c_str(), "rb")) {
#else
    explicit GzLineReader(const std::string& path, unsigned zbuf = 1 << 20) : fp_(openedOrEnd(path)) {
#endif
        if (fp_) gzbuffer(fp_, zbuf);
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
        path_ = path;
        zbuf_ = zbuf;
#endif
    }
    ~GzLineReader() {
        if (fp_) gzclose(fp_);
    }
    GzLineReader(const GzLineReader&) = delete;
    GzLineReader& operator=(const GzLineReader&) = delete;

    /** False if the file could not be opened. */
    explicit operator bool() const { return fp_ != nullptr; }

    /**
     * True when reading stopped on an error rather than at the end of the file: a
     * gzip stream cut short (zlib hands over what decompressed, then reports
     * Z_BUF_ERROR), corrupt data, or a path that cannot be read. getline() is
     * false from then on, exactly as at the end of a file, so a caller that does
     * not ask reads a truncated file as a short one; error() is zlib's message.
     */
    bool failed() const { return !error_.empty(); }
    const std::string& error() const { return error_; }

    bool getline(std::string& line) {
        line.clear();
        bool any = false;
        for (;;) {
            if (pos_ == len_ && !fill()) return any;
            const char* start = buf_.data() + pos_;
            const char* nl = static_cast<const char*>(std::memchr(start, '\n', len_ - pos_));
            if (nl) {
                line.append(start, nl - start);
                pos_ = static_cast<size_t>(nl - buf_.data()) + 1;
                return true;
            }
            line.append(start, len_ - pos_);
            pos_ = len_;
            any = true;
        }
    }

private:
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
    // gzopen, or the end of the run when zlib is refused its record of the file: it gives no file then, as
    // for a path that cannot be opened, with errno at ENOMEM. A reader without a file gives no line and no
    // error, so every caller that had not asked whether the file was opened (they ask of a path they have
    // seen to be there) read the file as one that holds nothing. errno is looked at here, before the
    // reader's own requests can change it.
    static gzFile openedOrEnd(const std::string& path) {
        const gzFile fp = gzopen(path.c_str(), "rb");
        if (!fp && errno == ENOMEM) endForMemoryOfOpening(path.c_str());
        return fp;
    }
#endif
    bool fill() {
        if (!fp_) return false;
        int n = gzread(fp_, buf_.data(), static_cast<unsigned>(buf_.size()));
        if (n <= 0) {
            int code = Z_OK;
            const char* msg = gzErrorAtEnd(fp_, &code);
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
            // zlib asks for its two buffers, `zbuf` and twice `zbuf` bytes, and for the state of its
            // inflate when it is first read from, and says Z_MEM_ERROR ("out of memory") when it is
            // refused them. That is no defect of the file, which is what every caller makes of error():
            // the run ends for want of memory, with what the tool takes back.
            if (code == Z_MEM_ERROR) endForMemoryOfReader(path_.c_str(), 3 * static_cast<size_t>(zbuf_));
#endif
            if (n < 0 || (code != Z_OK && code != Z_STREAM_END)) error_ = (msg && *msg) ? msg : "read error";
            return false;
        }
        pos_ = 0;
        len_ = static_cast<size_t>(n);
        return true;
    }

    gzFile fp_;
    std::string error_;
    std::vector<char> buf_ = std::vector<char>(1 << 16);
    size_t pos_ = 0, len_ = 0;
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
    std::string path_;                  // for the line of an ending for want of memory
    unsigned zbuf_ = 0;
#endif
};

/**
 * Bytes of sequence data in a reference file, for sizing filters: the size of a
 * plain file; for a gzip file the uncompressed size, taken from the trailer
 * (ISIZE, exact for the single-member file `gzip` writes) or, when the trailer
 * cannot be right (a multi-member bgzip file, or over 4 GB), by decompressing
 * once. Headers and newlines are counted too, which only makes a filter larger.
 * Sizing from the compressed size would give a gzipped genome a quarter of the
 * bits it needs.
 *
 * The trailer is not taken either when it states more than 16 times the file's
 * bytes. The last four bytes of a file cut short are bytes of its data and state
 * anything: half of the 13 kB a 40 kb genome compresses to stated 0.7 to 3.4 GB
 * over the nine levels of zlib 1.3.2, and that number sized what a tree build and
 * a comparison allocate for the genome before they read it, 64 bits and 8 bytes
 * a byte. Sequence text compresses 2.9 to 3.4 to 1 (an E. coli genome at the
 * levels 1, 6 and 9). Of the files that genome's gzip can be cut to, 0.21 to
 * 0.28 % still state a size that is taken, 25 MB at most, five times the genome;
 * with the 1032 to 1 that a deflate stream can reach it was 16 to 20 % of them,
 * and up to 1.7 GB. A file that is not taken at its word is counted by
 * decompressing, as far as zlib reads it: a whole file that compresses better
 * than 16 to 1 (runs of N, of one base) gives its size that way, read once more.
 *
 * A whole file can state a size that is not its own: the trailer is the last
 * member's size in a file of several members, and the size modulo 2^32 of a text
 * over 4 GB. From the file's bytes to 16 times as many it is taken, as it was,
 * and the file is sized by it. Beyond that the file is counted like any other,
 * so it is sized by its whole text where it was sized by its trailer: a genome
 * of 81 kb with a second member of 3 Mb of N behind it, 34 kB of gzip, gives
 * 3 131 350 bytes where it gave the 3 050 008 of that member.
 *
 * A file that cannot be opened or read is sized by its bytes, and a caller that
 * goes on finds out what is wrong with it when it reads it. Not so a file that
 * cannot be opened or counted for want of memory: nothing is wrong with it, the
 * readers read it whole, and the bytes of a gzip file are about a third of its
 * text (above), so the filter of its k-mers (64 bits a byte) or the batch sized by
 * it was that much too small and nothing was said. A tree build went on and ended
 * with exit status 0. In such a build of 8 phages on one thread, each phage a gzip
 * file in members of up to 60000 bytes of text with an empty last one, which is
 * bgzip's layout, zlib opens 126 files and 15 of them here: with one of those
 * refused the build chose 94297 node candidates for 94321 at -c500 and wrote a
 * level sketch with 4 other signatures at -c5000. Three requests are refused so,
 * none of them an exception: the C library's for its record of the stream that the
 * first and the last bytes are read through (fopen gives none and errno is ENOMEM;
 * the stream is then one that is not open, which was a file that is not gzip),
 * zlib's for its record of a file it is to count (gzopen gives none, ENOMEM), and
 * zlib's for its buffers when it first reads that file (gzread gives -1 and gzerror
 * Z_MEM_ERROR; nothing was counted). In a translation unit that defines
 * UNIQSKETCH_READERS_END_FOR_MEMORY each ends the run: the first with the tool's
 * general line, the two of zlib with the lines of a GzLineReader.
 */
inline size_t uncompressedSize(const std::string& path) {
    struct stat st;
    if (stat(path.c_str(), &st) != 0) return 0;
    const size_t compressed = static_cast<size_t>(st.st_size);
    std::ifstream in(path, std::ios::binary);
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
    // errno is fopen's here: the stream has asked for nothing else since.
    if (!in.is_open() && errno == ENOMEM) endForMemory(memoryEnding().general);
#endif
    unsigned char magic[2] = {0, 0};
    in.read(reinterpret_cast<char*>(magic), 2);
    if (!in || magic[0] != 0x1f || magic[1] != 0x8b) return compressed;   // not gzip
    unsigned char t[4] = {0, 0, 0, 0};
    in.seekg(-4, std::ios::end);
    in.read(reinterpret_cast<char*>(t), 4);
    size_t isize = t[0] | (size_t(t[1]) << 8) | (size_t(t[2]) << 16) | (size_t(t[3]) << 24);
    if (in && isize >= compressed && isize <= 16 * compressed) return isize;
    gzFile fp = gzopen(path.c_str(), "rb");
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
    if (!fp && errno == ENOMEM) endForMemoryOfOpening(path.c_str());
#endif
    if (!fp) return compressed;
    gzbuffer(fp, 1 << 20);
    std::vector<char> buf(1 << 20);
    size_t total = 0;
    for (int n; (n = gzread(fp, buf.data(), static_cast<unsigned>(buf.size()))) > 0;) total += static_cast<size_t>(n);
#ifdef UNIQSKETCH_READERS_END_FOR_MEMORY
    // The megabyte of gzbuffer above and twice that, as zlib asks for them. Any other error of zlib's is the
    // file's, as before: what was read of it is its count.
    int code = Z_OK;
    gzerror(fp, &code);
    if (code == Z_MEM_ERROR) endForMemoryOfReader(path.c_str(), 3 * (static_cast<size_t>(1) << 20));
#endif
    gzclose(fp);
    return total ? total : compressed;
}

/**
 * The compression format of a file the tools cannot read, from its first bytes:
 * "bzip2", "xz" or "zip"; nullptr for anything else (plain text and gzip, which
 * zlib reads, included). zlib passes what is not gzip through as it is, so such
 * a file was read as text that holds no sequence: a query of bzip2 reads gave an
 * empty table and exit status 0. Only a regular file is looked at: reading the
 * first bytes of a pipe (reads given as <(zcat ...)) would take them from it.
 */
inline const char* unsupportedCompression(const std::string& path) {
    struct stat st;
    if (stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) return nullptr;
    std::ifstream in(path, std::ios::binary);
    unsigned char m[6] = {0, 0, 0, 0, 0, 0};
    in.read(reinterpret_cast<char*>(m), 6);
    if (m[0] == 'B' && m[1] == 'Z' && m[2] == 'h') return "bzip2";
    if (m[0] == 0xFD && m[1] == '7' && m[2] == 'z' && m[3] == 'X' && m[4] == 'Z' && m[5] == 0) return "xz";
    if (m[0] == 'P' && m[1] == 'K' && m[2] == 3 && m[3] == 4) return "zip";
    return nullptr;
}

/**
 * Check if a file exists and is readable.
 *
 * @param fPath  Path to the file.
 * @return True if the file exists and can be opened for reading.
 */
inline bool fileExists(const std::string& fPath) {
    std::ifstream f(fPath);
    return f.good();
}

/**
 * Is there anything at `path`: a file, a directory, a pipe, or a link, whatever it
 * points to? Asked without opening it. fileExists asks whether the path can be
 * opened, so a file without read permission is not there for it, and a pipe
 * without a writer does not let it come back. The query asks this of the sketches
 * of a tree index that may be absent, a level sketch and the within-group sketch:
 * one that is there and cannot be read must be refused, not passed over as if the
 * index had been built without it.
 */
inline bool pathExists(const std::string& path) {
    struct stat st;
    return lstat(path.c_str(), &st) == 0;
}

/**
 * Validate that a file exists, printing an error and returning false if not.
 *
 * @param fPath  Path to the file.
 * @param context  Description of what the file is for (e.g. "reference file", "read file").
 * @return True if the file exists.
 */
inline bool validateFile(const std::string& fPath, const std::string& context) {
    if (!fileExists(fPath)) {
        std::cerr << "Error: " << context << " not found: " << fPath << "\n";
        return false;
    }
    return true;
}

/**
 * Validate that all files in a vector exist.
 *
 * @param files  Vector of file paths.
 * @param context  Description of what the files are for.
 * @return True if all files exist.
 */
inline bool validateFiles(const std::vector<std::string>& files, const std::string& context) {
    bool allGood = true;
    for (const auto& f : files) {
        if (!validateFile(f, context)) {
            allGood = false;
        }
    }
    return allGood;
}

/**
 * Can the file `path` be written? It is opened for appending, so an existing
 * file keeps its contents, and a file the probe itself created is removed again.
 * A path that exists and is not a regular file (a pipe, /dev/stdout) is asked
 * about, not opened: opening a pipe would be seen by its reader.
 *
 * uniqsketch and querysketch write their results late (the sketch once the leaf
 * signatures of a build are selected, the table at the end of a query),
 * comparesketch as the comparison runs, and all three opened them without a
 * check: a path in a missing or read-only directory cost the whole run (47
 * minutes for the 5 493-genome build at the time), left no sketch or table, or a
 * 0-byte sketch, and returned 0. Each tool asks this of its outputs before it
 * starts.
 */
inline bool canWriteFile(const std::string& path) {
    struct stat st;
    const bool existed = stat(path.c_str(), &st) == 0;
    if (existed && !S_ISREG(st.st_mode)) return !S_ISDIR(st.st_mode) && access(path.c_str(), W_OK) == 0;
    std::ofstream probe(path, std::ios::app);
    if (!probe) return false;
    probe.close();
    if (!existed) std::remove(path.c_str());
    return true;
}

/** Is `path` a directory in which files can be created? */
inline bool canWriteDir(const std::string& path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode) && access(path.c_str(), W_OK | X_OK) == 0;
}

/**
 * Close a file the build has written and stop the build if it could not be opened,
 * if any write to it failed or if the close did (a full disk or a quota can show
 * only there). The files the build reads back or hands to the query were closed
 * without a look. A level's stat file that could not be written was read back as
 * a level without references: the level's sketch came out empty, nothing was said
 * and the build ended with exit status 0 (the 16 genomes of test/tree_rules at
 * -c50 with the stat file of level 1 not writable: a sketch_level_1.tsv of 0
 * bytes where the build writes 43 526).
 */
inline void closeWritten(std::ofstream& out, const std::string& path) {
    out.close();
    if (out.fail()) {
        std::cerr << "Error: could not write " + path + " (disk full or not writable?)\n";
        exit(EXIT_FAILURE);
    }
}

/**
 * A number as the tools write one that is read again, by a person or from a file
 * (the entropy threshold of a build, and the bound it is held to): text that reads
 * back as the same double, with the fewest significant digits at which %g gives
 * such a text. 0.8 is 0.8 and not the 0.80000000000000004 that 17 digits make of
 * it, and 1e-320 is that. A whole number of magnitude below 1e15 is written out,
 * 10 and -10 where %g with one digit gives 1e+01 and -1e+01, and zero is 0
 * whatever its sign.
 *
 * That is the shortest decimal that reads back, but for 46 powers of two: 2^-24
 * is written with 17 digits, 5.9604644775390625e-08, where 5.960464477539063e-08
 * reads back too (the doubles below a power of two are closer to it than those
 * above, and the 16 digits nearest to it are not the 16 that read back as it).
 */
inline std::string shortestNumber(double value) {
    char text[40];
    if (value == 0) return "0";
    if (std::fabs(value) < 1e15 && std::floor(value) == value) {
        std::snprintf(text, sizeof text, "%.0f", value);
        return text;
    }
    for (int digits = 1; digits <= 17; digits++) {
        std::snprintf(text, sizeof text, "%.*g", digits, value);
        if (std::strtod(text, nullptr) == value) break;
    }
    return text;
}

/**
 * Prepend a prefix to the basename of a path, preserving the directory component.
 * e.g. prefixBasename("../out/x.tsv", "log_") -> "../out/log_x.tsv"
 *      prefixBasename("x.tsv", "log_")        -> "log_x.tsv"
 *
 * @param fPath  File path (may include directory components).
 * @param prefix  String to prepend to the basename.
 * @return Path with prefix applied to the basename only.
 */
inline std::string prefixBasename(const std::string& fPath, const std::string& prefix) {
    size_t slash = fPath.rfind('/');
    if (slash == std::string::npos) {
        return prefix + fPath;
    }
    return fPath.substr(0, slash + 1) + prefix + fPath.substr(slash + 1);
}

/**
 * Estimate the largest genome size (in bases) among a set of files, using the
 * (uncompressed) file size as a fast proxy. Used to size Bloom filters to the
 * largest input genome without scanning the sequences. FASTA headers/newlines
 * overestimate by a few percent, which is harmless (and conservative) for
 * Bloom-filter sizing.
 *
 * @param files  Vector of file paths.
 * @return Largest file size in bytes, or 5000000 if none could be stat'd.
 */
inline size_t estimateMaxGenomeSize(const std::vector<std::string>& files) {
    size_t maxSize = 0;
    for (const auto& f : files) maxSize = std::max(maxSize, uncompressedSize(f));
    return maxSize > 0 ? maxSize : 5000000;
}

/**
 * Resolve Bloom-filter sizing parameters, falling back to an exact bound when the
 * ntCard streaming estimate is unreliable on small inputs.
 *
 * ntCard estimates the number of distinct (dbfSize) and solid (sbfSize) k-mers by
 * sampling hashed k-mers into a fixed set of buckets. On very small inputs (for
 * example a handful of short references at a coarse tree level, or a tiny sample)
 * too few k-mers reach the sample buckets and the estimate degenerates: it can come
 * back as 0, or, through statistical noise, larger than the total number of k-mers
 * actually present. Either way the original guards rejected the input.
 *
 * The total k-mer count is known exactly (counted, not sampled, by getCardinality)
 * and is a hard upper bound on the distinct count, since distinct <= total. So when
 * an estimate is out of range we clamp it to that exact total. This never undersizes
 * the Bloom filters (an oversized filter only lowers the false-positive rate and, for
 * the small inputs that trigger this, costs trivial memory). For healthy inputs the
 * estimates already satisfy 0 < estimate <= total, so this is a no-op.
 *
 * @param totalKmers  Exact total number of k-mers processed (from getCardinality).
 * @param dbfSize  Distinct k-mer estimate to validate/clamp (in/out).
 * @param sbfSize  Solid k-mer estimate to validate/clamp (in/out).
 * @return True if there is any k-mer content to build from (totalKmers > 0).
 */
inline bool resolveBloomSizes(size_t totalKmers, size_t& dbfSize, size_t& sbfSize) {
    if (totalKmers == 0) {
        return false;  // genuinely no k-mers (e.g. all sequences shorter than k)
    }
    if (dbfSize == 0 || dbfSize > totalKmers) {
        dbfSize = totalKmers;
    }
    // Solid k-mers are a subset of the distinct k-mers, so sbfSize must satisfy
    // 0 < sbfSize <= dbfSize. ntCard's sampled estimate can violate this on small
    // inputs (returning 0, or even a value above dbfSize); clamp to dbfSize, which is
    // the correct upper bound and keeps the distinct-minus-solid diagnostic sensible.
    if (sbfSize == 0 || sbfSize > dbfSize) {
        sbfSize = dbfSize;
    }
    return true;
}

#endif // FILEUTIL_HPP_
