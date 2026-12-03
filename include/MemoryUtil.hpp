#ifndef MEMORYUTIL_HPP_
#define MEMORYUTIL_HPP_

#include <sys/stat.h>
#include <unistd.h>

#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iostream>
#include <new>
#include <stdexcept>
#include <string>

/**
 * The end of a run for whose work the machine has no memory: one line on stderr
 * and exit status 1, in uniqsketch and comparesketch.
 *
 * A request for memory that cannot be met is an exception, std::bad_alloc, and one
 * that nothing catches ends the process with an abort: "terminate called after
 * throwing an instance of 'std::bad_alloc'", exit status 134, and no word of what
 * was asked for or of what would need less. Both tools ended so: a tree build
 * whose carriage counter the machine does not give (32768 MB for 300 genomes of
 * 300 species, in a process that may have 20 GiB of address space: the abort came
 * after 5 s, with the tree written), and any build or comparison whose -b asks
 * for a filter that no machine has (uniqsketch -b 4294967295, comparesketch
 * -b 2147483647). querysketch ends such a run with one line (outOfMemory in its
 * main(), SketchIndex::memoryError).
 *
 * The request that fails is seldom where a handler of main() can catch it. Much of
 * the tools' memory is asked for inside OpenMP regions, which an exception may not
 * leave: the runtime ends the process there, on whatever thread it is. So the
 * ending is taken in two places. Where the code knows what it asked for (a build's
 * carriage counter and the filters sized by -b, the filters of a comparison's
 * threads), it catches the exception on the spot and calls endForMemory with the
 * thing and its size. Every other request that is made through operator new, which
 * is every container and string of the tools and of the library, ends in
 * std::terminate, the function the runtime calls for an exception that nothing
 * catches; a tool that has called endOnMemoryFailure has its own handler there
 * (terminateForMemory), which gives the tool's general line for std::bad_alloc and
 * leaves every other exception to the runtime's handler, as before. (What the
 * library catches itself does not come there: a stream's requests, below.)
 *
 * That handler is not always called with the exception in hand. One that cannot
 * leave a region and has passed an object with a destructor there comes to
 * std::terminate still on its way, and the handler has nothing to look at: it was
 * the runtime's "terminate called without an active exception", exit status 134
 * and nothing taken back, which is how a request refused inside the parallel loop
 * of sampleGenomes ended a tree build (terminateForMemory has the case). So
 * operator new is given a handler as well (memoryRefused), which marks the thread
 * it refuses before the exception is thrown, and an exception that is on its way
 * on a marked thread is taken for that refusal.
 *
 * Two kinds of request are not made through operator new, and neither is an
 * exception by itself. The readers ask the C library. kseq.h does not look at what
 * malloc and realloc give it and read on with a null pointer, a segmentation
 * fault. zlib says Z_MEM_ERROR when it is refused its buffers, which the tools
 * read as a defect of the file: "<reference>: out of memory (truncated or corrupt
 * file?)", exit status 1 and nothing taken back. And zlib that is refused its
 * record of a file it is to open gives no file (gzopen returns null and errno is
 * ENOMEM), which the readers that do not look at what gzopen gives them, and a
 * GzLineReader, read as a file that holds nothing: the build went on as if the
 * reference held no sequence where it was read so, said nothing and ended with
 * exit status 0 and another index (3 of 336 tree builds of 8 gzip genomes on 4
 * threads, in 113152 to 116224 kB of address space: two counted 595968 distinct
 * k-mers of 652288 and have another signature in the leaf sketch and in a level
 * sketch, one has a level sketch of 2368 signatures for 2494).
 * In a translation unit that defines UNIQSKETCH_READERS_END_FOR_MEMORY before its
 * includes, as uniqsketch and comparesketch do, the three end as the other
 * requests do: kseq's requests, what zlib is refused under kseq and a file that
 * kseq is given and that zlib could not open for want of memory are
 * std::bad_alloc, thrown as operator new has it thrown (vendor/kseq_gz.h), and a
 * GzLineReader that zlib leaves without its file or without its buffers ends the
 * run with their name (endForMemoryOfOpening, endForMemoryOfReader, called in
 * FileUtil.hpp). querysketch does not define it and its readers are what they
 * were, token for token.
 *
 * uncompressedSize is no reader, and it is refused as they are. It sizes a filter
 * of a genome's k-mers or a batch by a reference before the reference is read,
 * and gives the bytes of the file where it cannot open or read it. So it did when
 * memory was refused: to the C library for its record of the stream that the
 * first and the last bytes of the file are read through (fopen gives none, errno
 * is ENOMEM), or, where a gzip file is counted through zlib because its trailer
 * is not taken (one in several members, as bgzip writes), to zlib for its record
 * of the file or for its buffers. A gzip file is about a third of its text, what
 * was sized by it was that much too small, and nothing was said: a tree build
 * went on, ended with exit status 0 and could have written another index
 * (FileUtil.hpp has the case). With the same name defined the three end the run:
 * the stream with the general line, zlib's two with the lines of a GzLineReader.
 *
 * And the OpenMP runtime asks for itself. When libgomp is refused a thread or
 * memory of its own it writes its own line ("libgomp: Thread creation failed:
 * Resource temporarily unavailable", "libgomp: Out of memory allocating 16
 * bytes") and ends the process with exit status 1. Nothing here is called, so
 * that line stands in place of the tool's and nothing is taken back.
 *
 * And a stream of the library keeps what it is refused to itself: its functions
 * catch what a request of theirs throws and set the stream's badbit, and the
 * stream reads as one that has ended. std::getline, refused the room for a line,
 * gives what it gives at the end of the file. Nothing here is called, so nothing
 * is said: a list of references with a line of 96 MB after its fourth, read in
 * 131072 kB of address space, is a list of four to both tools, which build and
 * compare those and end with exit status 0, as before (without the limit the line
 * is a reference that is not found, exit status 1). The files a build reads back
 * line by line are read with the same function.
 *
 * And a stream whose file cannot be opened for want of memory says no more than
 * that it is not open: the C library, refused its record of the stream, gives
 * none (errno is ENOMEM), and the code that opened it reads a file that is not
 * there. Only uncompressedSize looks at errno then. Elsewhere the run ends with
 * the line of a file that is missing, cannot be written or is not what the build
 * wrote ("Error: reference file not found: ...", "Error: could not write ...",
 * "Error: <file>: not a uniqsketch candidate file"), exit status 1 and nothing
 * taken back, where the code takes that for an error; and where it does not, a
 * file the build wrote and reads back line by line, the build goes on without
 * what the file held and can end with exit status 0 and another index. Of the
 * 99 streams that a tree build of 8 gzip genomes opens on one thread, each
 * refused in turn, 15 are uncompressedSize's and end with the general line, 59
 * end with such a line of a file, 18 complete with the whole index and 7 with
 * another: the stat file of a level read back (a level sketch of 0 bytes), that
 * of -r read back (a leaf sketch of 0 bytes), and the leaf sketch, the group
 * sketch or a level sketch read for the files that are made of them (a group
 * sketch, ancestor signatures or a reachability table that are not the whole
 * index's). b85ff9b's uniqsketch does the same with those 7.
 *
 * This is the end of a request the machine refuses: one above what it has or may
 * commit, or above a limit on the address space of the process (ulimit -v). A
 * process that is given its memory and then cannot be given the pages when it
 * writes to them is ended by the kernel, and nothing here is called.
 */

/** What a tool has asked of its ending (endOnMemoryFailure). */
struct MemoryEnding {
    const char* general = "this run";               // what a request that no code names was for, after "not enough memory for "
    void (*takeBack)() = nullptr;                   // called before the line is written: removes an output that is not whole
    std::terminate_handler before = nullptr;        // std::terminate's handler before the tool's
};
inline MemoryEnding& memoryEnding() {
    static MemoryEnding ending;
    return ending;
}

/**
 * End the run: what the tool takes back (MemoryEnding::takeBack), then the line
 * "Error: not enough memory for <what>" and exit status 1. `what` names the thing
 * and, after it, what would need less.
 *
 * It may be called on any thread, and on several at once: every thread of a
 * comparison asks for its own filter at the same moment. The first to come ends
 * the run with its line and the others wait for that end. The line is put together
 * without a request for memory and written once. A second call on the thread that
 * is ending the run (a request that failed in what the tool takes back) is an
 * abort, as before, and not a wait without end.
 */
[[noreturn]] inline void endForMemory(const char* what) {
    static std::atomic_flag taken = ATOMIC_FLAG_INIT;
    static thread_local bool mine = false;
    if (mine) std::abort();
    if (taken.test_and_set()) {
        for (;;) pause();
    }
    mine = true;
    if (memoryEnding().takeBack) memoryEnding().takeBack();
    char line[2048];
    std::snprintf(line, sizeof line, "Error: not enough memory for %.1900s\n", what);
    std::cerr << line;
    exit(EXIT_FAILURE);
}

/**
 * Has this thread been refused memory, by operator new or by one of the requests
 * that say so as operator new does (memoryRefused)? It is what std::terminate's
 * handler has to go by when it is called for an exception that it cannot look at
 * (terminateForMemory).
 */
inline bool& memoryRefusedHere() {
    static thread_local bool refused = false;
    return refused;
}

/**
 * operator new's handler once a tool has called endOnMemoryFailure: the function
 * operator new calls when it is refused memory, before it would throw. It marks
 * the thread and throws what operator new throws, so nothing else changes: a
 * request made with std::nothrow still gives a null pointer. The requests of the
 * tools that are not operator new's and throw std::bad_alloc themselves call the
 * handler in the same place (kseq's and zlib's under it, vendor/kseq_gz.h; the
 * blocked Bloom filter's, vendor/BlockedBloomFilter.hpp), so they are marked too.
 */
inline void memoryRefused() {
    memoryRefusedHere() = true;
    throw std::bad_alloc();
}

/**
 * std::terminate's handler once a tool has called endOnMemoryFailure.
 *
 * Mostly the exception that nothing caught is the current one here, on whatever
 * thread it was thrown and whether it tried to leave an OpenMP region or main().
 * For std::bad_alloc the run ends through endForMemory with the tool's general
 * line; std::length_error stands beside it, as in querysketch, for a request
 * larger than a container can be.
 *
 * Not always. Where the exception has a handler, or a frame that ends the run,
 * further up the stack than the region it cannot leave, the runtime unwinds
 * towards it, and when it has run the destructors of what is alive in the region
 * the region's own code calls std::terminate: with the exception on its way and
 * not in hand, so that it cannot be looked at. That is what a refusal inside the
 * parallel loop of sampleGenomes came to on the thread that had entered the loop
 * (the 8 phages on one thread, in 26688 to 26832 kB of address space): "terminate
 * called without an active exception", exit status 134, nothing taken back. An
 * exception that is on its way on a thread that has been refused memory
 * (memoryRefusedHere) is taken for that refusal and ends the run the same way.
 * The mark is of the thread and stays: after a refusal the code made do with (a
 * request with std::nothrow, as std::stable_sort makes for its buffer), another
 * exception that comes to this place on that thread is taken for it as well.
 *
 * Any other exception, and a std::terminate without one, goes to the handler that
 * was there before, the runtime's, which aborts, having named the exception where
 * the library is built to. So does an exception for a size that no request was
 * made for (std::length_error, or std::bad_alloc for a count beyond what a
 * container can hold) when it comes here on its way and not in hand: the thread
 * has not been refused anything.
 */
[[noreturn]] inline void terminateForMemory() {
    if (const std::exception_ptr thrown = std::current_exception()) {
        try {
            std::rethrow_exception(thrown);
        } catch (const std::bad_alloc&) {
            endForMemory(memoryEnding().general);
        } catch (const std::length_error&) {
            endForMemory(memoryEnding().general);
        } catch (...) {
        }
    } else if (memoryRefusedHere() && std::uncaught_exceptions() > 0) {
        endForMemory(memoryEnding().general);
    }
    if (memoryEnding().before) memoryEnding().before();
    std::abort();
}

/**
 * From here on, a request for memory that fails and that nothing catches ends the
 * run with "Error: not enough memory for <general>" and exit status 1, after
 * takeBack() if one is given. Called once, at the start of main().
 *
 * @param general   What the run is, with what would need less: the text after
 *                  "not enough memory for ". It must outlive the run (a literal).
 * @param takeBack  What the tool removes before any such ending, the ones taken
 *                  through endForMemory included: an output that is not whole.
 */
inline void endOnMemoryFailure(const char* general, void (*takeBack)() = nullptr) {
    MemoryEnding& ending = memoryEnding();
    ending.general = general;
    ending.takeBack = takeBack;
    const std::terminate_handler was = std::set_terminate(terminateForMemory);
    if (was != terminateForMemory) ending.before = was;
    std::set_new_handler(memoryRefused);
}

/**
 * The end of a run in which zlib was refused the memory it reads a file with: the
 * two buffers behind gzbuffer(zbuf), `bytes` of them together (zlib asks for them,
 * and for the state of its inflate, at the first read). The line names them and
 * the file and goes on with the tool's general one, which says what would need
 * less. It is put together without a request for memory, like endForMemory's.
 */
[[noreturn]] inline void endForMemoryOfReader(const char* path, size_t bytes) {
    char what[1800];
    std::snprintf(what, sizeof what, "zlib's buffers for reading %.900s (%zu kB), in %.700s", path,
                  (bytes + 1023) >> 10, memoryEnding().general);
    endForMemory(what);
}

/**
 * The end of a run in which zlib was refused the memory to open a file with: its
 * record of the file, which gzopen asks for before it opens it. gzopen gives no
 * file then and leaves errno at ENOMEM, which is all that tells this from a path
 * that cannot be opened, and a reader that went on read a file that holds nothing.
 * The line names the file and goes on with the tool's general one, like
 * endForMemoryOfReader's.
 */
[[noreturn]] inline void endForMemoryOfOpening(const char* path) {
    char what[1800];
    std::snprintf(what, sizeof what, "zlib to open %.900s, in %.700s", path, memoryEnding().general);
    endForMemory(what);
}

/** A size as the build's lines give one: whole MB of 2^20 bytes, rounded up. */
inline std::string megabytes(size_t bytes) {
    return std::to_string((bytes >> 20) + ((bytes & ((size_t(1) << 20) - 1)) ? 1 : 0)) + " MB";
}

/**
 * A Bloom filter of `bits` bits, or the end of the run when the machine has no
 * memory for it (endForMemory). `what` names the filter and what would need less.
 * The filter is made in the caller's variable: `Filter f = filterOrEnd<Filter>(...)`.
 */
template <typename Filter>
inline Filter filterOrEnd(size_t bits, unsigned hashNum, unsigned kmerSize, const std::string& what) {
    try {
        return Filter(bits, hashNum, kmerSize);
    } catch (const std::bad_alloc&) {
        endForMemory(what.c_str());
    }
}

/**
 * What a build that ends for want of memory takes back (leaveNoPartialIndex): the
 * sketch (-o) and the output directory (-f), what was under -o when the build
 * began, and whether a tree build has made its tree. One for the process: the
 * ending is taken where the request fails, or by std::terminate's handler, and
 * neither has anything else of the build.
 */
struct BuildOutputs {
    std::string sketch;                 // -o; empty until the build may write
    std::string outdir;                 // -f
    bool sketchWasThere = false;        // was anything under -o when the build began,
    struct stat sketchWas;              // and what
    bool sketchIsRead = false;          // it is a file this build reads (buildReads)
    bool treeMade = false;              // a tree build has made its tree, which it writes next
};
inline BuildOutputs& buildOutputs() {
    static BuildOutputs outputs;
    return outputs;
}

/**
 * From here on the build may write: what is under -o now, for the ending that has
 * to tell a sketch this build began from one it has not touched.
 */
inline void buildMayWrite(const std::string& sketch, const std::string& outdir) {
    BuildOutputs& outputs = buildOutputs();
    outputs.sketch = sketch;
    outputs.outdir = outdir;
    outputs.sketchWasThere = stat(sketch.c_str(), &outputs.sketchWas) == 0;
    outputs.sketchIsRead = false;
    outputs.treeMade = false;
}

/**
 * A file this build reads: a reference, a list of them, the tree of --tree-file.
 * Told after buildMayWrite, for the one that stands under -o as well, by that name
 * or by another (a link): it is the user's and no sketch, and the ending leaves it
 * where it is for as long as the build has not written there (leaveNoPartialIndex).
 */
inline void buildReads(const std::string& path) {
    BuildOutputs& outputs = buildOutputs();
    struct stat read;
    if (outputs.sketchWasThere && stat(path.c_str(), &read) == 0 && read.st_dev == outputs.sketchWas.st_dev &&
        read.st_ino == outputs.sketchWas.st_ino)
        outputs.sketchIsRead = true;
}

/**
 * What a build that ends for want of memory takes back (endOnMemoryFailure): the
 * sketch under -o, when a query would read it as a whole index and it is not one.
 *
 * A tree build writes its tree first and its leaf sketch late: after the level
 * sketches, before the within-group sketch, the carriers of the level signatures
 * and the reachability report. From the tree on, an earlier index in the output
 * directory is no longer whole (its level sketches went when the tree was made,
 * removeEarlierTreeFiles), and a leaf sketch under -o, the earlier build's or this
 * one's, is all a query needs beside the tree to read the directory as an index: a
 * level sketch that is not there is a level it goes without, and one without its
 * carriers column counts every carried signature. So the sketch is removed, and
 * said to be. What stays in the directory (tree_index.tsv, build_params.tsv,
 * leaves.tsv, the level sketches written so far, the candidate files) no query
 * reads without it, and it shows how far the build came.
 *
 * What is under -o is removed whatever index it was the leaf sketch of. The build
 * knows its own tree and nothing of an earlier sketch's: with -f another directory
 * than that of the index the sketch belongs to, that index was whole and loses its
 * sketch (the build would have written its own over it at its end). The line says
 * what is known: this build's tree is not a whole index, and a query given the
 * directory with that sketch would have read the two as one.
 *
 * A flat build writes nothing a query reads but the sketch, at its end: one that
 * it has begun is removed, and one of an earlier build that it has not touched,
 * a whole index, stays, as it does in a tree build that ends before its tree.
 * What is under -o and is not a regular file (a pipe, /dev/null) stays as well.
 *
 * So does a file the build reads, as long as the build has not written there
 * (buildReads): a reference, a list or the tree of --tree-file that is named by -o
 * too is no sketch of any index, and the ending removed it, tree made, as "this
 * sketch". Nothing is said of it. Once the build has written its sketch over it,
 * as the command line asked, what is there is that sketch and goes like any other.
 *
 * What is removed is the name under -o. Where that is a symbolic link, the file it
 * named stays, as the earlier sketch it was or with as much of the new one as the
 * build wrote through the link, and the line says so: the name is gone, the file
 * is still one a query would read with the directory. And a removal that fails (a
 * directory that cannot be written) is said with its reason: the sketch is still
 * there, and the line was the Error alone.
 */
inline void leaveNoPartialIndex() {
    const BuildOutputs& outputs = buildOutputs();
    struct stat now, name;
    if (outputs.sketch.empty() || stat(outputs.sketch.c_str(), &now) != 0 || !S_ISREG(now.st_mode)) return;
    const bool begun = !outputs.sketchWasThere || now.st_size != outputs.sketchWas.st_size ||
                       now.st_mtime != outputs.sketchWas.st_mtime;
    if (!outputs.treeMade && !begun) return;
    if (outputs.sketchIsRead && !begun) return;
    const bool link = lstat(outputs.sketch.c_str(), &name) == 0 && S_ISLNK(name.st_mode);
    const bool removed = std::remove(outputs.sketch.c_str()) == 0;
    const char* const why = removed ? "" : std::strerror(errno);
    std::cerr << "uniqsketch: " << (removed ? "removed " : "could not remove ") << outputs.sketch << " (-o)";
    if (!removed) std::cerr << ", " << why;
    else if (link) std::cerr << ", a symbolic link, and not the file it named";
    const char* const sketch = !removed ? "this sketch, which is still there," :
                               link ? "that file, which stays," : "this sketch";
    if (outputs.treeMade)
        std::cerr << ": the tree this build made in " << outputs.outdir << " (-f) is not a whole index, and a query given "
                  << "that directory with " << sketch << (removed && !link ? " would have read" : " would read")
                  << " the two as one\n";
    else if (removed && !link)
        std::cerr << ": the build ended before the sketch was whole\n";
    else
        std::cerr << ": the build ended before the sketch was whole, and " << sketch << " holds as much of it as was "
                  << "written\n";
}

#endif // MEMORYUTIL_HPP_
