/*
 * Shared kseq.h instantiation for GzInput, the reader of plain and gzip files (include/GzInput.hpp).
 * Include this header wherever you need kseq_t / kseq_init / kseq_read with a GzInput*.
 */

#ifndef KSEQ_GZ_H_
#define KSEQ_GZ_H_

#include <zlib.h>
#include "GzInput.hpp"
#include "kseq.h"

/* kseq's read. A file that was not opened is null here, as it is for the readers, and gives -1 as gzread
   did for it: kseq reads no record from it. */
static inline int gzInputRead(GzInput* file, void* buf, unsigned len) {
    return file ? file->read(buf, len) : -1;
}

#ifndef UNIQSKETCH_READERS_END_FOR_MEMORY

KSEQ_INIT(GzInput*, gzInputRead)

#else

/*
 * The same instantiation for a translation unit that defines
 * UNIQSKETCH_READERS_END_FOR_MEMORY before its includes (uniqsketch and
 * comparesketch; include/MemoryUtil.hpp says why): a request for memory that is
 * refused is std::bad_alloc here, as it is for operator new.
 *
 * kseq.h does not look at what calloc, malloc and realloc give it (eight calls:
 * the stream and its buffer, the record, and the strings of a record as they
 * grow), so a refused request was a null pointer that the next memcpy or
 * assignment wrote through: a segmentation fault in the middle of a build or a
 * comparison. When the file's reader is refused its buffers its read returns -1,
 * which kseq hands on as the end of the records (kseq_read returns -3): a reader
 * that only loops while records come took the file for one that had ended. And
 * when the record of the file that is to be opened is refused, there is no file,
 * which kseq takes without a look: the read returns -1 for it at once, and the
 * same reader took the file for one that holds no record.
 *
 * kseq.h itself is as upstream has it. Its functions are instantiated inside a
 * namespace that has functions named calloc, malloc and realloc of its own, which
 * unqualified lookup finds before the C library's (the arguments are integers and
 * pointers to char, so nothing else is looked up), and they are given a read
 * that asks the file why it failed. Of the four names the readers use, three are
 * brought back to where they were; kseq_init is one that looks at the file first.
 */
#include <cerrno>
#include <cstdlib>
#include <new>

namespace kseq_checked {

/* What a refused request comes to: std::bad_alloc, thrown as operator new has it thrown, by the handler a
   tool has set for operator new where it has set one (include/MemoryUtil.hpp: memoryRefused marks the
   thread, which is what std::terminate's handler goes by for an exception it cannot look at). */
[[noreturn]] static inline void refused() {
    if (const std::new_handler handler = std::get_new_handler()) handler();
    throw std::bad_alloc();
}
static inline void* orBadAlloc(void* given) {
    if (!given) refused();
    return given;
}
static inline void* calloc(size_t count, size_t size) { return orBadAlloc(std::calloc(count, size)); }
static inline void* malloc(size_t size) { return orBadAlloc(std::malloc(size)); }
static inline void* realloc(void* was, size_t size) { return orBadAlloc(std::realloc(was, size)); }

/* The file's read (GzInput::read), with its Z_MEM_ERROR as std::bad_alloc. A file that was not opened is
   null here, as it is for kseq: the read is -1 for it and there is no code to ask for. */
static inline int readOrBadAlloc(GzInput* file, void* buf, unsigned len) {
    const int got = gzInputRead(file, buf, len);
    if (got < 0 && file) {
        int code = Z_OK;
        file->error(&code);
        if (code == Z_MEM_ERROR) refused();
    }
    return got;
}

KSEQ_INIT(GzInput*, readOrBadAlloc)

} // namespace kseq_checked

using kseq_checked::kseq_t;
using kseq_checked::kseq_read;
using kseq_checked::kseq_destroy;

/* kseq_init for the file GzInput::open has just given, which is how every reader calls it. No file and errno
   at ENOMEM is the record of the file refused: std::bad_alloc, like kseq's own requests. No file for
   any other reason (a path that cannot be opened) is the reader's to tell, as before: kseq reads it as a
   file without a record. */
static inline kseq_t* kseq_init(GzInput* file) {
    if (!file && errno == ENOMEM) kseq_checked::refused();
    return kseq_checked::kseq_init(file);
}

#endif // UNIQSKETCH_READERS_END_FOR_MEMORY

#endif // KSEQ_GZ_H_
