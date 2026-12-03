/*
 * Shared kseq.h instantiation for gzFile.
 * Include this header wherever you need kseq_t / kseq_init / kseq_read with gzFile.
 */

#ifndef KSEQ_GZ_H_
#define KSEQ_GZ_H_

#include <zlib.h>
#include "kseq.h"

#ifndef UNIQSKETCH_READERS_END_FOR_MEMORY

KSEQ_INIT(gzFile, gzread)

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
 * comparison. When zlib is refused its buffers gzread returns -1, which kseq
 * hands on as the end of the records (kseq_read returns -3): a reader that only
 * loops while records come took the file for one that had ended. And when zlib is
 * refused its record of the file it is to open, gzopen gives no file, which kseq
 * takes without a look: gzread returns -1 for it at once, and the same reader took
 * the file for one that holds no record.
 *
 * kseq.h itself is as upstream has it. Its functions are instantiated inside a
 * namespace that has functions named calloc, malloc and realloc of its own, which
 * unqualified lookup finds before the C library's (the arguments are integers and
 * pointers to char, so nothing else is looked up), and they are given a gzread
 * that asks zlib why it failed. Of the four names the readers use, three are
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

/* gzread, with zlib's Z_MEM_ERROR as std::bad_alloc. A file that gzopen did not open is null here, as
   it is for kseq: gzread returns -1 for it and gzerror leaves the code alone. */
static inline int gzreadOrBadAlloc(gzFile file, void* buf, unsigned len) {
    const int got = gzread(file, buf, len);
    if (got < 0) {
        int code = Z_OK;
        gzerror(file, &code);
        if (code == Z_MEM_ERROR) refused();
    }
    return got;
}

KSEQ_INIT(gzFile, gzreadOrBadAlloc)

} // namespace kseq_checked

using kseq_checked::kseq_t;
using kseq_checked::kseq_read;
using kseq_checked::kseq_destroy;

/* kseq_init for the file gzopen has just given, which is how every reader calls it. No file and errno at
   ENOMEM is zlib refused its record of the file: std::bad_alloc, like kseq's own requests. No file for
   any other reason (a path that cannot be opened) is the reader's to tell, as before: kseq reads it as a
   file without a record. */
static inline kseq_t* kseq_init(gzFile file) {
    if (!file && errno == ENOMEM) kseq_checked::refused();
    return kseq_checked::kseq_init(file);
}

#endif // UNIQSKETCH_READERS_END_FOR_MEMORY

#endif // KSEQ_GZ_H_
