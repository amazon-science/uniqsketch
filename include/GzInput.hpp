/*
 * GzInput.hpp -- the reader of plain and gzip files of the uniqsketch tools.
 *
 * This file is an altered rewrite, in C++, of functions of the zlib library,
 * which it follows function by function: gz_load, gz_avail, gz_look, gz_decomp,
 * gz_fetch, gzread, gzgetc, gzungetc and gzclose_r of gzread.c, and gz_open,
 * gzbuffer, gzerror and gz_error of gzlib.c. It is not the original software
 * and no part of zlib, and the authors of zlib did not write it.
 *
 * What is altered. The functions are the members of one class and only read:
 * nothing is written, sought or skipped, and no position is kept. A file that
 * ends inside a gzip member is an error to the read that finds its end, where
 * gzread returned 0 without one when the member's bytes had run out as its
 * buffer became full. The file is opened with O_RDONLY and no other flag, a
 * buffer size below 2 or above 2^31 - 1 is passed over, the length of a read is
 * not held to what an int can return, and a byte is put back where there is room
 * before the text that waits, which there is behind a byte that was read: no
 * text is moved for it. The comment of the class says what is kept, and why.
 *
 * zlib's notice, with the conditions of its distribution and use, is in
 * THIRD-PARTY-LICENSES.
 */

#ifndef GZINPUT_HPP_
#define GZINPUT_HPP_

#include <fcntl.h>
#include <unistd.h>
#include <zlib.h>

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>

/**
 * A plain or gzip file as the tools read it: what zlib's gzopen, gzbuffer, gzread,
 * gzgetc, gzungetc, gzerror and gzclose were to them, with the end of a gzip
 * stream told by the stream itself.
 *
 * The tools read every reference and every read file through those functions,
 * and asked gzerror how a file had ended: a gzip stream cut short hands over what
 * decompressed and is "unexpected end of file" (Z_BUF_ERROR) only to a reader
 * that asks. What that answer is worth is the library's business, and changed.
 * zlib up to 1.3.1 keeps it until the file is closed, but does not look where
 * the stream's bytes run out as the buffer it fills becomes full, so the tools
 * asked twice (gzErrorAtEnd, until this reader). zlib 1.3.2 drops it at the next
 * gzread, so a file cut short was read as a complete one unless that read handed
 * over no text (12706 of the 12755 lengths the gzip of 40000 bytes of FASTA can
 * be cut to: an index of half a genome, a table of half the reads, exit status
 * 0), and gives it unasked for a complete file whose bytes end where its input
 * buffer is full (24576 bytes of gzip with 65536 of text through kseq, 1 MiB
 * and 2 MiB behind a buffer of 1 MiB), which the tools then refused as cut. No
 * question to the gz functions of that library tells the two apart: for a file
 * of 1048576 bytes and the same file with 5 bytes of a second member behind it
 * every one of them answers alike.
 *
 * What tells them apart is inflate, which says Z_STREAM_END when it has read a
 * member's last block and checked its trailer (CRC-32 and length), and no
 * earlier. So the file is read here with read(2) and inflated with inflate, and
 * of zlib nothing else is called. A file that ends inside a member is
 * "unexpected end of file" from the read that finds it at its end, and stays so.
 *
 * Everything else is gzread's (gzread.c of zlib 1.2.7 to 1.3.1, function by
 * function: load, avail, look, decomp, fetch, read), because the tools were
 * validated on it and their answers must not move:
 *   - The first two bytes decide: 1f 8b is gzip, anything else (an empty file
 *     and a file of one byte, too) is handed over as it is.
 *   - After a member: no byte left is the end of the file; 1f 8b begins the next
 *     member (a concatenation, the blocks of bgzip and its empty last one), and
 *     what is wrong with it is an error; anything else, one last byte included,
 *     is passed over and not read. (The tools' second question, gzErrorAtEnd,
 *     was one more gzread, and that one began where zlib loaded its next buffer
 *     of the file: bytes that begin 1f 8b exactly there, behind bytes that begin
 *     no member, were inflated for it. A member cut short there refused the
 *     file, and a whole one was more text, less its first byte, to a reader
 *     that asked on. Here they are passed over like the bytes on either side.)
 *   - Text is inflated into a buffer of this reader, twice the size of the one
 *     the file is read into, for a read smaller than that and at the start of
 *     every member, and into the caller's otherwise; a plain file is read into
 *     the same buffer. So a reader gets the pieces it got (kseq's 16384 bytes
 *     straight from inflate behind the 8192 of a file that is given no buffer
 *     size), at gzread's speed, and of a file cut short or corrupt the text it
 *     got from zlib 1.2.7 before the refusal.
 *   - read() gives -1 for corrupt data, a read error and memory refused, and
 *     nothing of that call's text; error() gives zlib's code and "<file>:
 *     <message>" (inflate's own words for corrupt data, strerror's for a read
 *     error), "out of memory" without the file for Z_MEM_ERROR.
 *   - Memory is asked of malloc, in the blocks zlib asked for and where it did:
 *     the record of the file and its name at open (no file and errno at ENOMEM
 *     when one is refused), the two buffers and inflate's state at the first read
 *     (Z_MEM_ERROR), the message of an error when there is one to tell
 *     (Z_MEM_ERROR in its place). The endings of MemoryUtil.hpp go by that.
 *
 * It follows that the tools read a file as zlib 1.2.7 read it, whatever zlib is
 * loaded. With zlib 1.3.2 that also takes back what that library does otherwise:
 * a file of the two or three bytes 1f 8b (08), and one whose third or fourth
 * byte is no gzip header's, are errors again and not text, and bytes after the
 * last member that begin 1f 8b are a member again.
 *
 * Not told, because the bytes do not tell it: a file cut exactly between two
 * members, or one byte into a later member (a lone 1f, passed over), and a file
 * of which one byte is left. A reader that stops before the end of the file
 * (headerLineDefect) learns nothing of its end, as before.
 */
class GzInput {
public:
    /**
     * The file at `path`, or nullptr when it cannot be opened: with errno at ENOMEM
     * when it is the record of the file that was refused, as gzopen left it.
     */
    static GzInput* open(const char* path) {
        GzInput* in = over(-1, path);
        if (in && (in->fd_ = ::open(path, O_RDONLY)) < 0) {
            const int why = errno;
            close(in);
            errno = why;
            return nullptr;
        }
        return in;
    }

    /**
     * A reader of the open descriptor `fd` (a pipe, say), which close() closes;
     * `name` is what error() calls it. nullptr and ENOMEM as open().
     */
    static GzInput* over(int fd, const char* name) {
        void* room = std::malloc(sizeof(GzInput));
        char* named = room ? static_cast<char*>(std::malloc(std::strlen(name) + 1)) : nullptr;
        if (!named) {
            std::free(room);
            errno = ENOMEM;
            return nullptr;
        }
        GzInput* in = new (room) GzInput;
        in->fd_ = fd;
        in->name_ = std::strcpy(named, name);
        return in;
    }

    /** Closes the file and gives back the reader's memory; nothing for a file that was not opened. */
    static void close(GzInput* in) {
        if (!in) return;
        if (in->size_) {
            inflateEnd(&in->strm_);
            std::free(in->out_);
            std::free(in->in_);
        }
        if (in->fd_ >= 0) ::close(in->fd_);
        std::free(in->said_);
        std::free(in->name_);
        std::free(in);
    }
    GzInput(const GzInput&) = delete;
    GzInput& operator=(const GzInput&) = delete;

    /**
     * The bytes the file is read into at a time, before the first read (gzbuffer):
     * 8192 when none is given. The text of a gzip file waits in twice as many.
     */
    void buffer(unsigned size) {
        if (size_ == 0 && size >= 2 && (size << 1) > size) want_ = size;
    }

    /**
     * Up to `len` bytes of text into `buf`: `len` of them until the text ends, then
     * fewer, then 0; -1 where reading stopped on corrupt data, a read error or
     * memory refused. After a return of less than `len`, error() says how the file
     * ended.
     *
     * Kept out of line, as the call of gzread was: compiled into the readers' loops
     * (g++ 7.3.1, -O3) it made a flat build of 200 megabases of gzip FASTA 0.8 %
     * slower than with gzread; called, the build takes the time it took.
     */
    [[gnu::noinline]] int read(void* buf, unsigned len) {
        if (err_ != Z_OK && err_ != Z_BUF_ERROR) return -1;
        unsigned char* to = static_cast<unsigned char*>(buf);
        unsigned got = 0, n;
        while (len) {
            if (have_) {                                    // text that waits in the reader's buffer
                n = have_ > len ? len : have_;
                std::memcpy(to, next_, n);
                next_ += n;
                have_ -= n;
            } else if (eof_ && strm_.avail_in == 0) {
                // The file has ended. Inside a member, that is a file cut short: inflate has not
                // said Z_STREAM_END. gzread returned 0 here without a look when the bytes had run
                // out as its buffer became full, and was asked again.
                if (how_ == GZIP && err_ == Z_OK) fail(Z_BUF_ERROR, "unexpected end of file");
                break;
            } else if (how_ == LOOK || len < (size_ << 1)) {
                if (!fetch()) return -1;
                continue;
            } else if (how_ == COPY) {                      // a large read of a plain file: straight into `buf`
                if (!load(to, len, &n)) return -1;
            } else {                                        // and of a gzip file: inflated straight into `buf`
                strm_.avail_out = len;
                strm_.next_out = to;
                if (!decomp()) return -1;
                n = have_;
                have_ = 0;
            }
            len -= n;
            to += n;
            got += n;
        }
        return static_cast<int>(got);
    }

    /** The next byte of text, or -1 where read() gives 0 or -1 (gzgetc). */
    int getc() {
        unsigned char c;
        return read(&c, 1) < 1 ? -1 : c;
    }

    /**
     * Puts `c` back to be read next (gzungetc), as comparesketch does with the
     * first character of a header line it has looked at. One byte after a getc()
     * is always taken; -1 when there is no room before text that waits.
     */
    int ungetc(int c) {
        if (c < 0 || !out_ || (err_ != Z_OK && err_ != Z_BUF_ERROR)) return -1;
        if (have_ == 0) next_ = out_ + (size_ << 1);
        else if (next_ == out_) return -1;
        *--next_ = static_cast<unsigned char>(c);
        ++have_;
        return c;
    }

    /**
     * How reading went so far, in zlib's codes and words (gzerror): Z_OK and an
     * empty string; Z_BUF_ERROR, "<file>: unexpected end of file", for a gzip
     * stream that ends before its end; Z_DATA_ERROR and inflate's message for
     * corrupt data; Z_ERRNO and strerror's for a read error; Z_MEM_ERROR, "out of
     * memory". It is the reader's own state: asking changes nothing, and no later
     * read takes an answer back.
     */
    const char* error(int* code) const {
        *code = err_;
        return err_ == Z_OK ? "" : err_ == Z_MEM_ERROR ? "out of memory" : said_;
    }

private:
    GzInput() = default;

    /**
     * The error and its message, "<file>: <why>", in a block that is asked for now, as
     * zlib's gz functions keep theirs: with no memory for it the error is that.
     */
    bool fail(int code, const char* why) {
        if (code != Z_BUF_ERROR) have_ = 0;
        err_ = code;
        std::free(said_);
        said_ = nullptr;
        if (code == Z_MEM_ERROR) return false;
        const size_t room = std::strlen(name_) + std::strlen(why) + 3;
        said_ = static_cast<char*>(std::malloc(room));
        if (said_) std::snprintf(said_, room, "%s: %s", name_, why);
        else err_ = Z_MEM_ERROR;
        return false;
    }

    /** Up to `len` bytes of the file into `buf`, fewer only at its end; false for a read error. */
    bool load(unsigned char* buf, unsigned len, unsigned* got) {
        ssize_t n;
        *got = 0;
        do {
            n = ::read(fd_, buf + *got, len - *got);
            if (n <= 0) break;
            *got += static_cast<unsigned>(n);
        } while (*got < len);
        if (n < 0) return fail(Z_ERRNO, std::strerror(errno));
        if (n == 0) eof_ = true;
        return true;
    }

    /** More of the file behind what inflate has not taken yet. */
    bool avail() {
        if (err_ != Z_OK && err_ != Z_BUF_ERROR) return false;
        if (!eof_) {
            unsigned got;
            if (strm_.avail_in) std::memmove(in_, strm_.next_in, strm_.avail_in);
            if (!load(in_ + strm_.avail_in, size_ - strm_.avail_in, &got)) return false;
            strm_.avail_in += got;
            strm_.next_in = in_;
        }
        return true;
    }

    /** At the start of the file and after every member: is what follows a member, plain text, or nothing to read? */
    bool look() {
        if (size_ == 0) {
            // The two buffers and inflate's state, at the first read and for a plain file as well.
            in_ = static_cast<unsigned char*>(std::malloc(want_));
            out_ = static_cast<unsigned char*>(std::malloc(static_cast<size_t>(want_) << 1));
            if (!in_ || !out_ || inflateInit2(&strm_, 15 + 16) != Z_OK) {       // 15 + 16: a gzip member and nothing else
                std::free(out_);
                std::free(in_);
                in_ = out_ = nullptr;
                return fail(Z_MEM_ERROR, "out of memory");
            }
            size_ = want_;
        }
        if (strm_.avail_in < 2) {
            if (!avail()) return false;
            if (strm_.avail_in == 0) return true;
        }
        if (strm_.avail_in > 1 && strm_.next_in[0] == 0x1f && strm_.next_in[1] == 0x8b) {
            inflateReset(&strm_);
            how_ = GZIP;
            plain_ = false;
            return true;
        }
        if (!plain_) {                      // bytes after the last member that begin no member
            strm_.avail_in = 0;
            eof_ = true;
            have_ = 0;
            return true;
        }
        next_ = out_;
        if (strm_.avail_in) {
            std::memcpy(out_, strm_.next_in, strm_.avail_in);
            have_ = strm_.avail_in;
            strm_.avail_in = 0;
        }
        how_ = COPY;
        return true;
    }

    /**
     * Inflates until the room given in strm_ is full, the member ends or the file
     * does; what was written waits at next_. The file ending here is the cut that
     * hands over text: said, and what decompressed is the caller's.
     */
    bool decomp() {
        int ret = Z_OK;
        const unsigned had = strm_.avail_out;
        do {
            if (strm_.avail_in == 0 && !avail()) return false;
            if (strm_.avail_in == 0) {
                fail(Z_BUF_ERROR, "unexpected end of file");
                break;
            }
            ret = inflate(&strm_, Z_NO_FLUSH);
            if (ret == Z_STREAM_ERROR || ret == Z_NEED_DICT) return fail(Z_STREAM_ERROR, "internal error: inflate stream corrupt");
            if (ret == Z_MEM_ERROR) return fail(Z_MEM_ERROR, "out of memory");
            if (ret == Z_DATA_ERROR) return fail(Z_DATA_ERROR, strm_.msg ? strm_.msg : "compressed data error");
        } while (strm_.avail_out && ret != Z_STREAM_END);
        have_ = had - strm_.avail_out;
        next_ = strm_.next_out - have_;
        if (ret == Z_STREAM_END) how_ = LOOK;               // the member is whole: what follows it is looked at
        return true;
    }

    /** Text into the reader's own buffer, as far as there is any. */
    bool fetch() {
        do {
            if (how_ == LOOK) {
                if (!look()) return false;
                if (how_ == LOOK) return true;
            } else if (how_ == COPY) {
                if (!load(out_, size_ << 1, &have_)) return false;
                next_ = out_;
                return true;
            } else {
                strm_.avail_out = size_ << 1;
                strm_.next_out = out_;
                if (!decomp()) return false;
            }
        } while (have_ == 0 && (!eof_ || strm_.avail_in));
        return true;
    }

    enum How { LOOK, COPY, GZIP };

    int fd_ = -1;
    char* name_ = nullptr;                  // what error() calls the file
    char* said_ = nullptr;                  // "<name>: <message>" when there is an error to tell
    unsigned want_ = 8192, size_ = 0;       // bytes of the file read at a time: asked for, and in use (0: no buffers yet)
    unsigned char* in_ = nullptr;           // size_ bytes of the file
    unsigned char* out_ = nullptr;          // twice as many of text
    unsigned char* next_ = nullptr;         // text that waits, have_ bytes of it
    unsigned have_ = 0;
    How how_ = LOOK;
    bool plain_ = true;                     // no member has been read: bytes that begin no member are the file's text
    bool eof_ = false;                      // read(2) has given 0
    int err_ = Z_OK;
    z_stream strm_ = z_stream();
};

#endif // GZINPUT_HPP_
