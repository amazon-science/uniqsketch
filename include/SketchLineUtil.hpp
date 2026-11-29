#ifndef SKETCHLINEUTIL_HPP_
#define SKETCHLINEUTIL_HPP_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>

/**
 * The lines of the sketch files, split into their fields.
 *
 * uniqsketch writes one signature a line, its fields separated by a tab:
 *
 *   seq  refId  refName  numRef  contig  pos                  the sketch of a flat build and the leaf
 *                                                             sketch of a tree build (-o)
 *   seq  refId  refName  numRef  contig  pos  carriers        a level sketch (sketch_level_<L>.tsv); the
 *                                                             seventh field is absent from an index built
 *                                                             without node carriers
 *   seq  refId  refName  numRef  contig  pos  carriers  node  the within-group sketch (sketch_group.tsv)
 *
 * seq is the signature, refId the number of its reference in the file's numbering and
 * refName its name, numRef the number of references the file numbers, contig and pos
 * where the signature starts in the reference, carriers the leaf ids of the other
 * genomes that hold the k-mer, separated by commas, or `-` for none, and node the node
 * within which a within-group signature is unique.
 *
 * The query's loader (SketchIndexUtil.hpp) takes its fields from splitSketchLine; the
 * loaders it replaced each stated the split by hand, as did two readers that no tool
 * called, of a level's carriers and of the signature positions, which are gone. The
 * build's own passes over the sketches it has just written (GroupSketchUtil.hpp: the
 * leaf signatures the within-group selection leaves out, the selected lines, the
 * counts and the level signatures of the reachability report, the copy with the
 * carriers column) still split by hand, at tabs or through a stream.
 */
enum SketchColumn : size_t {
    SKETCH_SEQ = 0,
    SKETCH_REF_ID = 1,
    SKETCH_REF_NAME = 2,
    SKETCH_NUM_REF = 3,
    SKETCH_CONTIG = 4,
    SKETCH_POS = 5,
    SKETCH_CARRIERS = 6,
    SKETCH_NODE = 7,
    SKETCH_COLUMNS = 8          // the fields of the longest line, a within-group one
};

/** One field of a line: the bytes [begin, end). */
struct SketchField {
    const char* begin;
    const char* end;
    size_t size() const { return static_cast<size_t>(end - begin); }
};

/**
 * Split the line [line, lineEnd) into its first `want` fields and return how many of
 * them it has; `field` has room for `want`. A field is a run of bytes other than a
 * tab and a space, so a run of blanks separates two fields as one tab does and blanks
 * before the first field and after the last are passed over: the split the readers
 * made by hand. What follows the last field asked for is not looked at. Nothing is
 * read at lineEnd or after it, so the line may lie in a buffer that goes on.
 *
 * A line with fewer fields than a reader needs is that reader's to judge: the fields
 * found are returned and their number says so.
 */
inline size_t splitSketchLine(const char* line, const char* lineEnd, size_t want, SketchField* field) {
    size_t n = 0;
    const char* p = line;
    while (n < want) {
        while (p < lineEnd && (*p == '\t' || *p == ' ')) ++p;
        if (p >= lineEnd) break;
        const char* b = p;
        // A field's first bytes one by one, which is all of a short one. The rest
        // of a long one, a signature or a carrier list, is searched for the next
        // tab and then for a space before it: the lists are half of the bytes of a
        // within-group sketch, and byte by byte the split was most of the time
        // the query's loader spent on a line.
        for (const char* first = p + std::min<size_t>(16, static_cast<size_t>(lineEnd - p)); p < first && *p != '\t' && *p != ' ';) ++p;
        if (p < lineEnd && *p != '\t' && *p != ' ') {
            const char* tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(lineEnd - p)));
            const char* end = tab ? tab : lineEnd;
            const char* space = static_cast<const char*>(std::memchr(p, ' ', static_cast<size_t>(end - p)));
            p = space ? space : end;
        }
        field[n++] = {b, p};
    }
    return n;
}

/**
 * A field that is a number as uniqsketch writes one: one to ten decimal digits and
 * nothing else, of a value that fits 32 bits. False for anything else, and `out` is
 * then as it was: a sign, a blank or a carriage return in the field, a value above
 * 4294967295, and more than ten digits whatever their value (00000000001 is refused:
 * the largest value has ten, and uniqsketch writes no leading zero). strtoul, by
 * which these fields were read, takes a sign and leading white space, and turns
 * what is too large into the largest value it has.
 */
inline bool sketchNumber(const SketchField& field, uint32_t& out) {
    if (field.begin == field.end || field.size() > 10) return false;
    uint64_t value = 0;
    for (const char* p = field.begin; p < field.end; ++p) {
        const unsigned digit = static_cast<unsigned>(static_cast<unsigned char>(*p)) - '0';
        if (digit > 9) return false;
        value = value * 10 + digit;
    }
    if (value > UINT32_MAX) return false;
    out = static_cast<uint32_t>(value);
    return true;
}

/**
 * The ids of a carriers field, in its order: fn(id) for each. True when the field is
 * `-` alone (no id) or numbers (sketchNumber: ten digits at most) separated by single
 * commas; false at the first byte that fits neither, with the ids before it handed
 * over.
 */
template <class F>
inline bool forEachSketchCarrier(const SketchField& field, F&& fn) {
    if (field.size() == 1 && *field.begin == '-') return true;
    uint64_t value = 0;
    unsigned digits = 0;
    for (const char* p = field.begin;; ++p) {
        if (p == field.end || *p == ',') {
            if (digits == 0 || value > UINT32_MAX) return false;
            fn(static_cast<uint32_t>(value));
            if (p == field.end) return true;
            value = 0;
            digits = 0;
            continue;
        }
        const unsigned digit = static_cast<unsigned>(static_cast<unsigned char>(*p)) - '0';
        if (digit > 9 || ++digits > 10) return false;
        value = value * 10 + digit;
    }
}

#endif // SKETCHLINEUTIL_HPP_
