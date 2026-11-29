#ifndef SKETCHLINEUTIL_HPP_
#define SKETCHLINEUTIL_HPP_

#include <cstddef>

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
 * The query's loaders (loadSketch in QuerySketchUtil.hpp, loadGroupSketch in
 * GroupSketchUtil.hpp) take their fields from splitSketchLine, and so do the two
 * readers of NodeCarrierUtil.hpp, of a level's carriers and of the signature
 * positions; each used to state the split by hand. The build's own passes over the
 * sketches it has just written (GroupSketchUtil.hpp: the leaf signatures the
 * within-group selection leaves out, the selected lines, the counts and the level
 * signatures of the reachability report, the copy with the carriers column) still
 * split by hand, at tabs or through a stream.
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
        while (p < lineEnd && *p != '\t' && *p != ' ') ++p;
        field[n++] = {b, p};
    }
    return n;
}

#endif // SKETCHLINEUTIL_HPP_
