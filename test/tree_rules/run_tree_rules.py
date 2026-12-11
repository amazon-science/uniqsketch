#!/usr/bin/env python3
"""Rule-stack test of the tree query, through the real binaries.

usage: run_tree_rules.py BINDIR [WORKDIR] [--jobs N] [--query-threads N] [--build-threads N]
                         [--reuse] [--out NAME] [--index-digest FILE] [-v]

runTreeQuery lives in src/querysketch.cpp and no unit test can call it, so the
rules it applies after the read pass (carried-signature settlement, pruning and
rejoin, leaf rescue and its single-read rule, the within-group mask, family rows
and their suppression, the breadth floors) were exercised only by the validation
sweeps, which take most of an hour and live outside the repository. This test
builds a 19-genome synthetic index in which each of those rules has a structure
of its own (gen_fixture.py), queries it with samples that each make one rule
decide the result (gen_reads.py), and compares the rows with expected.tsv. It
also runs the index variants an older uniqsketch would have written, so the
fallbacks stay exercised, a copy with CRLF line endings in build_params.tsv, which
has to give the index's tables, and copies that name their format in
build_params.tsv (this index's, which has to change nothing, and the next one,
which this querysketch has to refuse) or whose build_params.tsv cannot be read
(refused as well), builds the index a second time from its own
tree_index.tsv (uniqsketch --tree-file), which has to give the same index and the
same tables, and gives that tree once more with a threshold too few, which has to
be refused with nothing written. One more index is of seven genomes of its own
(gen_fixture.split), a lineage split into two nodes of one level that are both
filled from the sequence they share: its level sketch holds a carried k-mer on a
line of either node, as the level sketches of dense indexes do and the fixture's
does not, and six samples hold the query to counting such a k-mer for the node
of its first line alone, among a node's signatures and among those a member
carries. In that index the two nodes stand at the last level above the leaves,
and which of them the build numbers first is the order of a hash table of the
C++ runtime (with that of g++ 7.3.1, which the tools built with GCC 10.5 load
as well on the validation machine, the node of the first lines; with that of
GCC 11.2 the other). An index of
those seven genomes and two more (gen_fixture.split_top) has the two nodes at the
first of two levels and a member of the second node that no sketch has a line of,
which leaves.tsv alone numbers; three queries of it hold what a member carries
where such lines stand at the first level. Each of these two indexes has a level
sketch beside the one that holds such lines. The seven genomes built with one
threshold (build_split_one) are a tree of one level, whose one level sketch
holds them, and two queries of it, on samples of the six, hold what a member
carries where an index has no other level. The seven genomes built with two
thresholds that part them alike (build_split_skipped) are a tree of two levels
with a sketch for the second alone: the two nodes stand at level 1 under a
level that has no node and no sketch, and one query holds what a member carries
where the first sketch of an index is not that of the tree's first level. The
nine genomes built with three thresholds (build_split_three) are an index of
three level sketches, the second of which holds such lines, and two queries of
it hold what a member carries there, beside a resolved member and for the one
that the leaf sketch has no line of. Each of these five indexes has seven
copies, made from its files and not built (split_copies): every combination of
three changes, which are the numbers of the two nodes exchanged in the level
sketch that holds such lines, no leaves.tsv, and a count in the build's table
below the lines the query takes from it. An index and its copies are its eight
forms, and each of the 14 samples that are queried on an index as built is
queried on each of its seven copies as well, 98 queries: a copy with the
numbers exchanged has to give the table of the form that differs from it in the
exchange alone, so that each of the five indexes is queried with the first
lines under the smaller of the two numbers and under the larger, whichever of
them the runtime gave the build, with leaves.tsv and without, with the build's
count and with the lower one; a copy without leaves.tsv numbers a member by its
lines in the leaf sketch, and the query names the leaves that have no number;
and a copy with the lower count takes from a count no more than it holds.
Three more builds hold --minhash-size,
which main() hands to the tree's clustering and to --cluster and which no unit
test can follow there: the index with the default size spelled out, and a tree
and a --cluster build with one hash a sketch; the rebuild from the tree file is
given a size as well, which must do nothing there. The build with the default size
spelled out runs on another number of threads than the first build, so that its
comparison also holds the build to one index whatever the thread count. Two
builds hold --run-margin, which main() hands to every selection of a build and
to build_params.tsv: the genomes but H6 and H7 with two more, a pair that
differs by one base of two runs (gen_fixture.py, which says why those two are
left out of the list), without the option and with it. Without it each
of the pair has signatures at both runs, and one read of the other that lost a
base of a run puts a row on it; with it the signatures such a read shows are in
no sketch of the index, leaf, node or within-group, and the row is gone. What
the option selects for H6 and H7 is held on a build of the 19 genomes with it,
which the last stage makes (cli_run_margin_pair): no sketch of that build has a
k-mer of either across the run in which the two differ, and the leaf signatures
of each are those of the index less the ones that a read of the other shows
after one base of that run gained or lost. A last
block runs the flat query, which lives in querysketch's main(): the leaf sketch
queried without --tree, for the flat breadth floor and --breadth, and the sketch
of a uniqsketch --cluster build of the same genomes, queried with reads of a
member that the clustering left out of it. Six samples of H6 and H7 have reads
with one base more or one base fewer than their genome, in or beside a
single-base run, the error a sequencing instrument makes most often there; the
genomes are two that differ by the length of that run. What the query does today
with a read that has the run one base off towards the relative's length, a
strain row of the relative, is recorded as it is, and what has to hold whatever
signatures a build selects is held beside it (run_length_checks). Nothing is
committed but the generators and the expectations; the whole run takes
about 28 s.

Four stages, so that a failure says what moved:
  INDEX  the index holds the structures the samples rely on (read from the index
         files, by name; nothing here depends on the leaf numbering, and, the
         builds of list_run.txt apart, one check alone on which k-mers were
         selected: that of the signatures of H6 and H7, which the hazard
         recorded in S44 and S45 stands on);
  ROWS   each query's exit status and result rows (name, resolution, members)
         are those of expected.tsv;
  RULE   counters on stderr and numbers in the table show that the rule the case
         is named for is what produced the rows;
  CLI    command lines of the three tools that have to be refused, and beside them
         ones that have to be taken as before, a build that ended in a fault and
         has to complete, and tree builds that run to their last file and have to
         end with exit status 1, having selected no signature or none but
         within-group ones: exit status, message and what was written; an -o
         that names a file the build reads, which has to be refused with that
         file as it was and nothing written; what a flat build says of a reference
         that it leaves without a signature, with --run-margin and without it;
         what a tree build says of those it leaves without a leaf signature;
         what a tree build with --run-margin selects for H6 and H7; and gzip
         input, whole, cut short and with bytes behind its last member, which the
         three tools have to read alike whatever zlib is loaded (the block
         before main(); main() of a tool is in no suite).
A failed INDEX check means the build changed and the samples no longer test what
they claim; the ROWS and RULE failures that follow it are consequences.

What the cases do not pin (each survived a one-edit mutant of querysketch):
  - the stream of a refusal: a query's stdout and stderr are read here as one
    file, so the refusal of an index format written to stdout passes;
  - the family hit threshold in runTreeQuery: generateTreeQueryResult applies it
    again, so removing either copy changes nothing;
  - which of a node's calls is kept when it is scored at two levels: both levels
    hold the same signatures here, so the two calls are the same numbers;
  - "explained" as the sum over resolved members: no node here has two resolvable
    members carrying different parts of its signatures;
  - how large the margin of a family row beside a resolved member may be (a
    tenth of the node's signatures in use, 50 at least): in P05_F3_F1 and in
    the cases of the same reads on the other four indexes of the lineage and
    on the copies of the five, the cases where the lines that are no signature
    of the node could decide it, the excess is 199 or more for a margin of 53,
    and a margin of three tenths, 159, which is more than a tenth of all the
    node's lines, reports the row as well;
  - what a member carries in an index of another shape than the five of the
    split lineage's indexes (one level sketch, under a tree of one level and
    as the second level of two; two level sketches, with the lines that are no
    signature of their node in the first and in the second; three, with such
    lines in the second), each of which the cases hold in eight forms: with
    the numbers of the two nodes as built or exchanged, with leaves.tsv or
    without, with the build's count or with one below those lines, in every
    combination, forty forms in all. With those lines taken from a member's
    count in these five shapes and in no other, every check passes. Of the
    shapes left out, each with a variant of its own that passes:
      - four level sketches or more: the lines taken, or the leaves' numbers
        made, only in an index of three level sketches at most;
      - three level sketches with such lines in the first or in the last: the
        lines taken only from the second of three, or the numbers made only
        for lines in the second of three (the 19-genome index has three level
        sketches and no such line, and the two that its copy dup_line adds,
        to the first and to the second, have no carriers);
      - a level without a sketch below the last level sketch, where
        split_skipped has it above the first: the lines taken, or the numbers
        made, only where the last level sketch is that of the level next
        above the leaves;
      - a level without a sketch between two level sketches: the numbers made
        unless such a level lies between two level sketches;
      - two level sketches or more under a level without a sketch above the
        first of them, where split_skipped has one: the lines taken under
        such a level only in an index of one level sketch;
      - two levels or more without a sketch: the lines taken, or the numbers
        made, only under a tree with one such level at most;
      - such lines in two level sketches of one index: the lines taken only
        from the first sketch that has any;
  - what a member carries on a form of the five shapes that is none of the
    forty. In every one of them the two nodes have the numbers 2 and 3 of a
    level of four references: what a member carries of a node that its level
    numbers first is not held, nor under any other number, and with the
    lines taken only under a node whose number is above 0 (or, besides, in an
    index of two level sketches), only under the numbers 2 and 3, or only in
    a level of four references, every check passes. The lower count of a
    copy is half the second lines that F3 holds, for F3 alone: with a count
    stopped at none only where it is half those lines or less, every check
    passes. The two numbers are exchanged in the one sketch that holds such
    lines and no other number of an index is changed, and a copy either has
    the leaves.tsv of its index or none: an index whose leaves.tsv names
    some of its leaves is none of the forms, and none was tried. Nor does a
    form of one index hold the samples of another: those of F1 alone, of F1
    beside G, of E1 and of E1 with F1 are queried on the eight forms of the
    first index alone, that of F3 alone on those of three of the five, and
    that of F4 on those of the two indexes of nine genomes;
  - what a member carries under other numbers of the leaves, or by a table
    whose rows stand in another order, than the test's own build gives.
    Both differ with the build's C++ runtime, as the numbers of the two
    nodes do, and no copy changes them: with the runtime of g++ 7.3.1,
    which is the system's on the validation machine and which the tools
    built there with GCC 10.5 load as well, the leaf numbered last is F3
    in each of the five indexes and the last row of
    ancestor_signatures.tsv is F3's of node F; with that of GCC 11.2, and
    with GCC 10.5's own when its tools are linked with -static-libstdc++
    instead, the last leaf is E1 and the last row is E1's of node E. Five
    variants keyed on that pass every check with the one numbering and
    fail with the other. With the lines not taken from the count of the
    leaf numbered last, with that leaf given no number, or with the
    table's last row not read, every check passes with the runtime of
    GCC 11.2, and 73, 73 and 69 checks fail with that of g++ 7.3.1. With
    the lines taken only from the count of the last leaf or of a leaf
    without a line in the leaf sketch, or not from the count of the leaf
    whose number is one above its node's, every check passes with the
    runtime of g++ 7.3.1, and 73 and 32 fail with that of GCC 11.2. So the
    test run with the one numbering does not hold what such a variant
    changes on the forty forms as a build with the other numbers them;
  - what F1, the member of node F without a line in the leaf sketch, carries
    in the indexes of seven genomes where its count is the fewest of the
    node. That is only on the copies with the lower count that have
    leaves.tsv, where F3 carries none and is not counted: node F's call is
    judged there against the 498 that F1 carries, and no case tells them
    from the 528 signatures in use, which a count is capped at. With the
    lines taken only from a member that has a line in the leaf sketch,
    unless the tree has nine leaves, every check passes built with each of
    the three compilers; the table of the sample of F1 alone on
    split_lineage_low_count and on its copy with the numbers exchanged
    changes with --tree-breadth=0.97, which no case has there: node F's
    call is withheld at breadth 0.943 and the row of the five genomes of
    the lineage stands in its place;
  - which leaves an index without leaves.tsv numbers beyond those of the leaf
    sketch: numbering a leaf by its within-group lines as well passes (no index
    here has a leaf of that kind under a node with lines that are no signature
    of it);
  - the carriers of a k-mer that two nodes of a level list when the first line
    names none and a later one does: a build names them on both lines, and so
    do the lines added by hand (querysketchtest holds the case);
  - a carrier's lineage attested on two reads rather than one, and a
    signature-less leaf blocking as a present carrier on coarse-level evidence:
    the genomes have no carrier of that kind (a signature-less carrier under a
    node with ten signatures in one read; a signature-less carrier of a
    within-group signature that the narrowing dropped). A carrier seen through a
    within-group signature, which they do not have either, is held on a copy of
    the index with such a line added (the cases G_seen and G_ambiguous).

Exit status: 0 when every check passes, 1 otherwise.
"""
import argparse
import errno
import gzip
import hashlib
import itertools
import os
import re
import shutil
import struct
import subprocess
import sys
import threading
import zlib
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True      # nothing is written into the source tree
import gen_fixture  # noqa: E402
import gen_reads    # noqa: E402

# Thresholds sized to the fixture: clusters at 12000, 4000 and 300 distinguishing
# k-mers give the three internal levels; two carriers per carried node signature.
BUILD = ["--tree=12000,4000,300", "--node-carriers=2", "-c1000", "-k81"]
QUERY_FILES = ["tree_index.tsv", "leaves.tsv", "build_params.tsv", "sketch_level_0.tsv", "sketch_level_1.tsv",
               "sketch_level_2.tsv", "sketch_group.tsv", "ancestor_signatures.tsv"]
LOCUS_GAP = 500            # QuerySketchConfig::locusGap
TREE_FILE = "tree_file"    # the index rebuilt from its own tree (rebuild_from_tree), under variants/
TREE_FILE_ARG = "idx/outdir/tree_index.tsv"
SIZE_DEFAULT = "minhash_2000"   # the index with --minhash-size=2000 (rebuild_with_sizes), under variants/
SIZE_ONE = "minhash_1"          # the index with one hash in a reference's sketch
CLUSTER_ONE = "cluster_minhash_1"   # a flat --cluster build with one hash a sketch
SIZE_REFUSED = "minhash_0"      # a build that has to be refused
CLUSTER = "cluster_1500"        # a flat --cluster=1500 build (build_cluster), under variants/
RUN_OFF = "run_off"             # the tree index of list_run.txt, the genomes but H6 and H7 and the pair H1 and H2 (build_run_margin)
RUN_ON = "run_on"               # the same with --run-margin
FLAT = "flat:"                  # before an index name in expected.tsv: its sketch_uniq.tsv queried without --tree

checks = []                # (stage, case, description, ok, detail)


def check(stage, case, what, ok, detail=""):
    checks.append((stage, case, what, bool(ok), detail))


def tsv(path, skip=0):
    with open(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh][skip:]


def run(cmd, cwd, log):
    with open(log, "w") as fh:
        try:
            return subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, timeout=300).returncode
        except subprocess.TimeoutExpired:
            fh.write("\nrun_tree_rules.py: timed out after 300 s\n")
            return -1


# ---------------------------------------------------------------- the index and its variants
def build_index(bindir, work, threads):
    G = gen_fixture.write(work)
    os.makedirs(os.path.join(work, "idx"), exist_ok=True)
    rc = run([os.path.join(bindir, "uniqsketch")] + BUILD + ["-t", str(threads), "-o", "idx/sketch_uniq.tsv",
              "-f", "idx/outdir", "-r", "idx/db.tsv", "@list.txt"], work, os.path.join(work, "idx", "build.log"))
    if rc != 0:
        sys.exit("uniqsketch failed (exit %d); see %s" % (rc, os.path.join(work, "idx", "build.log")))
    return G


def make_variants(work):
    """Copies of the index with one piece removed or altered, as an index from an older uniqsketch would be.

    The copy crlf_params is not of that kind: its build_params.tsv is that of the index with CRLF
    line endings. Nor are those named format1 and format2, which have an index_format line added to
    build_params.tsv, as a uniqsketch of a later layout would write it (format 2), and params_dir
    and params_link, whose build_params.tsv is there and cannot be read.
    """
    idx = os.path.join(work, "idx")
    vdir = os.path.join(work, "variants")
    shutil.rmtree(vdir, ignore_errors=True)

    def mk(name):
        out = os.path.join(vdir, name, "outdir")
        os.makedirs(out)
        shutil.copy(os.path.join(idx, "sketch_uniq.tsv"), os.path.join(vdir, name))
        for f in QUERY_FILES:
            shutil.copy(os.path.join(idx, "outdir", f), out)
        return out

    def edit(path, old, new):
        with open(path) as fh:
            text = fh.read()
        assert old in text, (path, old)
        with open(path, "w") as fh:
            fh.write(text.replace(old, new))

    os.remove(os.path.join(mk("no_ancestor"), "ancestor_signatures.tsv"))
    os.remove(os.path.join(mk("no_params"), "build_params.tsv"))
    os.remove(os.path.join(mk("no_group"), "sketch_group.tsv"))
    os.remove(os.path.join(mk("no_leaves"), "leaves.tsv"))
    os.remove(os.path.join(mk("no_level0"), "sketch_level_0.tsv"))
    os.remove(os.path.join(mk("no_level1"), "sketch_level_1.tsv"))
    os.remove(os.path.join(mk("no_tree"), "tree_index.tsv"))
    out = mk("no_carriers")
    for lvl in "012":
        p = os.path.join(out, "sketch_level_%s.tsv" % lvl)
        rows = tsv(p)
        with open(p, "w") as fh:
            fh.write("".join("\t".join(r[:6]) + "\n" for r in rows))
    edit(os.path.join(mk("largest_rep"), "build_params.tsv"), "node_representative\tcentral", "node_representative\tlargest")
    edit(os.path.join(mk("margin1"), "build_params.tsv"), "strict_margin\t1", "strict_margin\t0")
    # The layout the tools were not built with: "standard" for the default build, "blocked" for
    # one made with -DUNIQSKETCH_STANDARD_BF, whose index says "standard".
    p = os.path.join(mk("other_bf"), "build_params.tsv")
    with open(p) as fh:
        built = "blocked" if "bloom_filter\tblocked" in fh.read() else "standard"
    edit(p, "bloom_filter\t" + built, "bloom_filter\t" + ("standard" if built == "blocked" else "blocked"))
    # build_params.tsv with CRLF line endings, as an editor or a transfer in text mode leaves it:
    # the same lines, a carriage return before every line feed.
    def crlf(path):
        with open(path, "rb") as fh:
            text = fh.read()
        assert b"\r" not in text, path
        with open(path, "wb") as fh:
            fh.write(text.replace(b"\n", b"\r\n"))

    crlf(os.path.join(mk("crlf_params"), "build_params.tsv"))
    # The index's format, named in build_params.tsv: format 1, the layout of this index, spelled out;
    # format 2, which this querysketch does not read; format 2 without tree_index.tsv, the first
    # file of the directory that a query otherwise looks for; and the two formats in a file with
    # CRLF line endings. The build names no format (format 1 is the file without the line), which
    # index_checks holds it to.
    for name, value in (("format1", "1"), ("format2", "2"), ("format2_no_tree", "2"), ("format1_crlf", "1"),
                        ("format2_crlf", "2")):
        with open(os.path.join(mk(name), "build_params.tsv"), "a") as fh:
            fh.write("index_format\t%s\n" % value)
        if name.endswith("_crlf"):
            crlf(os.path.join(vdir, name, "outdir", "build_params.tsv"))
    os.remove(os.path.join(vdir, "format2_no_tree", "outdir", "tree_index.tsv"))
    # A build_params.tsv that is there and cannot be read: a directory of that name, which opens and
    # gives no byte, and a link to nothing, which does not open. (A file without read permission is
    # the same to the query and is left to the unit test: root reads it.)
    p = os.path.join(mk("params_dir"), "build_params.tsv")
    os.remove(p)
    os.mkdir(p)
    p = os.path.join(mk("params_link"), "build_params.tsv")
    os.remove(p)
    os.symlink("no_such_file", p)
    # A k-mer with two lines in a level sketch: node QA's first signature again, on a line of
    # node QB's. A build writes two lines for a carried k-mer that fills two nodes of a level
    # (the index of build_split has them as the build writes them); this one has no carriers.
    # The same at level 0, the coarsest: lineage PP's first signature on a line of lineage R's.
    # And in the leaf sketch, where no build writes one: D's first signature on a line of A1's.
    out = mk("dup_line")
    for path, first, second in ((os.path.join(out, "sketch_level_1.tsv"), "A2", "B2"),
                                (os.path.join(out, "sketch_level_0.tsv"), "X3", "B2"),
                                (os.path.join(vdir, "dup_line", "sketch_uniq.tsv"), "D", "A1")):
        rows = tsv(path)
        a = next(r for r in rows if r[2] == first)
        b = next(r for r in rows if r[2] == second)
        with open(path, "a") as fh:
            fh.write("\t".join([a[0], b[1], second] + a[3:]) + "\n")
    # leaves.tsv one leaf short of the leaf sketch
    p = os.path.join(mk("short_leaves"), "leaves.tsv")
    with open(p) as fh:
        lines = fh.readlines()
    with open(p, "w") as fh:
        fh.writelines(lines[:-1])


def rebuild_from_tree(bindir, work, threads):
    """The index once more, its tree read from the first build's tree_index.tsv (uniqsketch --tree-file).

    That file names each node after the member the level builds chose, not the genome
    the merges named; the rebuild has to come out as the same index all the same.
    --minhash-size is given with it: a tree that is read sketches no reference, so the
    option has to change nothing, leave no line and be said to have no effect.
    """
    out = os.path.join("variants", TREE_FILE)
    os.makedirs(os.path.join(work, out))
    return run([os.path.join(bindir, "uniqsketch")] + BUILD + ["--tree-file=" + TREE_FILE_ARG, "--minhash-size=5",
                "-t", str(threads), "-o", out + "/sketch_uniq.tsv", "-f", out + "/outdir", "-r", out + "/db.tsv",
                "@list.txt"], work, os.path.join(work, out, "build.log"))


def index_differences(a, b, params_line=""):
    """The files in which build b differs from build a, or that one of them lacks, and the number compared.

    b's build_params.tsv is expected to be a's with `params_line` added.
    """
    def files(top):
        found = set()
        for d, _, names in os.walk(os.path.join(top, "outdir")):
            found.update(os.path.relpath(os.path.join(d, n), top) for n in names)
        return found | set(["sketch_uniq.tsv", "db.tsv"])

    def content(path, name):
        with open(os.path.join(path, name), "rb") as fh:
            data = fh.read()
        if os.path.basename(name) in ("db_uniq_count.tsv", "db.tsv"):      # they name the build's own -f directory
            data = b"".join(line.split(b"/")[-1] for line in data.splitlines(True))
        return data

    differ = sorted(files(a) ^ files(b))
    for name in sorted(files(a) & files(b)):
        want = content(a, name)
        if name == os.path.join("outdir", "build_params.tsv"):
            want += params_line.encode()
        if content(b, name) != want:
            differ.append(name)
    return differ, len(files(a) | files(b))


def tree_file_check(work, rc):
    """INDEX: the rebuild from the index's own tree is that index, file for file; --minhash-size does nothing there."""
    what = "rebuilt from its own tree_index.tsv (--tree-file), the index is the same file for file, " \
           "build_params.tsv with the tree_file line added; --minhash-size=5 beside it changes nothing and is said to"
    a, b = os.path.join(work, "idx"), os.path.join(work, "variants", TREE_FILE)
    if rc != 0 or not os.path.exists(os.path.join(b, "sketch_uniq.tsv")):
        check("INDEX", "-", what, False, "uniqsketch --tree-file: exit %d, or no index (--reuse of a run without one); "
              "see %s" % (rc, os.path.join(b, "build.log")))
        return
    differ, total = index_differences(a, b, "tree_file\t%s\n" % TREE_FILE_ARG)
    with open(os.path.join(b, "build.log")) as fh:
        warned = "--minhash-size has no effect with --tree-file" in fh.read()
    check("INDEX", "-", what, not differ and warned, "%d of %d files differ or are in one index only: %s; the warning %s" %
          (len(differ), total, ", ".join(differ[:8]), "given" if warned else "not given"))


def tree_file_refusal(bindir, work):
    """INDEX: the index's own tree, given with a threshold too few, is refused and nothing is written.

    The refusal is in uniqsketch's main(), which no suite calls: without this run a build
    that printed the reason and went on, one that ended with exit status 0, and one that
    checked the file after making its output directory passed every test.
    """
    what = "its own tree_index.tsv with two thresholds for its three levels (--tree-file) is refused: exit status 1, " \
           "the reason on stderr after the option and the file, nothing written"
    out = os.path.join("variants", TREE_FILE + "_refused")          # there, and empty: a build would fill it
    shutil.rmtree(os.path.join(work, out), ignore_errors=True)
    os.makedirs(os.path.join(work, out))
    log = os.path.join(work, "variants", TREE_FILE + "_refused.log")
    rc = run([os.path.join(bindir, "uniqsketch"), BUILD[0].rsplit(",", 1)[0]] + BUILD[1:] +
             ["--tree-file=" + TREE_FILE_ARG, "-t", "1", "-o", out + "/sketch_uniq.tsv", "-f", out + "/outdir",
              "-r", out + "/db.tsv", "@list.txt"], work, log)
    with open(log) as fh:
        said = fh.read()
    reason = "with 2 threshold(s) in --tree the leaves are at level 2"
    named = ("Error: --tree-file %s: " % TREE_FILE_ARG) in said
    left = os.listdir(os.path.join(work, out))
    check("INDEX", "-", what, rc == 1 and reason in said and named and not left,
          "exit %d; the reason %s; the option and the file %s; %d file(s) or directories written" %
          (rc, "given" if reason in said else "not given", "named" if named else "not named", len(left)))


def direct_pass_compiled(bindir):
    """INDEX: uniqsketch is the tool with the direct pair pass of the tree step (SketchPairsUtil.hpp).

    buildHierarchicalTree takes that pass above 20000 references only where src/uniqsketch.cpp
    includes SketchPairsUtil.hpp before TreeSketchUtil.hpp. No build of a suite has that many
    references, so with the include dropped the tool was the one without the pass, byte for byte,
    and every test passed. The pass's refusal text is in the binary only when it is compiled in.
    """
    with open(os.path.join(bindir, "uniqsketch"), "rb") as fh:
        compiled = b"sketch hashes are held by two references or more" in fh.read()
    check("INDEX", "-", "uniqsketch holds the direct pair pass of the tree step (sets above 20 000 references)", compiled,
          "the text of sketchPairsBelow's refusal is not in the binary: src/uniqsketch.cpp does not include "
          "SketchPairsUtil.hpp before TreeSketchUtil.hpp")


def header_line_refusal(bindir, work):
    """INDEX: references in which sequence precedes the first header line are refused before any is read.

    uniqsketch asks in main(), which no suite calls. scanFasta refuses such a file too,
    and a build that left it to the first scan passed every other check: by then the
    tree is clustered and written and one of two such files may be named, and --cluster,
    which scans the representative of a cluster only, ended with exit status 0 when the
    file was another member of it.
    """
    hdir = os.path.join(work, "headerless")
    shutil.rmtree(hdir, ignore_errors=True)
    os.makedirs(hdir)

    def genome(name):
        with open(os.path.join(work, "genomes", name + ".fa")) as fh:
            return fh.readlines()

    def refused(name, options, replaced, expect):
        """One build of list.txt with the files of `replaced` put in; returns (ok, detail)."""
        for ref, lines in replaced.items():
            with open(os.path.join(hdir, ref + ".fa"), "w") as fh:
                fh.writelines(lines)
        with open(os.path.join(work, "list.txt")) as fh:
            listed = fh.read()
        for ref in replaced:
            assert "genomes/%s.fa\n" % ref in listed, ref
            listed = listed.replace("genomes/%s.fa\n" % ref, "headerless/%s.fa\n" % ref)
        with open(os.path.join(work, "list_%s.txt" % name), "w") as fh:
            fh.write(listed)
        out = os.path.join("variants", name)                         # there, and empty: a build would fill it
        shutil.rmtree(os.path.join(work, out), ignore_errors=True)
        os.makedirs(os.path.join(work, out))
        log = os.path.join(work, "variants", name + ".log")
        rc = run([os.path.join(bindir, "uniqsketch")] + options + ["-t", "2", "-o", out + "/sketch_uniq.tsv",
                  "-f", out + "/outdir", "-r", out + "/db.tsv", "@list_%s.txt" % name], work, log)
        with open(log) as fh:
            said = fh.read()
        want = ["Error: headerless/%s.fa: sequence precedes the first header line: line %d starts with '%s', not '>'" % e
                for e in expect]
        named = sum(1 for w in want if w in said)
        left = os.listdir(os.path.join(work, out))
        return (rc == 1 and named == len(want) and not left,
                "exit %d; %d of %d file(s) named with their line; %d file(s) or directories written" % (rc, named, len(want), len(left)))

    d, u, x1s = genome("D"), genome("U"), genome("X1s")
    ok, detail = refused("headerless_tree", BUILD, {"D": d[1:], "U": ["\n", "\n"] + u[1:]},
                         [("D", 1, d[1][0]), ("U", 3, u[1][0])])
    check("INDEX", "-", "two references without their header line, one of them behind two empty lines, are refused in a tree "
          "build: exit status 1, each named with the line its sequence starts at, nothing written", ok, detail)
    # X1s is one substitution away from X1 and is clustered under it: a member that is not scanned.
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    ok, detail = refused("headerless_cluster", flat + ["--cluster=300"], {"X1s": d[1:2] + x1s}, [("X1s", 1, d[1][0])])
    check("INDEX", "-", "a reference with a line of sequence before its header is refused in a --cluster build: "
          "exit status 1, the file named, nothing written", ok, detail)


def rebuild_with_sizes(bindir, work, threads):
    """Four runs of uniqsketch with --minhash-size; their exit statuses, by directory under variants/.

    The size is parsed and handed on in main(): to buildHierarchicalTree, to
    clusterReferences, and to build_params.tsv when it is not the default.
    """
    def build(name, options, t=threads):
        out = os.path.join("variants", name)
        os.makedirs(os.path.join(work, out))
        return run([os.path.join(bindir, "uniqsketch")] + options + ["-t", str(t), "-o", out + "/sketch_uniq.tsv",
                    "-f", out + "/outdir", "-r", out + "/db.tsv", "@list.txt"], work, os.path.join(work, out, "build.log"))

    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    # The build that has to give the first index file for file runs on another number
    # of threads: one, or two when the first build ran on one.
    other = 1 if threads != 1 else 2
    return {SIZE_DEFAULT: build(SIZE_DEFAULT, BUILD + ["--minhash-size=2000"], other),
            SIZE_ONE: build(SIZE_ONE, BUILD + ["--minhash-size=1"]),
            CLUSTER_ONE: build(CLUSTER_ONE, flat + ["--cluster=300", "--minhash-size=1"]),
            SIZE_REFUSED: build(SIZE_REFUSED, BUILD + ["--minhash-size=0"])}


def minhash_size_checks(work, rcs):
    """INDEX: --minhash-size reaches the tree and the clusters; 2000 spelled out is the default, on any thread count; 0 is refused."""
    idx, vdir = os.path.join(work, "idx"), os.path.join(work, "variants")

    def built(name, what):
        ok = rcs.get(name, 0) == 0 and os.path.exists(os.path.join(vdir, name, "sketch_uniq.tsv"))
        if not ok:
            check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index (--reuse of a run without one); see %s" %
                  (rcs.get(name, 0), os.path.join(vdir, name, "build.log")))
        return ok

    what = "built with --minhash-size=2000 on another number of threads, the index is the same file for file, " \
           "build_params.tsv included, and stderr names no size"
    if built(SIZE_DEFAULT, what):
        differ, total = index_differences(idx, os.path.join(vdir, SIZE_DEFAULT))
        with open(os.path.join(vdir, SIZE_DEFAULT, "build.log")) as fh:
            quiet = "MinHash sketch size" not in fh.read()
        check("INDEX", "-", what, not differ and quiet, "%d of %d files differ or are in one index only: %s; stderr %s" %
              (len(differ), total, ", ".join(differ[:8]), "names no size" if quiet else "names a size"))

    # With one hash a sketch two references are at distance 0 when they share their
    # smallest k-mer hash and are not compared otherwise: the nodes are those groups,
    # all at the finest level, and --cluster gives the same groups at any threshold.
    groups = None
    what = "built with --minhash-size=1, the tree's nodes are groups at the finest level only (not the default tree's), " \
           "build_params.tsv has the minhash_size line and stderr names the size"
    if built(SIZE_ONE, what):
        one = os.path.join(vdir, SIZE_ONE)
        rows = tsv(os.path.join(one, "outdir", "tree_index.tsv"), 1)
        name_of = {r[0]: r[1] for r in rows}
        nodes = [r for r in rows if r[4] == "no"]
        finest = str(len(BUILD[0].split(",")) - 1)
        groups = set(frozenset(name_of[c] for c in r[5].split(",")) for r in nodes)
        with open(os.path.join(idx, "outdir", "build_params.tsv")) as fh:
            want = fh.read() + "minhash_size\t1\n"
        with open(os.path.join(one, "outdir", "build_params.tsv")) as fh:
            params = fh.read()
        with open(os.path.join(one, "build.log")) as fh:
            said = "MinHash sketch size 1 " in fh.read()
        default_nodes = sum(1 for r in tsv(os.path.join(idx, "outdir", "tree_index.tsv"), 1) if r[4] == "no" and r[2] == finest)
        check("INDEX", "-", what, len(nodes) > default_nodes and all(r[2] == finest for r in nodes) and params == want and said,
              "%d nodes at levels %s (the default tree has %d at level %s); build_params.tsv %s; stderr %s" %
              (len(nodes), ",".join(sorted(set(r[2] for r in nodes))) or "-", default_nodes, finest,
               "as expected" if params == want else "not the default's plus the line", "names the size" if said else "is silent"))
    what = "--cluster with --minhash-size=1 gives the clusters that are the nodes of the tree built with that size"
    if built(CLUSTER_ONE, what) and groups is not None:
        members = {}
        for r in tsv(os.path.join(vdir, CLUSTER_ONE, "outdir", "clusters.tsv"), 1):
            members.setdefault(r[0], set()).add(r[2])
        clusters = set(frozenset(m) for m in members.values() if len(m) > 1)
        check("INDEX", "-", what, clusters == groups and len(groups) > 0,
              "%d clusters of two or more references, %d nodes, %d in both" % (len(clusters), len(groups), len(clusters & groups)))
    out = os.path.join(vdir, SIZE_REFUSED)
    if os.path.exists(out):
        left = sorted(set(os.listdir(out)) - set(["build.log"]))
        check("INDEX", "-", "--minhash-size=0 is refused: exit status 1, nothing written", rcs.get(SIZE_REFUSED, 1) == 1 and not left,
              "exit %d; written: %s" % (rcs.get(SIZE_REFUSED, 1), ", ".join(left) or "nothing"))


TINY = 300                          # bases of each of the three genomes of tiny_build: 220 k-mers of 81
TINY_TREE = "tiny_tree"             # their tree build (cardinality_memory_check), under variants/
TINY_FLAT = "tiny_flat"             # their flat build
COUNTER_TABLE_KB = 2 * (1 << 27) * 2 // 1024    # ntCard's table of 2 x 2^27 16-bit counters: 512 MB


def tiny_build(bindir, work, threads, name, options):
    """One build of three genomes of TINY bases under variants/<name>: its exit status and largest resident set (kB).

    T1 and T2 are unrelated and T1s is T1 with one substitution, so a tree over them
    has one node, at its finest level. The three hold 660 k-mers of 81, fewer than one
    k-mer of ntCard's sample stands for, and none of them is in the sample. The build
    is small enough to be made at every run, --reuse or not, and takes run()'s time
    limit. The resident set is the ru_maxrss the system reports when the process is
    waited for, kilobytes on Linux and bytes on macOS. It counts from the fork, so it
    includes what the child takes over from this driver and is not the build's own
    peak.
    """
    os.makedirs(os.path.join(work, "tiny"), exist_ok=True)
    t1 = gen_fixture.rand_dna(TINY, 9001)
    for genome, seq in (("T1", t1), ("T1s", gen_fixture.substitute(t1, TINY // 2)), ("T2", gen_fixture.rand_dna(TINY, 9002))):
        with open(os.path.join(work, "tiny", genome + ".fa"), "w") as fh:
            fh.write(">%s synthetic\n%s\n" % (genome, seq))
    with open(os.path.join(work, "list_tiny.txt"), "w") as fh:
        fh.write("tiny/T1.fa\ntiny/T1s.fa\ntiny/T2.fa\n")
    out = os.path.join("variants", name)
    shutil.rmtree(os.path.join(work, out), ignore_errors=True)
    os.makedirs(os.path.join(work, out))
    cmd = [os.path.join(bindir, "uniqsketch")] + options + ["-t", str(threads), "-o", out + "/sketch_uniq.tsv",
           "-f", out + "/outdir", "-r", out + "/db.tsv", "@list_tiny.txt"]
    with open(os.path.join(work, out, "build.log"), "w") as fh:
        proc = subprocess.Popen(cmd, cwd=work, stdout=fh, stderr=subprocess.STDOUT)
        limit = threading.Timer(300, proc.kill)
        limit.start()
        try:
            _, status, usage = os.wait4(proc.pid, 0)
        finally:
            limit.cancel()
    proc.returncode = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    return proc.returncode, usage.ru_maxrss // (1024 if sys.platform == "darwin" else 1)


def cardinality_memory_check(bindir, work, threads):
    """INDEX: a build holds no counter table for the cardinality of its references.

    getCardinality counted ntCard's sample of its input into 2 x 2^27 16-bit counters:
    512 MB allocated, zeroed and walked at every call, whatever the input held. It now
    estimates from the samples of its files, 4 bytes for a sampled k-mer, and gives
    the same three numbers, which is what the unit test holds it to. So nothing
    in an index, in a table or in a suite shows which of the two a build did, and a
    return of the table would pass every other check. Two builds of three genomes of
    300 bases, a tree with a node level, which estimates before its node levels, and
    a flat build, which estimates before its leaf level, have to end with status 0
    and stay below half the table's size. With the table each of them holds all of
    it: at 1 to 8 threads, 529 to 530 MB built with g++ 7.3.1 -O3 and 605 to 627 MB
    built with the sanitizers of the CI. Without it this driver reads 11 to 13 MB
    for them, which is what the forked process takes over from the driver before it
    becomes uniqsketch (the builds' own peak is 5 to 6 MB), and 23 to 54 MB with the
    sanitizers. Returns the two exit statuses, by directory under variants/.
    """
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    built = [(TINY_TREE, tiny_build(bindir, work, threads, TINY_TREE, BUILD)),
             (TINY_FLAT, tiny_build(bindir, work, threads, TINY_FLAT, flat))]
    bound = COUNTER_TABLE_KB // 2
    check("INDEX", "-", "a tree build and a flat build of three genomes of %d bases hold no counter table for the "
          "cardinality estimate: exit status 0 and a largest resident set under %d kB, half the table's size" % (TINY, bound),
          all(rc == 0 and kb < bound for _, (rc, kb) in built),
          "; ".join("%s: exit %d, %d kB" % (name, rc, kb) for name, (rc, kb) in built))
    return {name: rc for name, (rc, _) in built}


LEAF_FLAT = "leaf_sizes_flat"            # a flat build of the fixture's list (leaf_size_checks), under variants/
LEAF_TWO_TREE = "leaf_sizes_two_tree"    # a tree build of two unrelated genomes: no node level
LEAF_TWO_FLAT = "leaf_sizes_two_flat"    # the flat build of those two


def leaf_sizes(log):
    """The distinct and the repeat k-mers a build printed for its leaf level: a pair for each time it did."""
    if not os.path.exists(log):
        return None
    with open(log) as fh:
        found = re.findall(r"^Number of distinct k-mers: (\d+)\nNumber of repeat k-mers: (\d+)$", fh.read(), re.M)
    return [(int(distinct), int(repeat)) for distinct, repeat in found]


def leaf_size_checks(bindir, work, threads, reuse, tiny):
    """INDEX: the leaf level of a tree build is sized as a flat build of the same references is.

    uniqsketch sizes the two Bloom filters of the leaf level from three numbers of
    its references: ntCard's estimate of their distinct and of their repeated k-mers,
    and their k-mer total, which stands in for an estimate that is 0 or above it. It
    prints the two sizes. A flat build measures the three numbers there. A tree build
    with a node level has measured them for the node levels, over the same
    references, and hands the leaf level those numbers instead of reading every genome
    again; a tree without a node level measures at the leaf level, as a flat build
    does. Both ways are in uniqsketch's main(), which no suite calls, and a leaf level
    sized from other numbers still gives every row the queries here expect. So three
    more builds: the fixture's list flat, and two unrelated genomes as a tree and
    flat. Their estimate of the distinct k-mers is in range, so the k-mer total
    decides nothing in them: it is held by the two builds of three genomes of 300
    bases (tiny_build; `tiny` is their exit statuses), whose estimate is 0, so that
    the total is both sizes, and whose tree has a node level. What holds an index to
    the bytes of an earlier build's is the comparison of whole indexes, which is made
    on the validation sets, outside the repository; this is the part of it a test run
    can check.
    """
    def build(name, options, listing):
        out = os.path.join("variants", name)
        os.makedirs(os.path.join(work, out))
        return run([os.path.join(bindir, "uniqsketch")] + options + ["-t", str(threads), "-o", out + "/sketch_uniq.tsv",
                    "-f", out + "/outdir", "-r", out + "/db.tsv", "@" + listing], work, os.path.join(work, out, "build.log"))

    rcs = dict(tiny)
    if not reuse:
        with open(os.path.join(work, "list_two.txt"), "w") as fh:
            fh.write("genomes/D.fa\ngenomes/U.fa\n")
        flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
        rcs.update({LEAF_FLAT: build(LEAF_FLAT, flat, "list.txt"),
                    LEAF_TWO_TREE: build(LEAF_TWO_TREE, BUILD, "list_two.txt"),
                    LEAF_TWO_FLAT: build(LEAF_TWO_FLAT, flat, "list_two.txt")})

    def compare(what, tree_log, flat_name, tree_name=None, node_level=False, total=None):
        """One check: the tree build and the flat build each print one pair of sizes, the same pair.

        With `tree_name` the tree build's exit status counts as well, and it has to have
        written a level sketch or none, as `node_level` says; with `total` both sizes
        have to be that number.
        """
        tree = leaf_sizes(tree_log)
        flat = leaf_sizes(os.path.join(work, "variants", flat_name, "build.log"))
        if tree is None or flat is None:
            check("INDEX", "-", what, False, "no build log (--reuse of a run without these builds)")
            return
        names = [n for n in (tree_name, flat_name) if n]
        levels = None
        if tree_name:
            out = os.path.join(work, "variants", tree_name, "outdir")
            levels = sorted(f for f in os.listdir(out) if f.startswith("sketch_level_")) if os.path.isdir(out) else []
        ok = all(rcs.get(n, 0) == 0 for n in names) and len(tree) == 1 and min(tree[0]) > 0 and tree == flat and \
            (levels is None or bool(levels) == node_level) and (total is None or tree == [(total, total)])
        check("INDEX", "-", what, ok, "(distinct, repeat) printed by the tree build: %s, by the flat build: %s; %s%s" %
              (tree, flat, ", ".join("%s: exit %d" % (n, rcs.get(n, 0)) for n in names),
               "" if levels is None else "; level sketches: %s" % (", ".join(levels) or "none")))

    compare("the leaf level of the tree build is sized as the flat build of the same list is: each prints the "
            "distinct and the repeat k-mers of its leaf level once, and they are the same numbers",
            os.path.join(work, "idx", "build.log"), LEAF_FLAT)
    compare("a tree build of two unrelated genomes has no node level and sizes its leaf level itself: exit status 0, "
            "no level sketch, and the numbers the flat build of the two prints",
            os.path.join(work, "variants", LEAF_TWO_TREE, "build.log"), LEAF_TWO_FLAT, LEAF_TWO_TREE)
    kmers = 3 * (TINY - 80)
    compare("a tree build of three genomes of %d bases has a node level and no k-mer in ntCard's sample: exit status 0, "
            "a level sketch, and a leaf level sized from the k-mer total its node levels were measured with (%d), as "
            "the flat build's is from the total it measures" % (TINY, kmers),
            os.path.join(work, "variants", TINY_TREE, "build.log"), TINY_FLAT, TINY_TREE, node_level=True, total=kmers)


def small_reference_check(work, tiny):
    """INDEX: a tree build says, once, how many references are smaller than each --tree threshold, and only then.

    A threshold is a number of k-mers, and a reference whose k-mer positions, less one part in the hashes of its
    MinHash sketch, are fewer than a threshold is below it from every reference that shares one hash of that
    sketch: the level joins it with all of them. The three genomes of tiny_build have 220 k-mer positions each,
    fewer than each of the fixture's three thresholds, so their tree build has to name the three for every
    threshold, in one line on stderr.
    The line comes from the tree step, which is called from uniqsketch's main(): a build that lost the call passed
    every other check. The flat build of the same genomes, which clusters nothing, says nothing of it, and neither
    does the build of the fixture's index, whose smallest genome has more positions than the largest threshold
    (the validated sets are of that kind, and their build logs are what they were).
    """
    def said(log):
        if not os.path.exists(log):
            return None
        with open(log) as fh:
            return [line.rstrip("\n") for line in fh if "smaller than a --tree threshold" in line]

    thresholds = BUILD[0].split("=")[1].split(",")
    want = "Warning: 3 of 3 references are smaller than a --tree threshold (%s), a reference being taken at its k-mer " \
           "positions less one part in the hashes of its MinHash sketch, the most it is estimated at from another: at such " \
           "a level a reference is merged with every reference that shares one hash of its sketch, however little else " \
           "the two share, so its node need not be a group of relatives; thresholds below the smallest reference by more " \
           "than one part in the sketch size, or a tree given with --tree-file, avoid it" % \
           ", ".join("3 below %s" % t for t in thresholds)
    tree = said(os.path.join(work, "variants", TINY_TREE, "build.log"))
    flat = said(os.path.join(work, "variants", TINY_FLAT, "build.log"))
    index = said(os.path.join(work, "idx", "build.log"))
    check("INDEX", "-", "the tree build of three genomes of %d bases says once that the three are smaller than each of the "
          "thresholds %s and what follows; their flat build and the build of the index, whose genomes are all above the "
          "largest threshold by more than one part in their sketches, say nothing of it" % (TINY, ", ".join(thresholds)),
          tiny.get(TINY_TREE, 1) == 0 and tree == [want] and flat == [] and index == [],
          "tree build: exit %d, %s; flat build: %s; index: %s" %
          (tiny.get(TINY_TREE, 1), "no log" if tree is None else "%d such line(s)%s" % (len(tree), "" if tree == [want] else
                                                                                         ": " + " | ".join(tree)[:300]),
           "no log" if flat is None else "%d such line(s)" % len(flat), "no log" if index is None else "%d such line(s)" % len(index)))


def build_cluster(bindir, work, threads):
    """A flat index of the genomes with uniqsketch --cluster=1500; its exit status.

    --cluster replaces the reference list by one representative of each cluster before
    the flat build, in uniqsketch's main(), which no suite calls. At 1500 distinguishing
    k-mers the clusters are four of the tree's level-1 nodes (X, Y, QA and QB); they are
    the same at every threshold tried from 1000 to 2300, and at 2500 W and V join too.
    """
    out = os.path.join("variants", CLUSTER)
    os.makedirs(os.path.join(work, out))
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    return run([os.path.join(bindir, "uniqsketch")] + flat + ["--cluster=1500", "-t", str(threads), "-o", out + "/sketch_uniq.tsv",
                "-f", out + "/outdir", "-r", out + "/db.tsv", "@list.txt"], work, os.path.join(work, out, "build.log"))


def cluster_checks(work, rc):
    """INDEX: the --cluster build names its clusters in clusters.tsv and sketches their representatives only."""
    what = "built with --cluster=1500: X1 stands for X1, X1s, X2 and X3, Y1 for Y2, A1 for A2, B1 for B2, H7 for H6, the " \
           "seven others for themselves; the sketch holds signatures of representatives only (of all but W and SL, " \
           "which have nothing of their own among them)"
    top = os.path.join(work, "variants", CLUSTER)
    if rc != 0 or not os.path.exists(os.path.join(top, "sketch_uniq.tsv")):
        check("INDEX", "-", what, False, "uniqsketch --cluster: exit %d, or no index (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return
    members = {}
    for r in tsv(os.path.join(top, "outdir", "clusters.tsv"), 1):
        members.setdefault(r[1], set()).add(r[2])
    want = dict(X1=set(["X1", "X1s", "X2", "X3"]), Y1=set(["Y1", "Y2"]), A1=set(["A1", "A2"]), B1=set(["B1", "B2"]),
                H7=set(["H6", "H7"]))
    want.update((n, set([n])) for n in ("SB", "SL", "D", "W", "V", "U", "T"))
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    check("INDEX", "-", what, members == want and sketched == set(want) - set(["W", "SL"]),
          "clusters: %s; references with signatures: %s" %
          (" ".join(sorted("%s=%s" % (k, "|".join(sorted(v))) for k, v in members.items())), ",".join(sorted(sketched))))


def build_run_margin(bindir, work, threads):
    """Two tree builds of list_run.txt, without and with --run-margin; their exit statuses, by directory under variants/.

    The option is parsed in main(), which hands it to the leaf sketch, to every node
    level with its carried pools and to the within-group selection through the build's
    configuration, and writes it to build_params.tsv; no suite calls main(). The list
    is the fixture's without H6 and H7 (gen_fixture.RUN_LIST_WITHOUT says why) and with
    H1 and H2, which differ by one base of two runs.
    """
    def build(name, options):
        out = os.path.join("variants", name)
        os.makedirs(os.path.join(work, out))
        return run([os.path.join(bindir, "uniqsketch")] + BUILD + options + ["-t", str(threads), "-o", out + "/sketch_uniq.tsv",
                    "-f", out + "/outdir", "-r", out + "/db.tsv", "@list_run.txt"], work, os.path.join(work, out, "build.log"))

    return {RUN_OFF: build(RUN_OFF, []), RUN_ON: build(RUN_ON, ["--run-margin=%d" % gen_fixture.RUN_MARGIN])}


def run_margin_checks(work, rcs):
    """INDEX: --run-margin reaches the leaf, the node and the within-group selections, and build_params.tsv."""
    n = gen_fixture.RUN_MARGIN
    tops = {name: os.path.join(work, "variants", name) for name in (RUN_OFF, RUN_ON)}
    for name, top in tops.items():
        if rcs.get(name, 0) != 0 or not os.path.exists(os.path.join(top, "sketch_uniq.tsv")):
            check("INDEX", "-", "the index of the genomes but H6 and H7 and the pair H1 and H2 is built%s" %
                  ("" if name == RUN_OFF else " with --run-margin=%d" % n), False,
                  "uniqsketch: exit %d, or no index (--reuse of a run without one); see %s" %
                  (rcs.get(name, 0), os.path.join(top, "build.log")))
            return
    # The run of n - 1 bases and the run of n bases of each of the two, and whether the k-mer at a position of
    # the genome holds a run with a base on either side.
    layout = gen_fixture.run_layout()
    shorter = {g: next(run for run in layout[g] if run[1] == n - 1) for g in gen_fixture.RUN_NAMES}
    longer = {g: next(run for run in layout[g] if run[1] == n) for g in gen_fixture.RUN_NAMES}

    def holds(row, run):
        return int(row[5]) < run[0] and run[0] + run[1] < int(row[5]) + KMER

    def sketches(top):
        """The lines of an index by kind of sketch: the leaf sketch, the node levels, the within-group sketch."""
        out = os.path.join(top, "outdir")
        levels = sorted(f for f in os.listdir(out) if re.match(r"sketch_level_\d+\.tsv$", f))
        return dict(leaf=tsv(os.path.join(top, "sketch_uniq.tsv")),
                    node=[r for f in levels for r in tsv(os.path.join(out, f))],
                    group=tsv(os.path.join(out, "sketch_group.tsv")) if os.path.exists(os.path.join(out, "sketch_group.tsv")) else [])

    off, on = sketches(tops[RUN_OFF]), sketches(tops[RUN_ON])
    pair = set(gen_fixture.RUN_NAMES)
    at = lambda rows, g, run: [r for r in rows if r[2] == g and holds(r, run)]
    counts = lambda idx: " ".join("%s: %d and %d leaf, %d node" % (g, len(at(idx["leaf"], g, shorter[g])),
                                  len(at(idx["leaf"], g, longer[g])), len(at(idx["node"], g, shorter[g]))) for g in sorted(pair))
    check("INDEX", "-", "built without the option, H1 and H2 are told apart by both runs: each has leaf signatures that hold "
          "its run of %d bases and others that hold its run of %d, and nothing else; their node has signatures that hold "
          "its representative's run of %d" % (n - 1, n, n - 1),
          all(len(at(off["leaf"], g, shorter[g])) >= 10 and len(at(off["leaf"], g, longer[g])) >= 10 and
              all(holds(r, shorter[g]) or holds(r, longer[g]) for r in off["leaf"] if r[2] == g) for g in pair) and
          sum(len(at(off["node"], g, shorter[g])) for g in pair) >= 3,
          "signatures that hold the run of %d and of %d, and node signatures that hold the run of %d: %s" % (n - 1, n, n - 1, counts(off)))
    kept = all(sorted(at(on["leaf"], g, longer[g])) == sorted(at(off["leaf"], g, longer[g])) for g in pair)
    others = sorted(r for r in on["leaf"] if r[2] not in pair) == sorted(r for r in off["leaf"] if r[2] not in pair)
    left = [(kind, r[2]) for kind in ("leaf", "node", "group") for r in on[kind] for g in pair if r[2] == g and holds(r, shorter[g])]
    check("INDEX", "-", "built with --run-margin=%d, no signature of H1 or H2 holds its run of %d bases, which a read of the "
          "other shows after a base lost from its run of %d: none in the leaf sketch, none at a node level, none within the "
          "group; those that hold the run of %d are the lines they were (a base gained in a run of %d is not asked about), "
          "and so are the lines of the 17 other genomes" % (n, n - 1, n, n, n - 1),
          not left and kept and others and all(len(at(on["leaf"], g, longer[g])) >= 10 for g in pair),
          "%d signatures hold a run of %d (%s); the lines at the runs of %d are %s; the lines of the other genomes are %s; %s" %
          (len(left), n - 1, ", ".join(sorted(set("%s of %s" % l for l in left))) or "none", n, "the same" if kept else "others",
           "the same" if others else "others", counts(on)))
    with open(os.path.join(tops[RUN_OFF], "outdir", "build_params.tsv")) as fh:
        want = fh.read() + "run_margin\t%d\n" % n
    with open(os.path.join(tops[RUN_ON], "outdir", "build_params.tsv")) as fh:
        params = fh.read()
    said = {}
    for name, top in tops.items():
        with open(os.path.join(top, "build.log")) as fh:
            said[name] = "--run-margin=" in fh.read()
    status = {name: {r[1]: r[5] for r in tsv(os.path.join(top, "outdir", "reachability.tsv"), 1) if r[1] in pair}
              for name, top in tops.items()}
    check("INDEX", "-", "the build_params.tsv of the build with --run-margin=%d is that of the build without it and the line "
          "run_margin, stderr names the option in that build alone, and H1 and H2 have signatures of their own in both" % n,
          params == want and said[RUN_ON] and not said[RUN_OFF] and
          all(status[name] == dict.fromkeys(pair, "own") for name in tops),
          "build_params.tsv %s; stderr names the option: %s with it, %s without; reachability %s" %
          ("as expected" if params == want else "not the other's plus the line", said[RUN_ON], said[RUN_OFF], status))


def run_margin_rule(R):
    """RULE: the rows of the M_ cases rest on the one read that misreads a run; where the margin refuses, it hits nothing."""
    def one_read(case, name, what):
        row = R[case].rows.get(name, {})
        check("RULE", case, what, row.get("reads") == 1 and row.get("count", 0) >= 10 and row.get("count") == row.get("sigs_hit"),
              "the row of %s: %s" % (name, row or "none"))

    one_read("M_lost_off", "H1", "the row of H1 is one read's: ten or more of its signatures, each hit once")
    hits = R["M_lost_on"].leaf_hits("H1")
    check("RULE", "M_lost_on", "no signature of H1 has a hit: the read that made the row has none to find",
          hits == 0, "hits on signatures of H1: %s" % hits)
    one_read("M_gained_on", "H2", "the row of H2 is one read's: ten or more of the signatures that hold its run of four, each hit once")


# ---------------------------------------------------------------- a lineage split into two nodes of one level
SPLIT = "split_lineage"         # the index of the seven genomes of gen_fixture.split() (build_split), under variants/
# Two levels: E1, E2 and F1, F2, F3 at 300 distinguishing k-mers, the five at 2000; a quota that the 400 to 500
# bases a node has of its own leave short by more than the 1000 the two nodes share; and three carriers a
# signature, which the 1000 bases have outside node E (the members of node F).
SPLIT_BUILD = ["--tree=2000,300", "--node-carriers=3", "-c2000", "-k81"]
# The three changes that a copy of an index of the split lineage can have (split_copy); a copy is under variants/ by
# the index's name and the names of its changes, in this order:
RENUMBERED = "_renumbered"      # the numbers of the two nodes exchanged in the level sketch that holds the second lines
NO_LEAVES = "_no_leaves"        # no leaves.tsv
LOW_COUNT = "_low_count"        # a table that counts for F3 half (rounded down) the second lines F3 holds
CHANGES = (RENUMBERED, NO_LEAVES, LOW_COUNT)
# The seven copies of an index, each by its changes in that order: the three with one change, the three with two and
# the one with all three. With the index as built, which has none, they are the eight forms of the index.
COPIES = tuple(c for n in (1, 2, 3) for c in itertools.combinations(CHANGES, n))
# What a copy holds of its index beside the leaf sketch and the level sketches: the other files a query reads.
SPLIT_FILES = ["tree_index.tsv", "leaves.tsv", "build_params.tsv", "sketch_group.tsv", "ancestor_signatures.tsv"]


def copy_name(index, changes):
    """The name under variants/ of the copy of `index` with `changes`, a tuple of COPIES; the index's own for none."""
    return index + "".join(changes)


def second_lines(path, first_node, second_node, first_carriers=None, second_carriers=None):
    """Of a level sketch: the lines of first_node, its distinct k-mers, the lines of second_node, its second lines, and
    those of them whose two lines name the carriers given.

    A second line is a line of second_node whose k-mer an earlier line of first_node holds. The carriers are sets of
    leaf ids, those the lines of first_node and of second_node are to name; without them the last number is 0.
    """
    first, a, b, shared, listed = {}, 0, 0, 0, 0
    for r in tsv(path):
        if r[2] == first_node:
            a += 1
            first.setdefault(r[0], r[6])
        elif r[2] == second_node:
            b += 1
            if r[0] in first:
                shared += 1
                listed += (first_carriers is not None and set(first[r[0]].split(",")) == first_carriers and
                           set(r[6].split(",")) == second_carriers)
    return a, len(first), b, shared, listed


def split_dir(work, index):
    """The directory of an index of the split lineage under variants/, once it and those of its copies are removed."""
    for changes in ((),) + COPIES:
        shutil.rmtree(os.path.join(work, "variants", copy_name(index, changes)), ignore_errors=True)
    return os.path.join(work, "variants", index)


def split_files(top):
    """The files of the index at `top` that a copy of it holds, by their paths in it: the leaf sketch, the level
    sketches the build wrote and the files of SPLIT_FILES."""
    out = os.path.join(top, "outdir")
    levels = sorted(f for f in os.listdir(out) if f.startswith("sketch_level_") and f.endswith(".tsv")) if os.path.isdir(out) else []
    return ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in levels + SPLIT_FILES]


def rewrite(path, row):
    """The file at `path` with each line, as its list of fields, replaced by row(fields)."""
    rows = [row(r) for r in tsv(path)]
    with open(path, "w") as fh:
        fh.write("".join("\t".join(r) + "\n" for r in rows))


def exchange_numbers(top, out, sketch, node):
    """The change RENUMBERED of a copy with the files `out`: the numbers of node E (its lines name E2) and node F (F2) in
    `sketch`, each given to the other on every line that has it."""
    p = os.path.join(out, sketch)
    number = {r[2]: r[1] for r in tsv(p)}
    other = {number.get("E2"): number.get("F2"), number.get("F2"): number.get("E2")}
    rewrite(p, lambda r: r[:1] + [other.get(r[1], r[1])] + r[2:])


def leave_out_leaves(top, out, sketch, node):
    """The change NO_LEAVES of a copy with the files `out`."""
    os.remove(os.path.join(out, "leaves.tsv"))


def lower_count(top, out, sketch, node):
    """The change LOW_COUNT of a copy with the files `out`: F3 holds the k-mer of every second line of `node`, node F
    (the INDEX checks hold each index to that); the copy's count for F3 is half their number in the index at `top`,
    rounded down."""
    shared = second_lines(os.path.join(top, "outdir", sketch), "E2", "F2")[3]
    rewrite(os.path.join(out, "ancestor_signatures.tsv"),
            lambda r: r[:4] + [str(shared // 2)] + r[5:] if r[0] == "F3" and r[2] == node else r)


CHANGE = {RENUMBERED: exchange_numbers, NO_LEAVES: leave_out_leaves, LOW_COUNT: lower_count}


def split_copy(work, index, sketch, node, changes):
    """One copy of an index of the split lineage, with `changes` (a tuple of COPIES), from the index's own files.

    Nothing is built: a copy is the leaf sketch and the files of the index that a
    query reads (split_files), and each change that its name says is made on
    them, one after the other; a change touches one file, and no two the same.
    """
    top = os.path.join(work, "variants", index)
    copy = os.path.join(work, "variants", copy_name(index, changes))
    os.makedirs(os.path.join(copy, "outdir"))
    for f in split_files(top):
        shutil.copy(os.path.join(top, f), os.path.join(copy, f))
    for c in changes:
        CHANGE[c](top, os.path.join(copy, "outdir"), sketch, node)


def split_copies(work, index, sketch, node, rc):
    """The seven copies of an index of the split lineage, from the files its build wrote; returns rc, the build's exit
    status, with which a build function ends.

    Which of the two nodes a build numbers first is the order in which a hash table
    of the C++ runtime hands out the level's groups (TreeSketchUtil.hpp): with the
    runtime of g++ 7.3.1, which the tools built with GCC 10.5 load as well on the
    validation machine, each of the five indexes has the node of the first lines,
    node E, before node F, and with that of GCC 11.2 the three indexes of the
    seven genomes have node F first.
    So one change of a copy is the two numbers exchanged in `sketch`, the level
    sketch that holds the second lines: of two forms of an index that differ in
    this alone, one has the first lines under the smaller number and the other
    under the larger, whichever the build gave them. The two other changes make
    an index as no build writes it: no leaves.tsv, and a table that counts for F3
    half as many lines of `node`, node F, as the second lines F3 holds, where a
    build counts those and the node's other lines that F3 holds. A copy has one
    of the three, two of them or all three (COPIES), so that the index and its
    copies are every combination of the three: what a query does without
    leaves.tsv, with the lower count and with both is held under either order of
    the two numbers. No copy is made of a build that failed or lacks a file of
    split_files or the sketch.
    """
    top = os.path.join(work, "variants", index)
    files = split_files(top)
    if rc != 0 or not all(os.path.exists(os.path.join(top, f)) for f in files + [os.path.join("outdir", sketch)]):
        return rc
    for changes in COPIES:
        split_copy(work, index, sketch, node, changes)
    return rc


def copy_differences(work, index, sketch, node, shared, changes):
    """What the copy of an index of the split lineage with `changes` is not, read against the index's own files: a list
    of (path in the copy, words, whether the words are of the file's lines), empty for a copy that is what its name says.

    The copy is to hold the files of split_files and no other, without leaves.tsv
    where it has that change. Each file is read against the index's file of its
    name: the level sketch that holds the second lines, in a copy with the numbers
    exchanged, line for line against the index's lines with the number of node E
    on every line that has node F's and node F's on every line that has node E's,
    nothing else of a line changed; the table, in a copy with the lower count,
    line for line against the index's lines with the count of F3 under node F at
    half the node's second lines; every other file byte for byte.
    """
    top = os.path.join(work, "variants", index)
    copy = os.path.join(work, "variants", copy_name(index, changes))
    held = set(os.path.relpath(os.path.join(d, f), copy) for d, _, names in os.walk(copy) for f in names)
    want = set(split_files(top)) - (set([os.path.join("outdir", "leaves.tsv")]) if NO_LEAVES in changes else set())
    off = [(f, f, False) for f in sorted(held ^ want)]
    made = {}       # the files that the changes rewrite, as the index's lines give them
    if RENUMBERED in changes:
        rows = tsv(os.path.join(top, "outdir", sketch))
        e, f = (sorted(set(r[1] for r in rows if r[2] == n)) for n in ("E2", "F2"))
        if len(e) == 1 and len(f) == 1 and e != f:
            other = {e[0]: f[0], f[0]: e[0]}
            made[os.path.join("outdir", sketch)] = [r[:1] + [other.get(r[1], r[1])] + r[2:] for r in rows]
        else:
            off.append((os.path.join("outdir", sketch), "the index's %s has not one number for node E and another for node F "
                        "(%s and %s)" % (sketch, ",".join(e) or "none", ",".join(f) or "none"), True))
    if LOW_COUNT in changes:
        table = tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"))
        lowered = sum(1 for r in table if r[0] == "F3" and r[2] == node)
        if lowered == 1:
            made[os.path.join("outdir", "ancestor_signatures.tsv")] = [
                r[:4] + [str(shared // 2)] + r[5:] if r[0] == "F3" and r[2] == node else r for r in table]
        else:
            off.append((os.path.join("outdir", "ancestor_signatures.tsv"), "the index's table has %d lines of F3 under node F"
                        % lowered, True))
    for f in sorted(held & want):
        if f in made:
            got = tsv(os.path.join(copy, f))
            differ = [i for i, (a, b) in enumerate(itertools.zip_longest(made[f], got), 1) if a != b]
            if differ:
                off.append((f, "%s is not the index's with that change at %d of its %d lines, the first of them line %d" %
                            (f, len(differ), len(got), differ[0]), True))
        else:
            with open(os.path.join(top, f), "rb") as a, open(os.path.join(copy, f), "rb") as b:
                if a.read() != b.read():
                    off.append((f, "%s differs" % f, True))
    return off


def split_copy_checks(work, index, sketch, node, shared, of, sketch_words):
    """INDEX: the seven copies of an index of the split lineage are the index but for the changes each is named for.

    `of` names the index in the checks and `sketch_words` its level sketch `sketch`, the one that holds the second
    lines, `shared` of them; `node` is node F as the build's table names it. Every line of every file of a copy is read
    against the index's (copy_differences).
    """
    off = {changes: copy_differences(work, index, sketch, node, shared, changes) for changes in COPIES}

    def at(changes, f):
        return os.path.join(work, "variants", copy_name(index, changes), "outdir", f)

    def said(changes, named, of_named):
        """What the copy with `changes` is not, in words: of the lines of its file `named`, or of all else."""
        return ["%s: %s" % (copy_name(index, changes), words) for f, words, lines in off[changes]
                if (lines and f == os.path.join("outdir", named)) == of_named]

    # The copy with the numbers exchanged is the index line for line but for the two numbers, on every line of the
    # sketch, so the node of the first lines has the smaller number in one of the two and the larger in the other,
    # whichever the build gave it.
    def numbers(changes, name):
        path = at(changes, sketch)
        return " and ".join(sorted(set(r[1] for r in tsv(path) if r[2] == name))) if os.path.exists(path) else "no sketch"

    wrong = said((RENUMBERED,), sketch, True)
    check("INDEX", "-", "the copy of %s with the numbers of node E and node F exchanged: its %s is the "
          "index's line for line but for those two numbers, each node having the other's, so the node of the first lines has "
          "the smaller number in one of the two indexes and the larger in the other" % (of, sketch_words),
          os.path.exists(at((RENUMBERED,), sketch)) and not wrong,
          "node E %s and node F %s in the index, %s and %s in the copy%s" %
          (numbers((), "E2"), numbers((), "F2"), numbers((RENUMBERED,), "E2"), numbers((RENUMBERED,), "F2"),
           "".join("; " + w for w in wrong)))
    # The table of the copy with the lower count is the index's line for line but for the count of F3 under node F.
    table = tsv(at((), "ancestor_signatures.tsv"))
    low = tsv(at((LOW_COUNT,), "ancestor_signatures.tsv")) if os.path.exists(at((LOW_COUNT,), "ancestor_signatures.tsv")) else []
    f3 = [r for r in table if r[0] == "F3" and r[2] == node]
    f3_low = [r for r in low if r[0] == "F3" and r[2] == node]
    check("INDEX", "-", "the copies of %s without leaves.tsv and with a lower count: the one has no leaves.tsv, and the "
          "other's table counts for F3 half as many lines of node F as the node has second lines, the other counts being the "
          "index's" % of,
          not os.path.exists(at((NO_LEAVES,), "leaves.tsv")) and len(f3) == 1 and
          low == [r[:4] + [str(shared // 2)] + r[5:] if r is f3[0] else r for r in table],
          "F3 %s in the copy's table, %s in the index's, %d second lines" %
          (",".join(r[4] for r in f3_low) or "without a line", ",".join(r[4] for r in f3) or "without a line", shared))
    # Nothing else differs: a copy holds no file beyond those of split_files, and each of them but the one it is named
    # for is the index's.
    wrong = (said((RENUMBERED,), sketch, False) + said((NO_LEAVES,), "leaves.tsv", False) +
             said((LOW_COUNT,), "ancestor_signatures.tsv", False))
    check("INDEX", "-", "the three copies of %s: each holds the leaf sketch and the files of the index that a query reads and "
          "no other, byte for byte the index's but for the sketch with the two numbers exchanged, the leaves.tsv left out and "
          "the table with the lower count" % of, not wrong, "; ".join(wrong))
    # The copies with two changes and the one with all three: each change is what it is in the copy that has it alone.
    wrong = ["%s: %s" % (copy_name(index, changes), words) for changes in COPIES if len(changes) > 1
             for _, words, _ in off[changes]]
    check("INDEX", "-", "the four copies of %s with two of the three changes or with all three: each holds the files of "
          "the three copies and no other, without leaves.tsv where its name says so; its %s is the index's line for line "
          "but for the two numbers, exchanged on every line, and its table the index's line for line but for the count of "
          "F3 under node F, each where its name says so and byte for byte the index's where not, as is every other file" %
          (of, sketch_words), not wrong, "; ".join(wrong))


def split_built(work, index):
    """Whether an index of the split lineage and its seven copies are there, each with its leaf sketch."""
    return all(os.path.exists(os.path.join(work, "variants", copy_name(index, c), "sketch_uniq.tsv")) for c in ((),) + COPIES)


NO_NUMBER = r"Tree query: (\d+) of (\d+) leaves have no number \(no line in the leaf sketch and no \S*leaves\.tsv\)"


def form_facts(top, index, node, where):
    """What the checks of the copies of an index of the split lineage (form_rule_checks) need of the index at `top`
    beside what its own INDEX checks return: its name under variants/, node F as the table names it, the words of a
    check for where its second lines stand, the table's count of node F's lines by member, the names that have a line
    in the leaf sketch, the number of leaves and of those without such a line."""
    table = {r[0]: int(r[4]) for r in tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1) if r[2] == node}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    leaves = set(r[1] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1))
    return dict(index=index, node=node, where=where, table=table, sketched=sketched, leaves=len(leaves),
                unnumbered=len(leaves - sketched))


def beside_checks(R, node, own, margin, cases):
    """RULE: node F's row beside its resolved member F3, by the line the query writes of it on stderr.

    cases: (case, what F3 is to carry of the node, whether leaves without a number are to be named, the check's words).
    """
    beside = r"reported beside a resolved member.*\n  %s\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n" % node
    for case, carries, unnumbered, what in cases:
        r = R[case]
        m = re.search(beside, r.err)
        hit, total, explained = map(int, m.groups()) if m else (0, 0, 0)
        noted = re.search(NO_NUMBER, r.err) is not None
        check("RULE", case, what,
              m is not None and total == own and explained == carries and hit > explained + margin and noted == unnumbered,
              ("sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d; %s" %
               (hit, total, explained, carries, own, margin, "leaves without a number are named" if noted else "no leaf without a number")
               if m else "no family row beside a resolved member"))


def unnumbered_check(R, case, node, own, facts, what):
    """RULE: the sample of F4, which no sketch has a line of, on a copy without leaves.tsv of an index of the nine genomes.

    F4 has no number there: its count keeps the second lines and is capped at the signatures in use, and the fewest a
    member carries is what F2 or F3 does, the members that the leaf sketch numbers. `facts` is what the index's INDEX
    checks return.
    """
    r = R[case]
    n = re.search(NO_NUMBER, r.err)
    m = re.search(r"call\(s\) withheld.*\n  %s\tcount \d+\treads \d+\tsigs_hit (\d+)/(\d+)\tmember carries (\d+)\tbreadth " % node, r.err)
    check("RULE", case, what,
          n is not None and tuple(map(int, n.groups())) == (facts["unnumbered"], facts["leaves"]) and
          m is not None and tuple(map(int, m.groups())) == (facts["f4"], own, facts["numbered"]),
          "%s; %s; expected %d of %d leaves and sigs_hit %d/%d against %d" %
          ("%s of %s leaves without a number" % n.groups() if n else "no note about leaves without a number",
           "withheld on sigs_hit %s/%s, member carries %s" % m.groups() if m else "node F's call is not withheld",
           facts["unnumbered"], facts["leaves"], facts["f4"], own, facts["numbered"]))


def copy_rule_checks(R, node, own, f3, margin, no_leaves, low_count, where):
    """RULE: the copies without leaves.tsv and with the lower count of an index of the split lineage, on the sample of
    F3 and F1; `where` says in the checks' words which index it is."""
    beside_checks(R, node, own, margin, (
        (no_leaves, f3, True, "without leaves.tsv %s: node F's row is reported beside its resolved member F3, which has the "
         "number its lines in the leaf sketch give it and carries the table's count without the node's second lines; the "
         "leaves without a number are named" % where),
        (low_count, 0, False, "a count in the table below the second lines the member holds %s is a count of none, and node "
         "F's row is reported beside F3" % where)))


def build_split(bindir, work, threads):
    """The index of the split lineage, from inside its directory, and its samples under reads/; the build's exit status.

    Where a lineage is split into two nodes of one level and neither has enough
    sequence of its own for its quota, both are filled from what they share, and
    the level sketch has such a k-mer twice: on a line of each node, with the other
    node's members as its carriers. The level sketches of dense indexes hold
    thousands of such lines, and the fixture's index none: of its nodes only X is
    filled. Here every carried signature of the two nodes is of that kind, and the
    build's count of what a member of the second node carries (ancestor_signatures.tsv)
    holds the second node's lines with them. The index has the seven copies of
    split_copies.
    """
    top = split_dir(work, SPLIT)
    G = gen_fixture.write_split(top)
    os.makedirs(os.path.join(work, "reads"), exist_ok=True)
    for name, reads in gen_reads.split_samples(G).items():
        gen_reads.write(os.path.join(work, "reads", name + ".fq"), reads)
    rc = run([os.path.join(bindir, "uniqsketch")] + SPLIT_BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
              "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))
    return split_copies(work, SPLIT, "sketch_level_1.tsv", "cluster_L1_F2", rc)


def split_checks(work, rc):
    """INDEX: the two nodes of the split lineage list the same carried k-mers; returns what the RULE stage needs, or None."""
    top = os.path.join(work, "variants", SPLIT)
    what = "the split lineage: E1 and E2 are a node at level 1, F1, F2 and F3 another, the five one node at level 0, G and H alone"
    if rc != 0 or not split_built(work, SPLIT):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index or no copy of it (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return None
    rows = tsv(os.path.join(top, "outdir", "tree_index.tsv"), 1)
    name_of = {r[0]: r[1] for r in rows}
    got = {r[1]: "|".join(sorted(name_of[c] for c in r[5].split(","))) for r in rows if r[4] == "no"}
    want = {"cluster_L1_E2": "E1|E2", "cluster_L1_F2": "F1|F2|F3", "cluster_L0_F2": "cluster_L1_E2|cluster_L1_F2"}
    check("INDEX", "-", what, got == want, " ".join("%s=%s" % kv for kv in sorted(got.items())))
    if got != want:
        return None
    # The level-1 lines of node E (representative E2) and of node F (F2), in file order: E's come first. A line of
    # F's whose k-mer a line of E's holds is the second line of that k-mer.
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1)}
    first, e_lines, f_lines, shared, listed = {}, 0, 0, 0, 0
    for r in tsv(os.path.join(top, "outdir", "sketch_level_1.tsv")):
        if r[2] == "E2":
            e_lines += 1
            first.setdefault(r[0], r[6])
        elif r[2] == "F2":
            f_lines += 1
            if r[0] in first:
                shared += 1
                listed += (set(r[6].split(",")) == set([leaf_id["E1"], leaf_id["E2"]]) and
                           set(first[r[0]].split(",")) == set([leaf_id["F1"], leaf_id["F2"], leaf_id["F3"]]))
    check("INDEX", "-", "the split lineage: more than half of node F's level-1 lines, 600 or more, hold a k-mer that an earlier "
          "line of node E's holds, each of the two lines with the other node's members as its carriers; node F has 300 or "
          "more lines besides, and node E as many lines as it has distinct k-mers",
          shared >= 600 and listed == shared and f_lines - shared >= 300 and 2 * shared > f_lines and len(first) == e_lines,
          "node E: %d lines, %d k-mers; node F: %d lines, %d of them second lines, %d of these with the carriers expected" %
          (e_lines, len(first), f_lines, shared, listed))
    # What the members of node F carry of it, as the build counts it: of the node's lines, the second ones among
    # them. F3 has signatures of its own and F1 has none; F3 carries every second line (listed == shared says so), and
    # of the others fewer than F1 by more than the margin of a family row beside a resolved member (a tenth of the
    # node's signatures in use, 50 at least), while its count as the table has it is no less than those in use.
    own = f_lines - shared
    carried = {r[0]: int(r[4]) for r in tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1) if r[2] == "cluster_L1_F2"}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    f1, f3 = carried.get("F1", 0) - shared, carried.get("F3", 0) - shared
    margin = max(50, -(-own // 10))
    check("INDEX", "-", "the split lineage: F3 has leaf signatures and F1 none; the table counts for F3 as many of node F's lines as "
          "the node has without its second lines, or more; without the second lines F3 carries 100 or more and F1 more than F3 "
          "by over twice the margin of a family row beside a resolved member",
          "F3" in sketched and "F1" not in sketched and carried.get("F3", 0) >= own and f3 >= 100 and f1 - f3 > 2 * margin,
          "F3 %s, F1 %s of %d lines by the table; %d and %d without the %d second lines; margin %d; with leaf signatures: %s" %
          (carried.get("F3"), carried.get("F1"), f_lines, f3, f1, shared, margin, ",".join(sorted(sketched))))
    split_copy_checks(work, SPLIT, "sketch_level_1.tsv", "cluster_L1_F2", shared, "the index of the split lineage", "level-1 sketch")
    return dict(e_lines=e_lines, f_lines=f_lines, shared=shared, f3=f3, margin=margin,
                **form_facts(top, SPLIT, "cluster_L1_F2", "in the index of the split lineage"))


EXCHANGED = "with the numbers of the two nodes exchanged, as %s: "      # before the words of a RULE check, on a renumbered copy


def split_rule_checks(R, sp, cases=("P01_F1", "P02_F1_G", "P03_E1", "P04_E1_F1", "P05_F3_F1", "P06_F3"), lead=None):
    """RULE: a k-mer on a line of two nodes of a level is a signature of the first node alone.

    The six cases of the index, or with `cases` and `lead` those of the same samples on its copy with the numbers of the
    two nodes exchanged, each held to what its case on the index is held to.
    """
    own = sp["f_lines"] - sp["shared"]
    p01, p02, p03, p04, p05, p06 = cases

    def words(case, what):
        return what if lead is None else lead % case + what

    r = R[p01]
    f = r.rows.get("cluster_L1_F2", {})
    check("RULE", p01, words("P01_F1", "node F's sigs_total is its lines without those whose k-mer node E lists first; no family call is "
          "withheld; the level-0 call was dropped for the level-1 one"),
          f.get("sigs_total") == own and "call(s) withheld" not in r.err and "cluster_L0_F2\tfor cluster_L1_F2" in r.err,
          "sigs_total %s, expected %d of %d lines; %s" % (f.get("sigs_total"), own, sp["f_lines"],
                                                           "a call is withheld" if "call(s) withheld" in r.err else "none withheld"))
    r = R[p02]
    ab = {n: v["abundance"] for n, v in r.rows.items()}
    check("RULE", p02, words("P02_F1_G", "abundances within 0.03 of 0.5 and 0.5, node F's on the same sigs_total"),
          all(abs(ab.get(n, 0) - 0.5) < 0.03 for n in ("G", "cluster_L1_F2")) and
          r.rows.get("cluster_L1_F2", {}).get("sigs_total") == own, "%s; sigs_total %s" % (ab, r.rows.get("cluster_L1_F2", {}).get("sigs_total")))
    r = R[p03]
    s = r.settle()
    check("RULE", p03, words("P03_E1", "node E's sigs_total is all its lines: the carried signatures that node F lists too are in use "
          "for node E, their first node, and were hit"),
          r.rows.get("cluster_L1_E2", {}).get("sigs_total") == sp["e_lines"] and s.get("used_hit", 0) >= sp["shared"],
          "sigs_total %s of %d lines; %s" % (r.rows.get("cluster_L1_E2", {}).get("sigs_total"), sp["e_lines"], s))
    # A member of each node: node E's carried signatures are set aside for their carrier F1, which is attested, and
    # its row stands on the rest, fewer than the lines the table counts for E1 (the cap of a member's count at the
    # signatures in use: against E1's whole count the call is under the floor).
    r = R[p04]
    s = r.settle()
    e = r.rows.get("cluster_L1_E2", {})
    check("RULE", p04, words("P04_E1_F1", "node E's carried signatures are all set aside and its sigs_total is its lines without them, "
          "node F's is its lines without the second ones; no family call is withheld"),
          e.get("sigs_total") == sp["e_lines"] - sp["shared"] and s.get("aside") == sp["shared"] and
          r.rows.get("cluster_L1_F2", {}).get("sigs_total") == own and "call(s) withheld" not in r.err,
          "node E sigs_total %s, expected %d; node F %s, expected %d; %s; %s" %
          (e.get("sigs_total"), sp["e_lines"] - sp["shared"], r.rows.get("cluster_L1_F2", {}).get("sigs_total"), own, s,
           "a call is withheld" if "call(s) withheld" in r.err else "none withheld"))
    # F3, resolved, beside F1, which has no signature of its own: what F3 carries of node F is the table's count
    # without the second lines, and the hits beyond it are F1's.
    r = R[p05]
    m = re.search(r"reported beside a resolved member.*\n  cluster_L1_F2\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n", r.err)
    hit, total, explained = map(int, m.groups()) if m else (0, 0, 0)
    check("RULE", p05, words("P05_F3_F1", "node F's row is reported beside its resolved member F3: F3 carries the table's count without "
          "the node's second lines, and the node's hits exceed that by more than the margin"),
          m is not None and total == own and explained == sp["f3"] and hit > explained + sp["margin"],
          "sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d" %
          (hit, total, explained, sp["f3"], own, sp["margin"]) if m else "no family row beside a resolved member")
    r = R[p06]
    check("RULE", p06, words("P06_F3", "no family row beside F3 alone, and no call withheld: the signatures of node F that were hit are "
          "those F3 carries"), "reported beside a resolved member" not in r.err and "call(s) withheld" not in r.err)
    if lead is None:
        split_rule_checks(R, sp, ("P20_F1_lineage_renumbered", "P21_F1_G_lineage_renumbered", "P22_E1_lineage_renumbered",
                                  "P23_E1_F1_lineage_renumbered", "P24_F3_F1_lineage_renumbered", "P25_F3_lineage_renumbered"),
                          EXCHANGED)
        copy_rule_checks(R, "cluster_L1_F2", own, sp["f3"], sp["margin"], "P26_F3_F1_lineage_no_leaves",
                         "P27_F3_F1_lineage_low_count", "in the index of the split lineage")


# ---------------------------------------------------------------- the split lineage with its two nodes at the first level
SPLIT_TOP = "split_top"         # the index of the nine genomes of gen_fixture.split_top() (build_split_top), under variants/
# The two nodes at level 0 and no node above them: E1, E2 and F1 to F4 at 335 distinguishing k-mers, G and G2 alone at
# 18; four carriers a signature, which the 1000 shared bases have outside node E (the members of node F). What other
# thresholds give was tried one threshold at a time, and beside another value of the other than this build's: the
# first beside a second threshold of 20, not 18, and the second beside a first of 300, not 335. Of the first
# thresholds tried, from 200 to 440, F4 is in node F at 290 and not at 280, and the two nodes are one at 400 and two
# at 380; of the second thresholds tried, from 4 to 50, G and G2 are a node of the second level at 12 and not at 8,
# and F1 and F2 are a node of that level at 28 and not at 24. No build at any of those eight values is part of this
# test.
SPLIT_TOP_BUILD = ["--tree=335,18", "--node-carriers=4", "-c2000", "-k81"]


def build_split_top(bindir, work, threads):
    """The index of the nine genomes of gen_fixture.split_top(), its sample and its seven copies; the build's exit status.

    The index of build_split holds the lines that are another node's signatures at
    its last level above the leaves, under a node of the level before. Here the
    two nodes are at the first of two levels with no node above them, the second
    level has a node of two other genomes and no such line, and node F has a
    member, F4, that no sketch has a line of: its number, by which the carrier
    lists name it, is in leaves.tsv alone, and in a copy without that file it
    has none. The seven copies are those of split_copies.
    """
    top = split_dir(work, SPLIT_TOP)
    G = gen_fixture.write_split_top(top)
    os.makedirs(os.path.join(work, "reads"), exist_ok=True)
    for name, reads in gen_reads.split_top_samples(G).items():
        gen_reads.write(os.path.join(work, "reads", name + ".fq"), reads)
    rc = run([os.path.join(bindir, "uniqsketch")] + SPLIT_TOP_BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
              "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))
    return split_copies(work, SPLIT_TOP, "sketch_level_0.tsv", "cluster_L0_F2", rc)


def split_top_checks(work, rc):
    """INDEX: the split lineage with its two nodes at level 0 and a member without a line in any sketch.

    Returns what the RULE stage needs, or None.
    """
    top = os.path.join(work, "variants", SPLIT_TOP)
    what = "the split lineage at the first level: E1 and E2 are a node at level 0, F1 to F4 another, G and G2 one at level 1, H alone"
    if rc != 0 or not split_built(work, SPLIT_TOP):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index or no copy of it (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return None
    rows = tsv(os.path.join(top, "outdir", "tree_index.tsv"), 1)
    name_of = {r[0]: r[1] for r in rows}
    got = {r[1]: "|".join(sorted(name_of[c] for c in r[5].split(","))) for r in rows if r[4] == "no"}
    want = {"cluster_L0_E2": "E1|E2", "cluster_L0_F2": "F1|F2|F3|F4", "cluster_L1_G2": "G|G2"}
    check("INDEX", "-", what, got == want, " ".join("%s=%s" % kv for kv in sorted(got.items())))
    if got != want:
        return None
    # Level 0, as split_checks reads level 1 of the other index: node E's lines come first, and a line of node F's
    # whose k-mer a line of E's holds is the second line of that k-mer. Level 1 has no k-mer under two references.
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1)}
    level0 = os.path.join(top, "outdir", "sketch_level_0.tsv")
    e_lines, e_kmers, f_lines, shared, listed = second_lines(
        level0, "E2", "F2", set(leaf_id[n] for n in ("F1", "F2", "F3", "F4")), set(leaf_id[n] for n in ("E1", "E2")))
    owner, twice, g_lines = {}, 0, 0
    for r in tsv(os.path.join(top, "outdir", "sketch_level_1.tsv")):
        twice += owner.setdefault(r[0], r[2]) != r[2]
        g_lines += r[2] == "G2"
    check("INDEX", "-", "the split lineage at the first level: more than half of node F's level-0 lines, 600 or more, hold a k-mer "
          "that an earlier line of node E's holds, each of the two lines with the other node's members as its carriers; node F "
          "has 300 or more lines besides, and node E as many lines as it has distinct k-mers; the level-1 sketch has lines of "
          "the node of G and G2 and no k-mer under two references",
          shared >= 600 and listed == shared and f_lines - shared >= 300 and 2 * shared > f_lines and e_kmers == e_lines and
          g_lines > 0 and twice == 0,
          "node E: %d lines, %d k-mers; node F: %d lines, %d of them second lines, %d of these with the carriers expected; "
          "level 1: %d lines of the node of G and G2, %d of a k-mer that another reference lists before" %
          (e_lines, e_kmers, f_lines, shared, listed, g_lines, twice))
    # What the members of node F carry of it without its second lines, all of which each of them holds (listed ==
    # shared). F3 and F1 are to each other what they are in the other index. F4 has no line in a sketch and carries
    # fewer than half as many as F2 or F3, the members that the leaf sketch numbers: judged against either of those
    # its hits are under the breadth floor, judged against its own count they are not.
    own = f_lines - shared
    carried = {r[0]: int(r[4]) for r in tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1) if r[2] == "cluster_L0_F2"}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    grouped = set(r[2] for r in tsv(os.path.join(top, "outdir", "sketch_group.tsv")))
    f1, f2, f3, f4 = (carried.get(n, 0) - shared for n in ("F1", "F2", "F3", "F4"))
    margin = max(50, -(-own // 10))
    check("INDEX", "-", "the split lineage at the first level: F2 and F3 have leaf signatures, F1 and F4 no line in the leaf sketch "
          "or in the within-group sketch; without the second lines F3 carries 100 or more of node F's lines, F1 more than F3 by "
          "over twice the margin of a family row beside a resolved member, and F4 50 or more and fewer than half of what F2 "
          "or F3 carries",
          set(["F2", "F3"]) <= sketched and not set(["F1", "F4"]) & (sketched | grouped) and f3 >= 100 and f1 - f3 > 2 * margin and
          f4 >= 50 and 2 * f4 < min(f2, f3),
          "F1 %d, F2 %d, F3 %d, F4 %d of the %d lines without the %d second lines; margin %d; with leaf signatures: %s; with "
          "within-group signatures: %s" % (f1, f2, f3, f4, own, shared, margin, ",".join(sorted(sketched)),
                                            ",".join(sorted(grouped)) or "none"))
    split_copy_checks(work, SPLIT_TOP, "sketch_level_0.tsv", "cluster_L0_F2", shared, "that index", "level-0 sketch")
    return dict(f_lines=f_lines, shared=shared, f3=f3, f4=f4, numbered=min(f2, f3), margin=margin,
                **form_facts(top, SPLIT_TOP, "cluster_L0_F2", "at the first of two levels"))


def split_top_rule_checks(R, st):
    """RULE: the lines that are another node's signatures leave a member's count at the first of two levels, under either
    numbering of the two nodes, and by the number that leaves.tsv gives the member."""
    own = st["f_lines"] - st["shared"]
    beside_checks(R, "cluster_L0_F2", own, st["margin"], (
        ("P07_F3_F1_top", st["f3"], False, "node F's row is reported beside its resolved member F3, which carries the table's "
         "count without the node's second lines, at the first of two levels; no leaf is without a number"),
        ("P10_F3_F1_renumbered", st["f3"], False, "the same with the numbers of the two nodes exchanged"),
        ("P12_F3_F1_no_leaves", st["f3"], True, "the same without leaves.tsv: F3 has the number its lines in the leaf sketch give it"),
        ("P14_F3_F1_low_count", 0, False, "a count in the table below the second lines the member holds is a count of none, and "
         "node F's row is reported beside F3")))
    r = R["P08_F3_top"]
    check("RULE", "P08_F3_top", "no family row beside F3 alone, and no call withheld: the signatures of node F that were hit are "
          "those F3 carries", "reported beside a resolved member" not in r.err and "call(s) withheld" not in r.err)
    # F4 alone, which no sketch has a line of: its hits are the lines of node F it carries without the second ones, and
    # the call is judged against that count, the fewest a member carries.
    for case in ("P09_F4", "P11_F4_renumbered"):
        r = R[case]
        f = r.rows.get("cluster_L0_F2", {})
        check("RULE", case, "node F's row on the signatures F4 carries, which are the table's count without the node's second "
              "lines: no call is withheld and no leaf is without a number",
              f.get("sigs_hit") == st["f4"] and f.get("sigs_total") == own and "call(s) withheld" not in r.err and
              re.search(NO_NUMBER, r.err) is None,
              "sigs_hit %s/%s, expected %d/%d; %s" % (f.get("sigs_hit"), f.get("sigs_total"), st["f4"], own,
                                                       "a call is withheld" if "call(s) withheld" in r.err else "none withheld"))
    unnumbered_check(R, "P13_F4_no_leaves", "cluster_L0_F2", own, st,
                     "without leaves.tsv the query names the leaves that have no number, those without a line in "
                     "the leaf sketch, and node F's call is withheld on the count of a member that has one")


# ---------------------------------------------------------------- the split lineage as a tree of one level
SPLIT_ONE = "split_one"         # the index of the seven genomes of gen_fixture.split() with one threshold (build_split_one), under variants/
# One threshold, the second of SPLIT_BUILD: E1, E2 and F1, F2, F3 are the two nodes of the tree's one level, G and H
# alone, and the index has one level sketch. Of the thresholds tried, from 100 to 2000, F3 is in node F at 204 and not
# at 200, and the two nodes are one at 425 and two at 420. A second threshold of 4, 12, 20 or 24 adds a level without
# a node, for which a build writes no sketch: the one level sketch under a tree of two levels is then this index's
# line for line but for the numbers of the two nodes, each of which has the other's in the builds made at those four
# values with g++ 7.3.1 (at 25 F1 and F2 are a node of that level). The one threshold leaves nothing between this
# index and that of build_split but the level above the two nodes. The quota and the carriers are those of SPLIT_BUILD.
SPLIT_ONE_BUILD = ["--tree=300"] + SPLIT_BUILD[1:]


def build_split_one(bindir, work, threads):
    """The index of the split lineage built with one threshold, from inside its directory; the build's exit status.

    The indexes of build_split and build_split_top have two level sketches each, and
    the lines that are another node's signatures stand in the second of them in the
    one and in the first in the other. Here the tree has one level above its leaves,
    that of the two nodes, and the index one level sketch, which holds those lines:
    a query that took them from a member's count only in an index of two level
    sketches or more passed every check on those two. The genomes are those of
    build_split, written once more for a build from inside its own directory, and
    the samples are two of that index's: nothing is written under reads/. The index
    has the seven copies of split_copies.
    """
    top = split_dir(work, SPLIT_ONE)
    gen_fixture.write_split(top)
    rc = run([os.path.join(bindir, "uniqsketch")] + SPLIT_ONE_BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
              "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))
    return split_copies(work, SPLIT_ONE, "sketch_level_0.tsv", "cluster_L0_F2", rc)


def split_one_checks(work, rc):
    """INDEX: the split lineage as a tree of one level, its one level sketch holding the lines that two nodes list.

    Returns what the RULE stage needs, or None.
    """
    top = os.path.join(work, "variants", SPLIT_ONE)
    what = "the split lineage as a tree of one level: E1 and E2 are a node at level 0, F1, F2 and F3 another, G and H alone, " \
           "the leaves are at level 1 and the index has one level sketch, that of level 0"
    if rc != 0 or not split_built(work, SPLIT_ONE):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index or no copy of it (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return None
    rows = tsv(os.path.join(top, "outdir", "tree_index.tsv"), 1)
    name_of = {r[0]: r[1] for r in rows}
    got = {r[1]: "|".join(sorted(name_of[c] for c in r[5].split(","))) for r in rows if r[4] == "no"}
    want = {"cluster_L0_E2": "E1|E2", "cluster_L0_F2": "F1|F2|F3"}
    leaves_at = sorted(set(r[2] for r in rows if r[4] == "yes"))
    sketches = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.startswith("sketch_level_"))
    shape = got == want and leaves_at == ["1"] and sketches == ["sketch_level_0.tsv"]
    check("INDEX", "-", what, shape, "%s; leaves at level %s; level sketches: %s" %
          (" ".join("%s=%s" % kv for kv in sorted(got.items())), ",".join(leaves_at), ", ".join(sketches) or "none"))
    if not shape:
        return None
    # The lines of the one level sketch, as split_checks reads level 1 of the index of two levels: node E's come
    # first, and a line of node F's whose k-mer a line of E's holds is the second line of that k-mer.
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1)}
    e_lines, e_kmers, f_lines, shared, listed = second_lines(
        os.path.join(top, "outdir", "sketch_level_0.tsv"), "E2", "F2", set(leaf_id[n] for n in ("F1", "F2", "F3")),
        set(leaf_id[n] for n in ("E1", "E2")))
    check("INDEX", "-", "the split lineage as a tree of one level: more than half of node F's lines in the one level sketch, 600 or "
          "more, hold a k-mer that an earlier line of node E's holds, each of the two lines with the other node's members as its "
          "carriers; node F has 300 or more lines besides, and node E as many lines as it has distinct k-mers",
          shared >= 600 and listed == shared and f_lines - shared >= 300 and 2 * shared > f_lines and e_kmers == e_lines,
          "node E: %d lines, %d k-mers; node F: %d lines, %d of them second lines, %d of these with the carriers expected" %
          (e_lines, e_kmers, f_lines, shared, listed))
    # What F3 and F1 carry of node F, as in the index of two levels: the table counts the node's lines, the second
    # ones among them, all of which F3 holds (listed == shared).
    own = f_lines - shared
    carried = {r[0]: int(r[4]) for r in tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1) if r[2] == "cluster_L0_F2"}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    f1, f3 = carried.get("F1", 0) - shared, carried.get("F3", 0) - shared
    margin = max(50, -(-own // 10))
    check("INDEX", "-", "the split lineage as a tree of one level: F3 has leaf signatures and F1 none; the table counts for F3 as "
          "many of node F's lines as the node has without its second lines, or more; without the second lines F3 carries 100 or "
          "more and F1 more than F3 by over twice the margin of a family row beside a resolved member",
          "F3" in sketched and "F1" not in sketched and carried.get("F3", 0) >= own and f3 >= 100 and f1 - f3 > 2 * margin,
          "F3 %s, F1 %s of %d lines by the table; %d and %d without the %d second lines; margin %d; with leaf signatures: %s" %
          (carried.get("F3"), carried.get("F1"), f_lines, f3, f1, shared, margin, ",".join(sorted(sketched))))
    split_copy_checks(work, SPLIT_ONE, "sketch_level_0.tsv", "cluster_L0_F2", shared,
                      "the index of the split lineage as a tree of one level", "one level sketch")
    return dict(f_lines=f_lines, shared=shared, f3=f3, margin=margin,
                **form_facts(top, SPLIT_ONE, "cluster_L0_F2", "in a tree of one level"))


def split_one_rule_checks(R, so, cases=("P15_F3_F1_one", "P16_F3_one"), lead=None):
    """RULE: the lines that are another node's signatures leave a member's count where the index has one level sketch.

    The two cases of the index, or with `cases` and `lead` those of the same samples on its copy with the numbers of the
    two nodes exchanged.
    """
    own = so["f_lines"] - so["shared"]
    p15, p16 = cases

    def words(case, what):
        return what if lead is None else lead % case + what

    r = R[p15]
    m = re.search(r"reported beside a resolved member.*\n  cluster_L0_F2\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n", r.err)
    hit, total, explained = map(int, m.groups()) if m else (0, 0, 0)
    check("RULE", p15, words("P15_F3_F1_one", "node F's row is reported beside its resolved member F3 in a tree of one level: F3 carries the "
          "table's count without the second lines of the one level sketch, and the node's hits exceed that by more than the margin"),
          m is not None and total == own and explained == so["f3"] and hit > explained + so["margin"],
          "sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d" %
          (hit, total, explained, so["f3"], own, so["margin"]) if m else "no family row beside a resolved member")
    r = R[p16]
    check("RULE", p16, words("P16_F3_one", "no family row beside F3 alone, and no call withheld: the signatures of node F that were hit are "
          "those F3 carries"), "reported beside a resolved member" not in r.err and "call(s) withheld" not in r.err)
    if lead is None:
        split_one_rule_checks(R, so, ("P28_F3_F1_one_renumbered", "P29_F3_one_renumbered"), EXCHANGED)
        copy_rule_checks(R, "cluster_L0_F2", own, so["f3"], so["margin"], "P30_F3_F1_one_no_leaves", "P31_F3_F1_one_low_count",
                         "in a tree of one level")


# ---------------------------------------------------------------- the split lineage under a level that has no sketch
SPLIT_SKIPPED = "split_skipped"     # the index of the seven genomes of gen_fixture.split() with two thresholds that part them alike (build_split_skipped), under variants/
# Two thresholds, the second of SPLIT_BUILD and one below it that parts the genomes as it does: E1, E2 and F1, F2, F3
# are the two nodes at both, G and H alone. The tree then has two levels above its leaves, the build writes the two
# nodes at the second of them and no sketch for the first ("Tree level 0: same partition as level 1, skipped"), and
# the index's one level sketch is sketch_level_1.tsv: its level in the tree, 1, is not its place among the sketches,
# the first. Of the other second thresholds tried below 300, 210 gives this tree as well; with 100 node F is F1 and F2
# at level 1 and takes F3 at level 0, and each level has its sketch; with 4, 12, 20 or 24 the level without a node is
# the second and the sketch that of level 0 (see SPLIT_ONE_BUILD). The first values at which the tree changes were
# not looked for. The quota and the carriers are those of SPLIT_BUILD.
SPLIT_SKIPPED_BUILD = ["--tree=300,205"] + SPLIT_BUILD[1:]


def build_split_skipped(bindir, work, threads):
    """The index of the split lineage under a level that has no sketch, from inside its directory; the build's exit status.

    A build writes no sketch for a level of the tree that parts the genomes as the
    level after it does, or as the leaves do. The index then has fewer level
    sketches than the tree has levels, and the level of a sketch in the tree is not
    its place among the sketches a query loads. In the indexes of build_split,
    build_split_top and build_split_one every level has its sketch: a query that
    took the lines that are another node's signatures from a member's count only
    where the tree has as many levels as the index has level sketches, or only
    from a sketch whose level is its place among them, passed every check on
    those three. Here the two thresholds give one partition, the two nodes stand
    at level 1 of a tree whose level 0 has no node, and the one level sketch, that
    of level 1, holds those lines. The genomes are those of build_split, written
    once more for a build from inside its own directory, and the sample is one of
    that index's: nothing is written under reads/. The index has the seven copies
    of split_copies.
    """
    top = split_dir(work, SPLIT_SKIPPED)
    gen_fixture.write_split(top)
    rc = run([os.path.join(bindir, "uniqsketch")] + SPLIT_SKIPPED_BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
              "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))
    return split_copies(work, SPLIT_SKIPPED, "sketch_level_1.tsv", "cluster_L1_F2", rc)


def split_skipped_checks(work, rc):
    """INDEX: the split lineage under a tree of two levels, the first of which has no node and no sketch.

    Returns what the RULE stage needs, or None.
    """
    top = os.path.join(work, "variants", SPLIT_SKIPPED)
    what = "the split lineage under a level that has no sketch: E1 and E2 are a node at level 1, F1, F2 and F3 another, G and H " \
           "alone, no node is at level 0, the leaves are at level 2 and the index has one level sketch, that of level 1"
    if rc != 0 or not split_built(work, SPLIT_SKIPPED):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index or no copy of it (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return None
    rows = tsv(os.path.join(top, "outdir", "tree_index.tsv"), 1)
    name_of = {r[0]: r[1] for r in rows}
    got = {r[1]: "|".join(sorted(name_of[c] for c in r[5].split(","))) for r in rows if r[4] == "no"}
    want = {"cluster_L1_E2": "E1|E2", "cluster_L1_F2": "F1|F2|F3"}
    nodes_at = sorted(set(r[2] for r in rows if r[4] == "no"))
    leaves_at = sorted(set(r[2] for r in rows if r[4] == "yes"))
    sketches = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.startswith("sketch_level_"))
    shape = got == want and nodes_at == ["1"] and leaves_at == ["2"] and sketches == ["sketch_level_1.tsv"]
    check("INDEX", "-", what, shape, "%s; nodes at level %s; leaves at level %s; level sketches: %s" %
          (" ".join("%s=%s" % kv for kv in sorted(got.items())), ",".join(nodes_at), ",".join(leaves_at),
           ", ".join(sketches) or "none"))
    if not shape:
        return None
    # The lines of the one level sketch, as split_one_checks reads the sketch of level 0 in the tree of one level:
    # node E's come first, and a line of node F's whose k-mer a line of E's holds is the second line of that k-mer.
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1)}
    e_lines, e_kmers, f_lines, shared, listed = second_lines(
        os.path.join(top, "outdir", "sketch_level_1.tsv"), "E2", "F2", set(leaf_id[n] for n in ("F1", "F2", "F3")),
        set(leaf_id[n] for n in ("E1", "E2")))
    check("INDEX", "-", "the split lineage under a level that has no sketch: more than half of node F's lines in the sketch of "
          "level 1, 600 or more, hold a k-mer that an earlier line of node E's holds, each of the two lines with the other "
          "node's members as its carriers; node F has 300 or more lines besides, and node E as many lines as it has distinct "
          "k-mers",
          shared >= 600 and listed == shared and f_lines - shared >= 300 and 2 * shared > f_lines and e_kmers == e_lines,
          "node E: %d lines, %d k-mers; node F: %d lines, %d of them second lines, %d of these with the carriers expected" %
          (e_lines, e_kmers, f_lines, shared, listed))
    # What F3 and F1 carry of node F, as in the other indexes of the seven genomes: the table counts the node's lines,
    # the second ones among them, all of which F3 holds (listed == shared).
    own = f_lines - shared
    carried = {r[0]: int(r[4]) for r in tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1) if r[2] == "cluster_L1_F2"}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    f1, f3 = carried.get("F1", 0) - shared, carried.get("F3", 0) - shared
    margin = max(50, -(-own // 10))
    check("INDEX", "-", "the split lineage under a level that has no sketch: F3 has leaf signatures and F1 none; the table counts "
          "for F3 as many of node F's lines as the node has without its second lines, or more; without the second lines F3 "
          "carries 100 or more and F1 more than F3 by over twice the margin of a family row beside a resolved member",
          "F3" in sketched and "F1" not in sketched and carried.get("F3", 0) >= own and f3 >= 100 and f1 - f3 > 2 * margin,
          "F3 %s, F1 %s of %d lines by the table; %d and %d without the %d second lines; margin %d; with leaf signatures: %s" %
          (carried.get("F3"), carried.get("F1"), f_lines, f3, f1, shared, margin, ",".join(sorted(sketched))))
    split_copy_checks(work, SPLIT_SKIPPED, "sketch_level_1.tsv", "cluster_L1_F2", shared,
                      "the index of the split lineage under a level that has no sketch", "one level sketch, that of level 1,")
    return dict(f_lines=f_lines, shared=shared, f3=f3, margin=margin,
                **form_facts(top, SPLIT_SKIPPED, "cluster_L1_F2", "under a level that has no sketch"))


def split_skipped_rule_checks(R, sk, case="P17_F3_F1_skipped", lead=None):
    """RULE: the lines that are another node's signatures leave a member's count where a level of the tree has no sketch.

    The case of the index, or with `case` and `lead` that of the same sample on its copy with the numbers of the two
    nodes exchanged.
    """
    own = sk["f_lines"] - sk["shared"]
    r = R[case]
    m = re.search(r"reported beside a resolved member.*\n  cluster_L1_F2\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n", r.err)
    hit, total, explained = map(int, m.groups()) if m else (0, 0, 0)
    check("RULE", case, ("" if lead is None else lead % "P17_F3_F1_skipped") +
          "node F's row is reported beside its resolved member F3 under a level that has no sketch: F3 "
          "carries the table's count without the second lines of the sketch of level 1, the first the query loads, and the "
          "node's hits exceed that by more than the margin",
          m is not None and total == own and explained == sk["f3"] and hit > explained + sk["margin"],
          "sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d" %
          (hit, total, explained, sk["f3"], own, sk["margin"]) if m else "no family row beside a resolved member")
    if lead is None:
        split_skipped_rule_checks(R, sk, "P32_F3_F1_skipped_renumbered", EXCHANGED)
        copy_rule_checks(R, "cluster_L1_F2", own, sk["f3"], sk["margin"], "P33_F3_F1_skipped_no_leaves",
                         "P34_F3_F1_skipped_low_count", "under a level that has no sketch")


# ---------------------------------------------------------------- the split lineage among three level sketches
SPLIT_THREE = "split_three"     # the index of the nine genomes of gen_fixture.split_top() with three thresholds (build_split_three), under variants/
# The two thresholds of SPLIT_TOP_BUILD under the first of SPLIT_BUILD: the six genomes of the lineage are one node at
# level 0, E1, E2 and F1 to F4 its two nodes at level 1, G and G2 a node at level 2 and H alone, and each of the three
# levels has its sketch. The lines that are another node's signatures stand in the second of the three sketches,
# with the four carriers of SPLIT_TOP_BUILD and its quota. No other three thresholds were tried on the nine genomes;
# what the last two do as the two thresholds of a tree of two levels is said at SPLIT_TOP_BUILD.
SPLIT_THREE_BUILD = ["--tree=2000,335,18"] + SPLIT_TOP_BUILD[1:]


def build_split_three(bindir, work, threads):
    """The index of the nine genomes of gen_fixture.split_top() with three thresholds, from inside its directory; the
    build's exit status.

    The indexes of build_split, build_split_top and build_split_one have one or two
    level sketches, and the lines that are another node's signatures stand in the
    first or in the last of them; the 19-genome index has three and no such line
    with carriers. Here the index has three level sketches and those lines stand in
    the second, which is neither the first nor the last: a query that took them
    from a member's count only in an index of one or two level sketches, only
    under a tree of one or two levels, or only from the first and the last of the
    level sketches passed every check on those. Each member of node F carries
    every signature of the node of the six above the two nodes, so that where the
    call of node F for the sample of F4 is withheld, as it is with those lines in
    the member's count, the row of the six stands in its place. The genomes are
    those of build_split_top, written once more for a build from inside its own
    directory, and the samples are two of the other indexes': nothing is written
    under reads/. The index has the seven copies of split_copies.
    """
    top = split_dir(work, SPLIT_THREE)
    gen_fixture.write_split_top(top)
    rc = run([os.path.join(bindir, "uniqsketch")] + SPLIT_THREE_BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
              "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))
    return split_copies(work, SPLIT_THREE, "sketch_level_1.tsv", "cluster_L1_F2", rc)


def split_three_checks(work, rc):
    """INDEX: the split lineage among three level sketches, its two nodes at the second of three levels.

    Returns what the RULE stage needs, or None.
    """
    top = os.path.join(work, "variants", SPLIT_THREE)
    what = "the split lineage among three level sketches: the six of the lineage are one node at level 0, E1 and E2 a node at " \
           "level 1 and F1 to F4 another, G and G2 one at level 2, H alone, the leaves are at level 3 and each of the three " \
           "levels has its sketch"
    if rc != 0 or not split_built(work, SPLIT_THREE):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index or no copy of it (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return None
    # The nodes by their level and their children: the node of the six is named after a member that the build
    # chooses, and no row of the two samples is of it.
    rows = tsv(os.path.join(top, "outdir", "tree_index.tsv"), 1)
    name_of = {r[0]: r[1] for r in rows}
    got = sorted((r[2], "|".join(sorted(name_of[c] for c in r[5].split(",")))) for r in rows if r[4] == "no")
    want = [("0", "cluster_L1_E2|cluster_L1_F2"), ("1", "E1|E2"), ("1", "F1|F2|F3|F4"), ("2", "G|G2")]
    leaves_at = sorted(set(r[2] for r in rows if r[4] == "yes"))
    sketches = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.startswith("sketch_level_"))
    shape = got == want and leaves_at == ["3"] and sketches == ["sketch_level_0.tsv", "sketch_level_1.tsv", "sketch_level_2.tsv"]
    check("INDEX", "-", what, shape, "%s; leaves at level %s; level sketches: %s" %
          (" ".join("level %s: %s" % n for n in got), ",".join(leaves_at), ", ".join(sketches) or "none"))
    if not shape:
        return None
    # Level 1, as split_top_checks reads level 0 of the index of two levels: node E's lines come first, and a line of
    # node F's whose k-mer a line of E's holds is the second line of that k-mer. The sketches of level 0 and of level 2
    # have lines and no k-mer under two references.
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(top, "outdir", "leaves.tsv"), 1)}
    e_lines, e_kmers, f_lines, shared, listed = second_lines(
        os.path.join(top, "outdir", "sketch_level_1.tsv"), "E2", "F2", set(leaf_id[n] for n in ("F1", "F2", "F3", "F4")),
        set(leaf_id[n] for n in ("E1", "E2")))
    others = []
    for level in ("0", "2"):
        owner, lines, twice = {}, 0, 0
        for r in tsv(os.path.join(top, "outdir", "sketch_level_%s.tsv" % level)):
            lines += 1
            twice += owner.setdefault(r[0], r[2]) != r[2]
        others.append((lines, twice))
    check("INDEX", "-", "the split lineage among three level sketches: more than half of node F's lines in the sketch of level 1, "
          "600 or more, hold a k-mer that an earlier line of node E's holds, each of the two lines with the other node's "
          "members as its carriers; node F has 300 or more lines besides, and node E as many lines as it has distinct k-mers; "
          "the sketches of level 0 and of level 2 have lines and no k-mer under two references",
          shared >= 600 and listed == shared and f_lines - shared >= 300 and 2 * shared > f_lines and e_kmers == e_lines and
          all(lines > 0 and twice == 0 for lines, twice in others),
          "node E: %d lines, %d k-mers; node F: %d lines, %d of them second lines, %d of these with the carriers expected; "
          "level 0: %d lines, %d of a k-mer that another reference lists before; level 2: %d lines, %d" %
          ((e_lines, e_kmers, f_lines, shared, listed) + others[0] + others[1]))
    # What the members of node F carry of it without its second lines, as in the index of two levels: F3 and F1 are
    # to each other what they are there, and F4, without a line of its own in the leaf sketch or in the within-group
    # sketch, carries fewer than half as many as F2 or F3. Of the node of the six every member of node F carries as
    # many lines as the node has, so that the hits of any of them are a call of that node.
    own = f_lines - shared
    table = tsv(os.path.join(top, "outdir", "ancestor_signatures.tsv"), 1)
    carried = {r[0]: int(r[4]) for r in table if r[2] == "cluster_L1_F2"}
    above = {r[0]: (int(r[3]), int(r[4])) for r in table if r[1] == "0"}
    sketched = set(r[2] for r in tsv(os.path.join(top, "sketch_uniq.tsv")))
    grouped = set(r[2] for r in tsv(os.path.join(top, "outdir", "sketch_group.tsv")))
    f1, f2, f3, f4 = (carried.get(n, 0) - shared for n in ("F1", "F2", "F3", "F4"))
    margin = max(50, -(-own // 10))
    check("INDEX", "-", "the split lineage among three level sketches: F2 and F3 have leaf signatures, F1 and F4 no line in the "
          "leaf sketch or in the within-group sketch; without the second lines F3 carries 100 or more of node F's lines, F1 "
          "more than F3 by over twice the margin of a family row beside a resolved member, and F4 50 or more and fewer than "
          "half of what F2 or F3 carries; each of the four carries every line of the node of the six",
          set(["F2", "F3"]) <= sketched and not set(["F1", "F4"]) & (sketched | grouped) and f3 >= 100 and f1 - f3 > 2 * margin and
          f4 >= 50 and 2 * f4 < min(f2, f3) and all(n in above and above[n][0] == above[n][1] > 0 for n in ("F1", "F2", "F3", "F4")),
          "F1 %d, F2 %d, F3 %d, F4 %d of the %d lines without the %d second lines; margin %d; with leaf signatures: %s; with "
          "within-group signatures: %s; of the node of the six: %s" %
          (f1, f2, f3, f4, own, shared, margin, ",".join(sorted(sketched)), ",".join(sorted(grouped)) or "none",
           ", ".join("%s %d of %d" % (n, above[n][1], above[n][0]) for n in sorted(above))))
    split_copy_checks(work, SPLIT_THREE, "sketch_level_1.tsv", "cluster_L1_F2", shared,
                      "the index of the split lineage among three level sketches", "level-1 sketch")
    return dict(f_lines=f_lines, shared=shared, f3=f3, f4=f4, numbered=min(f2, f3), margin=margin, above=True,
                **form_facts(top, SPLIT_THREE, "cluster_L1_F2", "in an index of three level sketches"))


def split_three_rule_checks(R, s3, cases=("P18_F3_F1_three", "P19_F4_three"), lead=None):
    """RULE: the lines that are another node's signatures leave a member's count in the second of three level sketches.

    The two cases of the index, or with `cases` and `lead` those of the same samples on its copy with the numbers of the
    two nodes exchanged.
    """
    own = s3["f_lines"] - s3["shared"]
    p18, p19 = cases

    def words(case, what):
        return what if lead is None else lead % case + what

    r = R[p18]
    m = re.search(r"reported beside a resolved member.*\n  cluster_L1_F2\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n", r.err)
    hit, total, explained = map(int, m.groups()) if m else (0, 0, 0)
    check("RULE", p18, words("P18_F3_F1_three", "node F's row is reported beside its resolved member F3 in an index of three level sketches: "
          "F3 carries the table's count without the second lines of the second sketch, and the node's hits exceed that by "
          "more than the margin; no leaf is without a number"),
          m is not None and total == own and explained == s3["f3"] and hit > explained + s3["margin"] and
          re.search(NO_NUMBER, r.err) is None,
          "sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d" %
          (hit, total, explained, s3["f3"], own, s3["margin"]) if m else "no family row beside a resolved member")
    # F4 alone: its hits are the lines of node F it carries without the second ones, the call is judged against that
    # count and stands, and the call of the node of the six, every signature of which was hit, is dropped for it.
    r = R[p19]
    f = r.rows.get("cluster_L1_F2", {})
    dropped = re.search(r"dropped for a reported sub-group.*\n  cluster_L0_\S+\tfor cluster_L1_F2\t", r.err) is not None
    check("RULE", p19, words("P19_F4_three", "node F's row on the signatures F4 carries, which are the table's count without the second lines "
          "of the second sketch: no call is withheld, no leaf is without a number, and the call of the node of the six is "
          "dropped for node F's"),
          f.get("sigs_hit") == s3["f4"] and f.get("sigs_total") == own and "call(s) withheld" not in r.err and
          re.search(NO_NUMBER, r.err) is None and dropped,
          "sigs_hit %s/%s, expected %d/%d; %s; %s" % (f.get("sigs_hit"), f.get("sigs_total"), s3["f4"], own,
                                                       "a call is withheld" if "call(s) withheld" in r.err else "none withheld",
                                                       "the level-0 call is dropped for node F's" if dropped else
                                                       "no level-0 call dropped for node F's"))
    if lead is None:
        split_three_rule_checks(R, s3, ("P35_F3_F1_three_renumbered", "P36_F4_three_renumbered"), EXCHANGED)
        copy_rule_checks(R, "cluster_L1_F2", own, s3["f3"], s3["margin"], "P37_F3_F1_three_no_leaves",
                         "P39_F3_F1_three_low_count", "in an index of three level sketches")
        unnumbered_check(R, "P38_F4_three_no_leaves", "cluster_L1_F2", own, s3,
                         "without leaves.tsv in an index of three level sketches the query names the leaves that have no "
                         "number, those without a line in the leaf sketch, and node F's call is withheld on the count of a "
                         "member that has one")


# ---------------------------------------------------------------- the eight forms of each index of the split lineage
def carries(ix, member, form):
    """What `member` of node F carries of the node in a form of the index `ix`, by the query's rule (querysketch.cpp).

    `form` is the changes of a copy without the exchange of the two numbers, which is to change nothing: the count is
    the table's, or half the node's second lines for F3 in a copy with the lower count; a member that has a number
    carries it without the node's second lines, all of which each member holds, and not fewer than none; a member
    without a number, which without leaves.tsv is one without a line in the leaf sketch, keeps its count whole.
    """
    count = ix["shared"] // 2 if LOW_COUNT in form and member == "F3" else ix["table"][member]
    if NO_LEAVES in form and member not in ix["sketched"]:
        return count
    return count - min(count, ix["shared"])


def fewest(ix, form):
    """The count that a call of node F is judged against in a form of the index `ix` (familyBreadthRatio): the fewest
    that a member carries, a member that carries none not counted and no count above the node's signatures in use."""
    own = ix["f_lines"] - ix["shared"]
    held = [min(c, own) for c in (carries(ix, m, form) for m in sorted(ix["table"])) if c > 0]
    return min(held) if held else own


BESIDE = r"reported beside a resolved member.*\n  %s\tsigs_hit (\d+)/(\d+)\tresolved members carry at most (\d+)\n"
WITHHELD = r"call\(s\) withheld.*\n  %s\tcount \d+\treads \d+\tsigs_hit (\d+)/(\d+)\tmember carries (\d+)\tbreadth "
FORM_WORDS = {(): "", (NO_LEAVES,): "without leaves.tsv %s: ", (LOW_COUNT,): "with the lower count for F3 %s: ",
              (NO_LEAVES, LOW_COUNT): "without leaves.tsv and with the lower count for F3 %s: "}


def form_check(r, ix, form, reads):
    """What a query of the sample `reads` on a form of the index `ix` is held to: the words of its RULE check after
    those that name the form, whether it holds, and what was found.

    `form` is as in carries(). The samples are those of the five indexes as built, each held here to what its case on
    the index is held to where the form changes nothing for it, and to what the rule gives where it does: without
    leaves.tsv the query names the leaves without a number, a carrier among them cannot be taken for absent, and a
    member among them keeps the node's second lines in its count; with the lower count F3 carries none of node F.
    """
    node, own, shared, margin = ix["node"], ix["f_lines"] - ix["shared"], ix["shared"], ix["margin"]
    f = r.rows.get(node, {})
    held = "a call is withheld" if "call(s) withheld" in r.err else "none withheld"
    n = re.search(NO_NUMBER, r.err)
    if NO_LEAVES in form:
        noted = n is not None and tuple(map(int, n.groups())) == (ix["unnumbered"], ix["leaves"])
        note = "; the query names the leaves without a number, those without a line in the leaf sketch"
    else:
        noted = n is None
        note = "; no leaf is without a number"
    found = "; %s, expected %s" % ("%s of %s leaves without a number" % n.groups() if n else "no leaf without a number",
                                   "%d of %d" % (ix["unnumbered"], ix["leaves"]) if NO_LEAVES in form else "none")
    beside = re.search(BESIDE % node, r.err)
    hit, total, explained = map(int, beside.groups()) if beside else (0, 0, 0)
    if reads == "P01_F1.fq":
        return ("node F's sigs_total is its lines without those whose k-mer node E lists first; no family call is withheld; "
                "the level-0 call was dropped for the level-1 one" + note,
                f.get("sigs_total") == own and "call(s) withheld" not in r.err and "cluster_L0_F2\tfor %s" % node in r.err and noted,
                "sigs_total %s, expected %d of %d lines; %s%s" % (f.get("sigs_total"), own, ix["f_lines"], held, found))
    if reads == "P02_F1_G.fq":
        ab = {name: v["abundance"] for name, v in r.rows.items()}
        return ("abundances within 0.03 of 0.5 and 0.5, node F's on its lines without those whose k-mer node E lists first" + note,
                all(abs(ab.get(name, 0) - 0.5) < 0.03 for name in ("G", node)) and f.get("sigs_total") == own and noted,
                "%s; sigs_total %s, expected %d%s" % (ab, f.get("sigs_total"), own, found))
    if reads == "P03_E1.fq":
        s = r.settle()
        e = r.rows.get("cluster_L1_E2", {})
        if NO_LEAVES in form:
            return ("node E's carried signatures, those node F lists too, are all set aside for a carrier that may be "
                    "present: F1, without a line in the leaf sketch, has no name by which a lineage of its own could be "
                    "seen silent; node E's sigs_total is its lines without them" + note,
                    e.get("sigs_total") == ix["e_lines"] - shared and s.get("aside") == shared and
                    s.get("aside_possible") == shared and noted,
                    "sigs_total %s, expected %d of %d lines; %s%s" % (e.get("sigs_total"), ix["e_lines"] - shared, ix["e_lines"], s, found))
        return ("node E's sigs_total is all its lines: the carried signatures that node F lists too are in use for node E, "
                "their first node, and were hit" + note,
                e.get("sigs_total") == ix["e_lines"] and s.get("used_hit", 0) >= shared and noted,
                "sigs_total %s of %d lines; %s%s" % (e.get("sigs_total"), ix["e_lines"], s, found))
    if reads == "P04_E1_F1.fq":
        s = r.settle()
        e = r.rows.get("cluster_L1_E2", {})
        return ("node E's carried signatures are all set aside and its sigs_total is its lines without them, node F's is its "
                "lines without the second ones; no family call is withheld" + note,
                e.get("sigs_total") == ix["e_lines"] - shared and s.get("aside") == shared and f.get("sigs_total") == own and
                "call(s) withheld" not in r.err and noted,
                "node E sigs_total %s, expected %d; node F %s, expected %d; %s; %s%s" %
                (e.get("sigs_total"), ix["e_lines"] - shared, f.get("sigs_total"), own, s, held, found))
    if reads == "P05_F3_F1.fq":
        f3 = carries(ix, "F3", form)
        return ("node F's row is reported beside its resolved member F3, which %scarries %s, and the node's hits exceed that "
                "by more than the margin" %
                ("has the number its lines in the leaf sketch give it and " if NO_LEAVES in form else "",
                 "none of the node's signatures by a count below the second lines it holds" if LOW_COUNT in form else
                 "the table's count without the node's second lines") + note,
                beside is not None and total == own and explained == f3 and hit > explained + margin and noted,
                ("sigs_hit %d/%d, resolved members carry at most %d; expected %d of %d, margin %d" %
                 (hit, total, explained, f3, own, margin) if beside else "no family row beside a resolved member") + found)
    if reads == "P06_F3.fq":
        if LOW_COUNT in form:
            return ("F3 carries none of node F's signatures by a count below the second lines it holds: the node's hits, on the "
                    "lines that F3 holds beside those, are all beyond what it carries, and node F's row is reported beside "
                    "F3 alone" + note,
                    beside is not None and (hit, total, explained) == (ix["f3"], own, 0) and hit > margin and noted,
                    ("sigs_hit %d/%d, resolved members carry at most %d; expected %d/%d and 0, margin %d" %
                     (hit, total, explained, ix["f3"], own, margin) if beside else "no family row beside a resolved member") + found)
        return ("no family row beside F3 alone, and no call withheld: the signatures of node F that were hit are those F3 "
                "carries" + note,
                beside is None and "call(s) withheld" not in r.err and noted,
                "%s; %s%s" % ("a family row beside a resolved member" if beside else "no family row beside F3", held, found))
    if reads == "P09_F4.fq":
        if NO_LEAVES in form:
            m = re.search(WITHHELD % node, r.err)
            against = fewest(ix, form)
            return ("F4, without a line in the leaf sketch, has no number and its count keeps the node's second lines: node "
                    "F's call is withheld, judged against the fewest that a member is counted to carry, no count above the "
                    "node's signatures in use" + note,
                    m is not None and tuple(map(int, m.groups())) == (ix["f4"], own, against) and noted,
                    "%s; expected sigs_hit %d/%d against %d%s" %
                    ("withheld on sigs_hit %s/%s, member carries %s" % m.groups() if m else "node F's call is not withheld",
                     ix["f4"], own, against, found))
        above = ix.get("above", False)
        dropped = re.search(r"dropped for a reported sub-group.*\n  cluster_L0_\S+\tfor %s\t" % node, r.err) is not None
        return ("node F's row on the signatures F4 carries, which are the table's count without the node's second lines: no "
                "call is withheld%s" % (", and the call of the node of the six is dropped for node F's" if above else "") + note,
                f.get("sigs_hit") == ix["f4"] and f.get("sigs_total") == own and "call(s) withheld" not in r.err and
                dropped == above and noted,
                "sigs_hit %s/%s, expected %d/%d; %s; %s%s" %
                (f.get("sigs_hit"), f.get("sigs_total"), ix["f4"], own, held,
                 "a level-0 call is dropped for node F's" if dropped else "no level-0 call dropped for node F's", found))
    return ("a sample that the checks of the forms know", False, "%s is none of the samples of the five indexes" % reads)


def form_rule_checks(R, cases, ix):
    """RULE: what a member carries is held on each of the eight forms of an index of the split lineage.

    `ix` is what the index's INDEX checks return. Every sample that expected.tsv
    queries on the index as built is to be queried on each of its seven copies, by
    one case with the same options: a copy or a sample left out is a failed check.
    A case of a copy that the checks before these did not hold is held here
    (form_check) to what the query's rule gives on its form; on a copy with the
    numbers of the two nodes exchanged that is what the case of the same sample
    on the copy without the exchange is held to, which the check names.
    """
    done = set(c[1] for c in checks if c[0] == "RULE")

    def on(changes, built):
        return [c for c in cases if c["index"] == copy_name(ix["index"], changes) and c["reads"] == built["reads"] and
                c["options"] == built["options"]]

    missing = []
    for built in [c for c in cases if c["index"] == ix["index"]]:
        for changes in COPIES:
            found = on(changes, built)
            if len(found) != 1:
                missing.append("%s: %d cases on %s" % (built["id"], len(found), copy_name(ix["index"], changes)))
            form = tuple(c for c in changes if c != RENUMBERED)
            for case in found:
                if case["id"] in done:
                    continue
                words, ok, detail = form_check(R[case["id"]], ix, form, case["reads"][0])
                lead = ""
                if RENUMBERED in changes:
                    same = on(form, built)
                    lead = EXCHANGED % (same[0]["id"] if len(same) == 1 else "the case without the exchange")
                    ok = ok and len(same) == 1
                check("RULE", case["id"], lead + (FORM_WORDS[form] % ix["where"] if form else "") + words, ok, detail)
    check("RULE", "-", "the cases of %s: every sample that is queried on the index as built is queried on each of its seven "
          "copies as well, by one case with the same options" % ix["index"], not missing, "; ".join(missing))


def index_digest(work, path):
    """One line per index file the query reads (and the build's two reports): sha256 and name.

    The index is built from relative paths, so two builds of one source are expected
    to give the same lines whatever the machine or compiler, under one standard
    library (at 99d4462, 9 of the 11 lines differed between the runtimes of GCC 7.3.1
    and GCC 10.5, the query tables being the same; the library that a tool loads
    decides, not its compiler: on the validation machine, in December 2026, tools
    built with GCC 10.5 load the libstdc++ of g++ 7.3.1 and write its index, and
    write another with GCC 10.5's own library linked statically, the one that
    tools built with GCC 11.2 write with theirs); `diff` of two such files names
    what differs.
    """
    idx = os.path.join(work, "idx")
    names = ["sketch_uniq.tsv"] + sorted(os.path.join("outdir", f) for f in os.listdir(os.path.join(idx, "outdir"))
                                         if f.endswith(".tsv"))
    with open(path, "w") as out:
        for name in names:
            with open(os.path.join(idx, name), "rb") as fh:
                out.write("%s  %s\n" % (hashlib.sha256(fh.read()).hexdigest(), name))


# ---------------------------------------------------------------- builds that cannot write or read back a file
def failed_write_checks(bindir, work, threads):
    """INDEX: a build that cannot write one of its files, or read a candidate file back, stops there and names it.

    Eleven builds of the fixture's index, each with something in the way of one file. All
    eleven went on and ended with exit status 0: with the reference left without
    signatures at that level and its file named on stderr (a candidate file), without
    its carried signatures (a node's carried candidates), with an empty sketch and no
    line (a stat file that selection reads back), with nothing amiss but the file (the
    stat file of a within-group scan), with a level sketch that kept six columns and no
    line (the copy with the carriers column). The exits are in the build's loops, most
    of them parallel, which no suite can call and come back from.

    What is in the way is there before the build starts, but for the stat file of the
    leaf sketch (-r): a directory or a file that cannot be written is refused under
    that name before the build begins, so -r names level_0 under -f, which the build
    makes a directory before it comes to write the file. /dev/full takes the opening
    of a file and fails its writes, as a full disk does; it is Linux's, so the
    candidate file linked to it is left out elsewhere, the stat file linked to it is a
    directory there, and the read-only directory is left out for a user it does not
    stop. No file that the build reads back as text is linked to it: a build that went
    on would read its zeros without end.

    One build has a twentieth reference, a file without a sequence. Its candidate
    file holds no contig, so that nothing of it leaves the stream's buffer before the
    file is closed: the failed write shows in what the close answers and nowhere
    before. A build that asked the stream before closing it took the file for written
    and stopped later, on reading it back, with another message.
    """
    vdir = os.path.join(work, "variants")
    could_not = "Error: could not write variants/%s/"

    def read_only_level(top):
        os.makedirs(os.path.join(top, "outdir", "level_0"))
        os.chmod(os.path.join(top, "outdir", "level_0"), 0o555)
        return not os.access(os.path.join(top, "outdir", "level_0"), os.W_OK)

    def link(target, *name):
        def place(top):
            os.makedirs(os.path.join(top, *name[:-1]))
            os.symlink(target, os.path.join(top, *name))
            return os.path.exists(target)
        return place

    def directory(*name):
        def place(top):
            os.makedirs(os.path.join(top, *name))
            return True
        return place

    def nothing(top):
        os.makedirs(top)
        return True

    def empty_reference(top):
        os.makedirs(os.path.join(top, "outdir", "level_0"))
        open(os.path.join(top, "EMPTY.fa"), "w").close()
        os.symlink("/dev/full", os.path.join(top, "outdir", "level_0", "EMPTY.cand"))
        return os.path.exists("/dev/full")

    group_stat = ("outdir", "groups", "g0", "db_uniq_count.tsv")
    # Without carriers and with the largest member as representative a level is scanned by the plain rule.
    plain = [BUILD[0], "--node-carriers=0", "--node-representative=largest"] + BUILD[2:]
    # U stands for itself at level 0 and X3 for a node there, with carried candidates: the two candidate scans.
    # name, what is in the way, the options, -r, the Error lines of stderr, whether the build ends before the leaf
    # sketch, the case
    builds = [("unwritable_level", read_only_level, BUILD, "db.tsv", could_not + r"outdir/level_0/\w+\.cand ", True,
               "the directory of level 0 is read-only, so that no candidate file can be created in it"),
              ("full_candidate", link("/dev/full", "outdir", "level_0", "U.cand"), BUILD, "db.tsv",
               could_not + r"outdir/level_0/U\.cand ", True, "the writes of a candidate file fail (a link to /dev/full)"),
              ("full_empty_candidate", empty_reference, BUILD + [os.path.join("variants", "full_empty_candidate", "EMPTY.fa")],
               "db.tsv", could_not + r"outdir/level_0/EMPTY\.cand ", True,
               "the writes of the candidate file of a reference without a sequence fail, which shows only when the file "
               "is closed (a link to /dev/full)"),
              ("unwritable_node", directory("outdir", "level_0", "X3.cand"), BUILD, "db.tsv",
               could_not + r"outdir/level_0/X3\.cand ", True,
               "the candidate file of a node cannot be created (a directory has its name)"),
              ("unwritable_carried", directory("outdir", "level_0", "X3.carried"), BUILD, "db.tsv",
               could_not + r"outdir/level_0/X3\.carried ", True,
               "the carried candidates of a node cannot be written (a directory has the file's name)"),
              ("lost_candidate", link(os.devnull, "outdir", "level_0", "U.cand"), BUILD, "db.tsv",
               r"Error: variants/%s/outdir/level_0/U\.cand: not a uniqsketch candidate file$", True,
               "a candidate file reads back empty (a link to the null device)"),
              ("unwritable_stat", directory("outdir", "level_0", "db_uniq_count.tsv"), BUILD, "db.tsv",
               could_not + r"outdir/level_0/db_uniq_count\.tsv ", True,
               "the stat file of level 0 cannot be written (a directory has its name)"),
              ("unwritable_stat_plain", directory("outdir", "level_0", "db_uniq_count.tsv"), plain, "db.tsv",
               could_not + r"outdir/level_0/db_uniq_count\.tsv ", True,
               "the same for a level scanned without carriers (--node-carriers=0 --node-representative=largest)"),
              ("unwritable_leaf_stat", nothing, BUILD, os.path.join("outdir", "level_0"), could_not + r"outdir/level_0 ", True,
               "the stat file of the leaf sketch cannot be written (-r names what the build has made a directory by then)"),
              ("unwritable_group_stat", link("/dev/full", *group_stat) if os.path.exists("/dev/full") else directory(*group_stat),
               BUILD, "db.tsv", could_not + r"outdir/groups/g0/db_uniq_count\.tsv ", False,
               "the stat file of a within-group scan is opened and cannot be written (a link to /dev/full; a directory "
               "where there is none)"),
              ("unwritable_carriers", directory("outdir", "sketch_level_0.tsv.carriers.tmp"), BUILD, "db.tsv",
               could_not + r"outdir/sketch_level_0\.tsv\.carriers\.tmp ", False,
               "the copy of the level-0 sketch with its carriers column cannot be written (a directory has its name)")]
    for name, place, options, stat, pattern, early, what in builds:
        top = os.path.join(vdir, name)
        level = os.path.join(top, "outdir", "level_0")
        if os.path.isdir(level):
            os.chmod(level, 0o755)
        shutil.rmtree(top, ignore_errors=True)
        out = os.path.join("variants", name)
        try:
            if not place(top):
                continue
            rc = run([os.path.join(bindir, "uniqsketch")] + options + ["-t", str(threads), "-o", out + "/sketch_uniq.tsv",
                      "-f", out + "/outdir", "-r", os.path.join(out, stat), "@list.txt"], work, os.path.join(top, "build.log"))
        finally:
            if os.path.isdir(level):
                os.chmod(level, 0o755)
        with open(os.path.join(top, "build.log")) as fh:
            said = re.findall(r"^Error: .*$", fh.read(), re.M)
        # Nothing but the file in the way is named: the build stopped on it, not on what came of it later.
        named = bool(said) and all(re.match(pattern % name, line) for line in said)
        leaf = os.path.exists(os.path.join(top, "sketch_uniq.tsv"))
        check("INDEX", "-", "%s: the build stops with exit status 1 and names the file%s" %
              (what, ", before it writes the leaf sketch" if early else ""), rc == 1 and named and not (early and leaf),
              "exit %d; stderr: %s; leaf sketch %s" %
              (rc, " | ".join(said)[:300] or "no Error line", "written" if leaf else "not written"))


# ---------------------------------------------------------------- the files a build writes whatever its tree
def written_file_checks(bindir, work, threads):
    """INDEX: a build that cannot write one of the files it writes whatever its tree stops there and names it.

    tree_index.tsv, build_params.tsv, leaves.tsv, ancestor_signatures.tsv and
    reachability.tsv are written by every tree build, clusters.tsv by every build with
    --cluster. None was looked at when it was closed: every build here went on and
    ended with exit status 0, an earlier build's file, or none, in the place of the
    one it could not write.

    A copy of the index in which tree_index.tsv alone is write-protected, rebuilt with
    two thresholds. The build went on and the directory held the earlier tree over
    the sketches of the new one, which the query read as an index. It has to stop at
    the tree and write nothing. (Left out for a user whom the mode of a file does not
    stop.)

    Seven builds into a directory that holds nothing but what is in the way of one
    file: a link to /dev/full, where the file opens and no write goes through, or a
    directory where there is no /dev/full. The two builds with --cluster cluster by
    MinHash sketches and by the exact method, which write clusters.tsv each in a
    function of its own.

    Two builds under a limit on the size of the files they write, as a quota sets one
    (RLIMIT_FSIZE: a write past it fails). build_params.tsv gets a line after those of
    every tree build when the tree is read from a file (tree_file) and when
    --minhash-size is not the default (minhash_size), each added by a function that
    opens the file again. The limit is the size of the file without such a line, which
    is the index's, and the two references of these builds make a tree_index.tsv below
    it: the first write the limit stops is that of the added line.
    """
    vdir = os.path.join(work, "variants")
    uniqsketch = os.path.join(bindir, "uniqsketch")
    could_not = "Error: could not write variants/%s/outdir/%s (disk full or not writable?)"
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]

    def errors(log):
        with open(log) as fh:
            return re.findall(r"^Error: .*$", fh.read(), re.M)

    def command(name, options, leaf="sketch_uniq.tsv", refs="@list.txt"):
        out = os.path.join("variants", name)
        return [uniqsketch] + options + ["-t", str(threads), "-o", os.path.join(out, leaf), "-f", out + "/outdir",
                                         "-r", out + "/db.tsv", refs]

    top = earlier_index(work, "protected_tree")
    tree = os.path.join(top, "outdir", "tree_index.tsv")
    os.chmod(tree, 0o444)
    try:
        if not os.access(tree, os.W_OK):
            before = holds(top)
            rc = run(command("protected_tree", ["--tree=12000,300"] + BUILD[1:], "other_leaf.tsv"), work, top + ".log")
            now = holds(top)
            said = errors(top + ".log")
            written = sorted(n for n in now if now[n] != before.get(n, 0))
            check("INDEX", "-", "a write-protected tree_index.tsv in the directory of an earlier index stops a tree build into "
                  "it: exit status 1, the file named, and no file of this build beside the earlier tree",
                  rc == 1 and said == [could_not % ("protected_tree", "tree_index.tsv")] and not written,
                  "exit %d; stderr: %s; %d file(s) or directories written or new: %s" %
                  (rc, " | ".join(said)[:300] or "no Error line", len(written), ", ".join(written[:6])))
    finally:
        os.chmod(tree, 0o644)

    # name, the file, the options, whether the build ends before it writes the leaf sketch
    builds = [("unwritable_tree", "tree_index.tsv", BUILD, True),
              ("unwritable_params", "build_params.tsv", BUILD, True),
              ("unwritable_leaves", "leaves.tsv", BUILD, True),
              ("unwritable_ancestors", "ancestor_signatures.tsv", BUILD, False),
              ("unwritable_reachability", "reachability.tsv", BUILD, False),
              ("unwritable_clusters", "clusters.tsv", flat + ["--cluster=300"], True),
              ("unwritable_clusters_exact", "clusters.tsv", flat + ["--cluster=300", "--exact"], True)]
    for name, file, options, early in builds:
        top = os.path.join(vdir, name)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(os.path.join(top, "outdir"))
        if os.path.exists("/dev/full"):
            os.symlink("/dev/full", os.path.join(top, "outdir", file))
        else:
            os.mkdir(os.path.join(top, "outdir", file))
        rc = run(command(name, options), work, os.path.join(top, "build.log"))
        said = errors(os.path.join(top, "build.log"))
        leaf = os.path.exists(os.path.join(top, "sketch_uniq.tsv"))
        mode = " ".join(o for o in options if o.startswith(("--tree", "--cluster", "--exact")))
        check("INDEX", "-", "%s cannot be written (a link to /dev/full, or a directory of its name), %s: the build stops with "
              "exit status 1 and names the file%s" % (file, mode, ", before it writes the leaf sketch" if early else ""),
              rc == 1 and bool(said) and all(line == could_not % (name, file) for line in said) and not (early and leaf),
              "exit %d; stderr: %s; leaf sketch %s" %
              (rc, " | ".join(said)[:300] or "no Error line", "written" if leaf else "not written"))

    # The table of representatives is checked where one was opened. A tree build that chooses no representative
    # (the largest member stands for a node) opens none: it has to end as it always did, without the file.
    top = os.path.join(vdir, "no_table")
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(top)
    rc = run(command("no_table", [BUILD[0], "--node-carriers=0", "--node-representative=largest"] + BUILD[2:]), work,
             os.path.join(top, "build.log"))
    said = errors(os.path.join(top, "build.log"))
    table = os.path.exists(os.path.join(top, "outdir", "node_representatives.tsv"))
    leaf = os.path.exists(os.path.join(top, "sketch_uniq.tsv"))
    check("INDEX", "-", "a tree build that chooses no representative (--node-carriers=0 --node-representative=largest) writes "
          "no node_representatives.tsv and ends with exit status 0: the check of that file is for a build that opened it",
          rc == 0 and not said and not table and leaf,
          "exit %d; stderr: %s; node_representatives.tsv %s; leaf sketch %s" %
          (rc, " | ".join(said)[:300] or "no Error line", "written" if table else "not written", "written" if leaf else "not written"))

    try:
        import resource
        import signal
    except ImportError:
        return
    with open(os.path.join(work, "idx", "outdir", "build_params.tsv"), "rb") as fh:
        plain = fh.read()               # the file as every tree build with these options writes it
    with open(os.path.join(work, "list.txt")) as fh:
        two = fh.read().split()
    two = [two[0], two[-1]]

    def limited():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)       # the write fails (EFBIG) instead of ending the build
        resource.setrlimit(resource.RLIMIT_FSIZE, (len(plain), resource.getrlimit(resource.RLIMIT_FSIZE)[1]))

    for name, line in (("unwritable_tree_file_line", "tree_file"), ("unwritable_minhash_line", "minhash_size")):
        top = os.path.join(vdir, name)
        out = os.path.join("variants", name)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(top)
        with open(os.path.join(top, "list.txt"), "w") as fh:
            fh.write("".join(ref + "\n" for ref in two))
        with open(os.path.join(top, "tree.tsv"), "w") as fh:        # the two references as leaves, no node above them
            fh.write("node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n" +
                     "".join("%d\t%s\t%d\t-1\tyes\t\t%s\n" % (i, os.path.splitext(os.path.basename(ref))[0],
                                                                 len(BUILD[0].split(",")), ref) for i, ref in enumerate(two)))
        option = "--tree-file=" + out + "/tree.tsv" if line == "tree_file" else "--minhash-size=5"
        try:
            done = subprocess.run(command(name, BUILD + [option], refs="@" + out + "/list.txt"), cwd=work, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=300, preexec_fn=limited)
            rc, output = done.returncode, done.stdout
        except subprocess.TimeoutExpired as hung:
            rc, output = -1, (hung.stdout or b"") + b"\nrun_tree_rules.py: timed out after 300 s\n"
        except (subprocess.SubprocessError, OSError, ValueError):
            continue                                                 # no such limit can be set here
        with open(top + ".log", "wb") as fh:                         # through a pipe: the limit would cut a log, too
            fh.write(output)
        said = errors(top + ".log")
        params = tree = None
        if os.path.exists(os.path.join(top, "outdir", "build_params.tsv")):
            with open(os.path.join(top, "outdir", "build_params.tsv"), "rb") as fh:
                params = fh.read()
        if os.path.exists(os.path.join(top, "outdir", "tree_index.tsv")):
            tree = os.path.getsize(os.path.join(top, "outdir", "tree_index.tsv"))
        check("INDEX", "-", "the %s line cannot be added to build_params.tsv (a limit on the size of a file, at the size of "
              "that file without the line): the build stops with exit status 1 and names the file, which holds its other "
              "lines" % line,
              rc == 1 and said == [could_not % (name, "build_params.tsv")] and params == plain and
              tree is not None and tree <= len(plain),
              "exit %d; stderr: %s; build_params.tsv %s; tree_index.tsv of %s bytes under a limit of %d" %
              (rc, " | ".join(said)[:300] or "no Error line",
               "holds its other lines" if params == plain else "does not hold its other lines", tree, len(plain)))


# ---------------------------------------------------------------- a directory an earlier build used
REBUILD = ["--tree=12000,300", "--no-group-signatures"] + BUILD[1:]   # two levels for three, no within-group sketch
REMOVED = ["sketch_level_0.tsv", "sketch_level_1.tsv", "sketch_level_2.tsv", "sketch_group.tsv", "node_representatives.tsv"]


def rebuild_into_used(bindir, work, threads):
    """Another index of the genomes, built into a copy of the first index's directory and into an empty one.

    With two thresholds and --no-group-signatures the build writes neither a level-2
    sketch nor a within-group sketch, and both are in the directory it is given. Also a
    copy of the index with level sketches numbered at the leaf level and beyond it, as a
    build with five thresholds would have left them for a uniqsketch that did not remove
    them: the query has to pass them over. Returns the exit statuses of the two builds.
    """
    vdir = os.path.join(work, "variants")
    idx = os.path.join(work, "idx")
    for name in ("rebuilt_used", "rebuilt_clean", "stale_levels"):
        shutil.rmtree(os.path.join(vdir, name), ignore_errors=True)
    shutil.copytree(idx, os.path.join(vdir, "rebuilt_used"))
    os.makedirs(os.path.join(vdir, "rebuilt_clean"))
    rcs = {}
    for name in ("rebuilt_used", "rebuilt_clean"):
        out = os.path.join("variants", name)
        rcs[name] = run([os.path.join(bindir, "uniqsketch")] + REBUILD + ["-t", str(threads), "-o", out + "/sketch_uniq.tsv",
                         "-f", out + "/outdir", "-r", out + "/db.tsv", "@list.txt"], work, os.path.join(work, out, "build.log"))
    out = os.path.join(vdir, "stale_levels", "outdir")
    os.makedirs(out)
    shutil.copy(os.path.join(idx, "sketch_uniq.tsv"), os.path.join(vdir, "stale_levels"))
    for f in QUERY_FILES:
        shutil.copy(os.path.join(idx, "outdir", f), out)
    for level in (3, 4):
        shutil.copy(os.path.join(idx, "outdir", "sketch_level_1.tsv"), os.path.join(out, "sketch_level_%d.tsv" % level))
    return rcs


def used_directory_check(work, rcs):
    """INDEX: built into the directory of an earlier index, an index is the one an empty directory gives."""
    what = "rebuilt with two thresholds and --no-group-signatures into a copy of its own directory, the index is the one " \
           "that build gives in an empty directory, file for file; the build names the five files it removed, and what " \
           "else the directory holds is the earlier build's candidate files and the stat files beside them"
    used, clean = os.path.join(work, "variants", "rebuilt_used"), os.path.join(work, "variants", "rebuilt_clean")
    if any(rcs.get(n, 0) != 0 or not os.path.exists(os.path.join(work, "variants", n, "sketch_uniq.tsv"))
           for n in ("rebuilt_used", "rebuilt_clean")):
        check("INDEX", "-", what, False, "uniqsketch: exit %d and %d, or no index (--reuse of a run without one); see %s" %
              (rcs.get("rebuilt_used", 0), rcs.get("rebuilt_clean", 0), os.path.join(used, "build.log")))
        return
    differ, total = index_differences(clean, used)
    # A file of the clean build that the used directory lacks or holds with other
    # bytes, and a file of the used directory alone that is not scratch.
    wrong = [n for n in differ if os.path.exists(os.path.join(clean, n)) or not
             (n.endswith((".cand", ".carried")) or (os.path.basename(n) == "db_uniq_count.tsv" and n.count(os.sep) > 1))]
    line = "uniqsketch: removed from the output directory (-f) %s, where an earlier build left them: %s\n"
    with open(os.path.join(used, "build.log")) as fh:
        said = (line % (os.path.join("variants", "rebuilt_used", "outdir"), ", ".join(REMOVED))) in fh.read()
    with open(os.path.join(clean, "build.log")) as fh:
        quiet = "removed from the output directory" not in fh.read()
    check("INDEX", "-", what, not wrong and said and quiet,
          "%d of %d files are not as in the empty directory or are no scratch: %s; the removed files %s; the build into "
          "the empty directory %s" % (len(wrong), total, ", ".join(wrong[:8]), "named" if said else "not named",
                                      "names none" if quiet else "names some"))


def stale_levels_rule(R):
    """RULE: beside sketches numbered at the leaf level and beyond it, the query walks the tree's levels alone."""
    def walked(case):
        return re.findall(r"^Tree query: level (\d+) -> ", R[case].err, re.M)

    stale, built = R["V_stale_levels_S02"].settle(), R["S02_X3"].settle()
    check("RULE", "V_stale_levels_S02", "the levels walked are 0, 1 and 2, and the carried signatures settled are those of "
          "the index as built", walked("V_stale_levels_S02") == ["0", "1", "2"] and stale == built and bool(built),
          "levels %s; %s" % (",".join(walked("V_stale_levels_S02")), stale))


def earlier_index(work, name):
    """A copy of the index under variants/, as an earlier build left it; its path."""
    top = os.path.join(work, "variants", name)
    shutil.rmtree(top, ignore_errors=True)
    shutil.copytree(os.path.join(work, "idx"), top)
    return top


def holds(top):
    """What a directory holds: path -> the bytes of a file and the time it was last written, where a symbolic
    link points, None for a directory. A file written again with the bytes it had is another entry."""
    found = {}
    for d, dirs, names in os.walk(top):
        for n in dirs + names:
            path = os.path.join(d, n)
            if os.path.islink(path):
                found[os.path.relpath(path, top)] = ("link", os.readlink(path))
            elif os.path.isdir(path):
                found[os.path.relpath(path, top)] = None
            else:
                with open(path, "rb") as fh:
                    found[os.path.relpath(path, top)] = (fh.read(), os.stat(path).st_mtime_ns)
    return found


def in_the_way_checks(bindir, work):
    """INDEX: a tree build that cannot take out what an earlier build left removes nothing and writes nothing.

    Three builds into a copy of the index's directory, each of which has to end with
    exit status 1, say what is in the way and leave every file of the copy as it was,
    not written again either.

    A directory has the name of the within-group sketch (an empty one, which a removal
    would take). The tree is clustered, with a sketch size above every genome so that
    the clustering says a line of its own, and that line has to come before the
    refusal: the directory is looked at when the tree is made, which is when the build
    first writes, not before the references are sketched and clustered. A build that
    stops there, as one that is interrupted while it sketches thousands of genomes,
    has then removed nothing of the earlier index.

    The five files a tree build removes are write-protected, which does not keep them
    from being removed. The tree is read from a file, the other way to the first write,
    and the files every tree build writes are left writable, tree_index.tsv among them:
    a build that wrote its tree before it looked at the five would have written that
    file again. -o is another name (a write-protected -o is refused before anything
    else). Left out for a user whom the mode of a file does not stop.

    A level sketch is a symbolic link to a file kept beside the directory. The build
    neither takes the link away nor writes through it: the link and the file are as
    they were. The tree is read from a file here too, so this build holds the order of
    the refusal and the first write for every user.
    """
    line = "Error: output directory (-f) %s: cannot remove %s, which a tree build removes before it writes its own; " \
           "nothing was removed\n"

    def refused(name, options, leaf, in_the_way, what, after=None):
        top = os.path.join(work, "variants", name)
        out = os.path.join("variants", name)
        before = holds(top)
        log = top + ".log"
        rc = run([os.path.join(bindir, "uniqsketch")] + options + ["-t", "1", "-o", os.path.join(out, leaf), "-f", out + "/outdir",
                  "-r", out + "/db.tsv", "@list.txt"], work, log)
        with open(log) as fh:
            said = fh.read()
        now = holds(top)
        changed = sorted(n for n in set(before) | set(now) if before.get(n, 0) != now.get(n, 0))
        named = (line % (out + "/outdir", in_the_way)) in said
        quiet = "removed from the output directory" not in said
        late = after is None or 0 <= said.find(after) < said.find("Error: output directory")
        check("INDEX", "-", what, rc == 1 and named and quiet and not changed and late,
              "exit %d; what is in the way %s; %s; %d file(s) or directories of the copy gone, changed, written again or "
              "new: %s%s" %
              (rc, "named" if named else "not named", "nothing said to be removed" if quiet else "a removal is named",
               len(changed), ", ".join(changed[:6]),
               "" if after is None else "; the refusal comes %s the clustering's line" % ("after" if late else "before, or without,")))

    top = earlier_index(work, "in_the_way_dir")
    os.remove(os.path.join(top, "outdir", "sketch_group.tsv"))
    os.mkdir(os.path.join(top, "outdir", "sketch_group.tsv"))
    refused("in_the_way_dir", BUILD + ["--minhash-size=1000000"], "sketch_uniq.tsv", "sketch_group.tsv (not a file)",
            "a directory under the name of the within-group sketch stops a tree build into the directory of an earlier "
            "index: exit status 1, the name and the reason, no file of the earlier index removed or written, and that "
            "when the tree is made, after the references are clustered", after="sketched whole (--minhash-size)")

    top = earlier_index(work, "in_the_way_protected")
    protected = [os.path.join(top, "outdir", f) for f in REMOVED]
    for f in protected:
        os.chmod(f, 0o444)
    try:
        if not os.access(protected[0], os.W_OK):
            refused("in_the_way_protected", BUILD + ["--tree-file=" + TREE_FILE_ARG], "other_leaf.tsv",
                    ", ".join("%s (write-protected)" % f for f in REMOVED),
                    "the five files a tree build removes, write-protected in the directory of an earlier index, stop a "
                    "tree build into it (the tree read from a file, -o under another name): exit status 1, the five names "
                    "and the reason, no file of the earlier index removed or written, its tree_index.tsv, which is "
                    "writable, included")
    finally:
        for f in protected:
            if os.path.exists(f):
                os.chmod(f, 0o644)

    top = earlier_index(work, "in_the_way_link")
    os.mkdir(os.path.join(top, "elsewhere"))
    os.rename(os.path.join(top, "outdir", "sketch_level_1.tsv"), os.path.join(top, "elsewhere", "sketch_level_1.tsv"))
    os.symlink(os.path.join("..", "elsewhere", "sketch_level_1.tsv"), os.path.join(top, "outdir", "sketch_level_1.tsv"))
    refused("in_the_way_link", BUILD + ["--tree-file=" + TREE_FILE_ARG], "sketch_uniq.tsv", "sketch_level_1.tsv (a symbolic link)",
            "a symbolic link under the name of a level sketch stops a tree build into the directory of an earlier index "
            "(the tree read from a file): exit status 1, the name and the reason, the link not removed and the file it "
            "points at not written, no other file of the earlier index removed or written")


def flat_build_check(bindir, work, threads):
    """INDEX: a build without --tree removes nothing from a directory that holds a tree index."""
    what = "a flat build into the directory of the index removes none of its files: the ten .tsv files at the top of the " \
           "directory are there with the same bytes, and no removal is named"
    top = earlier_index(work, "flat_in_used")
    out = os.path.join("variants", "flat_in_used")
    kept = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.endswith(".tsv"))
    before = holds(os.path.join(top, "outdir"))
    log = top + ".log"
    rc = run([os.path.join(bindir, "uniqsketch")] + [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))] +
             ["-t", str(threads), "-o", out + "/flat_sketch.tsv", "-f", out + "/outdir", "-r", out + "/flat_db.tsv", "@list.txt"],
             work, log)
    now = holds(os.path.join(top, "outdir"))
    with open(log) as fh:
        quiet = "removed from the output directory" not in fh.read()
    changed = [f for f in kept if now.get(f) != before[f]]
    check("INDEX", "-", what, rc == 0 and len(kept) == 10 and not changed and quiet and os.path.exists(os.path.join(top, "flat_sketch.tsv")),
          "exit %d; %d of %d .tsv files gone or changed: %s; %s" %
          (rc, len(changed), len(kept), ", ".join(changed), "no removal named" if quiet else "a removal is named"))


# ---------------------------------------------------------------- a reference whose header line holds no name
NO_NAME = "no_name"            # the index with W's header line cut to ">", under variants/


def build_without_name(bindir, work, threads):
    """The index once more, from the same genomes under the same paths, with ">" alone as the header line of W.

    W stands for a node at levels 0 and 1 and has within-group signatures only, so
    its contig is in the lines of two level sketches and of the within-group sketch.
    The genomes are copied so that the list reads as the first build's did: the leaf
    numbering follows the paths.
    """
    top = os.path.join(work, "variants", NO_NAME)
    shutil.rmtree(top, ignore_errors=True)
    shutil.copytree(os.path.join(work, "genomes"), os.path.join(top, "genomes"))
    shutil.copy(os.path.join(work, "list.txt"), top)
    path = os.path.join(top, "genomes", "W.fa")
    with open(path) as fh:
        lines = fh.readlines()
    assert lines[0].startswith(">W"), lines[0]
    with open(path, "w") as fh:
        fh.writelines([">\n"] + lines[1:])
    return run([os.path.join(bindir, "uniqsketch")] + BUILD + ["-t", str(threads), "-o", "sketch_uniq.tsv", "-f", "outdir",
                "-r", "db.tsv", "@list.txt"], top, os.path.join(top, "build.log"))


def no_name_check(work, rc):
    """INDEX: a contig without a name is "-" in the sketches, which are otherwise those of the index as built."""
    what = "built with \">\" alone as the header line of W, the five sketches are those of the index with \"-\" as the " \
           "contig of W's lines, and reachability.tsv is the same file (W keeps its within-group signatures)"
    idx, top = os.path.join(work, "idx"), os.path.join(work, "variants", NO_NAME)
    if rc != 0 or not os.path.exists(os.path.join(top, "sketch_uniq.tsv")):
        check("INDEX", "-", what, False, "uniqsketch: exit %d, or no index (--reuse of a run without one); see %s" %
              (rc, os.path.join(top, "build.log")))
        return
    sketches = ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in QUERY_FILES if f.startswith("sketch_")]
    differ, renamed = [], 0
    for name in sketches:
        want = tsv(os.path.join(idx, name))
        for r in want:
            if r[2] == "W":
                r[4] = "-"
                renamed += 1
        if tsv(os.path.join(top, name)) != want:
            differ.append(name)
    with open(os.path.join(idx, "outdir", "reachability.tsv")) as a, open(os.path.join(top, "outdir", "reachability.tsv")) as b:
        if a.read() != b.read():
            differ.append("outdir/reachability.tsv")
    check("INDEX", "-", what, not differ and renamed >= 2000, "%d of %d files differ: %s; %d lines of W" %
          (len(differ), len(sketches) + 1, ", ".join(differ), renamed))


# ---------------------------------------------------------------- INDEX: what the samples rely on
def loci(positions):
    """Number of loci: runs of signature positions less than LOCUS_GAP apart."""
    positions = sorted(positions)
    return sum(1 for i, p in enumerate(positions) if i == 0 or p - positions[i - 1] > LOCUS_GAP)


def index_checks(work, G):
    """Check the planted structures; return what the RULE stage needs from the index."""
    out = os.path.join(work, "idx", "outdir")
    # The index's format: this layout is format 1, which is a build_params.tsv without an index_format
    # line. A build that wrote one would give another file than every build before it.
    with open(os.path.join(out, "build_params.tsv")) as fh:
        named = [line.rstrip("\n") for line in fh if line.startswith("index_format\t")]
    check("INDEX", "-", "the build names no format: its build_params.tsv has no index_format line (format 1 is the file "
          "without one)", not named, "it has: %s" % "; ".join(named).replace("\t", " "))
    reach = {r[1]: r for r in tsv(os.path.join(out, "reachability.tsv"), 1)}
    status = {n: r[5] for n, r in reach.items()}
    check("INDEX", "-", "which references have signatures of their own, within-group ones only, or none",
          status == dict(W="group", X1="family", X1s="family", X3="family", SL="family", Y2="family", A2="family",
                         B2="family", X2="own", SB="own", Y1="own", A1="own", B1="own", D="own", V="own", U="own",
                         T="own", H6="own", H7="own"), str(status))
    leaf_id = {r[1]: r[0] for r in tsv(os.path.join(out, "leaves.tsv"), 1)}
    nodes = {r[1]: r for r in tsv(os.path.join(out, "tree_index.tsv"), 1)}
    want = ["cluster_L0_B2", "cluster_L0_X3", "cluster_L1_A2", "cluster_L1_B2", "cluster_L1_H7", "cluster_L1_W",
            "cluster_L1_X1", "cluster_L1_Y2", "cluster_L2_X1"]
    got = sorted(n for n in nodes if n.startswith("cluster"))
    check("INDEX", "-", "the nine nodes and their names", got == want, str(got))
    if got != want:
        return None
    check("INDEX", "-", "three nested levels over X1 (level 2 in level 1 in level 0)",
          nodes["cluster_L2_X1"][3] == nodes["cluster_L1_X1"][0] and nodes["cluster_L1_X1"][3] == nodes["cluster_L0_X3"][0])
    lvl0 = tsv(os.path.join(out, "sketch_level_0.tsv"))
    lvl1 = tsv(os.path.join(out, "sketch_level_1.tsv"))
    # Node X's level-1 signatures by carrier set, as leaf names.
    name_of = {v: k for k, v in leaf_id.items()}
    xsig = {}
    for r in lvl1:
        if r[2] == "X1":
            key = frozenset(name_of[c] for c in r[6].split(",")) if r[6] != "-" else frozenset()
            xsig[key] = xsig.get(key, 0) + 1
    shown = {",".join(sorted(k)) or "-": v for k, v in xsig.items()}
    check("INDEX", "-", "node X: node-unique signatures, and carried ones with a sibling carrier (SB), "
          "an untestable one (SL) and a pair in another lineage (Y1, Y2)",
          xsig.get(frozenset(), 0) >= 200 and xsig.get(frozenset(["SB"]), 0) >= 50 and
          xsig.get(frozenset(["SL"]), 0) >= 50 and xsig.get(frozenset(["Y1", "Y2"]), 0) >= 50, str(shown))
    anc = {(r[0], r[2]): (int(r[3]), int(r[4])) for r in tsv(os.path.join(out, "ancestor_signatures.tsv"), 1)}
    x3 = anc.get(("X3", "cluster_L1_X1"), (1, 1))
    check("INDEX", "-", "node X: X3 carries under 60 % of its signatures (the rest are private to the representative)",
          x3[1] < 0.6 * x3[0], str(x3))
    sb = anc.get(("SB", "cluster_L0_X3"), (0, 0))
    check("INDEX", "-", "lineage PP (level 0): SB carries part of its signatures, with a margin of 100 or more",
          sb[0] >= 500 and 100 <= sb[1] <= sb[0] - 250, str(sb))
    r0 = anc.get(("B2", "cluster_L0_B2"), (0, 0))
    check("INDEX", "-", "node R (level 0): A1 and A2 carry none of its signatures, B1 and B2 all",
          anc.get(("A1", "cluster_L0_B2"), (0, 1))[1] == 0 and anc.get(("A2", "cluster_L0_B2"), (0, 1))[1] == 0 and
          r0[1] == r0[0] > 50 and anc.get(("B1", "cluster_L0_B2")) == r0, str(r0))
    grp = tsv(os.path.join(out, "sketch_group.tsv"))
    wg = [r for r in grp if r[2] == "W"]
    vg = [r for r in grp if r[2] == "V"]
    check("INDEX", "-", "W: within-group signatures only, every one carried by U",
          len(wg) >= 100 and all(r[6] == leaf_id["U"] for r in wg) and reach["W"][2] == "0", "%d" % len(wg))
    check("INDEX", "-", "V: within-group signatures nobody else carries, and some U carries",
          sum(r[6] == "-" for r in vg) >= 12 and sum(r[6] == leaf_id["U"] for r in vg) >= 12, "%d" % len(vg))
    # Carrier lists of two: the second half of block Z2 is in U and in T. Counted by
    # name, so that neither carrier's place in a list (the leaf numbering) matters here.
    # An index without T (--reuse of a work directory from before the 17th genome)
    # fails the check and does not stop the run.
    lists = [set(r[6].split(",")) - set("-") for r in vg]
    leaf_u, leaf_t = leaf_id.get("U"), leaf_id.get("T")
    v_u = sum(leaf_u in c for c in lists)
    v_t = sum(leaf_t in c for c in lists)
    v_ut = sum(c == set([leaf_u, leaf_t]) for c in lists)
    check("INDEX", "-", "V: within-group signatures with two carriers (U and T) beside those U alone carries; "
          "T carries none without U", v_ut >= 12 and v_t == v_ut and v_u - v_ut >= 12,
          "%d list U, %d list T, %d list both" % (v_u, v_t, v_ut))
    for rep, node in (("W", "WV"), ("Y2", "Y")):
        a = sum(1 for r in lvl0 if r[2] == rep)
        b = sum(1 for r in lvl1 if r[2] == rep)
        check("INDEX", "-", "node %s is scored at levels 0 and 1" % node, a >= 100 and b >= 100, "%d and %d signatures" % (a, b))
    pos, sig_at = {}, {}
    for r in tsv(os.path.join(work, "idx", "sketch_uniq.tsv")):
        pos.setdefault(r[2], []).append(int(r[5]))
        sig_at.setdefault(r[2], {})[int(r[5])] = r[0]
    nloci = {n: loci(pos.get(n, [])) for n in ("SB", "Y1")}
    check("INDEX", "-", "carriers of node X: SB has its signatures at two loci, Y1 at one", nloci == dict(SB=2, Y1=1), str(nloci))
    # H6 and H7 are one sequence up to their private blocks but for one run, RUN bases in H6 and one more in H7.
    # The k-mers of either that hold the run and a base on either side of it, 74 in H6 and 73 in H7, are in no
    # other genome. 71 and 72 of them are signatures: two substitutions or more from every other k-mer, which
    # is all the build asks, and one inserted or deleted base from the relative (the samples S44 and S45 rest
    # on that). The four others have the run within two bases of an end of the k-mer, where one base more or
    # fewer in the run is one substitution: each is one substitution from a k-mer of the relative, and the
    # build's margin of two substitutions (--min-margin) leaves it out.
    run = (gen_fixture.RUN_AT, gen_fixture.RUN)
    held = {n: sum(1 for p in pos.get(n, []) if p < run[0] and p + KMER > run[0] + run[1] + more)
            for n, more in (("H6", 0), ("H7", 1))}
    away = {n: len(pos.get(n, [])) - held[n] for n in held}
    check("INDEX", "-", "H6 and H7, a pair in one node that differs by the length of one run: each has 50 signatures or "
          "more that hold the run, and 100 or more away from it",
          nodes["cluster_L1_H7"][5].count(",") == 1 and min(held.values()) >= 50 and min(away.values()) >= 100,
          "holding the run: %s; away from it: %s" % (held, away))
    # The bounds above leave room: a build that left 14 of H7's 72 signatures across the run out passed them, and
    # S44 with it, on 55 hits for 69. So the two sketches are also held to what the build selects today, to the
    # k-mer. Neither genome reaches the quota (-c1000), so the build chooses nothing there: the signatures of
    # each are all the k-mers its rule admits, and against the relative that is every k-mer two substitutions or
    # more from each k-mer of it, on either strand (the 17 other genomes are unrelated sequence and take none
    # away). They are computed here from the two sequences (run_pair), and each sketch has to hold them all,
    # each at its position, and nothing else: 670 and 671, with 71 of the 74 and 72 of the 73 that hold the run.
    # This is the one INDEX check of the index of the 19 genomes that depends on which k-mers a build selects
    # (the bounds above depend on how many hold the run and how many do not); a build that keeps signatures away
    # from k-mers one run-length step from another reference fails both, as it turns S44 and S45 around.
    kmers, far = run_pair(G)
    whole = {n: sum(1 for p in far[n] if p < run[0] and p + KMER > run[0] + RUN_BASES[n]) for n in far}
    differ = {n: sorted(p for p in set(far[n]) | set(sig_at.get(n, {}))
                        if sig_at.get(n, {}).get(p) not in (far[n].get(p), gen_reads.revcomp(far[n].get(p, ""))))
              for n in far}
    check("INDEX", "-", "H6 and H7: the signatures of each are its k-mers that are two substitutions or more from every "
          "k-mer of the other, all of them and no other k-mer; of the k-mers that hold the run they are %s" %
          " and ".join("%d of the %d of %s" % (RUN_SIGNATURES[n], KMER - RUN_BASES[n] - 1, n) for n in sorted(far)),
          not any(differ.values()) and whole == RUN_SIGNATURES,
          "; ".join("%s: %d signatures, %d such k-mers of which %d hold the run, %d positions at which the two differ%s" %
                    (n, len(sig_at.get(n, {})), len(far[n]), whole[n], len(differ[n]),
                     (" (%s)" % ",".join(map(str, differ[n][:8]))) if differ[n] else "") for n in sorted(far)))
    return dict(xsig=xsig, v_group=len(vg), v_u=v_u, v_t=v_t, w_group=len(wg), kmers=kmers, far=far)


# ---------------------------------------------------------------- the queries
def load_cases():
    cases = []
    for r in tsv(os.path.join(HERE, "expected.tsv")):
        if not r or not r[0] or r[0].startswith("#"):
            continue
        assert len(r) == 7, r
        cases.append(dict(id=r[0], index=r[1], reads=r[2].split("+"), options=[] if r[3] == "-" else r[3].split(),
                          exit=int(r[4]), rows=r[5], pins=r[6]))
    return cases


def query(bindir, work, outdir, threads, case):
    flat = case["index"].startswith(FLAT)
    name = case["index"][len(FLAT):] if flat else case["index"]
    idx = "idx" if name == "idx" else os.path.join("variants", name)
    cmd = [os.path.join(bindir, "querysketch"), "-t", str(threads)] + ([] if flat else ["--tree=" + os.path.join(idx, "outdir")]) + \
          ["--r1", os.path.join("reads", case["reads"][0])]
    if len(case["reads"]) > 1:
        cmd += ["--r2", os.path.join("reads", case["reads"][1])]
    cmd += ["--ref", os.path.join(idx, "sketch_uniq.tsv"), "--out", os.path.join(outdir, case["id"] + ".tsv")] + case["options"]
    case["rc"] = run(cmd, work, os.path.join(work, outdir, case["id"] + ".stderr"))


class Result:
    """One query's table and stderr."""
    def __init__(self, work, outdir, case):
        self.table = os.path.join(work, outdir, case["id"] + ".tsv")
        self.log = os.path.join(work, outdir, "log_" + case["id"] + ".tsv")
        with open(os.path.join(work, outdir, case["id"] + ".stderr")) as fh:
            self.err = fh.read()
        self.rows = {}
        if os.path.exists(self.table):
            for r in tsv(self.table, 1):
                self.rows[r[0]] = dict(abundance=float(r[1]), count=int(r[2]), reads=int(r[3]), sigs_hit=int(r[4]),
                                       sigs_total=int(r[5]), resolution=r[6], members=r[7])

    def kinds(self):
        return set("%s:%s%s" % (n, v["resolution"], "" if v["members"] == "-" else ":" + v["members"])
                   for n, v in self.rows.items())

    def grab(self, pattern, keys):
        m = re.search(pattern, self.err)
        return dict(zip(keys, map(int, m.groups()))) if m else {}

    def settle(self):
        return self.grab(r"(\d+) in use \((\d+) with hits, for (\d+) node\(s\)\), (\d+) set aside with their hits "
                         r"\((\d+) had hits\): (\d+) for a carrier seen or attested by its lineage, (\d+) for a carrier "
                         r"that may be present; carriers of nodes with hits: (\d+) seen or attested, (\d+) excluded on "
                         r"their own loci, (\d+) possible, (\d+) without signatures \((\d+) of them possible",
                         ["used", "used_hit", "nodes", "aside", "aside_hit", "aside_present", "aside_possible", "seen",
                          "excluded", "possible", "untestable", "untestable_possible"])

    def leaf(self):
        return self.grab(r"leaf level: (\d+) leaves in play after narrowing \((\d+) with no global signatures\), (\d+) "
                         r"more by hits on their own global signatures, (\d+) by hits on their within-group signatures "
                         r"\((\d+) of these on one read", ["narrowed", "sigless", "rescued_global", "rescued_group", "one_read"])

    def lineage_present(self):
        m = re.search(r"; (\d+) signature-less leaves treated as present carriers on coarse-level evidence", self.err)
        return int(m.group(1)) if m else None

    def group(self):
        return self.grab(r"within-group signatures: (\d+) in use for (\d+) leaves, (\d+) withheld", ["used", "leaves", "withheld"])

    def rejoined(self):
        m = re.search(r"(\d+) node\(s\) pruned at a coarser level scored on their own evidence", self.err)
        return int(m.group(1)) if m else 0

    def leaf_hits(self, name):
        """Hits on a leaf's signatures, reported or not (the per-signature log)."""
        if not os.path.exists(self.log):
            return None
        return sum(int(r[3]) for r in tsv(self.log, 1) if r[0] == name)

    def signature_hits(self, name):
        """A leaf's signatures that were hit, each with its hits (the per-signature log)."""
        if not os.path.exists(self.log):
            return {}
        return {r[2]: int(r[3]) for r in tsv(self.log, 1) if r[0] == name}

    def readers(self, name):
        """The reads behind a leaf's hits, by name (the read log)."""
        path = os.path.join(os.path.dirname(self.log), "logread_" + os.path.basename(self.table))
        if not os.path.exists(path):
            return set()
        return set(n for r in tsv(path, 1) if r[0] == name for n in r[2:] if n)


def in_use(xsig, absent):
    """Node X's level-1 signatures in use when exactly the carriers in `absent` are absent."""
    return sum(n for carriers, n in xsig.items() if carriers <= frozenset(absent))


def rule_checks(R, facts, ix):
    """Evidence that the rule each case is named for produced its rows."""
    def rule(case, what, ok, detail=""):
        check("RULE", case, what, ok, detail)

    xsig = ix["xsig"]
    s = R["S01_X2"].settle()
    rule("S01_X2", "carriers: 2 excluded on their own loci, 2 without signatures of which 1 possible; carried signatures in use were hit",
         s.get("excluded") == 2 and s.get("untestable") == 2 and s.get("untestable_possible") == 1 and s.get("used_hit", 0) > 0, str(s))
    r = R["S02_X3"]
    s = r.settle()
    rule("S02_X3", "carried signatures in use were hit; the level-0 call was dropped for the level-1 one",
         s.get("used_hit", 0) > 0 and "cluster_L0_X3\tfor cluster_L1_X1" in r.err, str(s))
    want = in_use(xsig, ["SB", "Y1", "Y2"])
    got = r.rows.get("cluster_L1_X1", {}).get("sigs_total")
    rule("S02_X3", "the row's sigs_total is the signatures in use: node-unique, plus carried with every carrier absent "
         "(SB and Y1 excluded, Y2 silent), minus those set aside for SL", got == want, "%s, expected %d" % (got, want))
    s = R["S03_X3_low"].settle()
    rule("S03_X3_low", "both carriers with signatures are possible; no carried signature is in use",
         s.get("possible") == 2 and s.get("used") == 0, str(s))
    s = R["S04_SL"].settle()
    rule("S04_SL", "carried signatures set aside for a carrier that may be present; none in use was hit",
         s.get("aside_possible", 0) > 0 and s.get("used_hit") == 0, str(s))
    s = R["S05_SB"].settle()
    rule("S05_SB", "one carrier seen; its carried signatures set aside", s.get("seen") == 1 and s.get("aside_present", 0) > 0, str(s))
    r = R["S06_SB_X3"]
    rule("S06_SB_X3", "the family row is reported beside a resolved member; the level-1 call is withheld by the breadth floor",
         "reported beside a resolved member" in r.err and re.search(r"family-level call\(s\) withheld.*\n  cluster_L1_X1\t", r.err) is not None)
    s = R["S07_Y2"].settle()
    rule("S07_Y2", "both carriers in lineage Y are attested by it, the one with signatures included (it is not put to the "
         "exclusion test); no carried signature in use was hit",
         s.get("seen") == 2 and s.get("excluded") == 0 and s.get("used_hit") == 0, str(s))
    rule("S08_A2", "one node rejoined", R["S08_A2"].rejoined() == 1)
    rule("S09_B2", "the level-0 call was dropped for the level-1 one; nothing rejoined",
         "cluster_L0_B2\tfor cluster_L1_B2" in R["S09_B2"].err and R["S09_B2"].rejoined() == 0)
    rule("S10_A1", "one leaf rescued on its global signatures", R["S10_A1"].leaf().get("rescued_global") == 1, str(R["S10_A1"].leaf()))
    rule("S11_X1", "two enclosing calls dropped", R["S11_X1"].err.count("\tfor cluster_") == 2)
    g = R["S12_W"].group()
    rule("S12_W", "within-group signatures in use", g.get("used", 0) >= 100, str(g))
    g = R["S13_W_U"].group()
    rule("S13_W_U", "within-group signatures withheld, none in use", g.get("withheld", 0) >= 100 and g.get("used") == 0, str(g))
    rule("S15_V_amplicon", "a strain call was withheld by the breadth floor", "strain call(s) withheld" in R["S15_V_amplicon"].err)
    rule("S16_PP_locus", "a family call was withheld by the breadth floor", "family-level call(s) withheld" in R["S16_PP_locus"].err)
    r = R["S17_B2_b1read"]
    rule("S17_B2_b1read", "the strain row stands on one read", r.rows.get("B1", {}).get("reads") == 1, str(r.rows.get("B1")))
    rule("S19_D_b1read2", "one leaf rescued on its global signatures", R["S19_D_b1read2"].leaf().get("rescued_global") == 1)
    ab = {n: v["abundance"] for n, v in R["S22_mix"].rows.items()}
    rule("S22_mix", "abundances within 0.03 of 0.5, 0.25, 0.125, 0.125",
         all(abs(ab.get(n, 0) - t) < 0.03 for n, t in (("X2", 0.5), ("A1", 0.25), ("U", 0.125), ("D", 0.125))), str(ab))
    rule("S23_V_grouprescue", "one leaf rescued on its within-group signatures", R["S23_V_grouprescue"].leaf().get("rescued_group") == 1)
    r = R["S26_A2_a1read"]
    rule("S26_A2_a1read", "one node rejoined; one rescue on a single read", r.leaf().get("one_read") == 1 and r.rejoined() == 1, str(r.leaf()))
    s = R["S29_X2_12x"].settle()
    rule("S29_X2_12x", "of the two carriers with signatures, one is excluded (two loci) and one is possible (one locus)",
         s.get("excluded") == 1 and s.get("possible") == 1, str(s))
    r = R["S30_W_trace"]
    g = r.group()
    rule("S30_W_trace", "within-group signatures in use; nothing rejoined; node WV has three hits at each level",
         g.get("used", 0) >= 100 and r.rejoined() == 0 and facts["w_trace_hits"] == (3, 3), "%s %s" % (g, facts["w_trace_hits"]))
    r = R["S31_X3_x2short"]
    rule("S31_X3_x2short", "X2 has exactly five hits, on one read", r.leaf_hits("X2") == 5, str(r.leaf_hits("X2")))
    r = R["S32_D_a2read"]
    rule("S32_D_a2read", "the read holds ten or more signatures of node QA; nothing rejoined",
         facts["a2_read_signatures"] >= 10 and r.rejoined() == 0, "%d signatures" % facts["a2_read_signatures"])
    rule("S33_SB_sl_low", "SL's reads hit 10 to 90 of the node's signatures beyond SB's; no family row beside SB",
         10 <= facts["sl_low_signatures"] <= 90 and "reported beside a resolved member" not in R["S33_SB_sl_low"].err,
         "%d signatures" % facts["sl_low_signatures"])
    r = R["S34_X3_sbread"]
    s = r.settle()
    rule("S34_X3_sbread", "SB is seen on its one read and what it carries is set aside",
         s.get("seen", 0) >= 1 and s.get("aside_present", 0) >= 50 and r.rows.get("SB", {}).get("reads") == 1, str(s))
    r = R["S36_D_b2read"]
    rule("S36_D_b2read", "the family row stands on one read; nothing rejoined",
         r.rows.get("cluster_L1_B2", {}).get("reads") == 1 and r.rejoined() == 0, str(r.rows.get("cluster_L1_B2")))
    r = R["S37_D_b1mates"]
    rule("S37_D_b1mates", "B1 has two reads, one per mate", r.rows.get("B1", {}).get("reads") == 2, str(r.rows.get("B1")))
    a, b = R["S38_X2_X3x3"].rows.get("X2", {}), R["S24_X2_X3"].rows.get("X2", {})
    rule("S38_X2_X3x3", "X2's own evidence is that of S24 (the extra depth is all the sibling's)",
         a.get("count") == b.get("count") and a.get("count", 0) > 0, "%s vs %s" % (a.get("count"), b.get("count")))
    r = R["S39_B1_a1read"]
    rule("S39_B1_a1read", "A1 is rescued on its global signatures, on one read",
         r.leaf().get("rescued_global") == 1 and r.leaf().get("one_read") == 1 and r.rows.get("A1", {}).get("reads") == 1, str(r.leaf()))
    r = R["S40_D_b1read_qbread"]
    rule("S40_D_b1read_qbread", "B1 stands on one read, was kept by the narrowing (no rescue), and nothing rejoined",
         r.rows.get("B1", {}).get("reads") == 1 and r.leaf().get("rescued_global") == 0 and r.rejoined() == 0, str(r.leaf()))
    # Within-group signatures with two carriers: one carrier present withholds a
    # signature, whichever of the two it is and wherever it stands in the list. W is
    # in play beside V (their node is hit and W has no other signatures), and every
    # signature of W lists U. The numbers are those of the index in hand.
    g0, g1, g2 = R["S41_V"].group(), R["S42_V_T"].group(), R["S43_V_U"].group()
    v0, v1, v2 = (R[c].rows.get("V", {}).get("sigs_total") for c in ("S41_V", "S42_V_T", "S43_V_U"))
    both = ix["v_group"] + ix["w_group"]
    rule("S41_V", "no within-group signature is withheld: V's and W's are all in use",
         g0.get("withheld") == 0 and g0.get("used") == both, "%s; %d of V, %d of W" % (g0, ix["v_group"], ix["w_group"]))
    rule("S42_V_T", "withheld: V's signatures that list T, and no other; V's row has that many signatures fewer than in S41",
         g1.get("withheld") == ix["v_t"] and g1.get("used") == both - ix["v_t"] and v0 is not None and v1 == v0 - ix["v_t"],
         "%s; sigs_total %s vs %s; %d of V list T" % (g1, v1, v0, ix["v_t"]))
    rule("S43_V_U", "withheld: V's signatures that list U, alone or beside T, and W's; V's row has as many signatures "
         "fewer than in S41 as list U",
         g2.get("withheld") == ix["v_u"] + ix["w_group"] and g2.get("used") == ix["v_group"] - ix["v_u"] and
         v0 is not None and v2 == v0 - ix["v_u"],
         "%s; sigs_total %s vs %s; %d of V list U, %d of W" % (g2, v2, v0, ix["v_u"], ix["w_group"]))
    # Flat queries: the leaf sketch without --tree, and the --cluster sketch.
    r = R["F_breadth_S15"]
    rule("F_breadth_S15", "one call is withheld by the flat breadth floor, V's, and named on stderr with its 60 reads",
         "1 call(s) withheld, hits confined to a few signatures (breadth below 0.5; --breadth=0 to report them)" in r.err and
         re.search(r"\n  V\tcount \d+\treads 60\tsigs_hit \d+/\d+\tbreadth 0\.0", r.err) is not None,
         " | ".join(line.strip() for line in r.err.splitlines() if "withheld" in line or line.startswith("  ")) or "nothing withheld")
    v = R["F_breadth0_S15"].rows.get("V", {})
    rule("F_breadth0_S15", "V's row is the withheld call: 60 reads on under a tenth of its signatures; nothing is withheld",
         v.get("reads") == 60 and 0 < v.get("sigs_hit", 0) < 0.1 * v.get("sigs_total", 0) and
         "withheld" not in R["F_breadth0_S15"].err, str(v))
    ab = {n: v["abundance"] for n, v in R["F_mix_S22"].rows.items()}
    rule("F_mix_S22", "abundances within 0.03 of 0.5, 0.25, 0.125, 0.125",
         all(abs(ab.get(n, 0) - t) < 0.03 for n, t in (("X2", 0.5), ("A1", 0.25), ("U", 0.125), ("D", 0.125))), str(ab))
    y = R["C_member_S07"].rows.get("Y1", {})
    rule("C_member_S07", "Y2's reads hit the signatures of Y1 that Y2 carries: more than half of them and not all",
         0.5 * y.get("sigs_total", 0) < y.get("sigs_hit", 0) < y.get("sigs_total", 0), str(y))
    a, b = R["V_dup_line_S09"].rows.get("cluster_L1_B2", {}), R["S09_B2"].rows.get("cluster_L1_B2", {})
    rule("V_dup_line_S09", "sigs_total is that of the index as built: the added line is not one of the node's signatures; "
         "hits and reads are the same",
         a.get("sigs_total", 0) == b.get("sigs_total", -1) and a.get("count") == b.get("count") and a.get("reads") == b.get("reads"),
         "%s vs %s" % (a, b))
    # The same at level 0, where the node's call is dropped for the level-1 one and named on stderr with its numbers.
    def dropped(r):
        m = re.search(r"\n  cluster_L0_B2\tfor cluster_L1_B2\tcount (\d+)\treads (\d+)\tsigs_hit (\d+)/(\d+)\t", r.err)
        return m.groups() if m else None

    a, b = dropped(R["V_dup_line_S09"]), dropped(R["S09_B2"])
    rule("V_dup_line_S09", "the level-0 call that is dropped for the level-1 one has the hits, reads and signatures of the "
         "index as built: the line added to the level-0 sketch is not one of its node's signatures either",
         a is not None and a == b, "count, reads, sigs_hit, sigs_total: %s vs %s" % (a, b))
    # In the leaf sketch a k-mer under two leaves is a signature of both, as it was: the second leaf has it among its
    # signatures and no hit can be counted on it.
    a, b = R["V_dup_line_S10"].rows.get("A1", {}), R["S10_A1"].rows.get("A1", {})
    rule("V_dup_line_S10", "A1's sigs_total is one more than in the index as built: the line added to the leaf sketch is one "
         "of its signatures; hits, reads and sigs_hit are the same",
         a.get("sigs_total", 0) == b.get("sigs_total", -1) + 1 and
         all(a.get(c) == b.get(c) and a.get(c) is not None for c in ("count", "reads", "sigs_hit")), "%s vs %s" % (a, b))
    for case, text in (("V_no_ancestor_S16", "has no ancestor_signatures.tsv"), ("V_no_params_S19", "predates build_params.tsv"),
                       ("V_margin1_S19", "built without a strict margin"), ("V_no_group_S12", "has no within-group signatures"),
                       ("V_no_leaves_S02", "unnamed and kept in play"), ("V_short_leaves_S12", "is not the leaf sketch of the tree index"),
                       ("V_largest_rep_S16", "largest member as node representative"), ("V_other_bf_S12", "Bloom filter"),
                       ("V_no_tree_S12", "tree index file not found"), ("O_solid_empty", "insufficient k-mer content")):
        rule(case, "stderr says: %s" % text, text in R[case].err)
    # build_params.tsv with CRLF line endings is read as the file the build wrote: the notes on the
    # index that come from it are those of the index as built, the strict margin among them and
    # nothing on the node representative or the Bloom filter. With the carriage return left in the
    # values there were three notes, on a margin that is not strict, the largest member as
    # representative and another Bloom filter.
    def notes(r):
        return [line for line in r.err.splitlines() if line.startswith("Tree query: index")]

    for case, plain in (("V_crlf_params_S19", "S19_D_b1read2"), ("V_crlf_params_S16", "S16_PP_locus")):
        said = notes(R[case])
        rule(case, "stderr has the notes on the index that the index as built has: the strict margin, nothing on the node "
             "representative or the Bloom filter", said == notes(R[plain]) and
             any("single-read calls are reported" in line for line in said) and
             not any("largest member" in line or "Bloom filter" in line for line in R[case].err.splitlines()),
             "; ".join(said)[:400])
    # The index's format (build_params.tsv, index_format). A format this querysketch does not read is
    # refused before any file of the index directory is looked for, tree_index.tsv among them, and
    # whatever the options say: with --rcutoff, which sets what the query takes from that file, too.
    # In a file with CRLF line endings the line is read as its number. These queries print nothing
    # else, so the one line is their whole output: it is `begins` after the file's name and holds
    # `holds`, or is `begins` and no more where no `holds` is given.
    def refused(case, variant, what, begins, holds=None):
        r = R[case]
        said = r.err.splitlines()
        named = "Error: %s: %s" % (os.path.join("variants", variant, "outdir", "build_params.tsv"), begins)
        ok = len(said) == 1 and (said[0] == named if holds is None else said[0].startswith(named) and holds in said[0])
        rule(case, what + "; no table is written", ok and not os.path.exists(r.table),
             "%d line(s): %s" % (len(said), r.err[:300].strip()))

    for case, variant in (("V_format2_S19", "format2"), ("V_format2_rcutoff_S19", "format2"),
                          ("V_format2_no_tree_S19", "format2_no_tree"), ("V_format2_crlf_S19", "format2_crlf")):
        refused(case, variant, "the one line the query prints names build_params.tsv, the value 2 and the highest format "
                "read, 1", "index_format 2: ", "reads index formats up to 1")
    for case in ("V_format1_S19", "V_format1_crlf_S19"):
        rule(case, "the file is read as it was: stderr says the index was built with a strict margin",
             "single-read calls are reported" in R[case].err)
    # A build_params.tsv that is there and cannot be read is refused too, with the system's reason:
    # one that opens and gives no byte (a directory), and one that does not open (a link to nothing).
    needed = "; the index's format is read from it"
    refused("V_params_dir_S19", "params_dir", "the one line the query prints names build_params.tsv and says why it "
            "cannot be read", "the file cannot be read to its end (%s)%s" % (os.strerror(errno.EISDIR), needed))
    refused("V_params_link_S19", "params_link", "the one line the query prints names build_params.tsv and says why it "
            "cannot be opened", "the file is there and cannot be opened (%s)%s" % (os.strerror(errno.ENOENT), needed))
    rule("V_no_carriers_S02", "no settlement without the carriers column", "carried node signatures" not in R["V_no_carriers_S02"].err)
    rule("V_no_level0_S08", "nothing rejoined", R["V_no_level0_S08"].rejoined() == 0)


# ---------------------------------------------------------------- reads with a run-length error
# Cases S44 to S49: reads of H6 and H7 in which some reads have one base more or one base fewer than the genome
# (gen_reads.run_length_samples). The query takes the k-mers of a read as they are, so what such a read does is
# decided by the index: a k-mer that an error makes is a hit when a reference holds it as a signature, and
# nothing otherwise. S44 and S45 record what that gives today, a strain row of the relative that is not in the
# sample; a build that keeps signatures away from k-mers one run-length step from another reference is expected
# to turn those two lines of expected.tsv and their two checks here around, and with them the INDEX check that
# holds the signatures of H6 and H7 to the k-mer (index_checks). The four other cases, and the first four checks
# of every case, hold whatever leaf signatures the index selects: the first two take the signatures from the leaf
# sketch and from the query's own log, and the other two, that the reads named for an error are in the sample
# and hold it, and that they are the reads the case says and the only ones with an error, read no index file.
RUN_BASES = {"H6": gen_fixture.RUN, "H7": gen_fixture.RUN + 1}      # the bases of the run in either genome
# What the build selects today, in figures: of the k-mers of either genome that hold the run and a base on either
# side of it (74 and 73), the ones that are signatures (index_checks says which); and of the 70 k-mers of the
# relative that the one read of S44 and of S45 holds across the run, the ones that are hits (the S44 line of
# expected.tsv says which).
RUN_SIGNATURES = {"H6": 71, "H7": 72}
KNOWN_HITS = 69
# What a build with --run-margin=gen_fixture.RUN_MARGIN selects, in figures: the leaf signatures of either genome,
# which are the 670 and 671 of the index less the RUN_SIGNATURES above (cli_run_margin_pair says why, and holds
# the one build of the test that has the option and the two genomes to them).
RUN_MARGIN_SIGNATURES = {"H6": 599, "H7": 599}
# case, the genome sequenced, its relative, the bases of the run in the reads named for an error
RUN_CASES = [("S44_H6_T7", "H6", "H7", RUN_BASES["H6"] + 1), ("S45_H7_T6", "H7", "H6", RUN_BASES["H7"] - 1),
             ("S46_H6_T5", "H6", "H7", RUN_BASES["H6"] - 1), ("S47_H7_T8", "H7", "H6", RUN_BASES["H7"] + 1),
             ("S48_H6_beside", "H6", "H7", RUN_BASES["H6"]), ("S49_H7_T8_D", "H7", "H6", RUN_BASES["H7"] + 1)]
RUN_BESIDE = {"S49_H7_T8_D": ("D", 1)}      # case -> the genome whose reads stand beside the others, and their depth


def far_from(kmer, others):
    """Whether a k-mer is two substitutions or more from every k-mer of a set, and so not in it."""
    return kmer not in others and not any(kmer[:i] + b + kmer[i + 1:] in others
                                          for i in range(len(kmer)) for b in "ACGT" if b != kmer[i])


def run_pair(G):
    """H6 and H7 from their sequences: the k-mers of each on either strand, and those of them, as {position: k-mer},
    that are two substitutions or more from every k-mer of the other on either strand."""
    kmers = {}
    for n in RUN_BASES:
        fwd = set(G[n][i:i + KMER] for i in range(len(G[n]) - KMER + 1))
        kmers[n] = fwd | set(gen_reads.revcomp(k) for k in fwd)
    far = {n: {p: G[n][p:p + KMER] for p in range(len(G[n]) - KMER + 1) if far_from(G[n][p:p + KMER], kmers[other])}
           for n, other in (("H6", "H7"), ("H7", "H6"))}
    return kmers, far


def one_base_off(seq, least):
    """The k-mers, on either strand, that a read of a sequence shows after one base gained or lost in a single-base
    run of `least` bases or more: every such run of the sequence made one base longer and one base shorter, and
    each k-mer of the sequence so edited that holds a base of the run. Some of them are k-mers of the sequence as
    it stands: those that begin or end in the run, unless it is the whole of a lengthened run that they begin or
    end with."""
    shown = set()
    for m in re.finditer(r"(.)\1{%d,}" % (least - 1), seq):
        before, behind = seq[max(0, m.start() - KMER + 1):m.start()], seq[m.end():m.end() + KMER - 1]
        for bases in (len(m.group(0)) + 1, len(m.group(0)) - 1):
            edited = before + m.group(1) * bases + behind
            shown.update(edited[i:i + KMER] for i in range(len(edited) - KMER + 1))
    return shown | set(gen_reads.revcomp(k) for k in shown)


def runs(seq):
    """A sequence as its single-base runs, (base, length) one after the other."""
    return [(m.group(1), len(m.group(0))) for m in re.finditer(r"(.)\1*", seq)]


def one_lone_base_more(a, b):
    """Whether the runs a are the runs b with one run more among them, of a single base: no other run is longer,
    shorter, joined to its neighbour or cut in two."""
    i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), len(b))
    return len(a) == len(b) + 1 and a[i][1] == 1 and a[i + 1:] == b[i:]


def fastq(path):
    """The reads of a FASTQ file that gen_reads wrote, as (name, sequence)."""
    with open(path) as fh:
        lines = fh.read().split("\n")
    return [(lines[i][1:], lines[i + 1]) for i in range(0, len(lines) - 3, 4)]


def places(reads, signatures):
    """What the read pass counts for a set of signatures in a sample: per signature, the places where a read holds
    it, on either strand; and the names of the reads that hold any."""
    form = {}
    for sig in signatures:
        form[sig] = form[gen_reads.revcomp(sig)] = sig
    count, holders = dict.fromkeys(signatures, 0), set()
    for name, read in reads:
        for i in range(len(read) - KMER + 1):
            sig = form.get(read[i:i + KMER])
            if sig is not None:
                count[sig] += 1
                holders.add(name)
    return count, holders


def run_length_checks(work, R, facts, G, ix):
    """RULE: what reads with one base more or fewer in or beside a run did (cases S44 to S49)."""
    leaf = {}                           # reference -> its leaf signatures, each with its position
    for r in tsv(os.path.join(work, "idx", "sketch_uniq.tsv")):
        leaf.setdefault(r[2], {})[r[0]] = int(r[5])
    # the references that have within-group signatures
    within = set(r[2] for r in tsv(os.path.join(work, "idx", "outdir", "sketch_group.tsv")))
    misread = facts.get("misread", {})
    held = ix["kmers"]                  # H6, H7 -> the k-mers of the genome, on either strand
    run_at = gen_fixture.RUN_AT
    flank, length = gen_reads.FLANK, gen_reads.READ
    counted, sample = {}, {}            # case -> reference -> the hits its reads hold for it; case -> its reads by name
    for case, own, relative, bases in RUN_CASES:
        r = R[case]
        reads = fastq(os.path.join(work, "reads", case + ".fq"))
        # Every row: its hits are the places where a read holds one of its signatures, the leaf's own and any
        # within-group one the query admitted, and its reads, in the table and in the read log, are the reads
        # that hold one.
        wrong, counted[case] = [], {}
        for name, row in sorted(r.rows.items()):
            logged = r.signature_hits(name)
            want, holders = places(reads, set(leaf.get(name, {})) | set(logged))
            counted[case][name] = sum(want.values())
            if logged != {sig: n for sig, n in want.items() if n} or row["count"] != sum(want.values()) or \
                    row["sigs_hit"] != sum(1 for n in want.values() if n) or row["reads"] != len(holders) or \
                    r.readers(name) != holders:
                wrong.append("%s: %d hits on %d signatures from %d reads in the table (%d reads in the read log), %d on %d "
                             "from %d in the reads" % (name, row["count"], row["sigs_hit"], row["reads"], len(r.readers(name)),
                                                       sum(want.values()), sum(1 for n in want.values() if n), len(holders)))
        check("RULE", case, "the hits of every row are the places where a read holds one of its signatures, signature "
              "for signature, and its reads, in the table and in the read log, the reads that hold one",
              bool(r.rows) and not wrong, "; ".join(wrong) or "no row")
        # Every row: the signatures it is given in all, and its abundance. None of these leaves has a within-group
        # signature, so a row's signatures are the lines of its leaf in the leaf sketch; and its abundance is its
        # hits per signature over the sum of the rows', with the hits as they are counted above and the
        # signatures as the sketch has them. A row of one read is a row like the others in both.
        density = {name: counted[case][name] / float(len(leaf[name])) for name in r.rows if leaf.get(name)}
        total = sum(density.values()) or 1.0
        wrong = ["%s: %d signatures and abundance %s in the table, %d lines in the leaf sketch%s and abundance %.6f from "
                 "the reads" % (name, row["sigs_total"], row["abundance"], len(leaf.get(name, {})),
                                " (and within-group signatures)" if name in within else "", density.get(name, 0) / total)
                 for name, row in sorted(r.rows.items())
                 if name in within or row["sigs_total"] != len(leaf.get(name, {})) or
                 abs(row["abundance"] - density.get(name, 0) / total) >= 2e-6]
        check("RULE", case, "the signatures of every row are the lines its leaf has in the leaf sketch, and its abundance "
              "is its hits per signature over the sum of the rows', from the hits that the reads hold",
              bool(r.rows) and not wrong, "; ".join(wrong) or "no row")
        # The reads named for an error are in the file the query was given and hold that error: the run with the
        # number of bases the case is named for, between the two bases the genome has on either side of it, and
        # k-mers that the genome sequenced does not have. Where the run is one base off towards the relative's
        # length (S44, S45) every such k-mer is a k-mer of the relative, and in the other cases none is. Without
        # this the cases S46 to S49 hold for reads that have no error at all.
        behind = run_at + RUN_BASES[own]
        with_run = G[own][run_at - 2:run_at] + gen_fixture.RUN_BASE * bases + G[own][behind:behind + 2]
        towards, by_name, found = bases == RUN_BASES[relative], dict(reads), []
        for name in misread.get(case, []):
            read = by_name.get(name, "")
            strange = [read[i:i + KMER] for i in range(len(read) - KMER + 1) if read[i:i + KMER] not in held[own]]
            found.append((name, name in by_name, with_run in read or with_run in gen_reads.revcomp(read), len(strange),
                          sum(1 for k in strange if k in held[relative])))
        check("RULE", case, "the reads named for an error hold it: the run with %d bases, and ten k-mers or more that %s "
              "does not have, %s of them a k-mer of %s" % (bases, own, "every one" if towards else "none", relative),
              bool(found) and all(there and has_run and n >= 10 and theirs == (n if towards else 0)
                                  for _, there, has_run, n, theirs in found),
              "; ".join("%s: %s, the run with %d bases %s, %d k-mers that %s does not have, %d of them in %s" %
                        (name, "in the sample" if there else "not in the sample", bases, "held" if has_run else "not held",
                         n, own, theirs, relative) for name, there, has_run, n, theirs in found) or "no read is named")
        # The reads with an error are the ones the case says, and no other read has one. A read of the tile
        # holds the run with room for an error when it has 2 FLANK bases or more of the genome before the run
        # and 2 FLANK + 2 or more behind the run's first RUN bases: that is FLANK bases beyond everything a case
        # changes, in either genome. S44 and S45 change one of these reads, the one that has the run nearest its
        # middle, and the other cases every third of them in the order of their places, so that two reads in
        # three across the run are reads of the genome. Every read that is not named is the read of the tile
        # under its name, 150 bases of its genome as they stand (in S49 the reads of D as well), and the tile's
        # read is there for every number but those of the reads named. In S48 the change is one base that
        # stands alone, put in or taken out: the read has the runs of the genome there but for one run of a
        # single base, so that no run of the read is longer or shorter than the genome's. Without this check
        # the cases hold when every read across the run has the error, when another read has it than the one
        # with the run in its middle, and when the base put in beside the run makes a run there longer.
        begin = gen_reads.starts(len(G[own]), 20)
        room = [i for i, b in enumerate(begin) if b + 2 * flank <= run_at and run_at + gen_fixture.RUN + 2 * flank + 2 <= b + length]
        middle = min(room or [0], key=lambda i: abs(2 * begin[i] + length - 2 * run_at - RUN_BASES[own]))
        chosen = [middle] if towards else room[::3]
        tiled = dict(gen_reads.tile(own, G[own], 20))
        if case in RUN_BESIDE:
            tiled.update(gen_reads.tile(RUN_BESIDE[case][0], G[RUN_BESIDE[case][0]], RUN_BESIDE[case][1]))
        named = misread.get(case, [])
        number = {name: int(name.split("_")[1]) for name in named}
        changed = sorted(name for name, read in reads if name not in number and tiled.get(name) != read)
        missing = sorted(set(tiled) - set(by_name) - set("%s_%d" % (own, i) for i in number.values()))
        beside, alone = bases == RUN_BASES[own], True       # beside the run: the base put in or taken out stands alone
        for name in named if beside else []:
            start, read = begin[number[name]], by_name.get(name, "")
            seen = runs(gen_reads.revcomp(read) if number[name] % 2 else read)
            alone = alone and (one_lone_base_more(seen, runs(G[own][start:start + length - 1])) or
                               one_lone_base_more(runs(G[own][start:start + length + 1]), seen))
        check("RULE", case, "%s the %d reads that hold the run with room for an error%s, and every other read is as its "
              "genome has it" % ("one read is named for an error, the one with the run nearest its middle among" if towards
                                 else "the reads named for an error are every third of", len(room),
                                 ", each with one base that stands alone put in or taken out" if beside else ""),
              bool(room) and [number[name] for name in named] == chosen and all(name in by_name for name in named) and
              len(reads) == len(by_name) == len(tiled) and not changed and not missing and alone,
              "named: %s; expected the reads %s; %d reads in the sample for %d of the tile, %d of them neither named nor as "
              "the genome has them%s, %d of the tile's missing%s%s" %
              (",".join(named) or "none", ",".join(map(str, chosen)), len(reads), len(tiled), len(changed),
               " (%s)" % ",".join(changed[:5]) if changed else "", len(missing), " (%s)" % ",".join(missing[:5]) if missing else "",
               "" if alone else "; a change that is not one base standing alone"))
        sample[case] = by_name

    # The hazard, as it is today. One read with the run one base off towards the relative's length is the whole
    # of the relative's row: the hits are that read's, one on each of its k-mers that the build takes as a
    # signature of the relative, which are the k-mers of the relative two substitutions or more from every k-mer
    # of the genome sequenced (index_checks holds the sketch to them): 69 of the read's 70, all across the run.
    for case, own, relative, run in RUN_CASES[:2]:
        r, one = R[case], misread.get(case, [])
        row, hit = r.rows.get(relative, {}), r.signature_hits(relative)
        at = [leaf.get(relative, {}).get(sig, -KMER) for sig in hit]
        holds = [p < gen_fixture.RUN_AT and p + KMER > gen_fixture.RUN_AT + run for p in at]
        read = sample[case].get(one[0], "") if one else ""
        theirs = set(ix["far"][relative].values())
        mine = [read[i:i + KMER] for i in range(len(read) - KMER + 1)]
        taken = sum(1 for k in mine if k in theirs or gen_reads.revcomp(k) in theirs)
        check("RULE", case, "KNOWN: %s's row stands on the one read of %s that has the run with %d bases: %d hits, one on "
              "each k-mer of the read that is a k-mer of %s two substitutions or more from every k-mer of %s, and every "
              "signature hit holds the run" % (relative, own, run, KNOWN_HITS, relative, own),
              len(one) == 1 and r.readers(relative) == set(one) and row.get("reads") == 1 and
              row.get("count") == taken == KNOWN_HITS and len(hit) == row.get("count") and all(holds),
              "%s; read(s) %s; %d of %d signatures hit hold the run; %d of the %d k-mers of the read named are such k-mers of %s" %
              (row, ",".join(sorted(r.readers(relative))) or "none", sum(holds), len(hit), taken, len(mine), relative))

    # Away from the relative's length, and beside the run: no signature of the relative is hit, by any read.
    for case, own, relative, what in (("S46_H6_T5", "H6", "H7", "the run one base short"),
                                      ("S47_H7_T8", "H7", "H6", "the run one base long"),
                                      ("S48_H6_beside", "H6", "H7", "a base more or a base fewer beside the run")):
        r, with_error = R[case], misread.get(case, [])
        check("RULE", case, "%d reads of %s have %s, and no read hits a signature of %s" % (len(with_error), own, what, relative),
              len(with_error) >= 3 and r.leaf_hits(relative) == 0 and r.leaf_hits(own) == r.rows.get(own, {}).get("count", -1),
              "%s hits on %s; %s on %s" % (r.leaf_hits(relative), relative, r.leaf_hits(own), own))

    # Abundance: each row's hits per signature over their sum, from the hits counted in the reads; and what
    # coverage says, 20x of H7 to 1x of D, which is 0.952 and 0.048. H7 has 0.948. Without the errors the same
    # reads give 0.950, and not 0.952, because the signatures in the last bases of H7 are held by fewer reads than
    # the others; the five reads with the run one base long take the other 0.002. D has a read every 150 bases,
    # which hits about half of its signatures once each: its hits per signature (0.47) are not its hits per
    # signature hit (1), and an abundance taken from the second puts H7 at 0.90 and D at 0.10.
    r = R["S49_H7_T8_D"]
    density = {n: counted["S49_H7_T8_D"].get(n, 0) / float(v["sigs_total"]) for n, v in r.rows.items() if v["sigs_total"]}
    total = sum(density.values()) or 1.0
    ab = {n: v["abundance"] for n, v in r.rows.items()}
    part = {n: (v["sigs_hit"], v["sigs_total"]) for n, v in r.rows.items()}
    d_hit, d_all = part.get("D", (0, 0))
    check("RULE", "S49_H7_T8_D", "abundances are the hits per signature that the reads hold, over their sum, and within "
          "0.03 of 20/21 and 1/21, with fewer than two thirds of D's signatures hit",
          set(ab) == set(["H7", "D"]) and all(abs(ab[n] - density.get(n, 0) / total) < 2e-6 for n in ab) and
          abs(ab.get("H7", 0) - 20 / 21.0) < 0.03 and abs(ab.get("D", 0) - 1 / 21.0) < 0.03 and 0 < 3 * d_hit < 2 * d_all,
          "%s; from the reads %s; signatures hit of all %s" % (ab, {n: round(d / total, 6) for n, d in density.items()}, part))


# ---------------------------------------------------------------- within-group lines added to the index
# Cases G_*: copies of the index whose within-group sketch has one line more, for what the
# load does with a within-group signature before a read is seen. The fixture's genomes
# give the build no such line, so the index as built cannot show it.
GROUP_DUP = "group_dup"         # the added line repeats a leaf signature of its leaf
GROUP_FAR = "group_locus_far"   # the added line gives Y1 a signature 501 bases after its last one
GROUP_NEAR = "group_locus_near"         # 500 bases after it
GROUP_CONTIG = "group_locus_contig"     # at its position, on another contig
GROUP_DROPPED = "group_locus_dropped"   # 501 bases after it, the k-mer being a leaf signature of Y1
GROUP_TWICE = "group_twice"             # the added line is W's middle within-group line once more
GROUP_THRICE = "group_thrice"           # that line twice more, and before W's lines once under leaf D
GROUP_DROPPED_OWN = "group_dropped_own" # the added line gives SL, which has no signature, a leaf signature of X2
GROUP_AMBIGUOUS = "group_ambiguous"     # the added line gives Y1 a signature that X2's reads hit and that lists X2 as a carrier
GROUP_SEEN = "group_seen"               # the same line without a carrier
FAR_CARRIERS = "far_carriers"           # carrier lists that name, beside their leaves, numbers no leaf of the tree has


def leaf_rows(work, name):
    """The leaf sketch's rows of one reference, in file order."""
    return [r for r in tsv(os.path.join(work, "idx", "sketch_uniq.tsv")) if r[2] == name]


def group_line_variants(work):
    """Copies of the index with one line added to sketch_group.tsv, made anew on every run, also with --reuse."""
    idx = os.path.join(work, "idx")

    def mk(name, line, first=None):
        top = os.path.join(work, "variants", name)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(os.path.join(top, "outdir"))
        shutil.copy(os.path.join(idx, "sketch_uniq.tsv"), top)
        for f in QUERY_FILES:
            shutil.copy(os.path.join(idx, "outdir", f), os.path.join(top, "outdir"))
        path = os.path.join(top, "outdir", "sketch_group.tsv")
        if first:                   # a line before the others
            with open(path) as fh:
                text = fh.read()
            with open(path, "w") as fh:
                fh.write("\t".join(first) + "\n" + text)
        with open(path, "a") as fh:
            fh.write("".join("\t".join(row) + "\n" for row in (line if isinstance(line[0], list) else [line])))
        return top

    # X2's middle leaf signature once more, as a within-group signature of X2. The load
    # drops a within-group signature that repeats a leaf signature: left in, the k-mer
    # would be two entries of the query index and every hit on it would count twice.
    x2 = leaf_rows(work, "X2")
    if x2:                      # none: not the fixture's index, which index_checks reports
        mk(GROUP_DUP, x2[len(x2) // 2][:6] + ["-", "cluster_L1_X1"])

    # A within-group signature of W a second time. The k-mer is two entries of the query index, each with its
    # hits, and is admitted for W once, at its first line: admitted twice, it would count twice.
    wg = [r for r in tsv(os.path.join(idx, "outdir", "sketch_group.tsv")) if r[2] == "W"]
    if wg:
        mk(GROUP_TWICE, wg[len(wg) // 2])
    # The same k-mer on four lines: first under leaf D, which W's reads do not put in play, then W's own line,
    # then W's line twice more. The k-mer is admitted once, for W, at the first of its lines that can be: the
    # mark is the k-mer's (its first line's), so that the lines after the one admitted find it. Kept under the
    # line that was admitted, a third line of the k-mer would not see the mark and would count again.
    d = [r for r in tsv(os.path.join(idx, "outdir", "leaves.tsv"), 1) if r[1] == "D"]
    if wg and d:
        mid = wg[len(wg) // 2]
        mk(GROUP_THRICE, [mid, mid], first=[mid[0], d[0][0], "D"] + mid[3:])

    # SL has no signature of any kind, which makes it a carrier that cannot be seen or excluded (S01). A
    # within-group line of SL whose k-mer is a leaf signature of X2 is dropped at the load and gives SL none.
    sl = [r[0] for r in tsv(os.path.join(idx, "outdir", "leaves.tsv"), 1) if r[1] == "SL"]
    if x2 and sl:
        mk(GROUP_DROPPED_OWN, [x2[0][0], sl[0], "SL", x2[0][3], "SL_synthetic", "0", "-", "cluster_L0_X3"])

    # One within-group signature for Y1, an 81-mer no genome holds, beside its leaf
    # signatures, which are one locus (index_checks). Y1 carries signatures of node X and
    # is put to the exclusion test on the loci of its own signatures, the within-group
    # ones included: at 12x (S29) it may be present with one locus and is excluded with
    # two. A second locus begins more than LOCUS_GAP bases after the last signature of a
    # contig, or on another contig. A within-group signature that the load drops, here a
    # leaf signature of Y1 again, has no place among them wherever its line puts it.
    y1 = leaf_rows(work, "Y1")
    if not y1:
        return
    contig, last = y1[0][4], max(int(r[5]) for r in y1)
    absent = gen_fixture.rand_dna(81, 4242)

    # A within-group signature of Y1 that X2's reads hit: an 81-mer of the core X2 shares with its node, which no
    # sketch of the index holds, 500 bases after Y1's last leaf signature, so that Y1's signatures stay one locus.
    # Y1 carries signatures of node X and has no hit on its leaf signatures in a sample of X2. A hit on a
    # within-group signature says that its leaf or one of its carriers is there: with X2, which is there, as the
    # carrier, Y1 is not seen and stays the carrier that may be present (S29); with no carrier, Y1 is seen.
    held = set()
    for f in ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in QUERY_FILES if f.startswith("sketch_")]:
        held.update(r[0] for r in tsv(os.path.join(idx, f)))
    genome = gen_fixture.build()[1]["X2"]
    core = next((genome[p:p + 81] for p in range(20000, 21000)
                 if genome[p:p + 81] not in held and gen_reads.revcomp(genome[p:p + 81]) not in held), None)
    x2 = [r[0] for r in tsv(os.path.join(idx, "outdir", "leaves.tsv"), 1) if r[1] == "X2"]
    if core and x2:
        for name, carriers in ((GROUP_AMBIGUOUS, x2[0]), (GROUP_SEEN, "-")):
            mk(name, [core, y1[0][1], "Y1", y1[0][3], contig, str(last + LOCUS_GAP), carriers, "cluster_L1_Y2"])

    # Carrier lists that name numbers no leaf of the tree has, the largest a list can hold and the first beyond
    # the leaves, behind the carriers they have: in the level-1 sketch, every list of node X's carried
    # signatures; in the within-group sketch, every list of W's signatures. Such a number is no leaf, cannot be
    # present and blocks nothing. (The largest comes first: asked for among the leaves, it is far outside what
    # the query holds for them, where the first beyond them is one element past it.)
    top = os.path.join(work, "variants", FAR_CARRIERS)
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(os.path.join(top, "outdir"))
    shutil.copy(os.path.join(idx, "sketch_uniq.tsv"), top)
    for f in QUERY_FILES:
        shutil.copy(os.path.join(idx, "outdir", f), os.path.join(top, "outdir"))
    leaves = len(tsv(os.path.join(idx, "outdir", "leaves.tsv"), 1))
    for f, name in (("sketch_level_1.tsv", "X1"), ("sketch_group.tsv", "W")):
        rows = tsv(os.path.join(top, "outdir", f))
        for r in rows:
            if r[2] == name and len(r) > 6 and r[6] != "-":
                r[6] = "%s,4294967295,%d" % (r[6], leaves)
        with open(os.path.join(top, "outdir", f), "w") as fh:
            fh.write("".join("\t".join(r) + "\n" for r in rows))
    for name, kmer, where, pos in ((GROUP_FAR, absent, contig, last + LOCUS_GAP + 1), (GROUP_NEAR, absent, contig, last + LOCUS_GAP),
                                   (GROUP_CONTIG, absent, contig + "_2", last), (GROUP_DROPPED, y1[0][0], contig, last + LOCUS_GAP + 1)):
        mk(name, [kmer, y1[0][1], "Y1", y1[0][3], where, str(pos), "-", "cluster_L1_Y2"])


def group_line_checks(work, R):
    """RULE: what the added within-group lines did (cases G_*)."""
    x2 = leaf_rows(work, "X2")
    sig = x2[len(x2) // 2][0] if x2 else None

    def hits(case):
        return [int(r[3]) for r in tsv(R[case].log, 1) if r[0] == "X2" and r[2] == sig] if os.path.exists(R[case].log) else []

    a, b = hits("G_dup_S01"), hits("S01_X2")
    check("RULE", "G_dup_S01", "the repeated signature was hit, and the log has it once with the hits it has on the index as built",
          len(a) == 1 and a == b and a[0] > 0, "hits %s, on the index as built %s" % (a, b))

    wg = [r for r in tsv(os.path.join(work, "idx", "outdir", "sketch_group.tsv")) if r[2] == "W"]
    twice = wg[len(wg) // 2][0] if wg else None
    a = [int(r[3]) for r in tsv(R["G_twice_S12"].log, 1) if r[0] == "W" and r[2] == twice] if os.path.exists(R["G_twice_S12"].log) else []
    g, built = R["G_twice_S12"].group(), R["S12_W"].group()
    check("RULE", "G_twice_S12", "the within-group signature listed twice was hit, the log has it once, and as many within-group "
          "signatures are in use as on the index as built", len(a) == 1 and a[0] > 0 and g.get("used") == built.get("used", -1),
          "hits %s; %s, on the index as built %s" % (a, g, built))
    s, built = R["G_dropped_own_S01"].settle(), R["S01_X2"].settle()
    check("RULE", "G_dropped_own_S01", "the carriers are settled as on the index as built: SL is still a carrier without signatures",
          bool(s) and s == built and s.get("untestable") == 2, "%s; on the index as built %s" % (s, built))
    g, built = R["G_thrice_S12"].group(), R["S12_W"].group()
    a = [int(r[3]) for r in tsv(R["G_thrice_S12"].log, 1) if r[0] == "W" and r[2] == twice] if os.path.exists(R["G_thrice_S12"].log) else []
    check("RULE", "G_thrice_S12", "the within-group signature on four lines, the first of a leaf that is not in play, was hit, the "
          "log has it once for W, and as many within-group signatures are in use as on the index as built",
          len(a) == 1 and a[0] > 0 and g.get("used") == built.get("used", -1), "hits %s; %s, on the index as built %s" % (a, g, built))

    # Y1's added signature is hit by X2's reads. With X2 as its carrier that says nothing of Y1, and the carriers
    # are settled as in S29; without a carrier Y1 is seen, and what it carries is set aside for a carrier seen.
    built = R["S29_X2_12x"].settle()
    s = R["G_ambiguous_S29"].settle()
    check("RULE", "G_ambiguous_S29", "a hit on a within-group signature whose carrier is in the sample does not make its leaf "
          "seen: the carriers are settled as in S29, Y1 possible", bool(s) and s == built and s.get("seen") == 0 and s.get("possible") == 1,
          "%s; in S29 %s" % (s, built))
    s = R["G_seen_S29"].settle()
    check("RULE", "G_seen_S29", "a hit on a within-group signature without a carrier makes its leaf seen: Y1 is a carrier seen, "
          "none is possible, and the signatures set aside for a carrier that may be present in S29 are set aside for one seen",
          s.get("seen") == 1 and s.get("possible") == 0 and s.get("aside_present", 0) > 0 and
          s.get("aside") == built.get("aside", -1), "%s; in S29 %s" % (s, built))

    # Numbers beyond the leaves in carrier lists change nothing: the settlement of S01 and the within-group
    # signatures in use of S12 are those of the index as built.
    s, built = R["G_far_carriers_S01"].settle(), R["S01_X2"].settle()
    g, used = R["G_far_carriers_S12"].group(), R["S12_W"].group()
    check("RULE", "G_far_carriers_S01", "carriers that are no leaves of the tree are passed over: the carriers of node X are "
          "settled as on the index as built", bool(s) and s == built, "%s; on the index as built %s" % (s, built))
    check("RULE", "G_far_carriers_S12", "carriers that are no leaves of the tree withhold nothing: W's within-group signatures "
          "are in use as on the index as built", bool(g) and g == used, "%s; on the index as built %s" % (g, used))

    # Of node X's two carriers with signatures, SB is excluded on its two loci and Y1 follows its
    # own; the carried signatures that Y1 alone kept aside are in use once it is excluded.
    built = R["S29_X2_12x"].settle().get("used", 0)
    for case, loci, excluded, possible in (("G_far_S29", "two loci", 2, 0), ("G_contig_S29", "two loci", 2, 0),
                                           ("G_near_S29", "one locus", 1, 1), ("G_dropped_S29", "one locus", 1, 1)):
        s = R[case].settle()
        more = s.get("used", 0) - built
        check("RULE", case, "Y1's signatures are at %s: %d carrier(s) excluded on their own loci, %d possible, %s" %
              (loci, excluded, possible, "more carried signatures in use than in S29" if possible == 0 else
               "as many carried signatures in use as in S29"),
              s.get("excluded") == excluded and s.get("possible") == possible and (more > 0 if possible == 0 else more == 0),
              "%s; %d in use in S29" % (s, built))


# ---------------------------------------------------------------- sketches the query refuses, and lines it takes
# Cases D_*: copies of the index in which a sketch is not what uniqsketch writes. The query loads every sketch
# into arrays before it reads a read, and a line it cannot take ends it there: exit status 1, one Error line
# that names the file and the number of the line, no table. The loader before this one stopped on a line with
# too few fields or a number that is none, without the file or the line; the other lines here it read: a
# signature of another length or with another character stayed in the index and could not be hit, a negative
# reference id ended in a segmentation fault, a within-group line that is cut was passed over, as was the rest
# of a carrier list after `3,`, a leaf sketch cut inside the position of its last line was read with the digits
# that were left, a within-group sketch whose lines end with a carriage return alone was read as one line, and
# a number of references of a hundred million sized the query for as many. The number of references is held to
# the tree from both sides: a leaf sketch or a within-group sketch that numbers one leaf fewer is refused as
# one that numbers more is, and a level sketch may number as many as the tree has leaves and not one more. A
# directory or a link to nothing in the place of a level sketch or of the within-group sketch was an index
# without that sketch, and an index none of whose sketches holds a byte is refused as before.
# More copies hold what no build writes and the query takes (cases L_*): a leaf signature in lower case, blanks
# around the fields of a line, a level sketch and a within-group sketch of no byte, a level sketch that numbers
# as many references as the tree has leaves, and every file of the index with CR LF line ends, which gives the
# tables, the log_ files and the lines on stderr of the index as built (the loader before this one refused a
# leaf sketch with them and read the others with a carriage return in their last field). One line of stderr
# changes there: a coarsest level sketch whose first line begins with a blank was announced as holding no
# signatures and skipped, and read all the same; it is no longer announced. And a leaf sketch of 40 MB, read
# by the loader before this one in one byte range at one and at two threads and in two at eight, which the
# order of its log followed: the log of two threads is that of one, and that of eight has the same lines.
DAMAGED = [
    # case, variant, the file, what is done to it, what stderr says after "line N: " (@k: the index's k, @j: one
    # less, @: the number of references the file numbers)
    ("D_leaf_cut_S01", "damaged_leaf_cut", "sketch_uniq.tsv", "cut",
     "it has 3 field(s), a line of a sketch has six or more"),
    ("D_leaf_short_S01", "damaged_leaf_short", "sketch_uniq.tsv", ("field", 0, lambda v: v[1:]),
     "its signature has @j bases, the index's signatures @k"),
    ("D_leaf_n_S01", "damaged_leaf_n", "sketch_uniq.tsv", ("field", 0, lambda v: "N" + v[1:]),
     "its signature holds a character other than A, C, G and T"),
    ("D_leaf_refid_S01", "damaged_leaf_refid", "sketch_uniq.tsv", ("field", 1, lambda v: "-1"),
     "its reference id is `-1', a number below the @ references of the file is expected"),
    ("D_leaf_noend_S01", "damaged_leaf_noend", "sketch_uniq.tsv", "no_end",
     "no line end follows it: the sketch ends inside its last line"),
    ("D_level_refid_S01", "damaged_level_refid", "outdir/sketch_level_1.tsv", ("field", 1, lambda v: "1000"),
     "its reference id is `1000', a number below the @ references of the file is expected"),
    ("D_level_carriers_S01", "damaged_level_carriers", "outdir/sketch_level_1.tsv", ("field", 6, lambda v: "3,x,5"),
     "its carriers are `3,x,5', `-' or numbers separated by commas are expected"),
    ("D_group_cut_S01", "damaged_group_cut", "outdir/sketch_group.tsv", "cut",
     "it has 3 field(s), a line of the within-group sketch has eight"),
    ("D_group_refid_S01", "damaged_group_refid", "outdir/sketch_group.tsv", ("field", 1, lambda v: "99999999999"),
     "its reference id is `99999999999', a number below the @ references of the file is expected"),
    ("D_group_cr_S01", "damaged_group_cr", "outdir/sketch_group.tsv", "cr",
     "it holds a carriage return that is not part of its line end"),
    ("D_leaf_cr_S01", "damaged_leaf_cr", "sketch_uniq.tsv", ("field", 2, lambda v: v + "\r"),
     "it holds a carriage return that is not part of its line end"),
]
# Every line of the sketch names a hundred million references: the file agrees with itself and not with the tree.
MANY = "100000000"
NUMREF = [("D_level_numref_S01", "damaged_level_numref", "outdir/sketch_level_1.tsv"),
          ("D_group_numref_S12", "damaged_group_numref", "outdir/sketch_group.tsv"),
          ("D_leaf_numref_S01", "damaged_leaf_numref", "sketch_uniq.tsv")]
# One reference fewer than the tree has leaves, the last leaf's lines taken out: the leaf sketch (of an index
# without leaves.tsv, which could say so otherwise) and the within-group sketch. One more than the tree has
# leaves, and exactly as many, in a level sketch.
FEWER = [("D_leaf_fewer_S01", "damaged_leaf_fewer", "sketch_uniq.tsv"),
         ("D_group_fewer_S12", "damaged_group_fewer", "outdir/sketch_group.tsv")]
LEVEL_MORE = ("D_level_more_S01", "damaged_level_more", "outdir/sketch_level_1.tsv")
LEVEL_LEAVES = "level_leaves"
LEVEL_K = ("D_level_k_S01", "damaged_level_k", "outdir/sketch_level_1.tsv")     # its first signature one base short
# The same, and the leaf sketch's first signature one base short, in an index without build_params.tsv: the
# index's k is then that of its first sketch, which the message names.
NO_PARAMS_K = [("D_level_k_noparams_S01", "damaged_level_k_noparams", "outdir/sketch_level_1.tsv"),
               ("D_leaf_k_noparams_S01", "damaged_leaf_k_noparams", "sketch_uniq.tsv")]
LEAF_HINT = "  --ref takes the sketch (-o) written by the uniqsketch --tree build that wrote the directory"
# In the place of a sketch: a directory, a link to a file that is not there.
NOT_A_FILE = [("D_level_dir_S01", "damaged_level_dir", "outdir/sketch_level_1.tsv", "dir"),
              ("D_level_link_S01", "damaged_level_link", "outdir/sketch_level_1.tsv", "link"),
              ("D_group_link_S12", "damaged_group_link", "outdir/sketch_group.tsv", "link")]
ALL_EMPTY = ("D_all_empty_S01", "all_empty")    # the five sketches of no byte
LOWER_CASE = "lower_case"       # X2's middle leaf signature in lower case, as an index from soft-masked references has one
ODD_BLANKS = "odd_blanks"       # the leaf sketch with a blank before a line, two tabs in a row, a tab after a line;
                                # sketch_level_0.tsv with a blank before its first line
EMPTY_LEVEL = "empty_level0"    # sketch_level_0.tsv of no byte
EMPTY_GROUP = "empty_group"     # sketch_group.tsv of no byte
CRLF_ALL = "crlf_all"           # every file of the index with CR LF line ends
WIDE_LEAF = "wide_leaf"         # the leaf sketch with 70000 bytes in a seventh field of each line of X2: 40 MB
WIDE_FIELD = 70000


def damaged_variants(work):
    """The copies of the index for the cases D_* and L_*, made anew on every run (--reuse keeps the index only).

    Returns, per case that the query has to refuse, the one Error line it has to print.
    """
    idx = os.path.join(work, "idx")

    def mk(name):
        top = os.path.join(work, "variants", name)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(os.path.join(top, "outdir"))
        shutil.copy(os.path.join(idx, "sketch_uniq.tsv"), top)
        for f in QUERY_FILES:
            shutil.copy(os.path.join(idx, "outdir", f), os.path.join(top, "outdir"))
        return top

    def rewrite(path, lines, end="\n"):
        with open(path, "w", newline="") as fh:
            fh.write("\n".join(lines) + end)

    refused = {}
    for case, name, file, change, reason in DAMAGED:
        path = os.path.join(mk(name), file)
        rows = tsv(path)
        if not rows:                # not the fixture's index, which index_checks reports
            continue
        lines = ["\t".join(r) for r in rows]
        # A line in the middle of the file; for the carriers, the first line after it that names some.
        at = len(rows) // 2
        if change == "cut":         # the file ends inside the line, after its third field
            rewrite(path, lines[:at] + ["\t".join(rows[at][:3])], "")
        elif change == "no_end":    # the file ends inside the position of its last line, a digit short
            at = len(rows) - 1
            assert len(rows[at][5]) > 1, rows[at]
            rewrite(path, lines[:at] + [lines[at][:-1]], "")
        elif change == "cr":        # a carriage return where every line end was: the sketch is one line
            at = 0
            with open(path, "w", newline="") as fh:
                fh.write("\r".join(lines) + "\r")
        else:
            if change[1] == 6:
                at = next((i for i in range(at, len(rows)) if len(rows[i]) > 6 and rows[i][6] != "-"), at)
            rows[at][change[1]] = change[2](rows[at][change[1]])
            rewrite(path, ["\t".join(r) for r in rows])
        references = rows[at][3]
        refused[case] = "Error: %s: line %d: %s (damaged index?)" % (
            os.path.join("variants", name, file), at + 1,
            reason.replace("@k", str(KMER)).replace("@j", str(KMER - 1)).replace("@", references))

    leaves = sum(1 for r in tsv(os.path.join(idx, "outdir", "tree_index.tsv"), 1) if r[4] == "yes")
    for case, name, file in NUMREF:
        path = os.path.join(mk(name), file)
        rewrite(path, ["\t".join(r[:3] + [MANY] + r[4:]) for r in tsv(path)])
        shown = os.path.join("variants", name, file)
        if file == "sketch_uniq.tsv":
            refused[case] = "Error: --ref %s is not the leaf sketch of the tree index %s: it numbers %s references, the tree has " \
                            "%d leaves" % (shown, os.path.join("variants", name, "outdir"), MANY, leaves)
        else:
            refused[case] = "Error: %s: line 1: its number of references is %s, the tree has %d leaves (damaged or mixed " \
                            "index?)" % (shown, MANY, leaves)
    for case, name, file in FEWER:
        top = mk(name)
        path = os.path.join(top, file)
        rewrite(path, ["\t".join(r[:3] + [str(leaves - 1)] + r[4:]) for r in tsv(path) if int(r[1]) < leaves - 1])
        shown = os.path.join("variants", name, file)
        if file == "sketch_uniq.tsv":
            os.remove(os.path.join(top, "outdir", "leaves.tsv"))
            refused[case] = "Error: --ref %s is not the leaf sketch of the tree index %s: it numbers %d references, the tree has " \
                            "%d leaves" % (shown, os.path.join("variants", name, "outdir"), leaves - 1, leaves)
        else:
            refused[case] = "Error: %s: line 1: its number of references is %d, the tree has %d leaves (damaged or mixed " \
                            "index?)" % (shown, leaves - 1, leaves)
    case, name, file = LEVEL_MORE
    path = os.path.join(mk(name), file)
    rewrite(path, ["\t".join(r[:3] + [str(leaves + 1)] + r[4:]) for r in tsv(path)])
    refused[case] = "Error: %s: line 1: its number of references is %d, the tree has %d leaves (damaged or mixed index?)" % (
        os.path.join("variants", name, file), leaves + 1, leaves)
    path = os.path.join(mk(LEVEL_LEAVES), "outdir", "sketch_level_1.tsv")
    rewrite(path, ["\t".join(r[:3] + [str(leaves)] + r[4:]) for r in tsv(path)])

    def one_base_short(path):
        rows = tsv(path)
        if rows:
            rows[0][0] = rows[0][0][1:]
            rewrite(path, ["\t".join(r) for r in rows])

    case, name, file = LEVEL_K
    one_base_short(os.path.join(mk(name), file))
    refused[case] = "Error: %s: line 1: its signature has %d bases, the index's signatures %d (damaged or mixed index?)" % (
        os.path.join("variants", name, file), KMER - 1, KMER)
    for case, name, file in NO_PARAMS_K:
        top = mk(name)
        os.remove(os.path.join(top, "outdir", "build_params.tsv"))
        one_base_short(os.path.join(top, file))
        taken_from = "(build_params.tsv records no k: that of %s)" % os.path.join("variants", name, "outdir", "sketch_level_0.tsv")
        shown = os.path.join("variants", name, file)
        if file == "sketch_uniq.tsv":
            refused[case] = "Error: --ref %s is not the leaf sketch of the tree index %s: its signatures are %d-mers, the index's " \
                            "%d-mers %s" % (shown, os.path.join("variants", name, "outdir"), KMER - 1, KMER, taken_from)
        else:
            refused[case] = "Error: %s: line 1: its signature has %d bases, the index's signatures %d %s (damaged or mixed " \
                            "index?)" % (shown, KMER - 1, KMER, taken_from)

    for case, name, file, what in NOT_A_FILE:
        path = os.path.join(mk(name), file)
        os.remove(path)
        if what == "dir":
            os.makedirs(path)
        else:
            os.symlink("not_there.tsv", path)
        refused[case] = "Error: %s: cannot be read (not a file, or not readable?)" % os.path.join("variants", name, file)

    case, name = ALL_EMPTY
    top = mk(name)
    for f in ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in QUERY_FILES if f.startswith("sketch_")]:
        open(os.path.join(top, f), "w").close()
    refused[case] = "Error: no sketch of the index holds a signature: %s, %s" % (
        os.path.join("variants", name, "outdir"), os.path.join("variants", name, "sketch_uniq.tsv"))

    rows = tsv(os.path.join(mk(LOWER_CASE), "sketch_uniq.tsv"))
    x2 = [i for i, r in enumerate(rows) if r[2] == "X2"]
    if x2:
        rows[x2[len(x2) // 2]][0] = rows[x2[len(x2) // 2]][0].lower()
        rewrite(os.path.join(work, "variants", LOWER_CASE, "sketch_uniq.tsv"), ["\t".join(r) for r in rows])
    lines = ["\t".join(r) for r in tsv(os.path.join(mk(ODD_BLANKS), "sketch_uniq.tsv"))]
    if len(lines) > 30:
        lines[10] = " \t" + lines[10]
        lines[20] = lines[20].replace("\t", "\t\t", 1).replace("\t", " ", 1)
        lines[30] += "\t"
        rewrite(os.path.join(work, "variants", ODD_BLANKS, "sketch_uniq.tsv"), lines)
    level0 = os.path.join(work, "variants", ODD_BLANKS, "outdir", "sketch_level_0.tsv")
    with open(level0) as fh:
        text = fh.read()
    with open(level0, "w") as fh:
        fh.write(" " + text)
    open(os.path.join(mk(EMPTY_LEVEL), "outdir", "sketch_level_0.tsv"), "w").close()
    open(os.path.join(mk(EMPTY_GROUP), "outdir", "sketch_group.tsv"), "w").close()
    # Every file of the index that a query reads, the same lines with a carriage return before every line feed.
    top = mk(CRLF_ALL)
    for f in ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in QUERY_FILES]:
        with open(os.path.join(top, f), "rb") as fh:
            data = fh.read()
        assert b"\r" not in data, f
        with open(os.path.join(top, f), "wb") as fh:
            fh.write(data.replace(b"\n", b"\r\n"))

    # The leaf sketch above 32 MB, the size from which the loader before this one read a sketch in two byte ranges
    # when it had two threads for it: every line of X2 gets a seventh field, which the leaf sketch is not read
    # for, so that X2's lines are most of the file and its middle lies among them.
    rows = tsv(os.path.join(mk(WIDE_LEAF), "sketch_uniq.tsv"))
    rewrite(os.path.join(work, "variants", WIDE_LEAF, "sketch_uniq.tsv"),
            ["\t".join(r + ["x" * WIDE_FIELD] if r[2] == "X2" else r) for r in rows])
    return refused


def damaged_checks(work, R, refused):
    """RULE: the one Error line of each case D_*, and what the cases L_* show."""
    def log(case):
        if not os.path.exists(R[case].log):
            return None
        with open(R[case].log) as fh:
            return fh.read()

    for case, want in sorted(refused.items()):
        said = R[case].err.splitlines()
        errors = [line for line in said if line.startswith("Error")]
        check("RULE", case, "stderr ends with the one line \"%s\"; no table is written" % want,
              errors == [want] and (said[-1:] == [want] or said[-2:] == [want, LEAF_HINT]) and not os.path.exists(R[case].table),
              "%d Error line(s): %s; table %s" % (len(errors), " | ".join(errors)[:300], "written" if os.path.exists(R[case].table) else "not written"))
    # An index of sketches without a byte: each is said to hold no signatures before the query is refused.
    case, name = ALL_EMPTY
    skipped = ["Tree query: %s holds no signatures (damaged index?); skipped" % f for f in
               [os.path.join("variants", name, "outdir", "sketch_level_%d.tsv" % lvl) for lvl in (0, 1, 2)] +
               [os.path.join("variants", name, "sketch_uniq.tsv")]]
    said = [line for line in R[case].err.splitlines() if "holds no signatures" in line]
    check("RULE", case, "stderr says of each of the four sketches of the levels, coarsest first, that it holds no signatures",
          said == skipped, " | ".join(said)[:300])

    # The lower-case signature is hit as its upper-case form is on the index as built, and the log has it as the file does.
    x2 = leaf_rows(work, "X2")
    sig = x2[len(x2) // 2][0] if x2 else ""

    def hits(case, text):
        return [int(r[3]) for r in tsv(R[case].log, 1) if r[0] == "X2" and r[2] == text] if os.path.exists(R[case].log) else []

    a, b = hits("L_lower_case_S01", sig.lower()), hits("S01_X2", sig)
    check("RULE", "L_lower_case_S01", "the signature in lower case was hit, and the log has it once, in lower case, with the hits its "
          "upper-case form has on the index as built", len(a) == 1 and a == b and a[0] > 0 and not hits("L_lower_case_S01", sig),
          "hits %s, on the index as built %s" % (a, b))
    said = [line for line in R["L_odd_blanks_S01"].err.splitlines() if "holds no signatures" in line]
    check("RULE", "L_odd_blanks_S01", "no line of stderr says that a sketch holds no signatures: the level-0 sketch, whose first line "
          "begins with a blank, is read like the others", not said, " | ".join(said)[:300])
    skipped = "Tree query: %s holds no signatures (damaged index?); skipped" % os.path.join("variants", EMPTY_LEVEL, "outdir", "sketch_level_0.tsv")
    check("RULE", "L_empty_level0_S08", "stderr says that the level-0 sketch holds no signatures and is skipped; nothing rejoined",
          skipped in R["L_empty_level0_S08"].err.splitlines() and R["L_empty_level0_S08"].rejoined() == 0)
    # The index as built has within-group signatures and is not said to have none. The notice is for an index
    # that has none where they were asked for: without the sketch, and with a sketch of no byte, which is there
    # and holds none; not for a query that leaves them out with --no-group-signatures.
    notice = "index has no within-group signatures"
    check("RULE", "S12_W", "stderr does not say that the index has no within-group signatures; without the sketch it does",
          notice not in R["S12_W"].err and notice in R["V_no_group_S12"].err)
    check("RULE", "L_empty_group_S12", "stderr says that the index has no within-group signatures: its within-group sketch "
          "is there and holds none", notice in R["L_empty_group_S12"].err)
    check("RULE", "O_nogroup_S12", "stderr does not say that the index has no within-group signatures: the query left "
          "them out itself", notice not in R["O_nogroup_S12"].err)

    # The leaf level's line. Of the three leaves the narrowing keeps in a sample of X2, two have no leaf
    # signature (X3 and SL; X2 has), and the two leaves that count as present carriers on the evidence of their
    # lineage alone are leaves without a signature (X1 and X1s, which the narrowing dropped at level 2): SB,
    # which has signatures and whose level-0 node is lit by the same reads, is not one of them.
    lf, present = R["S01_X2"].leaf(), R["S01_X2"].lineage_present()
    check("RULE", "S01_X2", "leaf level: 3 leaves in play after narrowing, 2 of them without leaf signatures; 2 leaves "
          "without signatures, and no leaf with signatures, treated as present carriers on coarse-level evidence",
          lf.get("narrowed") == 3 and lf.get("sigless") == 2 and present == 2, "%s; %s present on coarse-level evidence" % (lf, present))

    # The index with CR LF line ends in every file: the log_ file of the index as built, byte for byte, and its
    # lines on stderr but for the time line and the names of the files.
    def said(case, name):
        return [line.replace(os.path.join("variants", name), "idx").replace(case, "@") for line in R[case].err.splitlines()
                if not line.startswith(("Tree query time", "Runtime"))]

    for case, built in (("L_crlf_S01", "S01_X2"), ("L_crlf_S02", "S02_X3"), ("L_crlf_S12", "S12_W"), ("L_crlf_flat_S22", "F_mix_S22")):
        a, b = log(case), log(built)
        check("RULE", case, "the log_ file is that of the index as built, byte for byte, and stderr has its lines",
              bool(a) and a == b and said(case, CRLF_ALL) == said(built, "idx"),
              "log_ %s; stderr %s" % ("the same" if a == b else "differs", "the same" if said(case, CRLF_ALL) == said(built, "idx") else
                                      "differs: %s" % " | ".join(l for l in said(case, CRLF_ALL) if l not in said(built, "idx"))[:300]))

    # The 40 MB leaf sketch. The log_ file has a leaf's signatures in the order of the map the loader before this
    # one built for it, which it built from the byte ranges it read the leaf sketch in: one range at one thread
    # and at two (four sketches, a thread each), two ranges at eight (two threads a sketch), the second beginning
    # among the lines of X2. What that order is at eight threads is the standard library's to say; that the
    # loader gives the order the map had is held in querysketchtest, against the map loader itself.
    one, two, eight, built = (log(c) for c in ("L_wide_t1_S01", "L_wide_t2_S01", "L_wide_t8_S01", "S01_X2"))
    lines = [sorted(text.splitlines()) if text else None for text in (one, two, eight, built)]
    check("RULE", "L_wide_t2_S01", "the log_ file of two threads is that of one thread, byte for byte, and has the lines of "
          "the index as built", bool(one) and one == two and lines[0] == lines[3] and len(lines[0]) > 100,
          "%s lines at one thread; %s" % (len(lines[0]) if lines[0] else "no", "the same bytes" if one == two else "other bytes"))
    check("RULE", "L_wide_t8_S01", "the log_ file of eight threads has the lines of one thread, in another order (a map put "
          "together from two has another order than one filled line by line)",
          bool(eight) and lines[2] == lines[0] and eight != one,
          "%s lines at eight threads, %s; %s" % (len(lines[2]) if lines[2] else "no",
                                                 "the same" if lines[2] == lines[0] else "not the same",
                                                 "in the order of one thread" if eight == one else "in another order"))


# ---------------------------------------------------------------- CLI: what the tools refuse, and what they still take
CLI = "cli"                # under WORKDIR: inputs and outputs of the command lines below
PAIR = CLI + "/pair.txt"   # two unrelated genomes of the fixture, as a list for comparesketch
KMER = int(next(o for o in BUILD if o.startswith("-k"))[2:])      # the fixture's k-mer length
RUN_SHORT = "run%d" % (gen_fixture.RUN_MARGIN - 1)    # 600 bases of H1 around its run of three (cli_inputs)
RUN_LONG = "run%d" % gen_fixture.RUN_MARGIN           # the same bases of H2, whose run there has four

# Option values that are not a number the option can take: the tool, the option and its value, and what stderr
# says after "<tool>: invalid value for <option>: `<value>' " ('=': the whole message after "<tool>: "). Each was
# taken before: a negative number wrapped in an unsigned field, a number beyond the field became its limit, an
# empty value left the option at its default; some then ended in a segmentation fault or an allocation failure.
#
# A tool that takes one of them, where it has to refuse it, runs with it: 8193 threads for -t 8193, and with
# -c 4294967296 past the 300 s the driver gives a command. These command lines therefore get REFUSAL_SECONDS,
# a refusal being a matter of milliseconds, and an environment in which OpenMP starts no more than
# REFUSAL_THREADS threads (OMP_THREAD_LIMIT), so that the stage costs a failed check and not the machine when
# it is run on tools from before the values were checked or on a change that lost a ceiling.
REFUSAL_SECONDS = 20
REFUSAL_THREADS = 8
# What follows "-e <value>" when the entropy filter would refuse every k-mer of the build's k with that threshold:
# the k, and the lowest threshold refused, which is the highest rate a k-mer of that length can have and a millionth
# of a millionth of it, rounded up: to six places, or to nine or twelve where fewer make a number above the value
# refused (0.9968927 is between the rate at k = 81, 0.99689261, and its 0.996893). The value is written as it reads
# back, a whole number of magnitude below 1e15 written out.
NO_KMER_PASSES = "refuses every k-mer at -k %d: a k-mer is low-complexity when its aggregate entropy rate is at or below " \
                 "-e, and that rate is at most %s for %d bases; give a smaller -e (a negative one refuses no k-mer) or another -k"
REFUSED_VALUES = [
    ("uniqsketch", ["-t", "-1"], "is negative"),
    ("uniqsketch", ["--threads=-4"], "is negative"),
    ("uniqsketch", ["-t", "8193"], "is too large (at most 8192)"),
    ("uniqsketch", ["-t", ""], "is not an integer"),
    ("uniqsketch", ["-k", "-1"], "is negative"),
    ("uniqsketch", ["-k", "4294967296"], "is too large (at most 4294967295)"),
    ("uniqsketch", ["-k", ""], "is not an integer"),
    ("uniqsketch", ["-b", "-1"], "is negative"),
    ("uniqsketch", ["-d", "-1"], "is negative"),
    ("uniqsketch", ["-d", "513"], "is too large (at most 512)"),
    ("uniqsketch", ["-s", "-1"], "is negative"),
    ("uniqsketch", ["-s", "2000000"], "is too large (at most 512)"),
    ("uniqsketch", ["-c", "4294967296"], "is too large (at most 2147483647)"),
    ("uniqsketch", ["-c", ""], "is not an integer"),
    ("uniqsketch", ["-e", "1e999"], "is not a number"),
    ("uniqsketch", ["-e", ""], "is not a number"),
    ("uniqsketch", ["-e", "1"], "=-e 1 " + NO_KMER_PASSES % (KMER, "0.996893", KMER)),
    ("uniqsketch", ["--entropy=0.9969"], "=-e 0.9969 " + NO_KMER_PASSES % (KMER, "0.996893", KMER)),
    ("uniqsketch", ["-e", "0.9968927"], "=-e 0.9968927 " + NO_KMER_PASSES % (KMER, "0.996892609", KMER)),
    ("uniqsketch", ["-e", "0.9968926085"], "=-e 0.9968926085 " + NO_KMER_PASSES % (KMER, "0.996892608436", KMER)),
    ("uniqsketch", ["-e", "10"], "=-e 10 " + NO_KMER_PASSES % (KMER, "0.996893", KMER)),
    ("uniqsketch", ["-k", "6"], "=-e 0.65, the default, " + NO_KMER_PASSES % (6, "0.605089", 6)),
    ("uniqsketch", ["-k", "5"], "=-e 0.65, the default, refuses every k-mer at -k 5, as any -e does: the low-complexity "
                               "filter takes no k-mer of 5 bases or fewer; -k must be at least 6"),
    ("uniqsketch", ["--cluster=-5"], "is negative"),
    ("uniqsketch", ["--min-margin=-1"], "is negative"),
    ("uniqsketch", ["--max-homopolymer=-1"], "is negative"),
    ("uniqsketch", ["--run-margin=-1"], "is negative"),
    ("uniqsketch", ["--run-margin=1"],                   # one base is no run
     "=--run-margin must be 0 (off) or at least 2 and less than k (81): the bases of the shortest run whose misreading by "
     "one base is guarded against"),
    ("uniqsketch", ["--run-margin=81"],                  # no k-mer holds a run of k - 1 bases with a base on either side
     "=--run-margin must be 0 (off) or at least 2 and less than k (81): the bases of the shortest run whose misreading by "
     "one base is guarded against"),
    ("uniqsketch", ["-k", "31", "--run-margin=31"],      # the range ends below the k of the build, not below 81
     "=--run-margin must be 0 (off) or at least 2 and less than k (31): the bases of the shortest run whose misreading by "
     "one base is guarded against"),
    ("uniqsketch", ["--run-margin=40", "-k", "31"],      # and below a k that is given after the option
     "=--run-margin must be 0 (off) or at least 2 and less than k (31): the bases of the shortest run whose misreading by "
     "one base is guarded against"),
    ("uniqsketch", ["--node-carriers=-2"], "is negative"),
    ("uniqsketch", ["--node-carriers=2147483648"], "is too large (at most 2147483647)"),
    ("uniqsketch", ["--node-carriers="], "is not an integer"),
    ("querysketch", ["-t", "-1"], "is negative"),
    ("querysketch", ["-t", "8193"], "is too large (at most 8192)"),
    ("querysketch", ["-b", "-1"], "is negative"),
    ("querysketch", ["-b", "0"], "=-b must be at least 1"),
    ("querysketch", ["-h", "2147483648"], "is too large (at most 2147483647)"),
    ("querysketch", ["-h", ""], "is not an integer"),
    ("querysketch", ["-s", "2147483648"], "is too large (at most 2147483647)"),
    ("querysketch", ["-a", "1e999"], "is not a number"),
    ("querysketch", ["-a", ""], "is not a number"),
    ("querysketch", ["--tree-prune=-5"], "is negative"),
    ("querysketch", ["--tree-prune=2147483648"], "is too large (at most 2147483647)"),
    ("querysketch", ["--tree-breadth="], "is not a number"),
    ("querysketch", ["--breadth=1e999"], "is not a number"),
    ("comparesketch", ["-t", "-1"], "is negative"),
    ("comparesketch", ["-t", "8193"], "is too large (at most 8192)"),
    ("comparesketch", ["-k", "-1"], "is negative"),
    ("comparesketch", ["-b", "-1"], "is negative"),
    ("comparesketch", ["-d", "-1"], "is negative"),
    ("comparesketch", ["-d", "513"], "is too large (at most 512)"),
    ("comparesketch", ["-g", "-1"], "is negative"),
    ("comparesketch", ["-g", "0"], "=-g must be at least 1"),
    ("comparesketch", ["-g", "18446744073709551616"], "is too large (at most 18446744073709551615)"),
    ("comparesketch", ["-g", "1152921504606846945"],                 # 16 times that is 511 bits short of 2^64
     "=-g 1152921504606846945 at 16 bits per element is more bits than a filter can have"),
    ("comparesketch", ["-m", "-1"], "is negative"),
    ("comparesketch", ["-m", "17179869184"], "is too large (at most 17179869183)"),
    ("comparesketch", ["--fpr", "-0.1"], "is negative"),
    ("comparesketch", ["--fpr", "1"], "is not below 1"),
    ("comparesketch", ["--fpr", "1e-60"], "=--fpr 1e-60 asks for more than 4294967295 bits per element with -d 3"),
    ("comparesketch", ["--fpr", ""], "is not a number"),
]


def cli_inputs(work, G):
    """The inputs of this block: WORKDIR/cli, and under reads/ the samples of the K_ cases of expected.tsv.

    Called before the queries. Returns the number of reads in each of those samples.
    """
    shutil.rmtree(os.path.join(work, CLI), ignore_errors=True)
    os.makedirs(os.path.join(work, CLI))
    with open(os.path.join(work, PAIR), "w") as fh:
        fh.write("genomes/D.fa\ngenomes/U.fa\n")
    # References comparesketch cannot use, each in a list of its own with genome U (cli/<name>.txt): genome D as a
    # gzip stream cut to half its bytes and as one with 64 bytes of its middle inverted, three files that begin as
    # bzip2, xz and zip files do, D without its header line and with four lines of sequence before it. Two it
    # compares as genomes of no k-mer positions, with a warning: a sequence one base short of k, and an empty file.
    # And two it compares as genome D: D as a whole gzip file, and D behind comment lines and a blank one (in a
    # directory of its own, the file's name being the genome's in the table).
    with open(os.path.join(work, "genomes", "D.fa"), "rb") as fh:
        fasta = fh.read()
    lines = fasta.split(b"\n")
    whole = gzip.compress(fasta)
    middle = len(whole) // 2
    corrupt = whole[:middle] + bytes(b ^ 0xFF for b in whole[middle:middle + 64]) + whole[middle + 64:]
    commented = b";genome D behind a comment line of an old FASTA file\n# and one with a > in it\n\n" + fasta
    os.makedirs(os.path.join(work, CLI, "comment"))
    for name, data in (("D.fa.gz", whole), ("cut.fa.gz", whole[:len(whole) // 2]), ("corrupt.fa.gz", corrupt),
                       ("bzip2.fa.bz2", b"BZh91AY&SY" + fasta[:200]),
                       ("xz.fa.xz", b"\xfd7zXZ\x00" + fasta[:200]), ("zip.fa.zip", b"PK\x03\x04" + fasta[:200]),
                       ("nohdr.fa", b"\n".join(lines[1:])), ("late.fa", b"\n".join(lines[1:5]) + b"\n" + fasta),
                       ("short.fa", b">short\n" + G["D"][:KMER - 1].encode() + b"\n"), ("empty.fa", b""),
                       ("comment/D.fa", commented)):
        with open(os.path.join(work, CLI, name), "wb") as fh:
            fh.write(data)
        with open(os.path.join(work, CLI, re.split(r"[./]", name)[0] + ".txt"), "w") as fh:
            fh.write("%s/%s\ngenomes/U.fa\n" % (CLI, name))
    # Lists of three: two unusable files in one list, a cut file behind two genomes, and an unusable file before another.
    for name, files in (("two", ("%s/cut.fa.gz" % CLI, "%s/short.fa" % CLI, "genomes/U.fa")),
                        ("last", ("genomes/U.fa", "genomes/D.fa", "%s/cut.fa.gz" % CLI)),
                        ("first", ("%s/short.fa" % CLI, "%s/nohdr.fa" % CLI, "genomes/U.fa"))):
        with open(os.path.join(work, CLI, name + ".txt"), "w") as fh:
            fh.write("".join(f + "\n" for f in files))
    # References that a flat build leaves without a signature (cli_no_signature). run3 and run4 are 600 bases of H1
    # and of H2 around their first run, which has three bases in H1 and four in H2: the k-mers of run3 that no
    # other reference has are those that hold its run with a base on either side, each of them what a read of run4
    # shows after a base lost from its four. part is the first 300 bases of genome U and has no k-mer of its own
    # beside it. Lists: cli/consumed.txt (run3, run4 and U), cli/nothing.txt (part and U) and cli/margin.txt (X1,
    # X1s, which is X1 with one substitution, and U: the k-mers of the two that no other reference has are those
    # that hold the substituted base, each one substitution away from a k-mer of the other).
    layout = gen_fixture.run_layout()
    for name in gen_fixture.RUN_NAMES:
        start, bases = layout[name][0]
        with open(os.path.join(work, CLI, "run%d.fa" % bases), "w") as fh:
            fh.write(">run%d\n%s\n" % (bases, G[name][start - 300:start + bases + 300]))
    with open(os.path.join(work, CLI, "part.fa"), "w") as fh:
        fh.write(">part\n%s\n" % G["U"][:300])
    for name, files in (("consumed", ("%s/%s.fa" % (CLI, RUN_SHORT), "%s/%s.fa" % (CLI, RUN_LONG), "genomes/U.fa")),
                        ("nothing", ("%s/part.fa" % CLI, "genomes/U.fa")),
                        ("margin", ("genomes/X1.fa", "genomes/X1s.fa", "genomes/U.fa"))):
        with open(os.path.join(work, CLI, name + ".txt"), "w") as fh:
            fh.write("".join(f + "\n" for f in files))
    # Samples without a k-mer of the index's length: reads of genome X2 one base short of k, reads of N, and a
    # file that is not reads (EMPTY.fq is the fourth).
    short = [G["X2"][i:i + KMER - 1] for i in range(0, 4000, 40)]
    with open(os.path.join(work, "reads", "K_short.fq"), "w") as fh:
        fh.write("".join("@short_%d\n%s\n+\n%s\n" % (i, r, "I" * len(r)) for i, r in enumerate(short)))
    with open(os.path.join(work, "reads", "K_alln.fq"), "w") as fh:
        fh.write("".join("@n_%d\n%s\n+\n%s\n" % (i, "N" * 150, "I" * 150) for i in range(50)))
    with open(os.path.join(work, "reads", "K_notreads.txt"), "w") as fh:
        fh.write("sample\tlibrary\nS1\tnot a read file\n")
    return dict(K_short=len(short), K_alln=50, K_notreads=0, O_empty=0)


def cli_command(tool, extra):
    """A command line that works (the driver's own build and queries, and a comparison), `extra` after its options."""
    if tool == "uniqsketch":
        return BUILD + ["-t", "2", "-o", "@OUT@/sketch_uniq.tsv", "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv"] + extra + ["@list.txt"]
    if tool == "querysketch":
        return ["-t", "2", "--tree=idx/outdir", "--ref", "idx/sketch_uniq.tsv", "--r1", "reads/S01_X2.fq",
                "--out", "@OUT@/out.tsv"] + extra
    return ["-t", "2", "-k%d" % KMER, "-o", "@OUT@/sim.tsv"] + extra + [PAIR, PAIR]


def cli_run(bindir, work, name, tool, args, refusal=False):
    """One command line, run in WORKDIR: its exit status, what it said, and the names it left under cli/<name>/.

    `refusal`: the command line has to be refused, and is run within the limits said at REFUSED_VALUES.
    """
    out = os.path.join(CLI, name)
    shutil.rmtree(os.path.join(work, out), ignore_errors=True)
    os.makedirs(os.path.join(work, out))
    log = os.path.join(work, CLI, name + ".log")
    cmd = [os.path.join(bindir, tool)] + [a.replace("@OUT@", out) for a in args]
    if refusal:
        with open(log, "w") as fh:
            try:
                rc = subprocess.run(cmd, cwd=work, stdout=fh, stderr=subprocess.STDOUT, timeout=REFUSAL_SECONDS,
                                    env=dict(os.environ, OMP_THREAD_LIMIT=str(REFUSAL_THREADS))).returncode
            except subprocess.TimeoutExpired:
                fh.write("\nrun_tree_rules.py: not refused: still running after %d s\n" % REFUSAL_SECONDS)
                rc = -1
    else:
        rc = run(cmd, work, log)
    with open(log, errors="replace") as fh:
        said = fh.read()
    return rc, said, sorted(os.listdir(os.path.join(work, out)))


def cli_file(work, name, path):
    """The bytes of a file a command of cli_run wrote, or None."""
    path = os.path.join(work, CLI, name, path)
    if not os.path.exists(path):
        return None
    with open(path, "rb") as fh:
        return fh.read()


def cli_option_values(bindir, work, G):
    """CLI: numeric option values. What cannot be used is refused by name before anything is written; the rest is taken."""
    for i, (tool, option, reason) in enumerate(REFUSED_VALUES):
        if reason.startswith("="):          # the whole message; the option may stand with another its range depends on
            shown, want = " ".join(option), "%s: %s\n" % (tool, reason[1:])
        else:
            name, value = (option[0].split("=", 1) if len(option) == 1 else option)
            shown = " ".join(option) if value else option[0] + ("" if len(option) == 1 else " ''")
            want = "%s: invalid value for %s: `%s' %s\n" % (tool, name, value, reason)
        rc, said, left = cli_run(bindir, work, "refused_%02d" % i, tool, cli_command(tool, option), refusal=True)
        check("CLI", "-", "%s %s is refused: exit status 1, \"%s\", nothing written" % (tool, shown, want.strip()),
              rc == 1 and want in said and not left,
              "exit %d; the message %s; written: %s" % (rc, "given" if want in said else "not given", ", ".join(left) or "nothing"))

    # Values at the edge of what is taken, and values the usage texts name, give what the command without them gives.
    def same(tool, options, file, why, base=None, says=None):
        if base is None:
            base = cli_run(bindir, work, "taken_%s" % tool, tool, cli_command(tool, []))[0]
        want = cli_file(work, "taken_%s" % tool, file)
        name = "taken_%s_%s" % (tool, "".join(c for c in "".join(options) if c.isalnum()))
        rc, said, _ = cli_run(bindir, work, name, tool, cli_command(tool, options))
        got = cli_file(work, name, file)
        check("CLI", "-", "%s %s is taken: %s" % (tool, " ".join(options), why),
              base == 0 and rc == 0 and want is not None and got == want and (says is None or says in said),
              "exit %d (%d without the option); the output %s%s" %
              (rc, base, "is the same" if got == want else "differs or is missing",
               "" if says is None or says in said else "; stderr lacks \"%s\"" % says))
        return base

    q = same("querysketch", ["-t", "0"], "out.tsv", "the table of the query without it")
    same("querysketch", ["--tree-prune=0"], "out.tsv",
         "the table of the query without it (the floor is one hit, a node without a hit has none)", q)
    same("querysketch", ["-h", "0", "-s", "0", "-a", "0"], "out.tsv",
         "the table of the query without them (no threshold is below these)", q)
    c = same("comparesketch", ["-t", "0"], "sim.tsv", "the table of the comparison without it")
    same("comparesketch", ["-m", "0"], "sim.tsv", "one LIST2 genome at a time, the same table", c)
    same("comparesketch", ["--fpr", "0.001"], "sim.tsv",
         "29 bits per element, as before, and the same table on two unrelated genomes",
         c, "comparesketch: target FPR 0.001 -> 29 bits/element\n")
    same("comparesketch", ["--fpr", "0"], "sim.tsv", "the bits of -b, the same table", c)
    # The table itself: every k-mer position of a genome is found in its own filter and none in the other's.
    rows = ["ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity"]
    for ref2 in "DU":
        for ref1 in "DU":
            n = len(G[ref1]) - KMER + 1
            rows.append("%s\t%s\t%d\t%d\t%d" % (ref1, ref2, 0 if ref1 == ref2 else n, n, ref1 == ref2))
    got = cli_file(work, "taken_comparesketch", "sim.tsv")
    check("CLI", "-", "comparesketch on two unrelated genomes: every k-mer position found in the genome's own filter, "
          "none in the other's", got == ("\n".join(rows) + "\n").encode(),
          "the table is not the expected one: %s" % os.path.join(work, CLI, "taken_comparesketch", "sim.tsv"))


def cli_flat_build_values(bindir, work):
    """CLI: a flat build of two genomes with -t 0 and the zeros that mean "off" spelled out is the build without them,
    and so is one with --run-margin at the top of its range, k - 1, at the fixture's k and at another.

    And a flat build is refused an entropy threshold that no k-mer passes as a tree build is (the command lines of
    REFUSED_VALUES are tree builds): it used to run and end with exit status 1 behind an empty sketch.
    """
    files = ["-o", "@OUT@/sketch_uniq.tsv", "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv", "genomes/D.fa", "genomes/U.fa"]

    def build(name, options):
        rc, said, _ = cli_run(bindir, work, name, "uniqsketch", BUILD[2:] + options + files)
        return rc, cli_file(work, name, "sketch_uniq.tsv"), said
    plain = build("flat_plain", [])
    zeros = build("flat_zeros", ["-t", "0", "--cluster=0", "--min-margin=0", "--max-homopolymer=0", "--run-margin=0"])
    check("CLI", "-", "uniqsketch -t 0 --cluster=0 --min-margin=0 --max-homopolymer=0 --run-margin=0 is taken: the sketch of "
          "the flat build without them", plain[0] == 0 and zeros[0] == 0 and plain[1] and plain[1] == zeros[1],
          "exit %d and %d; the sketch %s" % (plain[0], zeros[0], "is the same" if plain[1] == zeros[1] else "differs or is missing"))
    # The largest value taken is k - 1 whatever k is (REFUSED_VALUES has k itself, at 81 and at 31). The two genomes
    # are unrelated and hold no run of k - 2 bases, so the margin, which stderr says is on, refuses nothing.
    for k in (KMER, 31):
        at = [] if k == KMER else ["-k", str(k)]
        base = plain if k == KMER else build("flat_k%d" % k, at)
        top = build("flat_k%d_run_top" % k, at + ["--run-margin=%d" % (k - 1)])
        note = "uniqsketch: --run-margin=%d: a signature that a read of another reference shows after one base gained or " \
               "lost in a run of %d bases or more is not selected\n" % (k - 1, k - 1)
        check("CLI", "-", "uniqsketch %s is taken, k - 1 at k = %d: stderr says that the margin is on, and the sketch is that "
              "of the flat build without it" % (" ".join(at + ["--run-margin=%d" % (k - 1)]), k),
              base[0] == 0 and top[0] == 0 and base[1] and base[1] == top[1] and note in top[2] and note not in base[2],
              "exit %d and %d; the sketch %s; stderr %s" % (base[0], top[0], "is the same" if base[1] == top[1] else "differs or is missing",
                                                            "names the option" if note in top[2] else "does not name the option"))
    want = "uniqsketch: -e 1 %s\n" % (NO_KMER_PASSES % (KMER, "0.996893", KMER))
    rc, said, left = cli_run(bindir, work, "flat_refused", "uniqsketch", BUILD[2:] + ["-t", "2", "-e", "1"] + files, refusal=True)
    check("CLI", "-", "uniqsketch -e 1 is refused in a flat build as in a tree build: exit status 1, \"%s\", nothing written" %
          want.strip(), rc == 1 and want in said and not left,
          "exit %d; the message %s; written: %s" % (rc, "given" if want in said else "not given", ", ".join(left) or "nothing"))


def cli_entropy_threshold(bindir, work):
    """CLI: the entropy threshold (-e) in a tree build, past the values that are refused (REFUSED_VALUES).

    Three tree builds of the three genomes of 300 bases (tiny_build), which have a node, that select no signature:
    one with a threshold just below the one refused for the index's k, which no k-mer of a genome passes, and two
    with --max-homopolymer=1, which no k-mer of these genomes passes either. Each ended with exit status 0 and an
    index of empty sketches; it has to end as a flat build without a signature does. The first has to leave the
    threshold in build_params.tsv, which is otherwise the file of the build with the default options
    (variants/tiny_tree); the second, with the default threshold spelled out, has to leave no such line, as the
    builds with the default options leave none; the third, with a threshold a ten-thousandth above the default, has
    to leave its line, as every threshold but the default does. The line is written in uniqsketch's main().

    The other side of that error: tree builds, -e and --max-homopolymer at their defaults, whose leaf sketch is
    empty and that have to end with exit status 0, as they did. With the driver's options, one of a genome under
    three names, whose signatures are those of the node in a level sketch (the common case: genomes too close for a
    leaf signature). And two that leave two level sketches of which one is of no byte, the second and the first:
    the error is for a tree without a signature in its leaf sketch and in every level sketch, and a build that
    looked at one level sketch would end these with it.

    Between the two, a tree build of three genomes that have within-group signatures and no other, with the
    driver's options. It ended with exit status 0, and a query takes no such index: it has to end with exit
    status 1 and a line of its own, the first one not being true of it (a sketch under the directory holds
    signatures), behind the files it wrote; and a query of what it left has to be refused, which is what the line
    says. The same three genomes under a tree whose first level joins all three, built with their within-group
    signatures, have to end with exit status 0: one signature in a level sketch, and the build ends as it did.

    The error again where the output directory holds no sketch file (two genomes too close for a leaf signature
    under a tree that does not join them: no level sketch is built and no within-group one): a sketch that is not
    there holds no signature. And not where the leaf sketch is no regular file (-o /dev/null on two unrelated
    genomes, whose only signatures are leaf ones): the size of a device says nothing of what was written to it, and
    the build has to end with exit status 0, as it did.

    Two tree builds of the three genomes of 300 bases with thresholds on the other side of the default, 0.3 and
    -1, which select what the default selects there: each has to leave its line in build_params.tsv, and a query
    of each index has to say the threshold. And a query of a copy of the fixture's index whose build_params.tsv
    names a threshold has to give the index's table and say the threshold, which a query of the index does not.
    """
    listed = ["-t", "2", "-o", "@OUT@/sketch_uniq.tsv", "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv", "@list_tiny.txt"]
    what = "a build with the default threshold names none: the build_params.tsv of the index and that of the tree build " \
           "of the three genomes of 300 bases have no line \"entropy\""
    tiny = os.path.join(work, "variants", TINY_TREE, "outdir", "build_params.tsv")
    if not os.path.exists(tiny):
        check("CLI", "-", what, False, "no %s: the tree build of the three genomes wrote none" % tiny)
        return
    with open(tiny) as fh:
        default = fh.read()
    with open(os.path.join(work, "idx", "outdir", "build_params.tsv")) as fh:
        named = [line.rstrip("\n") for line in (default + fh.read()).splitlines() if line.startswith("entropy")]
    check("CLI", "-", what, not named, "; ".join(named).replace("\t", " "))

    def sketch_sizes(name):
        """The bytes of the sketches a tree build left under cli/<name>: {file name: bytes}, the leaf sketch first."""
        out = os.path.join(work, CLI, name, "outdir")
        sketches = [os.path.join(work, CLI, name, "sketch_uniq.tsv")] + \
                   ([os.path.join(out, f) for f in sorted(os.listdir(out)) if f.startswith("sketch_")] if os.path.isdir(out) else [])
        return {os.path.basename(f): os.path.getsize(f) if os.path.exists(f) else -1 for f in sketches}

    def no_signature_error(name):
        return "Error: no reference got a signature at any level of the tree; the sketch %s/%s/sketch_uniq.tsv is empty and " \
               "no sketch under %s/%s/outdir holds a signature\n" % (CLI, name, CLI, name)

    def empty_index(name, options, params, what):
        rc, said, left = cli_run(bindir, work, name, "uniqsketch", BUILD + options + listed)
        want = no_signature_error(name)
        sizes = sketch_sizes(name)
        levels = sum(1 for f in sizes if f.startswith("sketch_level_"))
        check("CLI", "-", "a tree build with %s selects no signature and ends as a flat build does: exit status 1 and "
              "\"%s\", behind a leaf sketch and a level sketch of no byte" % (" ".join(options), want.strip()),
              rc == 1 and want in said and levels >= 1 and not any(sizes.values()),
              "exit %d; the error %s; %d level sketch(es); bytes of its %d sketches: %s" %
              (rc, "given" if want in said else "not given", levels, len(sizes), list(sizes.values())))
        got = cli_file(work, name, "outdir/build_params.tsv")
        check("CLI", "-", what, got == params.encode(), "build_params.tsv: %s" % (got or b"none").decode(errors="replace").replace("\n", " | "))

    empty_index("entropy_below_ceiling", ["-e", "0.9968"], default + "entropy\t0.9968\n",
                "its build_params.tsv is that of the build with the default options and the line \"entropy 0.9968\" after it")
    empty_index("homopolymer_1", ["--max-homopolymer=1", "--entropy=0.65"], default.replace("max_homopolymer\t0\n", "max_homopolymer\t1\n"),
                "its build_params.tsv is that of the build with the default options but for max_homopolymer: the default "
                "threshold, spelled out, leaves no line")
    empty_index("homopolymer_1_near", ["--max-homopolymer=1", "-e", "0.6501"],
                default.replace("max_homopolymer\t0\n", "max_homopolymer\t1\n") + "entropy\t0.6501\n",
                "its build_params.tsv is that file with the line \"entropy 0.6501\" after it: a threshold a ten-thousandth "
                "off the default is recorded")

    # The other side: tree builds with an empty leaf sketch that are no error.
    def write_genome(genome, sequences):
        """cli/<genome>.fa: one sequence, or one after the other."""
        with open(os.path.join(work, CLI, "%s.fa" % genome), "w") as fh:
            for i, seq in enumerate([sequences] if isinstance(sequences, str) else sequences):
                fh.write(">%s%s synthetic\n" % (genome, "_%d" % (i + 1) if i else "") +
                         "".join(seq[j:j + 70] + "\n" for j in range(0, len(seq), 70)))

    def tree_build(name, genomes, options=BUILD):
        """A tree build of `genomes` ((name, sequence or sequences)...) with the driver's options, or with `options`:
        its exit status, its "Error:" lines, and the bytes of its sketches (sketch_sizes)."""
        for genome, sequences in genomes:
            write_genome(genome, sequences)
        with open(os.path.join(work, CLI, "list_%s.txt" % name), "w") as fh:
            fh.write("".join("%s/%s.fa\n" % (CLI, genome) for genome, _ in genomes))
        rc, said, _ = cli_run(bindir, work, name, "uniqsketch", options + listed[:-1] + ["@%s/list_%s.txt" % (CLI, name)])
        return rc, [line for line in said.split("\n") if line.startswith("Error:")], sketch_sizes(name)

    def no_leaf_signature(name, genomes, what, holds, options=BUILD):
        """That build has to end with exit status 0, no "Error:" line, a leaf sketch of no byte, and `holds` (given
        the bytes of the level sketches, the coarsest level first, and of the within-group sketch, -1 where the
        build wrote none)."""
        rc, errors, sizes = tree_build(name, genomes, options)
        levels = [n for f, n in sizes.items() if f.startswith("sketch_level_")]
        check("CLI", "-", "a tree build of %s%s ends as it did: exit status 0 and no error, with a leaf sketch of no byte and %s" %
              (" and ".join(", ".join(genome for genome, _ in genomes).rsplit(", ", 1)),
               "" if options is BUILD else " with " + " ".join(options), what),
              rc == 0 and not errors and sizes.get("sketch_uniq.tsv") == 0 and holds(levels, sizes.get("sketch_group.tsv", -1)),
              "exit %d; %s; bytes of its sketches: %s" %
              (rc, errors[-1] if errors else "no \"Error:\" line", ", ".join("%s %d" % item for item in sizes.items())))

    blocks, genomes = gen_fixture.build()
    no_leaf_signature("same_genome", [("same%d" % i, genomes["D"]) for i in (1, 2, 3)],
                      "the node's signatures in a level sketch (one genome under three names: no k-mer is one reference's alone)",
                      lambda levels, group: any(n > 0 for n in levels))
    # Genome W of the fixture is the blocks WC and Z. With WC' for WC with a substitution every 81 bases, gW = WC Z,
    # gV = WC and gU = WC' Z have no signature but within-group ones: every k-mer of WC is in gW and in gV, every
    # k-mer of WC' is one substitution from one of theirs, and Z is in gW and in gU, so no k-mer is one reference's
    # alone with the margin (no leaf signature); the node of gW and gV has none against gU for the same reasons
    # (a level sketch of no byte); and within that node the k-mers of Z are gW's alone.
    wc, z = blocks["WC"], blocks["Z"]

    def substituted(seq, first, every=KMER):
        for at in range(first, len(seq), every):
            seq = gen_fixture.substitute(seq, at)
        return seq
    decoy = substituted(wc, 40)
    # Such a build ended with exit status 0, and a query takes no index without a signature in its leaf sketch or in
    # a level sketch: an error, in a line of its own, with the files it wrote left as they are.
    rc, errors, sizes = tree_build("only_group", [("gW", wc + z), ("gV", wc), ("gU", decoy + z)])
    want = "Error: no reference got a signature other than within-group ones; the sketch %s/only_group/sketch_uniq.tsv is " \
           "empty and no level sketch under %s/only_group/outdir holds a signature, and a query takes no index without a " \
           "signature in one of them" % (CLI, CLI)
    levels = [n for f, n in sizes.items() if f.startswith("sketch_level_")]
    written = [f for f in ("tree_index.tsv", "build_params.tsv", "leaves.tsv", "reachability.tsv")
               if cli_file(work, "only_group", "outdir/" + f)]
    check("CLI", "-", "a tree build of gW, gV and gU, whose only signatures are within-group ones (gW = WC Z, gV = WC and "
          "gU = WC' Z, WC' being WC with a substitution every %d bases), is an error: exit status 1 and the one line "
          "\"%s\", behind a leaf sketch and level sketches of no byte, a within-group sketch that holds signatures and "
          "the tree, the parameters, the leaves and the reachability table it wrote" % (KMER, want),
          rc == 1 and errors == [want] and sizes.get("sketch_uniq.tsv") == 0 and bool(levels) and not any(levels) and
          sizes.get("sketch_group.tsv", -1) > 0 and len(written) == 4,
          "exit %d; %s; bytes of its sketches: %s; %d of the 4 other files written" %
          (rc, " | ".join(errors)[:400] if errors else "no \"Error:\" line", ", ".join("%s %d" % item for item in sizes.items()),
           len(written)))
    # What the line says of a query: the tree query of that directory with that sketch is refused.
    index = "%s/only_group" % CLI
    rc, said, left = cli_run(bindir, work, "only_group_query", "querysketch", ["-t", "2", "--tree=%s/outdir" % index, "--ref",
                             "%s/sketch_uniq.tsv" % index, "--r1", "reads/S01_X2.fq", "--out", "@OUT@/out.tsv"])
    want = "Error: no sketch of the index holds a signature: %s/outdir, %s/sketch_uniq.tsv" % (index, index)
    errors = [line for line in said.split("\n") if line.startswith("Error:")]
    check("CLI", "-", "a query of what that build left is refused, as the build's line says: exit status 1 and the one "
          "line \"%s\", no table written" % want, rc == 1 and errors == [want] and not left,
          "exit %d; %s; written: %s" %
          (rc, " | ".join(errors)[:400] if errors else "no \"Error:\" line", ", ".join(left) or "nothing"))
    # Two level sketches of which one is of no byte. The same three genomes under four thresholds, the first of
    # which joins all three, and without within-group signatures: the node of all three has signatures in the first
    # level sketch (k-mers over Z, which it holds against no other node), and the level of gW and gV beside gU has
    # none, as above.
    no_leaf_signature("first_level", [("gW", wc + z), ("gV", wc), ("gU", decoy + z)],
                      "two level sketches of which the first alone holds signatures (the node of all three; no within-group sketch)",
                      lambda levels, group: len(levels) == 2 and levels[0] > 0 and levels[1] == 0 and group == -1,
                      ["--tree=40000,12000,4000,300", "--no-group-signatures"] + BUILD[2:])
    # The same build with its within-group signatures, which is the build of only_group with one signature in a
    # level sketch: it ends as it did. An error for every tree with an empty leaf sketch and within-group signatures
    # would end it with exit status 1.
    no_leaf_signature("level_and_group", [("gW", wc + z), ("gV", wc), ("gU", decoy + z)],
                      "two level sketches of which the first alone holds signatures, and a within-group sketch that holds "
                      "signatures: one signature in a level sketch, and the within-group ones are no error",
                      lambda levels, group: len(levels) == 2 and levels[0] > 0 and levels[1] == 0 and group > 0,
                      ["--tree=40000,12000,4000,300"] + BUILD[2:])
    # And the other way round. hC is two sequences, WC with a substitution every 81 bases from base 40 and from base
    # 20; hA1 and hA2 are both WC Z. The tree is read (--tree-file): hA1 and hA2 under a node at its second level, hC
    # and that node under the root. With the largest member as a node's representative the root is represented by
    # hC, whose every k-mer is one substitution from a k-mer of hA1 (no signature under the strict margin: a first
    # level sketch of no byte), and at the second level the node of hA1 and hA2 has k-mers over Z, which hC lacks.
    with open(os.path.join(work, CLI, "tree_second_level.tsv"), "w") as fh:
        fh.write("node_id\tname\tlevel\tparent_id\tis_leaf\tchildren\tfile_path\n"
                 "0\thC\t2\t4\tyes\t\t%s/hC.fa\n1\thA1\t2\t3\tyes\t\t%s/hA1.fa\n2\thA2\t2\t3\tyes\t\t%s/hA2.fa\n"
                 "3\tnodeA\t1\t4\tno\t1,2\t%s/hA1.fa\n4\tnodeM\t0\t-1\tno\t0,3\t%s/hC.fa\n" % ((CLI,) * 5))
    no_leaf_signature("second_level", [("hC", [decoy, substituted(wc, 20)]), ("hA1", wc + z), ("hA2", wc + z)],
                      "two level sketches of which the second alone holds signatures (the node of hA1 and hA2, both WC Z, beside "
                      "hC, which is WC' and WC with its substitutions 20 bases earlier; no within-group sketch)",
                      lambda levels, group: len(levels) == 2 and levels[0] == 0 and levels[1] > 0 and group == -1,
                      ["--tree=40000,300", "--tree-file=%s/tree_second_level.tsv" % CLI, "--node-representative=largest",
                       "--no-group-signatures"] + BUILD[2:])

    # No sketch file under the output directory, and no signature: genome D and D with a substitution every 2000
    # bases share every k-mer or differ in one base of it (no leaf signature under the strict margin), and thresholds
    # of 100, 50 and 10 k-mers do not join them, so there is no node, no level sketch and no within-group sketch.
    write_genome("D_near", substituted(genomes["D"], 1000, 2000))
    files = ["-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv"]
    apart = ["--tree=100,50,10"] + BUILD[2:] + ["-t", "2"]
    rc, said, _ = cli_run(bindir, work, "no_sketch_file", "uniqsketch",
                          apart + ["-o", "@OUT@/sketch_uniq.tsv"] + files + ["genomes/D.fa", "%s/D_near.fa" % CLI])
    want, sizes = no_signature_error("no_sketch_file"), sketch_sizes("no_sketch_file")
    check("CLI", "-", "a tree build with %s of genome D and of D with a substitution every 2000 bases, which the tree does not "
          "join, selects no signature and ends as a flat build does: exit status 1 and \"%s\", behind a leaf sketch of no "
          "byte and no other sketch file" % (apart[0], want.strip()),
          rc == 1 and want in said and sizes == {"sketch_uniq.tsv": 0},
          "exit %d; the error %s; bytes of its sketches: %s" %
          (rc, "given" if want in said else "not given", ", ".join("%s %d" % item for item in sizes.items())))
    # A leaf sketch that is no regular file: two unrelated genomes under the same thresholds have leaf signatures and
    # no other, and with -o /dev/null nothing the build can look at holds one.
    rc, said, _ = cli_run(bindir, work, "leaf_to_device", "uniqsketch", apart + ["-o", "/dev/null"] + files + ["genomes/D.fa", "genomes/U.fa"])
    errors = [line for line in said.split("\n") if line.startswith("Error:")]
    others = [f for f in sketch_sizes("leaf_to_device") if f != "sketch_uniq.tsv"]
    check("CLI", "-", "a tree build with %s of two unrelated genomes, whose only signatures are leaf ones, ends as it did with "
          "-o /dev/null: exit status 0 and no error, and no sketch file under its output directory" % apart[0],
          rc == 0 and not errors and not others,
          "exit %d; %s; sketch files: %s" % (rc, errors[-1] if errors else "no \"Error:\" line", ", ".join(others) or "none"))

    # Thresholds on the other side of the default: 0.3 and -1 (the filter switched off) select on the three genomes
    # of 300 bases what the default selects, their k-mers being random sequence. Each is recorded, and said by a query.
    with open(os.path.join(work, "variants", TINY_TREE, "sketch_uniq.tsv"), "rb") as fh:
        tiny_sketch = fh.read()
    for name, value in (("entropy_low", "0.3"), ("entropy_off", "-1")):
        rc, _, _ = cli_run(bindir, work, name, "uniqsketch", BUILD + ["-e", value] + listed)
        sketch, got = cli_file(work, name, "sketch_uniq.tsv"), cli_file(work, name, "outdir/build_params.tsv")
        check("CLI", "-", "a tree build of the three genomes of %d bases with -e %s: exit status 0, the leaf sketch of the build "
              "with the default options, and its build_params.tsv with the line \"entropy %s\" after it" % (TINY, value, value),
              rc == 0 and bool(tiny_sketch) and sketch == tiny_sketch and got == (default + "entropy\t%s\n" % value).encode(),
              "exit %d; the leaf sketch %s; build_params.tsv: %s" %
              (rc, "is the same" if sketch == tiny_sketch else "differs or is missing",
               (got or b"none").decode(errors="replace").replace("\n", " | ")))
        index = "%s/%s" % (CLI, name)
        rc, said, _ = cli_run(bindir, work, name + "_query", "querysketch", ["-t", "2", "--tree=%s/outdir" % index, "--ref",
                              "%s/sketch_uniq.tsv" % index, "--r1", "reads/S01_X2.fq", "--out", "@OUT@/out.tsv"])
        want = "Tree query: index built with --entropy=%s (the default is 0.65)\n" % value
        check("CLI", "-", "a query of that index says its threshold: exit status 0 and \"%s\"" % want.strip(),
              rc == 0 and want in said, "exit %d; the threshold %s" % (rc, "said" if want in said else "not said"))

    # The index with a threshold named in its build_params.tsv, as a build with -e 0.8 leaves it.
    top = os.path.join(work, CLI, "entropy_index")
    os.makedirs(os.path.join(top, "outdir"))
    shutil.copy(os.path.join(work, "idx", "sketch_uniq.tsv"), top)
    for f in QUERY_FILES:
        shutil.copy(os.path.join(work, "idx", "outdir", f), os.path.join(top, "outdir"))
    with open(os.path.join(top, "outdir", "build_params.tsv"), "a") as fh:
        fh.write("entropy\t0.8\n")
    index = "%s/entropy_index" % CLI
    rc, said, _ = cli_run(bindir, work, "entropy_query", "querysketch", ["-t", "2", "--tree=%s/outdir" % index, "--ref",
                          "%s/sketch_uniq.tsv" % index, "--r1", "reads/S01_X2.fq", "--out", "@OUT@/out.tsv"])
    want = "Tree query: index built with --entropy=0.8 (the default is 0.65)\n"
    table, plain = cli_file(work, "entropy_query", "out.tsv"), cli_file(work, "taken_querysketch", "out.tsv")
    with open(os.path.join(work, CLI, "taken_querysketch.log"), errors="replace") as fh:
        quiet = "--entropy=" not in fh.read()
    check("CLI", "-", "a query of the index with the line \"entropy 0.8\" added to its build_params.tsv: exit status 0, the "
          "table of the index, and \"%s\", which the query of the index does not say" % want.strip(),
          rc == 0 and bool(plain) and table == plain and want in said and quiet,
          "exit %d; the table %s; the threshold %s; the query of the index %s" %
          (rc, "is the same" if table == plain else "differs or is missing", "said" if want in said else "not said",
           "says none" if quiet else "says one"))


LEAF_SUMMARY = "%s of %s references hold no leaf signatures; they need within-group signatures or a family row to be reported at all"


def cli_leaf_summary(work):
    """CLI: what a tree build says of the references that it leaves without a leaf signature.

    One line, when it has written its leaf sketch: "N of M references hold no leaf signatures; they need
    within-group signatures or a family row to be reported at all". The build selects its within-group signatures
    after that, and then scans what each reference can be reported through (its "Reachability:" line and
    reachability.tsv), so the line says what such references need, and the scan which of them have it. The line
    said that they "are reachable only through within-group signatures and family rows": of a reference, too, that
    the Reachability line of the same build then counted among those with nothing at any level, and in a build
    that ends with exit status 1 because no query takes its index.

    Nothing is run here. The line is read from what the tree builds of cli_entropy_threshold said that leave a
    reference without a leaf signature, and N and M from the reachability.tsv that each of them wrote. Among those
    references there have to be some with within-group signatures, some with a family row alone and some with
    nothing at any level, and among the builds some that end with an "Error:" line and some that end without one:
    the words are the same in each. The end of a build is told by that line alone: the "Runtime(sec)" line, the
    last of a build that completes, is printed by a tool built with OpenMP and by no other. The build of two
    unrelated genomes there (leaf_to_device) selects leaf signatures for both and has to say no such line. Its
    sketch goes to /dev/null, where the scan finds none to count, so its reachability.tsv gives both references
    no leaf signature and is not read.
    """
    names = ("same_genome", "level_and_group", "first_level", "second_level", "only_group", "no_sketch_file",
             "entropy_below_ceiling", "homopolymer_1", "homopolymer_1_near", "entropy_low", "entropy_off")
    wrong, have, ends = [], {}, {}
    for name in names:
        log, table = os.path.join(work, CLI, name + ".log"), os.path.join(work, CLI, name, "outdir", "reachability.tsv")
        if not (os.path.exists(log) and os.path.exists(table)):
            wrong.append("%s: no log of it, or no reachability.tsv" % name)
            continue
        with open(log, errors="replace") as fh:
            lines = [line for line in fh.read().splitlines() if line.strip()]
        rows = tsv(table)
        leaf, status = rows[0].index("leaf_signatures"), rows[0].index("status")
        without = [r[status] for r in rows[1:] if r[leaf] == "0"]
        want = LEAF_SUMMARY % (len(without), len(rows) - 1)
        said = [i for i, line in enumerate(lines) if "references hold no leaf signatures" in line]
        scan = [i for i, line in enumerate(lines) if line.startswith("Reachability: ")]
        if not without or len(said) != 1 or lines[said[0]] != want or len(scan) != 1 or said[0] > scan[0]:
            wrong.append("%s: %s, where \"%s\" was to be said once, before the one Reachability line" %
                         (name, " | ".join("\"%s\"" % lines[i] for i in said) or "no such line", want))
        for s in without:
            have[s] = have.get(s, 0) + 1
        end = "an Error line" if lines and lines[-1].startswith("Error: ") else "another line"
        ends[end] = ends.get(end, 0) + 1
    quiet = os.path.join(work, CLI, "leaf_to_device.log")
    if not os.path.exists(quiet):
        wrong.append("leaf_to_device: no log of it")
    else:
        with open(quiet, errors="replace") as fh:
            if "references hold no leaf signatures" in fh.read():
                wrong.append("leaf_to_device: says such a line")
    check("CLI", "-", "a tree build that leaves references without a leaf signature says once, before its Reachability line, "
          "\"%s\", N and M as its reachability.tsv counts them: %d builds of the command lines above (%s), whose references "
          "without a leaf signature have within-group signatures, a family row alone or nothing at any level, and which end "
          "with an error or without one; the tree build of two unrelated genomes with -o /dev/null says no such "
          "line" % (LEAF_SUMMARY % ("N", "M"), len(names), ", ".join(names)),
          not wrong and all(have.get(s) for s in ("group", "family", "none")) and sorted(ends) == ["an Error line", "another line"],
          "; ".join(wrong) or "references without a leaf signature by their status in reachability.tsv: %s; last lines of the builds: %s" %
          (", ".join("%s %d" % item for item in sorted(have.items())), ", ".join("%s %d" % item for item in sorted(ends.items()))))


def cli_no_signature(bindir, work):
    """CLI: what a flat build says of a reference that ends without a signature, with --run-margin and without it.

    The warning of a pool that the filters consumed names the run margin when the option is on, and the build's
    last line says what would reach the reference for each margin in force: a larger --run-margin or none first,
    then the remedies of the substitution margin, which alone are no advice where the run margin consumed the
    pool. (Nor is a larger --run-margin one where another filter consumed it; the line names it there too, and no
    check here holds it to that.) A pool that was empty to begin with is not the run margin's doing, and the line
    is then that of the build without the option. Without the option both lines are what they were before it, for
    a pool that a filter consumed as well.
    """
    n = gen_fixture.RUN_MARGIN
    on, strict = ["--run-margin=%d" % n], ["--min-margin=2", "--strict-margin"]
    larger = " a larger --run-margin or none,"
    lower = " a lower --min-margin, dropping --strict-margin or"
    tree = " a --tree index (which adds within-group signatures and family-level calls) would reach them"

    def build(lst, options):
        name = "pool_%s_%s" % (lst, "".join(c for c in "".join(options) if c.isalnum()) or "plain")
        rc, said, _ = cli_run(bindir, work, name, "uniqsketch", BUILD[2:] + options +
                              ["-o", "@OUT@/sketch_uniq.tsv", "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv", "@%s/%s.txt" % (CLI, lst)])
        sketch = os.path.join(work, CLI, name, "sketch_uniq.tsv")
        lines = said.splitlines()
        return dict(rc=rc, sketched=sorted(set(r[2] for r in tsv(sketch))) if os.path.exists(sketch) else [],
                    warned=[l for l in lines if l.startswith("Warning: ") and "no signatures selected" in l],
                    last=[l for l in lines if "references hold no signatures" in l])

    def got(b):
        return "exit %d; signatures of %s; warning: %s; last line: %s" % (
            b["rc"], ", ".join(b["sketched"]) or "no reference", " | ".join(b["warned"]) or "none", " | ".join(b["last"]) or "none")

    # The pool of run3 is the run margin's to consume: without the option the three references have signatures,
    # with the substitution margin and without it, and neither line is said.
    plain, safe = build("consumed", []), build("consumed", strict)
    check("CLI", "-", "uniqsketch without --run-margin on %s, %s and U, with the strict margin and without it: the three have "
          "signatures, and no line of a reference without one" % (RUN_SHORT, RUN_LONG),
          all(b["rc"] == 0 and b["sketched"] == sorted([RUN_SHORT, RUN_LONG, "U"]) and not b["warned"] and not b["last"]
              for b in (plain, safe)), "%s || with the strict margin: %s" % (got(plain), got(safe)))
    warning = "Warning: %s: no signatures selected from %d unique k-mer(s) (entropy, homopolymer, margin or run-margin filter " \
              "consumed the pool); it can never be reported" % (RUN_SHORT, KMER - n)
    for options, advice in ((on, larger + " or" + tree), (strict + on, larger + lower + tree)):
        b = build("consumed", options)
        last = "1 of 3 references hold no signatures and can never be reported;" + advice
        check("CLI", "-", "uniqsketch %s on %s, %s and U: %s, whose %d unique k-mers all hold a run of %d bases where %s has "
              "%d, gets no signature; the warning names the run margin among the filters that consumed its pool, and the last "
              "line is \"%s\"" % (" ".join(options), RUN_SHORT, RUN_LONG, RUN_SHORT, KMER - n, n - 1, RUN_LONG, n, last),
              b["rc"] == 0 and b["sketched"] == sorted([RUN_LONG, "U"]) and b["warned"] == [warning] and b["last"] == [last], got(b))
    # A reference without a k-mer of its own: the candidate scan has named it, and the run margin has consumed nothing.
    for options, advice in (([], ""), (strict, ";" + lower + tree)):
        last = "1 of 2 references hold no signatures and can never be reported" + advice
        off, with_run = build("nothing", options), build("nothing", options + on)
        check("CLI", "-", "uniqsketch %s on part, which has no k-mer of its own, and U: with %s and without it the last line is "
              "\"%s\", the line of a build without the option (an empty pool is not the run margin's doing)" %
              (" ".join(options) or "without a margin", on[0], last),
              all(b["rc"] == 0 and b["sketched"] == ["U"] and not b["warned"] and b["last"] == [last] for b in (off, with_run)),
              "%s || with %s: %s" % (got(off), on[0], got(with_run)))
    # A pool that a filter consumed, in a build without the option: X1 and X1s are one substitution apart, so the
    # strict margin leaves neither a signature. The warning of each names the three filters it named before the
    # option and no run margin, and the last line the remedies of the substitution margin alone.
    b = build("margin", strict)
    warnings = ["Warning: %s: no signatures selected from %d unique k-mer(s) (entropy, homopolymer or margin filter consumed "
                "the pool); it can never be reported" % (name, KMER) for name in ("X1", "X1s")]
    last = "2 of 3 references hold no signatures and can never be reported;" + lower + tree
    check("CLI", "-", "uniqsketch %s without --run-margin on X1, X1s and U: X1 and X1s, whose %d unique k-mers each are one "
          "substitution from the other's, get no signature; the warning of each names the entropy, homopolymer or margin "
          "filter and no run margin, and the last line is \"%s\", the lines of a build before the option" %
          (" ".join(strict), KMER, last),
          b["rc"] == 0 and b["sketched"] == ["U"] and sorted(b["warned"]) == warnings and b["last"] == [last], got(b))


def cli_run_margin_pair(work, G, far, name, options):
    """CLI: what a tree build of the fixture's genomes with --run-margin selects for H6 and H7 (the build cli/<name>).

    The builds of list_run.txt hold the option on a pair made for it and leave H6 and H7 out (gen_fixture.py says
    why). This build, made for the two lines of build_params.tsv, is of list.txt: the one build of the test that
    has the option and those two genomes, which differ by a run of six bases against seven. Without the option
    each has as leaf signatures its k-mers that are two substitutions or more from every k-mer of the other
    (`far`, to which index_checks holds the index), and 71 and 72 of them hold the run: H6's are what a read of H7
    shows after one base lost from its run, H7's what a read of H6 shows after one base gained in its run, the
    hits behind S45 and S44. Both runs have gen_fixture.RUN_MARGIN bases or more, so with that margin the build
    has to select none of them, and it has to refuse nothing else of the two genomes. What a read of the other
    shows after such an error is made here from the two sequences, for every run of that length or more
    (one_base_off), and the leaf signatures of each have to be the k-mers of `far` that are none of those, all of
    them, each at its position, and no other k-mer: 599 for each, the 670 and 671 less the ones that hold the
    run. Neither genome reaches the quota, so the build chooses nothing there; and the threshold that the command
    line gives with -e is below the default, so it refuses no k-mer that the default admits, and the default
    refuses none of `far`.

    The margin is in every selection of a build, and the lines of a node are k-mers of its representative: the
    index has lines across the run in each of its level sketches, those of the node of the two at the levels
    where it is scored and those of the two leaves at the level where each stands alone. So no line of any sketch
    of the build may be a k-mer of either genome that holds the run, whatever reference the line names.

    The pair of list_run.txt has runs of three bases against four, and a base gained in a run of three is below
    the margin: the builds of that list refuse for a base lost alone. H7's signatures across the run are refused
    for a base gained in a run inside the k-mer, and a uniqsketch that does not ask about one passes every other
    check of this test.

    Nothing here follows the number of a leaf or of a node, or the order of a sketch's lines: a leaf signature is
    taken by the name of its reference and its position, a line across the run by its k-mer. The build has the
    two threads of cli_command whatever the driver is given. No query is made of the build, so what S44 and S45
    give on an index with the margin is not held, and neither is what another margin than this one selects.
    """
    n = gen_fixture.RUN_MARGIN
    # The positions of either genome whose k-mer holds the run and a base on either side of it.
    at_run = {g: range(gen_fixture.RUN_AT + RUN_BASES[g] - KMER + 1, gen_fixture.RUN_AT) for g in RUN_BASES}
    # What the build has to select for each, as {position: k-mer}, and the positions that the option takes from
    # `far`, which have to be the ones that hold the run, by their number and by where they lie.
    want, taken = {}, {}
    for own, other in (("H6", "H7"), ("H7", "H6")):
        shown = one_base_off(G[other], n)
        want[own] = {p: k for p, k in far[own].items() if k not in shown}
        taken[own] = sorted(set(far[own]) - set(want[own]))
    figures = all(len(want[g]) == RUN_MARGIN_SIGNATURES[g] and len(taken[g]) == RUN_SIGNATURES[g] and
                  taken[g] == sorted(p for p in far[g] if p in at_run[g]) for g in far)

    def lines(top, sketch):
        return tsv(os.path.join(top, sketch)) if os.path.exists(os.path.join(top, sketch)) else None

    # The leaf signatures that the build has for each, by the name on the line, as (position, k-mer), and the
    # positions at which they are not what is wanted: no signature, another k-mer, a signature too many.
    built, index = os.path.join(work, CLI, name), os.path.join(work, "idx")
    leaf = lines(built, "sketch_uniq.tsv") or []
    got = {g: [(int(r[5]), r[0]) for r in leaf if r[2] == g] for g in far}
    at = {g: dict(got[g]) for g in far}
    differ = {g: sorted(p for p in set(want[g]) | set(at[g])
                        if p not in want[g] or at[g].get(p) not in (want[g][p], gen_reads.revcomp(want[g][p]))) for g in far}
    exact = all(len(got[g]) == len(at[g]) and not differ[g] for g in far)
    # The k-mers of either genome that hold the run, on either strand, and the lines of each sketch that are one:
    # the leaf sketch, the level sketches, the within-group sketch (None: no such file).
    across = set(G[g][p:p + KMER] for g in RUN_BASES for p in at_run[g])
    across |= set(gen_reads.revcomp(k) for k in across)
    sketches = ["sketch_uniq.tsv"] + [os.path.join("outdir", f) for f in QUERY_FILES if f.startswith("sketch_level_")] + \
               [os.path.join("outdir", "sketch_group.tsv")]

    def held(top):
        return [None if rows is None else sum(1 for r in rows if r[0] in across) for rows in (lines(top, f) for f in sketches)]

    here, there = held(built), held(index)
    check("CLI", "-", "a tree build of the genomes with %s: the leaf signatures of H6 and of H7 are the k-mers of each that "
          "are two substitutions or more from every k-mer of the other, less those that a read of the other shows after "
          "one base gained or lost in a run of %d bases or more, all of them, each at its position, and no other k-mer, "
          "which is %s, those left out being the ones that hold the run in which the two differ; and no line of a sketch "
          "of the build (leaf sketch, level sketches, within-group sketch) is a k-mer of either that holds that run, "
          "where the index has such lines in its leaf sketch and in each of its level sketches" %
          (" ".join(options), n, " and ".join("%d of %d for %s" % (RUN_MARGIN_SIGNATURES[g], RUN_MARGIN_SIGNATURES[g] +
                                                                    RUN_SIGNATURES[g], g) for g in sorted(far))),
          figures and exact and all(c == 0 for c in here) and all(there[:-1]),
          "%s; lines that are a k-mer across the run, in the leaf sketch, the level sketches and the within-group sketch: "
          "%s in the build, %s in the index" %
          ("; ".join("%s: %d leaf signatures at %d positions, %d position(s) at which they differ from the %d expected%s "
                     "(the %d such k-mers less %d, %d of which hold the run)" %
                     (g, len(got[g]), len(at[g]), len(differ[g]), len(want[g]),
                      (": %s" % ",".join(map(str, differ[g][:8]))) if differ[g] else "", len(far[g]), len(taken[g]),
                      sum(1 for p in taken[g] if p in at_run[g])) for g in sorted(far)),
           ", ".join("no file" if c is None else str(c) for c in here),
           ", ".join("no file" if c is None else str(c) for c in there)))


def cli_entropy_with_run_margin(bindir, work, G, far):
    """CLI: -e and --run-margin on one command line. Each has its checks above, and none of them gives both.

    uniqsketch's main() looks at the two values one after the other and writes the two lines of build_params.tsv
    one after the other. A tree build of the fixture's genomes with a threshold off the default and the margin on
    has to leave the file of the build with the default options (the index) and after it the line of the
    threshold, then the line of the margin. A command line on which neither value can be used has to be refused
    with the message of each, that of -e first, exit status 1 and nothing written. Both checks hold what the tool
    does today, the order of the lines and of the messages included: without them a main() that left out the line
    of the threshold where the margin is on, wrote the two lines in the other order, or said the refusal of the
    margin only where nothing was refused before it, passed every check.

    The tree build is also the one build of the test that has the margin and the genomes H6 and H7, which
    list_run.txt leaves out, and a third check holds what it selects for those two (cli_run_margin_pair).
    """
    n = gen_fixture.RUN_MARGIN
    options = ["-e", "0.3", "--run-margin=%d" % n]
    with open(os.path.join(work, "idx", "outdir", "build_params.tsv")) as fh:
        want = fh.read() + "entropy\t0.3\nrun_margin\t%d\n" % n
    rc, _, _ = cli_run(bindir, work, "entropy_run_margin", "uniqsketch", cli_command("uniqsketch", options))
    got = cli_file(work, "entropy_run_margin", "outdir/build_params.tsv")
    check("CLI", "-", "a tree build of the genomes with %s: exit status 0, and its build_params.tsv is that of the index with "
          "the lines \"entropy 0.3\" and \"run_margin %d\" after it, in that order" % (" ".join(options), n),
          rc == 0 and got == want.encode(),
          "exit %d; build_params.tsv: %s" % (rc, (got or b"none").decode(errors="replace").replace("\n", " | ")))
    cli_run_margin_pair(work, G, far, "entropy_run_margin", options)
    options = ["-e", "1", "--run-margin=1"]
    first = "uniqsketch: -e 1 %s\n" % (NO_KMER_PASSES % (KMER, "0.996893", KMER))
    second = "uniqsketch: --run-margin must be 0 (off) or at least 2 and less than k (%d): the bases of the shortest run " \
             "whose misreading by one base is guarded against\n" % KMER
    rc, said, left = cli_run(bindir, work, "refused_entropy_run_margin", "uniqsketch", cli_command("uniqsketch", options),
                             refusal=True)
    at = [said.find(first), said.find(second)]
    check("CLI", "-", "uniqsketch %s is refused for both values: exit status 1, the message of -e and after it \"%s\", "
          "nothing written" % (" ".join(options), second.strip()),
          rc == 1 and 0 <= at[0] < at[1] and not left,
          "exit %d; the message of -e %s, that of --run-margin %s%s; written: %s" %
          (rc, "given" if at[0] >= 0 else "not given", "given" if at[1] >= 0 else "not given",
           " before it" if 0 <= at[1] < at[0] else "", ", ".join(left) or "nothing"))


def cli_samples_without_kmers(R, reads):
    """RULE: a sample that holds no k-mer of the index's length says so, once, with its number of reads; others do not."""
    warning = re.compile(r"^Warning: the sample has no k-mer of length %d: (\d+) read\(s\) read, none of them holds one " %
                         KMER, re.M)
    for case, n in sorted(reads.items()):
        got = warning.findall(R[case].err)
        check("RULE", case, "stderr has the warning once: no k-mer of length %d, %d read(s) read" % (KMER, n),
              got == [str(n)], str(got))
    for case in ("K_short_r2", "S20_NEG", "S01_X2", "S25_X3_gz"):
        check("RULE", case, "no warning: the sample holds k-mers", "has no k-mer of length" not in R[case].err)


def cli_tree_twice(bindir, work):
    """CLI: --tree given twice is refused. The second list used to be added to the first and one tree built of both."""
    for i, second in enumerate(["--tree=10000,1000,300", BUILD[0]]):
        rc, said, left = cli_run(bindir, work, "tree_twice_%d" % i, "uniqsketch", cli_command("uniqsketch", [second]))
        want = "uniqsketch: %s: the option is given twice (before as %s)" % (second, BUILD[0])
        check("CLI", "-", "uniqsketch %s ... %s is refused: exit status 1, both lists named, nothing written" % (BUILD[0], second),
              rc == 1 and want in said and not left,
              "exit %d; the message %s; written: %s" % (rc, "given" if want in said else "not given", ", ".join(left) or "nothing"))


# The bytes that are no base and that vendor/nthash.hpp has a seed for all the same (seedTab[1], [3], [4] and [7], the
# slots it reads the complements of A, C, T and G from), each with the base of genome D whose place it takes in
# cli/seeded.fa. A flat build with -c1000 cuts the 40000 bases of D into windows of 40 and takes the first usable
# candidate of each: the first byte stands at the head of a window, so that the window's first candidate has it as
# its first base, and the others in the middle of one, so that the first candidates of two windows hold each
# among their middle bases.
SEEDED_BYTES = ((0x01, 5000), (0x03, 15020), (0x04, 25020), (0x07, 35020))


def cli_seeded_bytes(bindir, work, G):
    """CLI: a reference whose sequence holds a byte that is no base and that ntHash hashes all the same.

    A k-mer with an N, another IUPAC letter or any other byte without a seed gets no hash and is no candidate. The
    bytes 0x01, 0x03, 0x04 and 0x07 have a seed, so the k-mers of cli/seeded.fa that hold one are candidates, and
    the selection of a flat build of it beside genome U asks the entropy filter about them. The filter counted
    such a byte past its counters when it stood among the first three bases of the k-mer, and the build ended in a
    segmentation fault; further on it read the byte as T, and the k-mer became a signature with the byte in it, or
    with the N that the canonical form has in its place, in a sketch that querysketch refuses. The filter has to
    refuse every such k-mer: the build ends with exit status 0, and its sketch holds signatures of both
    references, of A, C, G and T alone, none of them over one of the four bytes.
    """
    seq = bytearray(G["D"].encode())
    for byte, at in SEEDED_BYTES:
        seq[at] = byte
    with open(os.path.join(work, CLI, "seeded.fa"), "wb") as fh:
        fh.write(b">seeded genome D with four bytes that are no base\n" +
                 b"".join(bytes(seq[i:i + 70]) + b"\n" for i in range(0, len(seq), 70)))
    rc, _, _ = cli_run(bindir, work, "seeded", "uniqsketch", BUILD[2:] + ["-t", "2", "-o", "@OUT@/sketch_uniq.tsv",
                       "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv", "%s/seeded.fa" % CLI, "genomes/U.fa"])
    # A line of the sketch: signature, number, reference, number of references, contig, position (from 0).
    rows = [line.split(b"\t") for line in (cli_file(work, "seeded", "sketch_uniq.tsv") or b"").split(b"\n") if line]
    whole = all(len(r) == 6 and r[5].isdigit() for r in rows)
    held = [sum(1 for r in rows if r[2:3] == [name]) for name in (b"seeded", b"U")]
    other = sum(1 for r in rows if r[0].strip(b"ACGT"))
    over = sum(1 for r in rows if r[2:3] == [b"seeded"] and any(int(r[5]) <= at < int(r[5]) + KMER for _, at in SEEDED_BYTES)) \
        if whole else -1
    check("CLI", "-", "a flat build of genome D with the bytes %s in place of four bases, beside genome U: exit status 0, "
          "signatures of both, each of A, C, G and T alone and none over one of the four bytes" %
          ", ".join("0x%02X" % byte for byte, _ in SEEDED_BYTES), rc == 0 and whole and all(held) and not other and not over,
          "exit %d; signatures: %d of the genome with the bytes, %d of U; %d with a byte other than A, C, G, T; %s over "
          "one of the four bytes" % (rc, held[0], held[1], other, over if whole else "lines of other than six fields; none counted"))


# A reference comparesketch cannot use: the list (cli_inputs), the file named after "Error: ", and the reason
# ({base}: the first base of genome D). The three compression formats are told by the file's first bytes, before
# anything is read or written.
UNUSABLE_REFERENCES = [
    ("cut", "cut.fa.gz", " (truncated or corrupt file?)"),
    ("corrupt", "corrupt.fa.gz", " (truncated or corrupt file?)"),
    ("bzip2", "bzip2.fa.bz2", " is bzip2-compressed; references must be plain or gzip-compressed"),
    ("xz", "xz.fa.xz", " is xz-compressed; references must be plain or gzip-compressed"),
    ("zip", "zip.fa.zip", " is zip-compressed; references must be plain or gzip-compressed"),
    ("nohdr", "nohdr.fa", ": text before the first header line: line 1 starts with '{base}', not '>'"),
    ("late", "late.fa", ": text before the first header line: line 1 starts with '{base}', not '>'"),
]

# A reference that holds no k-mer of length k, which comparesketch compares as the genome of no k-mer positions it
# is, as it always did, and now names after "Warning: " with the reason, as uniqsketch names such a file: the list
# (cli_inputs), the file, and the reason.
WARNED_REFERENCES = [
    ("short", "short.fa", ": no k-mer of length %d (1 sequence(s), the longest of %d bases)" % (KMER, KMER - 1)),
    ("empty", "empty.fa", ": no k-mer of length %d (no sequence)" % KMER),
]


def cli_compare_inputs(bindir, work, G):
    """CLI: comparesketch names a reference it cannot use and writes no row, and warns of one without a k-mer, whose
    rows are zeros; before, each of them got rows, exit status 0, and nothing was said."""
    def compare(name, list1, list2, options=()):
        rc, said, _ = cli_run(bindir, work, name, "comparesketch", ["-t", "2", "-k%d" % KMER, "-o", "@OUT@/sim.tsv"] +
                              list(options) + ["%s/%s.txt" % (CLI, list1), "%s/%s.txt" % (CLI, list2)])
        return rc, said, cli_file(work, name, "sim.tsv")

    reasons = {lst: (file, reason.format(base=G["D"][0])) for lst, file, reason in UNUSABLE_REFERENCES}

    def named(said, *lists):
        """The "Error: " lines are those of these files and no other, in this order, each with its reason."""
        errors = [l for l in said.splitlines() if l.startswith("Error: ")]
        return len(errors) == len(lists) and all(l.startswith("Error: %s/%s" % (CLI, reasons[lst][0])) and reasons[lst][1] in l
                                                 for l, lst in zip(errors, lists))

    def warned(said, *lists):
        """The "Warning: " lines are those of these files and no other, in this order, each with its reason and what follows."""
        warnings = [l for l in said.splitlines() if l.startswith("Warning: ")]
        line = {lst: "Warning: %s/%s%s; its rows have similarity 0" % (CLI, file, reason) for lst, file, reason in WARNED_REFERENCES}
        return warnings == [line[lst] for lst in lists]

    def rows(list1, list2):
        """The table of two lists of genome names: a name without a k-mer (short, empty) has no position."""
        table = ["ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity"]
        for ref1 in list1:
            for ref2 in list2:
                n = len(G[ref2]) - KMER + 1 if ref2 in G else 0
                found = ref1 == ref2 and n > 0
                table.append("%s\t%s\t%d\t%d\t%d" % (ref2, ref1, 0 if found else n, n, found))
        return ("\n".join(table) + "\n").encode()

    def left(table):
        return "none or empty" if not table else "%d bytes" % len(table)

    plain = cli_file(work, "taken_comparesketch", "sim.tsv")
    for what, lst in (("a gzip reference", "D"), ("comment lines before a reference's header line", "comment")):
        for side, lists in (("LIST2", ("pair", lst)), ("LIST1", (lst, "pair"))):
            rc, said, table = compare("%s_%s" % (lst, side), *lists)
            check("CLI", "-", "comparesketch with %s in %s: the table of the plain file" % (what, side),
                  rc == 0 and plain and table == plain,
                  "exit %d; the table %s" % (rc, "is the same" if table == plain else "differs or is missing"))
    for lst, file, reason in WARNED_REFERENCES:
        for side, lists, names in (("LIST2", ("pair", lst), (("D", "U"), (lst, "U"))), ("LIST1", (lst, "pair"), ((lst, "U"), ("D", "U")))):
            rc, said, table = compare("%s_%s" % (lst, side), *lists)
            check("CLI", "-", "comparesketch with %s in %s: exit status 0, \"Warning: %s/%s%s; its rows have similarity 0\" once "
                  "and no error, and the table with its rows of zeros" % (file, side, CLI, file, reason),
                  rc == 0 and warned(said, lst) and named(said) and table == rows(*names),
                  "exit %d; the file %s; table: %s" % (rc, "warned of once" if warned(said, lst) else "not warned of alone and with "
                                                         "the reason", "the expected one" if table == rows(*names) else left(table)))
    for lst, (file, reason) in ((u[0], reasons[u[0]]) for u in UNUSABLE_REFERENCES):
        early = "compressed" in reason                  # refused before the table is opened: no file at all
        for side, lists in (("LIST2", ("pair", lst)), ("LIST1", (lst, "pair"))):
            rc, said, table = compare("%s_%s" % (lst, side), *lists)
            check("CLI", "-", "comparesketch with %s in %s is an error: exit status 1, \"Error: %s/%s%s\" and no other, %s" %
                  (file, side, CLI, file, reason, "nothing written" if early else "no row written"),
                  rc == 1 and named(said, lst) and (table is None if early else not table),
                  "exit %d; the file %s; table: %s" % (rc, "named" if named(said, lst) else "not named alone and with the reason",
                                                      "none" if table is None else "%d bytes" % len(table)))
    rc, said, table = compare("two_LIST2", "pair", "two")
    both = named(said, "cut") and warned(said, "short")
    check("CLI", "-", "comparesketch with cut.fa.gz and short.fa in LIST2: exit status 1, cut.fa.gz named and short.fa warned of, "
          "no row written", rc == 1 and both and not table,
          "exit %d; %s; table: %s" % (rc, "both said" if both else "not both said", left(table)))
    rc, said, table = compare("cut_last_LIST1", "last", "pair", ["-t", "1"])
    check("CLI", "-", "comparesketch -t 1 with cut.fa.gz as the last of three LIST1 genomes: exit status 1, the file named, "
          "and the rows of the two genomes before it are not left behind", rc == 1 and named(said, "cut") and not table,
          "exit %d; table: %s" % (rc, left(table)))
    rc, said, table = compare("first_LIST1", "first", "pair", ["-t", "1"])
    said_of = named(said, "nohdr") and warned(said, "short")
    check("CLI", "-", "comparesketch -t 1 with short.fa and nohdr.fa as the first two of three LIST1 genomes: exit status 1, "
          "short.fa warned of and compared, nohdr.fa named, and the rows of short.fa not left behind", rc == 1 and said_of and not table,
          "exit %d; %s; table: %s" % (rc, "; ".join(l for l in said.splitlines() if l.startswith(("Error: ", "Warning: "))), left(table)))
    rc, said, table = compare("cut_LIST1_m0", "cut", "pair", ["-m", "0"])
    check("CLI", "-", "comparesketch -m 0 (one LIST2 genome a batch) with cut.fa.gz in LIST1: exit status 1, the file named, "
          "no row written", rc == 1 and named(said, "cut") and not table, "exit %d; table: %s" % (rc, left(table)))
    rc, said, table = compare("cut_last_LIST2_m0", "pair", "last", ["-m", "0"])
    check("CLI", "-", "comparesketch -m 0 with cut.fa.gz as the last of three LIST2 genomes, met after the two batches before "
          "it were compared: exit status 1, the file named, no row written", rc == 1 and named(said, "cut") and not table,
          "exit %d; table: %s" % (rc, left(table)))
    # The table into a pipe, which cannot be emptied: the rows of the genomes before the file stay, as they were
    # written, and the file gets none.
    try:
        piped = subprocess.run([os.path.join(bindir, "comparesketch"), "-t", "1", "-k%d" % KMER, "-o", "/dev/stdout",
                                "%s/last.txt" % CLI, PAIR], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=300)
        rc, rows, said = piped.returncode, piped.stdout.decode(errors="replace").splitlines(), piped.stderr.decode(errors="replace")
    except subprocess.TimeoutExpired:
        rc, rows, said = -1, [], ""
    want = ["ref1\tref2\tuniq_ref1\tall_ref1\tsimilarity"]
    for ref2 in "UD":
        for ref1 in "DU":
            n = len(G[ref1]) - KMER + 1
            want.append("%s\t%s\t%d\t%d\t%d" % (ref1, ref2, 0 if ref1 == ref2 else n, n, ref1 == ref2))
    check("CLI", "-", "comparesketch -t 1 -o /dev/stdout, a pipe, with cut.fa.gz as the last of three LIST1 genomes: exit "
          "status 1, the file named, the rows of the two genomes before it and no row of cut.fa.gz",
          rc == 1 and named(said, "cut") and rows == want, "exit %d; %d lines on stdout for %d" % (rc, len(rows), len(want)))


def cli_build_unreadable(bindir, work):
    """CLI: a build names a gzip reference that cannot be read to its end, and does not take it for want of memory.

    The file cut to half its bytes and the one with bytes inverted (cli_inputs), each with genome U, in a flat build
    and in a tree build into a copy of the index's directory with the earlier leaf sketch as -o. What the files'
    reader says is a defect of the file: one line that names the file and ends "(truncated or corrupt file?)", exit
    status 1. It is not what it says when it is refused memory, which ends the run with "not enough memory" and,
    tree made, takes the sketch under -o back: a line reader that took any error of the files' reader for that one
    would say so here. comparesketch is held to the same by cli_compare_inputs.
    """
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    for kind in ("cut", "corrupt"):
        ends = []
        for mode, options in (("flat", flat), ("tree", BUILD)):
            name = "unreadable_%s_%s" % (kind, mode)
            if mode == "tree":
                earlier_index(work, name)
                out = os.path.join("variants", name)
            else:
                out = os.path.join(CLI, name)
                shutil.rmtree(os.path.join(work, out), ignore_errors=True)
                os.makedirs(os.path.join(work, out))
            sketch = os.path.join(out, "sketch_uniq.tsv")
            log = os.path.join(work, CLI, name + ".log")
            rc = run([os.path.join(bindir, "uniqsketch")] + options + ["-t", "2", "-o", sketch, "-f", out + "/outdir", "-r",
                      out + "/db.tsv", "@%s/%s.txt" % (CLI, kind)], work, log)
            with open(log, errors="replace") as fh:
                said = fh.read()
            got = [line for line in said.splitlines() if line.startswith("Error")]
            named = len(got) == 1 and got[0].startswith("Error: %s/%s.fa.gz: " % (CLI, kind)) and \
                got[0].endswith(" (truncated or corrupt file?)")
            memory = "not enough memory" in said
            taken = ("uniqsketch: removed %s (-o)" % sketch) in said
            ends.append((rc == 1 and named and not memory and not taken,
                         "%s build: exit %d, %d Error line(s): %s%s%s" %
                         (mode, rc, len(got), " | ".join(got)[:200], "; want of memory is named" if memory else "",
                          "; a removal of the sketch is said" if taken else "")))
        check("CLI", "-", "uniqsketch with %s.fa.gz among its references, in a flat build and in a tree build over an earlier "
              "index: exit status 1 and one line, \"Error: %s/%s.fa.gz: ... (truncated or corrupt file?)\"; no line says "
              "\"not enough memory\" and none that the sketch under -o was removed" % (kind, CLI, kind),
              all(ok for ok, _ in ends), "; ".join(("" if ok else "NOT SO: ") + what for ok, what in ends))


def cli_cluster_member_unreadable(bindir, work):
    """CLI: --cluster names a reference it cannot read to its end though the file stands for no cluster.

    --cluster scans the representative of each cluster and no other member. Genome D cut to half its gzip bytes
    and D with bytes inverted (cli_inputs) hold a part of D's k-mers and are clustered under D, between D and U: read
    by the clustering alone, which loops while records come, each was taken for what was left of it (cut: 19030 of
    D's 39920 k-mer positions in clusters.tsv), and the build ended with exit status 0 and nothing said, whatever
    zlib was loaded. The clustering asks its reader how each file ended: exit status 1 and scanFasta's line, with
    clusters.tsv written (the member under D) and no sketch, by MinHash and with --exact.

    The question is the reader's error, so it holds for a file that a read error ends as well, gzip or plain. A
    directory given as a reference is one: its read fails, and it has no k-mer. With --exact it is clustered under
    D, and the build ended with exit status 0 and a sketch of D and U; now it ends as above, with the words of the
    read error. (By MinHash a reference without a k-mer stands for a cluster of its own, where its scan refused
    the directory before as it does now.)
    """
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    for kind in ("cut", "corrupt"):
        ends = []
        for mode, options in (("minhash", ["--cluster=30000"]), ("exact", ["--cluster=30000", "--exact"])):
            name = "cluster_member_%s_%s" % (kind, mode)
            out = os.path.join(CLI, name)
            shutil.rmtree(os.path.join(work, out), ignore_errors=True)
            os.makedirs(os.path.join(work, out))
            with open(os.path.join(work, CLI, name + ".txt"), "w") as fh:
                fh.write("genomes/D.fa\n%s/%s.fa.gz\ngenomes/U.fa\n" % (CLI, kind))
            sketch = os.path.join(out, "sketch_uniq.tsv")
            log = os.path.join(work, CLI, name + ".log")
            rc = run([os.path.join(bindir, "uniqsketch")] + flat + options + ["-t", "2", "-o", sketch, "-f", out + "/outdir", "-r",
                      out + "/db.tsv", "@%s/%s.txt" % (CLI, name)], work, log)
            with open(log, errors="replace") as fh:
                got = [line for line in fh.read().splitlines() if line.startswith("Error")]
            named = len(got) == 1 and got[0].startswith("Error: %s/%s.fa.gz: " % (CLI, kind)) and \
                got[0].endswith(" (truncated or corrupt file?)")
            table = os.path.join(work, out, "outdir", "clusters.tsv")
            member = os.path.exists(table) and any(r[1:3] == ["D", kind] for r in tsv(table, 1))
            written = os.path.exists(os.path.join(work, sketch))
            ends.append((rc == 1 and named and member and not written,
                         "%s: exit %d, %d Error line(s): %s; clusters.tsv %s; %s" %
                         (mode, rc, len(got), " | ".join(got)[:200], "has %s under D" % kind if member else "has no %s under D" % kind,
                          "a sketch is written" if written else "no sketch")))
        check("CLI", "-", "uniqsketch --cluster with %s.fa.gz between genome D, under which it is clustered, and U, by MinHash "
              "and with --exact: exit status 1 and one line, \"Error: %s/%s.fa.gz: ... (truncated or corrupt file?)\", "
              "clusters.tsv written and no sketch" % (kind, CLI, kind),
              all(ok for ok, _ in ends), "; ".join(("" if ok else "NOT SO: ") + what for ok, what in ends))
    name = "cluster_member_directory_exact"
    out = os.path.join(CLI, name)
    shutil.rmtree(os.path.join(work, out), ignore_errors=True)
    os.makedirs(os.path.join(work, out))
    os.makedirs(os.path.join(work, CLI, "directory.fa"), exist_ok=True)
    with open(os.path.join(work, CLI, name + ".txt"), "w") as fh:
        fh.write("genomes/D.fa\n%s/directory.fa\ngenomes/U.fa\n" % CLI)
    sketch = os.path.join(out, "sketch_uniq.tsv")
    log = os.path.join(work, CLI, name + ".log")
    rc = run([os.path.join(bindir, "uniqsketch")] + flat + ["--cluster=30000", "--exact", "-t", "2", "-o", sketch, "-f",
              out + "/outdir", "-r", out + "/db.tsv", "@%s/%s.txt" % (CLI, name)], work, log)
    with open(log, errors="replace") as fh:
        got = [line for line in fh.read().splitlines() if line.startswith("Error")]
    line = "Error: %s/directory.fa: %s (truncated or corrupt file?)" % (CLI, os.strerror(errno.EISDIR))
    table = os.path.join(work, out, "outdir", "clusters.tsv")
    member = os.path.exists(table) and any(r[1:] == ["D", "directory", "0"] for r in tsv(table, 1))
    written = os.path.exists(os.path.join(work, sketch))
    check("CLI", "-", "uniqsketch --cluster --exact with a directory, directory.fa, between genome D, under which it is "
          "clustered without a k-mer, and U: exit status 1 and one line, \"%s\", clusters.tsv written and no sketch" % line,
          rc == 1 and got == [line] and member and not written,
          "exit %d, %d Error line(s): %s; clusters.tsv %s; %s" %
          (rc, len(got), " | ".join(got)[:200], "has the directory under D" if member else "has no directory under D",
           "a sketch is written" if written else "no sketch"))


GZIP = CLI + "/gzip"       # under WORKDIR: the files of cli_gzip_input, a directory a shape, each under its plain copy's name
KSEQ_BUFFER = 8192         # bytes of a file the tools' reader takes at a time where none are named: a reference of comparesketch
SCAN_BUFFER = 1 << 20      # and where a megabyte is: a scan of uniqsketch, the read pass of querysketch. Text waits in twice as many


def gzip_member(text, size=None, level=6):
    """One gzip member of `text`: ten bytes of header, zlib's deflate stream at `level` (0: stored blocks), the
    CRC-32 and the length. With `size`, a comment in the header makes the member exactly that many bytes."""
    packer = zlib.compressobj(level, zlib.DEFLATED, -15)
    stream = packer.compress(text) + packer.flush()
    comment = b"" if size is None else b"c" * (size - len(stream) - 19) + b"\0"
    member = b"\x1f\x8b\x08" + (b"\x10" if comment else b"\0") + b"\0\0\0\0\0\x03" + comment + stream + \
        struct.pack("<II", zlib.crc32(text) & 0xFFFFFFFF, len(text) & 0xFFFFFFFF)
    assert size is None or len(member) == size, "%d bytes of text make a member of %d, not of %d" % (len(text), len(member), size)
    return member


def taken_for_text(member, text_bytes):
    """The bytes of a gzip member that inflate has taken when it has handed over `text_bytes` of text: the file cut
    there ends as a buffer of that many bytes of text is full."""
    unpacker = zlib.decompressobj(31)
    assert len(unpacker.decompress(member, text_bytes)) == text_bytes
    return len(member) - len(unpacker.unconsumed_tail)


def many_bases(n, seed):
    """`n` bases of gen_fixture's generator, 32 from each of its numbers where rand_dna takes one: the megabytes
    that fill the buffers of a scan and of the read pass, made in a fraction of a second."""
    rng = gen_fixture.Rng(seed)
    four = ["".join("ACGT"[(b >> s) & 3] for s in (0, 2, 4, 6)) for b in range(256)]
    return "".join(four[b] for _ in range((n + 31) // 32) for b in rng.next().to_bytes(8, "little"))[:n]


def fasta_of_size(name, seq, total):
    """FASTA text of exactly `total` bytes: one record, the first bases of `seq` in lines of 70, as many as there
    is room for, under a header line that takes the bytes left over."""
    lines = (total - len(name) - 2) // 71
    assert len(seq) >= 70 * lines
    body = "".join(seq[i:i + 70] + "\n" for i in range(0, 70 * lines, 70))
    rest = total - len(name) - 2 - len(body)
    return (">" + name + (" " + "x" * (rest - 1) if rest else "") + "\n" + body).encode()


def reads_of_size(seq, total, fastq=False):
    """Reads of 150 bases of `seq`, 37 bases apart, as FASTA or FASTQ text of exactly `total` bytes: the header
    line of the last read takes the bytes left over."""
    out, size = [], 0
    for i in itertools.count():
        at = (i * 37) % (len(seq) - 150)
        head = ("@r%d" if fastq else ">r%d") % i
        body = seq[at:at + 150] + ("\n+\n" + "I" * 150 if fastq else "") + "\n"
        left = total - size - (len(head) + 1 + len(body))
        if left < len(head) + 1 + len(body) + 8:            # no room for one more read: this is the last
            assert left >= 0
            out.append(head + (" " + "x" * (left - 1) if left else "") + "\n" + body)
            return "".join(out).encode()
        out.append(head + "\n" + body)
        size += len(head) + 1 + len(body)


def cli_gzip_input(bindir, work, G):
    """CLI: gzip input as the tools' own reader reads it (GzInput.hpp), whatever zlib is loaded.

    The tools read gzip files through zlib's gz functions and asked those how a file had ended. The zlib they were
    validated with (1.2.7) answers exactly; zlib 1.3.2 took most files that are cut short for whole ones that are
    shorter and refused whole ones whose bytes end where its buffer is full. The reader inflates the file itself
    and is held here through the three tools, on files of which every byte but the deflate streams is written
    here. A reference is given to comparesketch as the one genome of LIST1 and of LIST2 beside the pair D and U,
    and to a flat build of uniqsketch beside U; reads are given to a tree query of the index.

    Whole files, which have to give what their plain copies give (the table, the sketch, the rows) with exit
    status 0 and nothing said of the file:
      - bytes that end where the reader's buffer of the file is full and text that ends where its buffer of text
        is: 24576 bytes with 65536 of text behind 8192 (comparesketch); a megabyte with 196608, and two with four
        megabytes of text, behind a megabyte (uniqsketch, querysketch);
      - the text in four members, an empty member behind them, as block gzip ends its files, and 100 zero bytes
        behind that, which are passed over.
    Files cut short, which have to end the run with exit status 1 and the one line of such a file, nothing written:
      - read files cut to half their bytes, FASTQ and FASTA, as --r1 and as --r2: until now no command line held
        that querysketch refuses one;
      - a cut where the buffer of the file is full (8192 bytes of a reference of comparesketch, a megabyte of a
        reference of uniqsketch and of a read file), and where the buffer of text is (the bytes inflate takes for
        16384 bytes of text, and for two megabytes): there the gzread of zlib 1.2.7 says nothing by itself;
      - a file in stored blocks cut where a block ends behind whole records, which no parser can tell from a
        whole file: FASTQ reads, and a reference;
      - a reference that the first reader of a build does not ask about: a leaf of a --tree-file build, and the
        representative of a cluster of its own with --cluster. The scan that follows refuses it.
    Files that begin 1f 8b and hold no member, 1f 8b 08 00 before zeros and 1f 8b before FASTA text: gzip, and
    refused with inflate's words (zlib 1.3.2 reads the second as text).
    And what follows a first member (the three checks of cli_after_member).
    """
    top = os.path.join(work, GZIP)
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(top)
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    dest = ["-t", "2", "-o", "@OUT@/sketch_uniq.tsv", "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv"]

    def put(shape, name, data):
        """The file cli/gzip/<shape>/<name>: its path from WORKDIR."""
        os.makedirs(os.path.join(top, shape), exist_ok=True)
        with open(os.path.join(top, shape, name), "wb") as fh:
            fh.write(data)
        return "%s/%s/%s" % (GZIP, shape, name)

    def errors(said):
        return [line for line in said.splitlines() if line.startswith("Error")]

    def compared(name, path, side):
        """comparesketch with the file as the one genome of LIST1 or of LIST2: exit status, "Error" lines, table."""
        with open(os.path.join(top, name + ".txt"), "w") as fh:
            fh.write(path + "\n")
        lists = ["%s/%s.txt" % (GZIP, name), PAIR]
        name = "gzip_%s_compare_%s" % (name, side)
        rc, said, _ = cli_run(bindir, work, name, "comparesketch", ["-t", "2", "-k%d" % KMER, "-o", "@OUT@/sim.tsv"] +
                              (lists if side == "LIST1" else lists[::-1]))
        return rc, errors(said), cli_file(work, name, "sim.tsv")

    def built(name, path, options=None, others=("genomes/U.fa",)):
        """A build of uniqsketch (a flat one unless options are given) with the file: exit status, "Error" lines, sketch."""
        name = "gzip_%s_build" % name
        rc, said, _ = cli_run(bindir, work, name, "uniqsketch", (flat if options is None else options) + dest + [path] + list(others))
        return rc, errors(said), cli_file(work, name, "sketch_uniq.tsv")

    def queried(name, path, r2=None):
        """A tree query of the index with the file as --r1: exit status, "Error" lines, table."""
        name = "gzip_%s_query" % name
        rc, said, _ = cli_run(bindir, work, name, "querysketch", ["-t", "2", "--tree=idx/outdir", "--ref", "idx/sketch_uniq.tsv",
                                                                   "--r1", path, "--out", "@OUT@/out.tsv"] + (["--r2", r2] if r2 else []))
        return rc, errors(said), cli_file(work, name, "out.tsv")

    def as_plain(got, plain, what):
        """A run that has to give what the run on the plain copy gave: (ok, words)."""
        ok = plain[0] == 0 and plain[2] and got == plain
        return ok, "%s: exit %d, %s, %s" % (what, got[0], " | ".join(got[1])[:200] or "no Error line", "nothing written" if not got[2] else
                                           "what the plain copy gives" if got[2] == plain[2] else "not what the plain copy gives")

    def refused(got, path, why, what, query=False):
        """A run that has to end with the one line of a file that is not read to its end: (ok, words)."""
        line = "Error: %s: %s (%struncated or corrupt file?)" % (path, why, "unreadable, " if query else "")
        return got[0] == 1 and got[1] == [line] and not got[2], "%s: exit %d, %s, %s" % (
            what, got[0], " | ".join(got[1])[:300] or "no Error line", "nothing written" if not got[2] else "%d bytes written" % len(got[2]))

    def said_of(ends):
        return "; ".join(("" if ok else "NOT SO: ") + what for ok, what in ends)

    cut = "unexpected end of file"
    with open(os.path.join(work, "genomes", "D.fa"), "rb") as fh:
        d_fasta = fh.read()
    with open(os.path.join(work, "reads", "S01_X2.fq"), "rb") as fh:
        fastq = fh.read()
    rows = fastq.split(b"\n")
    records = [b"\n".join(rows[i:i + 4]) + b"\n" for i in range(0, len(rows) - 3, 4)]
    as_fasta = b"".join(b">" + rows[i][1:] + b"\n" + rows[i + 1] + b"\n" for i in range(0, len(rows) - 3, 4))

    # Whole files at full buffers, and in members with zero bytes behind them.
    texts = {"F": fasta_of_size("F", G["D"] + G["X2"], 4 * 2 * KSEQ_BUFFER), "S": fasta_of_size("S", many_bases(200000, 131), 3 << 16),
             "M": fasta_of_size("M", many_bases(4200000, 132), 2 * 2 * SCAN_BUFFER),
             "R": reads_of_size(G["X2"], 2 * 2 * SCAN_BUFFER), "Q": reads_of_size(G["X2"], 3 << 16, fastq=True)}
    sizes = {"F": 3 * KSEQ_BUFFER, "S": SCAN_BUFFER, "M": 2 * SCAN_BUFFER, "R": 2 * SCAN_BUFFER, "Q": SCAN_BUFFER}
    full, members = [], []
    for name, tool in (("F", "comparesketch"), ("S", "uniqsketch"), ("M", "uniqsketch"), ("R", "querysketch"), ("Q", "querysketch")):
        text = texts[name]
        ext = ".fq" if name == "Q" else ".fa"
        runs = [(", in " + side, lambda case, path, side=side: compared(case, path, side)) for side in ("LIST1", "LIST2")] \
            if tool == "comparesketch" else [("", built if tool == "uniqsketch" else queried)]
        whole = put("full", name + ext + ".gz", gzip_member(text, sizes[name]))
        quarter = len(text) // 4 + 13
        parts = None if name in "MR" else put("members", name + ext + ".gz", b"".join(
            gzip_member(text[i:i + quarter]) for i in range(0, len(text), quarter)) + gzip_member(b"") + bytes(100))
        for side, run_it in runs:
            plain = run_it("plain_" + name, put("plain", name + ext, text))
            full.append(as_plain(run_it("full_" + name, whole), plain, "%s%s, %d bytes with %d of text" % (tool, side, sizes[name], len(text))))
            if parts:
                members.append(as_plain(run_it("members_" + name, parts), plain, tool + side))
    check("CLI", "-", "a whole gzip file whose bytes end where the reader's buffer of the file is full and whose text ends where "
          "its buffer of text is, as a reference of comparesketch and of uniqsketch and as the reads of querysketch: exit status "
          "0, nothing said of the file, and the table, the sketch and the rows of its plain copy", all(ok for ok, _ in full), said_of(full))
    check("CLI", "-", "a whole gzip file in four members with an empty member and 100 zero bytes behind them, through the three "
          "tools: exit status 0, nothing said of the file, and the table, the sketch and the rows of its plain copy",
          all(ok for ok, _ in members), said_of(members))

    # Read files cut to half their bytes.
    ends = []
    for name, reads in (("reads.fq.gz", fastq), ("reads.fa.gz", as_fasta)):
        member = gzip_member(reads)
        path = put("half", name, member[:len(member) // 2])
        ends.append(refused(queried("half_" + name.split(".")[1], path), path, cut, "%s as --r1" % name, True))
        if name == "reads.fq.gz":
            ends.append(refused(queried("half_fq_r2", "reads/S01_X2.fq", path), path, cut, "%s as --r2 beside the whole reads" % name, True))
    check("CLI", "-", "querysketch with a gzip read file cut to half its bytes, FASTQ and FASTA: exit status 1 and the one line "
          "\"Error: <file>: unexpected end of file (unreadable, truncated or corrupt file?)\", no table", all(ok for ok, _ in ends), said_of(ends))

    # Cut where a buffer is full.
    ends = []
    member = gzip_member(d_fasta)
    for where, n in (("at %d bytes" % KSEQ_BUFFER, KSEQ_BUFFER), ("at %d bytes of text" % (2 * KSEQ_BUFFER), taken_for_text(member, 2 * KSEQ_BUFFER))):
        path = put("at_%d" % n, "D.fa.gz", member[:n])
        for side in ("LIST1", "LIST2"):
            ends.append(refused(compared("at_%d" % n, path, side), path, cut, "comparesketch, in %s, cut %s" % (side, where)))
    member = gzip_member(texts["M"])
    for where, n in (("at %d bytes" % SCAN_BUFFER, SCAN_BUFFER), ("at %d bytes of text" % (2 * SCAN_BUFFER), taken_for_text(member, 2 * SCAN_BUFFER))):
        path = put("at_%d" % n, "M.fa.gz", member[:n])
        ends.append(refused(built("at_%d" % n, path), path, cut, "uniqsketch, cut %s (%d of %d bytes)" % (where, n, len(member))))
    member = gzip_member(texts["R"], level=0)
    for where, n in (("at %d bytes" % SCAN_BUFFER, SCAN_BUFFER), ("at %d bytes of text" % (2 * SCAN_BUFFER), taken_for_text(member, 2 * SCAN_BUFFER))):
        path = put("at_%d" % n, "R.fa.gz", member[:n])
        ends.append(refused(queried("at_%d" % n, path), path, cut, "querysketch, cut %s (%d of %d bytes)" % (where, n, len(member)), True))
    check("CLI", "-", "a gzip file cut where the reader's buffer of the file is full, and where its buffer of text is, as a "
          "reference of comparesketch and of uniqsketch and as the reads of querysketch: exit status 1 and the one line "
          "\"Error: <file>: unexpected end of file (...truncated or corrupt file?)\", nothing written", all(ok for ok, _ in ends), said_of(ends))

    # Stored blocks, cut where a block ends: what is left is whole records, and whole lines.
    def stored_blocks(pieces, keep):
        """A gzip member of `pieces`, a stored block each (a full flush behind it), cut behind the first `keep`."""
        packer = zlib.compressobj(0, zlib.DEFLATED, -15)
        out = b"\x1f\x8b\x08\0\0\0\0\0\0\x03"
        for piece in pieces[:keep]:
            out += packer.compress(piece) + packer.flush(zlib.Z_FULL_FLUSH)
        return out

    ends = []
    path = put("block_end", "reads.fq.gz", stored_blocks([b"".join(records[i:i + 200]) for i in range(0, len(records), 200)], 6))
    ends.append(refused(queried("block_end", path), path, cut, "querysketch, FASTQ reads cut behind six blocks of 200 records", True))
    lines = d_fasta.splitlines(True)
    path = put("block_end", "D.fa.gz", stored_blocks([b"".join(lines[i:i + 100]) for i in range(0, len(lines), 100)], 3))
    ends.append(refused(built("block_end", path), path, cut, "uniqsketch, a reference cut behind three blocks of 100 lines"))
    for side in ("LIST1", "LIST2"):
        ends.append(refused(compared("block_end", path, side), path, cut, "comparesketch, the same reference in %s" % side))
    check("CLI", "-", "a gzip file in stored blocks cut where a block ends, so that whole records and whole lines are left, as "
          "the reads of querysketch and as a reference of uniqsketch and of comparesketch: exit status 1 and the one line "
          "\"Error: <file>: unexpected end of file (...truncated or corrupt file?)\", nothing written", all(ok for ok, _ in ends), said_of(ends))

    # A reference that the first reader of a build asks nothing about: the scan that follows refuses it.
    ends = []
    half = gzip_member(d_fasta)
    path = put("leaf", "D.fa.gz", half[:len(half) // 2])
    with open(os.path.join(work, "list.txt")) as fh:
        listed = fh.read().replace("genomes/D.fa\n", path + "\n")
    with open(os.path.join(top, "leaf.txt"), "w") as fh:
        fh.write(listed)
    got = built("leaf", "@%s/leaf.txt" % GZIP, BUILD + ["--tree-file=" + TREE_FILE_ARG], ())
    ends.append(refused(got, path, cut, "a leaf of a --tree-file build%s" % ("" if path in listed else " (NOT in the list)")))
    for mode, options in (("MinHash", ["--cluster=1500"]), ("--exact", ["--cluster=1500", "--exact"])):
        got = built("alone_" + mode.strip("-"), path, flat + options)
        table = cli_file(work, "gzip_alone_%s_build" % mode.strip("-"), "outdir/clusters.tsv") or b""
        stands = b"\tD\tD\t" in table and b"\tU\tU\t" in table
        ok, what = refused(got, path, cut, "--cluster by %s with the file and U, a cluster each%s" % (mode, "" if stands else " (NOT so in clusters.tsv)"))
        ends.append((ok and stands, what))
    check("CLI", "-", "uniqsketch with a gzip reference cut to half its bytes that the first reader of the build asks nothing "
          "about, a leaf of a --tree-file build and the representative of a cluster of its own with --cluster: the scan that "
          "follows ends the build, exit status 1 and the one line \"Error: <file>: unexpected end of file (truncated or corrupt "
          "file?)\", no sketch", all(ok for ok, _ in ends), said_of(ends))

    # No member behind 1f 8b.
    ends = []
    for shape, data, why in (("zeros", b"\x1f\x8b\x08\0" + bytes(100), "invalid stored block lengths"),
                             ("text", b"\x1f\x8b" + d_fasta, "unknown compression method")):
        path = put("no_member_" + shape, "D.fa.gz", data)
        for side in ("LIST1", "LIST2"):
            ends.append(refused(compared("no_member_" + shape, path, side), path, why, "comparesketch, 1f 8b before %s, in %s" % (shape, side)))
        ends.append(refused(built("no_member_" + shape, path), path, why, "uniqsketch, 1f 8b before %s" % shape))
        ends.append(refused(queried("no_member_" + shape, path), path, why, "querysketch, 1f 8b before %s" % shape, True))
    check("CLI", "-", "a file that begins 1f 8b and holds no gzip member, 1f 8b 08 00 before zeros and 1f 8b before FASTA text, "
          "through the three tools: exit status 1 and the one line \"Error: <file>: invalid stored block lengths (...truncated "
          "or corrupt file?)\" or \"Error: <file>: unknown compression method (...)\", nothing written", all(ok for ok, _ in ends), said_of(ends))

    cli_after_member(put, compared, built, queried, as_plain, said_of, d_fasta, fastq, G)


def cli_after_member(put, compared, built, queried, as_plain, said_of, d_fasta, fastq, G):
    """CLI: what follows the first member of a gzip file and begins no member is passed over, with all behind it.

    As the gzread of zlib 1.2.7 has it: behind a member, 1f 8b begins the next member; anything else ends the
    text, and nothing behind it is read. The tools asked that library how a file had ended by reading once more,
    and that read made it load a buffer of the file: where a first member was followed by bytes that are no
    member up to exactly the place of that load, and there by bytes that begin 1f 8b, those bytes were inflated. A
    member cut short there was refused, and so was one with a wrong CRC-32 when the library came to its end in that
    read: by uniqsketch and querysketch here, and by comparesketch when the member's text is shorter than 16384
    bytes, which that of this fixture is not. A whole one was more text, less the byte the question had read,
    to a reader that asked on: the line reader of uniqsketch did, behind a last line without its line feed, and the
    build ended with exit status 0 and another index (genome U behind genome D, beside U: no signature of U). The
    same bytes one byte further on were passed over. The tools' reader passes them over wherever they stand.

    Held on a first member with zero bytes behind it up to where the next buffer of the file begins: 8192 bytes a
    buffer for a reference of comparesketch, a megabyte for a scan of uniqsketch and for the read pass of
    querysketch. There: the first half of a member, a member with another CRC-32, and a whole member, of genome U
    behind genome D and of reads of D behind reads of X2; the whole member one byte further on, where the tools
    passed it over before; and the whole member behind a first member whose text lacks its last line feed. Each
    file has to give what the plain text of its first member gives, with exit status 0 and nothing said of it.

    That place (`begins`) is the next multiple of the buffer behind the member, where the library loaded behind a
    member that does not end in the last two bytes of a buffer. It loaded elsewhere too, and none of that is made
    here: one byte before a multiple when the member ends one byte before a buffer's end (at 16383 behind a member
    of 8191 bytes); at 8192 bytes in a reference of uniqsketch, whose pass for the first header line reads 8192
    bytes a buffer (a whole member there, behind a member of comment lines alone without the last line feed, was
    read on as text and refused as a sequence before the first header line); and, for uniqsketch behind text
    without its last line feed, at the load after that one as well. The tools' reader looks at no such place.
    """
    u_fasta = (">U\n" + "".join(G["U"][i:i + 70] + "\n" for i in range(0, len(G["U"]), 70))).encode()
    for tool, buffer, first, second in (("comparesketch", KSEQ_BUFFER, d_fasta, u_fasta), ("uniqsketch", SCAN_BUFFER, d_fasta, u_fasta),
                                        ("querysketch", SCAN_BUFFER, fastq, reads_of_size(G["D"], 60000, fastq=True))):
        member, behind = gzip_member(first), gzip_member(second)
        begins = ((len(member) + 2) // buffer + 1) * buffer
        assert first.endswith(b"\n") and not first.endswith(b"\n\n")
        bare = gzip_member(first[:-1])
        bare_begins = ((len(bare) + 2) // buffer + 1) * buffer
        name = "reads.fq.gz" if tool == "querysketch" else "D.fa.gz"
        runs = [(side, lambda case, path, side=side: compared(case, path, side)) for side in ("LIST1", "LIST2")] \
            if tool == "comparesketch" else [("", built if tool == "uniqsketch" else queried)]
        ends = []
        for side, run_it in runs:
            plain = run_it("after_plain_" + tool, "reads/S01_X2.fq" if tool == "querysketch" else "genomes/D.fa")
            for what, at, data in (("the first half of a member", begins, behind[:len(behind) // 2]),
                                   ("a member with another CRC-32", begins, behind[:-8] + bytes([behind[-8] ^ 1]) + behind[-7:]),
                                   ("a whole member", begins, behind), ("a whole member one byte further on", begins + 1, behind)):
                shape = "after_%s_%s" % (tool, what.replace(" ", "_").replace("-", "_"))
                path = put(shape, name, member + bytes(at - len(member)) + data)
                ends.append(as_plain(run_it(shape, path), plain, (side + ": " if side else "") + what))
            shape = "after_%s_no_last_line_feed" % tool
            plain = run_it(shape + "_plain", put(shape + "_plain", name[:-3], first[:-1]))
            path = put(shape, name, bare + bytes(bare_begins - len(bare)) + behind)
            ends.append(as_plain(run_it(shape, path), plain, (side + ": " if side else "") + "a whole member behind text without its last line feed"))
        check("CLI", "-", "%s with a gzip file of one member, zero bytes behind it up to where the reader's next buffer of the "
              "file begins (%d bytes a buffer), and there bytes that begin 1f 8b, the first half of a member, a member with "
              "another CRC-32 and a whole member, that one also behind text that lacks its last line feed: passed over with "
              "the zeros, as the whole member is one byte further on: exit status 0, nothing said of the file, and what the "
              "plain text of the first member gives" % (tool, buffer),
              all(ok for ok, _ in ends), "the member ends at %d, the next buffer begins at %d; %s" % (len(member), begins, said_of(ends)))


def cli_query_sketches(bindir, work):
    """CLI: sketches a query has to refuse that no case of expected.tsv can hold.

    A flat query (the cases of expected.tsv are tree queries): the leaf sketch as its sketch gives a table; a
    sketch of no byte is refused, as before; a megabyte of zeros where the first signature was, as a sketch
    whose first block is lost reads, is refused at its first line, and a megabyte of bases there is refused with
    the file named, where the first field of a sketch, whatever it holds, is the k of a flat query; a sketch
    that numbers more references than the memory at hand has room for ends with one line. And an index one of
    whose sketches has no read permission: the query went on without a level sketch or a within-group sketch
    that it could not open, to another table. The superuser can read such a file, so those two are left out
    for it.
    """
    def flat(name, sketch):
        return cli_run(bindir, work, name, "querysketch", ["-t", "2", "--ref", sketch, "--r1", "reads/S01_X2.fq",
                                                              "--out", "@OUT@/out.tsv"])

    def errors(said):
        return [line for line in said.splitlines() if line.startswith("Error")]

    rc, said, left = flat("flat_leaf", "idx/sketch_uniq.tsv")
    table = cli_file(work, "flat_leaf", "out.tsv")
    rows = [line.split("\t")[0] for line in table.decode().splitlines()[1:]] if table else []
    check("CLI", "-", "a flat query on the leaf sketch: exit status 0, the one row of X2", rc == 0 and rows == ["X2"],
          "exit %d; rows: %s" % (rc, ", ".join(rows) or "none"))

    with open(os.path.join(work, "idx", "sketch_uniq.tsv"), "rb") as fh:
        sketch = fh.read()
    # A line of X2 a second time: the signatures of a reference are its k-mers, each once, however many lines hold
    # one. The row of X2 is that of the sketch as built, sigs_total included.
    x2 = [line for line in sketch.split(b"\n") if line.split(b"\t")[2:3] == [b"X2"]]
    with open(os.path.join(work, CLI, "repeated_line.tsv"), "wb") as fh:
        fh.write(sketch + (x2[len(x2) // 2] + b"\n" if x2 else b""))
    rc, said, left = flat("flat_repeated", "%s/repeated_line.tsv" % CLI)
    again = cli_file(work, "flat_repeated", "out.tsv")
    check("CLI", "-", "a flat query on the leaf sketch with a line of X2 a second time: exit status 0 and the table of the "
          "sketch as built, the signatures of X2 counted once each", rc == 0 and bool(table) and again == table,
          "exit %d; the table %s" % (rc, "is the same" if again == table else "differs: %s" % (again or b"").decode(errors="replace")[:200]))

    # A pipe that nothing writes to, given as --ref: refused, by a flat query and by a tree query, where the look
    # for the file opened it and waited without end. The loader refuses a level sketch or a within-group sketch
    # that is a pipe (querysketchtest); --ref is looked for in main() before the loader sees it.
    pipe = os.path.join(CLI, "pipe.tsv")
    if hasattr(os, "mkfifo"):
        os.mkfifo(os.path.join(work, pipe))
        want = "Error: %s: cannot be read (not a file, or not readable?)" % pipe
        for name, options in (("flat_pipe", []), ("tree_pipe", ["--tree=idx/outdir"])):
            rc, said, left = cli_run(bindir, work, name, "querysketch", ["-t", "2"] + options + ["--ref", pipe, "--r1",
                                     "reads/S01_X2.fq", "--out", "@OUT@/out.tsv"], refusal=True)
            got = errors(said)
            check("CLI", "-", "a %s query with a pipe as --ref is refused within %d s: exit status 1, the one line \"%s\", "
                  "nothing written" % ("tree" if options else "flat", REFUSAL_SECONDS, want), rc == 1 and got == [want] and not left,
                  "exit %d; %d Error line(s): %s; written: %s" % (rc, len(got), " | ".join(got)[:300], ", ".join(left) or "nothing"))
        os.remove(os.path.join(work, pipe))
    first, rest = sketch.split(b"\n", 1)
    fields = first[first.index(b"\t"):]
    for name, data in (("empty_sketch.tsv", b""), ("zero_head.tsv", b"\0" * (1 << 20) + fields + b"\n" + rest),
                       ("long_k.tsv", b"A" * (1 << 20) + fields + b"\n" + rest)):
        with open(os.path.join(work, CLI, name), "wb") as fh:
            fh.write(data)
    for name, sketch, want in (
            ("flat_empty", "empty_sketch.tsv", "Error: the sketch holds no signatures: %s/empty_sketch.tsv" % CLI),
            ("flat_zero_head", "zero_head.tsv", "Error: %s/zero_head.tsv: line 1: its signature holds a character other than "
                                                "A, C, G and T (damaged index?)" % CLI),
            ("flat_long_k", "long_k.tsv", "Error: %s/long_k.tsv: " % CLI)):
        rc, said, left = flat(name, "%s/%s" % (CLI, sketch))
        got = errors(said)
        ok = len(got) == 1 and (got[0].startswith(want) if want.endswith(": ") else got[0] == want)
        check("CLI", "-", "a flat query on %s is refused: exit status 1, the one line \"%s%s\", nothing written" %
              (sketch, want, "..." if want.endswith(": ") else ""), rc == 1 and ok and not left,
              "exit %d; %d Error line(s): %s; written: %s" % (rc, len(got), " | ".join(got)[:300], ", ".join(left) or "nothing"))

    # The 40 MB leaf sketch as a flat query's: the loader before this one read it in one byte range at one thread
    # and in two at two, and the log_ file followed (the cases L_wide_ of expected.tsv, for a tree query).
    wide = os.path.join("variants", WIDE_LEAF, "sketch_uniq.tsv")
    logs = []
    for threads in ("1", "2"):
        name = "flat_wide_t" + threads
        rc, said, left = cli_run(bindir, work, name, "querysketch", ["-t", threads, "--ref", wide, "--r1", "reads/S01_X2.fq",
                                                                      "--out", "@OUT@/out.tsv"])
        logs.append((rc, cli_file(work, name, "out.tsv"), cli_file(work, name, "log_out.tsv")))
    (rc1, table1, log1), (rc2, table2, log2) = logs
    same = bool(log1) and bool(log2) and sorted(log1.splitlines()) == sorted(log2.splitlines())
    check("CLI", "-", "a flat query on the 40 MB leaf sketch at two threads: the table of one thread and the lines of its log_ "
          "file, in another order", rc1 == 0 and rc2 == 0 and bool(table1) and table1 == table2 and same and log1 != log2,
          "exit %d and %d; the table %s; the log_ lines %s, %s" %
          (rc1, rc2, "is the same" if table1 == table2 else "differs", "are the same" if same else "differ",
           "in the same order" if log1 == log2 else "in another order"))

    # A flat sketch every line of which numbers ten million references, queried with 768 MB of address space.
    # The load fits and the query's tables do not (at 400 MB the load does not either): either ends the query
    # with exit status 1 and one line, where a request for memory that failed ended it with an abort. A flat
    # query has no tree to hold that number to. The limit is Linux's to keep; a build that cannot start under
    # it (the sanitizers reserve their address space at start) is left out.
    if sys.platform.startswith("linux"):
        import resource

        def limited():
            resource.setrlimit(resource.RLIMIT_AS, (768 << 20, 768 << 20))

        tool = os.path.join(bindir, "querysketch")
        if subprocess.run([tool, "--version"], cwd=work, preexec_fn=limited, stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL).returncode == 0:
            many = os.path.join(CLI, "many_references.tsv")
            rows = tsv(os.path.join(work, "idx", "sketch_uniq.tsv"))
            with open(os.path.join(work, many), "w") as fh:
                fh.write("".join("\t".join(r[:3] + ["10000000"] + r[4:]) + "\n" for r in rows))
            out = os.path.join(CLI, "flat_many_references")
            shutil.rmtree(os.path.join(work, out), ignore_errors=True)
            os.makedirs(os.path.join(work, out))
            done = subprocess.run([tool, "-t", "2", "--ref", many, "--r1", "reads/S01_X2.fq", "--out", out + "/out.tsv"],
                                  cwd=work, preexec_fn=limited, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
            got = errors(done.stdout.decode(errors="replace"))
            left = sorted(os.listdir(os.path.join(work, out)))
            check("CLI", "-", "a flat query on a sketch that numbers ten million references, in 768 MB of address space, is "
                  "refused: exit status 1, one line that says \"not enough memory\", nothing written",
                  done.returncode == 1 and len(got) == 1 and "not enough memory" in got[0] and not left,
                  "exit %d; %d Error line(s): %s; written: %s" % (done.returncode, len(got), " | ".join(got)[:300], ", ".join(left) or "nothing"))

    if os.geteuid() == 0:
        return
    for name, file in (("unreadable_level", "outdir/sketch_level_1.tsv"), ("unreadable_group", "outdir/sketch_group.tsv")):
        top = os.path.join(work, CLI, name + "_index")
        if os.path.exists(os.path.join(top, file)):
            os.chmod(os.path.join(top, file), 0o644)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(os.path.join(top, "outdir"))
        shutil.copy(os.path.join(work, "idx", "sketch_uniq.tsv"), top)
        for f in QUERY_FILES:
            shutil.copy(os.path.join(work, "idx", "outdir", f), os.path.join(top, "outdir"))
        index = "%s/%s_index" % (CLI, name)
        os.chmod(os.path.join(top, file), 0)
        try:
            rc, said, left = cli_run(bindir, work, name, "querysketch", ["-t", "2", "--tree=%s/outdir" % index, "--ref",
                                     "%s/sketch_uniq.tsv" % index, "--r1", "reads/S12_W.fq", "--out", "@OUT@/out.tsv"])
        finally:
            os.chmod(os.path.join(top, file), 0o644)
        want = "Error: %s/%s: cannot be read (not a file, or not readable?)" % (index, file)
        got = errors(said)
        check("CLI", "-", "a tree query on an index whose %s has no read permission is refused: exit status 1, the one line "
              "\"%s\", nothing written" % (file, want), rc == 1 and got == [want] and not left,
              "exit %d; %d Error line(s): %s; written: %s" % (rc, len(got), " | ".join(got)[:300], ", ".join(left) or "nothing"))


# What uniqsketch says of an -o that names a file the build reads: -o as it was given, and which input the file is,
# named as it was given ("the reference file <file>", "the list file <file>", "the tree file <file> (--tree-file)").
SKETCH_IS_INPUT = "Error: the sketch file (-o) %s is %s, which this build reads; nothing was written"


def cli_sketch_names_input(bindir, work):
    """CLI: an -o that names a file the build reads is refused before anything is written.

    A build writes its sketch over whatever -o names. With -o on a reference, on the list or on the tree of
    --tree-file, a build that came to its sketch wrote the sketch over that file (a flat build and a tree build
    with -o on the list did so with exit status 0), and one that ended without a signature left the file at 0
    bytes. The refusal is in uniqsketch's main(), which no suite calls: one line that names -o, says which input
    the file is and names that input, both as they were given, and exit status 1.

    Each command line has a directory of its own, cli/<name>, with copies of the three genomes of 300 bases
    (tiny_build), a list of the copies and a copy of the tree of their tree build, and nothing else; -f and -r
    point into it. After a refusal the directory has to hold what it held: every file with its bytes and the time
    it was last written, a link as the link it was, and no new name (no output directory, no stat file, nothing
    left of a probe).

    - The kinds of build and of input: a tree build with -o on a reference of its list and on the list; a tree
      build from a tree file with -o on a reference, on the list and on the tree file; a flat build with -o on a
      reference given on the command line and on the list; a --cluster build with -o on a reference; a tree build
      with -o on a gzip reference.
    - The file is told by device and inode: -o as another spelling of the reference's path, as a second name of
      the file (a hard link) and as a symbolic link to it. The message names -o as given. (Its absolute path is
      held on the function, in uniqsketchtest, and not here: a tool takes no option value with a blank in it, so
      a check that gives -o the path of the work directory fails wherever that path has one.)
    - A path of -o that leads to the file through the output directory, which is not there until the build makes
      it (-f D -o D/../T2.fa). Such a path has nothing under it when the build asks first, so the build asks once
      more when it has made the directory, and takes the directory away again when it refuses: -o on a reference,
      on the list and on the tree file through that directory, and as a symbolic link to such a path. (A build
      that asked before it made the directory alone went on and wrote its sketch over the file.)
    - What was refused before is refused as it was: a tree file with a threshold too few, which is the last thing
      asked before the first write, with -o on the list, ends with the tree file's line and no word of -o.
    - What is no such file builds as before: -o on a name that is not there yet, and -o on a copy of a reference,
      which has the reference's bytes and is another file. Each has to end with exit status 0 and leave under -o
      the leaf sketch of the tree build of the three genomes (variants/tiny_tree), every input as it was.
    """
    with open(os.path.join(work, "variants", TINY_TREE, "sketch_uniq.tsv"), "rb") as fh:
        tiny_sketch = fh.read()
    genomes = ("T1", "T1s", "T2")
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    tree_file = ["--tree-file=@OUT@/tree.tsv"]
    listed, given = ["@@OUT@/list.txt"], ["@OUT@/%s.fa" % g for g in genomes]

    def ran(name, options, under, inputs, setup=None):
        """One build on copies of its own under cli/<name>, with -o `under`: its exit status, its Error lines, the
        names under cli/<name> that are gone, new, changed or written again, and what the directory holds now."""
        out = os.path.join(CLI, name)
        top = os.path.join(work, out)
        shutil.rmtree(top, ignore_errors=True)
        os.makedirs(top)
        for g in genomes:
            shutil.copy(os.path.join(work, "tiny", g + ".fa"), top)
        with open(os.path.join(top, "list.txt"), "w") as fh:
            fh.write("".join("%s/%s.fa\n" % (out, g) for g in genomes))
        shutil.copy(os.path.join(work, "variants", TINY_TREE, "outdir", "tree_index.tsv"), os.path.join(top, "tree.tsv"))
        if setup is not None:
            setup(top, out)
        before = holds(top)
        log = os.path.join(work, CLI, name + ".log")
        arguments = options + ["-t", "2", "-o", under, "-f", "@OUT@/outdir", "-r", "@OUT@/db.tsv"] + inputs
        rc = run([os.path.join(bindir, "uniqsketch")] + [a.replace("@OUT@", out) for a in arguments], work, log)
        with open(log, errors="replace") as fh:
            errors = [line for line in fh.read().splitlines() if line.startswith("Error")]
        now = holds(top)
        return rc, errors, sorted(n for n in set(before) | set(now) if before.get(n, 0) != now.get(n, 0)), now

    def refused(name, what, options, under, inputs, is_input, setup=None, how="is refused before anything is written"):
        out = os.path.join(CLI, name)
        rc, errors, changed, _ = ran(name, options, under, inputs, setup)
        want = SKETCH_IS_INPUT % (under.replace("@OUT@", out), is_input.replace("@OUT@", out))
        check("CLI", "-", "%s %s: exit status 1 and the one line \"%s\", every file of its directory as it was and "
              "nothing new there" % (what, how, want),
              rc == 1 and errors == [want] and not changed,
              "exit %d; %d Error line(s): %s; %d name(s) gone, new, changed or written again: %s" %
              (rc, len(errors), " | ".join(errors)[:300], len(changed), ", ".join(changed[:6])))

    refused("o_reference_tree", "a tree build with -o on a reference of its list", BUILD,
            "@OUT@/T2.fa", listed, "the reference file @OUT@/T2.fa")
    refused("o_list_tree", "a tree build with -o on its list", BUILD,
            "@OUT@/list.txt", listed, "the list file @OUT@/list.txt")
    refused("o_reference_tree_file", "a tree build from a tree file with -o on a reference", BUILD + tree_file,
            "@OUT@/T1.fa", listed, "the reference file @OUT@/T1.fa")
    refused("o_list_tree_file", "a tree build from a tree file with -o on the list", BUILD + tree_file,
            "@OUT@/list.txt", listed, "the list file @OUT@/list.txt")
    refused("o_tree_tree_file", "a tree build from a tree file with -o on that file", BUILD + tree_file,
            "@OUT@/tree.tsv", listed, "the tree file @OUT@/tree.tsv (--tree-file)")
    refused("o_reference_flat", "a flat build of references given on the command line with -o on one of them", flat,
            "@OUT@/T2.fa", given, "the reference file @OUT@/T2.fa")
    refused("o_list_flat", "a flat build with -o on its list", flat,
            "@OUT@/list.txt", listed, "the list file @OUT@/list.txt")
    refused("o_reference_cluster", "a --cluster build with -o on a reference (T1s, which is T1 with one substitution)",
            flat + ["--cluster=300"], "@OUT@/T1s.fa", listed, "the reference file @OUT@/T1s.fa")

    def gzipped(top, out):
        with open(os.path.join(top, "T2.fa"), "rb") as fh:
            fasta = fh.read()
        os.remove(os.path.join(top, "T2.fa"))
        with open(os.path.join(top, "T2.fa.gz"), "wb") as fh:
            fh.write(gzip.compress(fasta))
        with open(os.path.join(top, "list.txt"), "w") as fh:
            fh.write("%s/T1.fa\n%s/T1s.fa\n%s/T2.fa.gz\n" % (out, out, out))
    refused("o_reference_gzip", "a tree build with -o on a gzip reference", BUILD,
            "@OUT@/T2.fa.gz", listed, "the reference file @OUT@/T2.fa.gz", gzipped)

    # The same file under another name: told by device and inode, and -o named as it was given.
    refused("o_reference_spelling", "a tree build with -o on another spelling of a reference's path", BUILD,
            "@OUT@/../o_reference_spelling/./T2.fa", listed, "the reference file @OUT@/T2.fa")
    refused("o_reference_hard_link", "a tree build with -o on a second name of a reference (a hard link)", BUILD,
            "@OUT@/sketch_uniq.tsv", listed, "the reference file @OUT@/T2.fa",
            lambda top, out: os.link(os.path.join(top, "T2.fa"), os.path.join(top, "sketch_uniq.tsv")))
    refused("o_reference_link", "a tree build with -o on a symbolic link to a reference", BUILD,
            "@OUT@/sketch_uniq.tsv", listed, "the reference file @OUT@/T2.fa",
            lambda top, out: os.symlink("T2.fa", os.path.join(top, "sketch_uniq.tsv")))

    # A path that leads to the file through the output directory (-f), which no command line here has made: nothing
    # is under such a path until the build makes that directory, so the build asks once more when it has made it,
    # and takes it away again. A build that asked before it made the directory alone wrote its sketch over the file.
    through = "is refused once the build has made that directory, and the directory is taken away again"
    refused("o_reference_through_outdir", "a tree build with -o on a path that leads to a reference through the output "
            "directory, which is not there yet,", BUILD,
            "@OUT@/outdir/../T2.fa", listed, "the reference file @OUT@/T2.fa", how=through)
    refused("o_list_through_outdir", "a tree build with -o on a path that leads to its list through the output "
            "directory, which is not there yet,", BUILD,
            "@OUT@/outdir/../list.txt", listed, "the list file @OUT@/list.txt", how=through)
    refused("o_tree_through_outdir", "a tree build from a tree file with -o on a path that leads to that file through "
            "the output directory, which is not there yet,", BUILD + tree_file,
            "@OUT@/outdir/../tree.tsv", listed, "the tree file @OUT@/tree.tsv (--tree-file)", how=through)
    refused("o_link_through_outdir", "a tree build with -o on a symbolic link to a path that leads to a reference "
            "through the output directory, a link that names nothing until that directory is there,", BUILD,
            "@OUT@/sketch_uniq.tsv", listed, "the reference file @OUT@/T2.fa",
            lambda top, out: os.symlink("outdir/../T2.fa", os.path.join(top, "sketch_uniq.tsv")), how=through)

    # What was refused before is refused as it was: the tree file is asked before -o is.
    name = "o_list_tree_refused"
    out = os.path.join(CLI, name)
    rc, errors, changed, _ = ran(name, [BUILD[0].rsplit(",", 1)[0]] + BUILD[1:] + tree_file, "@OUT@/list.txt", listed)
    want = "Error: --tree-file %s/tree.tsv: " % out
    reason = "with 2 threshold(s) in --tree the leaves are at level 2"
    check("CLI", "-", "a tree build from a tree file with a threshold too few and -o on its list is refused for the tree "
          "file, as before, and not for -o: exit status 1, the one line \"%s... %s\", nothing written" % (want, reason),
          rc == 1 and len(errors) == 1 and errors[0].startswith(want) and reason in errors[0] and not changed,
          "exit %d; %d Error line(s): %s; %d name(s) gone, new, changed or written again: %s" %
          (rc, len(errors), " | ".join(errors)[:300], len(changed), ", ".join(changed[:6])))

    # What is no file the build reads builds as before.
    def built(name, what, under, setup=None):
        rc, errors, changed, now = ran(name, BUILD, "@OUT@/" + under, listed, setup)
        sketch = now.get(under)
        inputs = [n for n in changed if n in ("list.txt", "tree.tsv") or n.endswith(".fa")]
        check("CLI", "-", "%s builds as before: exit status 0 and no error, under -o the leaf sketch of the tree build of "
              "the three genomes of %d bases, the references and the list as they were" % (what, TINY),
              rc == 0 and not errors and bool(tiny_sketch) and sketch is not None and sketch[0] == tiny_sketch and
              not [n for n in inputs if n != under] and "outdir" in now,
              "exit %d; %s; the sketch under -o %s; inputs gone, changed or written again: %s" %
              (rc, errors[-1] if errors else "no \"Error\" line",
               "is the same" if sketch is not None and sketch[0] == tiny_sketch else "differs or is missing",
               ", ".join(n for n in inputs if n != under) or "none"))

    built("o_new", "a tree build with -o on a name that is not there yet", "sketch_uniq.tsv")
    built("o_copy", "a tree build with -o on a copy of a reference, which has its bytes and is another file,", "copy.fa",
          lambda top, out: shutil.copy(os.path.join(top, "T2.fa"), os.path.join(top, "copy.fa")))


def cli_no_memory(bindir, work):
    """CLI: a build or a comparison that asks for memory no machine has ends with one line and exit status 1.

    -b takes any number of bits per element, and a filter of 4294967295 bits for each k-mer of a build, or of
    2147483647 for each element of a comparison, is refused by the machine: uniqsketch and comparesketch then
    ended with "terminate called after throwing an instance of 'std::bad_alloc'" and exit status 134. The
    comparison asks inside an OpenMP region, on each of its threads, where no handler of main() can catch
    the exception. Four runs, each with 768 MB of address space, as the flat query on a sketch that numbers
    ten million references has, so that the request fails whatever memory the machine has:

    - a flat build into an empty directory: one line that names the filter of the distinct k-mers and -b,
      no sketch;
    - a flat build over the sketch of an earlier build: the same line, and that sketch, which the build has
      not touched and which is a whole index, is there with its bytes;
    - a tree build into a copy of the index's directory, with the earlier leaf sketch as -o: the line names
      the filter of tree level 0; the tree has been written by then and the earlier level sketches removed,
      so the leaf sketch, which with that tree a query would read as an index (a level sketch that is not
      there is a level it goes without), is removed and said to be, and a query of what is left is refused;
    - a comparison on two threads: one line that names the filter each thread has, and no row in the table.

    A fifth holds what the ending does not meet: the same tree build three times, with -o on a file the
    build reads (a reference, the list, the tree of --tree-file). Such an -o is refused before the build may
    write (cli_sketch_names_input), so the run ends with the line of that refusal and asks for no filter:
    the file is there with its bytes and the earlier index is whole, no file of it removed or written. (The
    build ran, made its tree and ended for want of memory, and the ending was told to leave that file.)

    Three more hold the requests that are not a filter's, which the limit alone refuses:

    - a tree build from the index's own tree (--tree-file) into a copy of the index's directory, with a
      genome of 2800000 bases in the place of U, in 128 MB: the count of the genomes that hold each k-mer
      is 128 MB for the distinct k-mers of that list, and it is the first request that 128 MB cannot hold.
      The line names it, its size and --node-carriers=0; the tree is written by then, from a file as from a
      clustering, so the earlier leaf sketch is removed and said to be;
    - a comparison on one thread, in 128 MB, of the fixture's genomes, listed twice, and then a file whose
      one line of sequence is 70 MB long. The reader's request for that line is one no code names: the run
      ends with the comparison's general line and a table of no byte. The rows of the genomes before the
      file are in the table by then, more of them than a stream holds back (the reader went on with the
      null pointer it was given: a segmentation fault, and 8191 bytes of rows left);
    - the tree build over what a query reads of the index, on one thread, at 1, 4, 8, 12, 16, 20, 24, 28
      and 32 MB above the least limit under which the tool starts (found here, to 256 kB) and on to 128
      MB above it, up to the first limit that lets the build complete: once with the fixture's genomes
      and once with gzip copies of them, which zlib inflates. The build's memory ends where the limit
      falls: at the counter, at a filter, at the buffers of a reference's reader (the line calls them
      zlib's), at a container. In each of
      these runs the build ends with exit status 1 and one line "Error: not enough memory for ..."; one
      that ends before its tree is made leaves the earlier index as it was, and one that ends after it
      leaves no sketch under -o and says that it removed it (a reference's reader that was left without
      its buffers ended with "out of memory (truncated or corrupt file?)" and left the sketch). One run
      at least has to end after its tree. The run that the limit lets complete ends the walk, and what
      it built has to be the whole index, file for file: a request that is refused may end a run and
      may not change its result. The OpenMP runtime's own ending, a line of libgomp and exit status 1
      with nothing taken back, is not the tool's: it is not held to this and is named in the detail.

    These are a dozen or so limits on one thread, megabytes apart. They do not show that every request
    ends so: where a refusal falls moves with the limit by less than a rung is wide and, on more threads,
    from run to run (a request refused in a region with the exception on its way, the files' reader
    refused its record of the file it opens: the unit suites hold those, testNoMemoryEnding).

    The limit is Linux's to keep; tools that cannot start under it (the sanitizers reserve their address
    space at start) are left out, and the last three as well where a limit of 1 MB does not keep the tool
    from starting.
    """
    if not sys.platform.startswith("linux"):
        return
    import random
    import resource

    def run_limited(tool, args, log=None, kilobytes=768 << 10):
        """Exit status and output of one command line in `kilobytes` of address space; the output is kept as cli/<log>.log."""
        def limited():
            resource.setrlimit(resource.RLIMIT_AS, (kilobytes << 10, kilobytes << 10))

        try:
            done = subprocess.run([os.path.join(bindir, tool)] + args, cwd=work, preexec_fn=limited, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=300)
            rc, said = done.returncode, done.stdout.decode(errors="replace")
        except subprocess.TimeoutExpired:
            rc, said = -1, "run_tree_rules.py: timed out after 300 s\n"
        if log:
            with open(os.path.join(work, CLI, log + ".log"), "w") as fh:
                fh.write(said)
        return rc, said

    def errors(said):
        return [line for line in said.splitlines() if line.startswith("Error")]

    def removal(sketch, outdir):
        """What a tree build that ends after its tree says of the sketch under -o."""
        return ("uniqsketch: removed %s (-o): the tree this build made in %s (-f) is not a whole index, and a query "
                "given that directory with this sketch would have read the two as one\n" % (sketch, outdir))

    if any(run_limited(tool, ["--version"])[0] != 0 for tool in ("uniqsketch", "comparesketch")):
        return
    flat = [o for o in BUILD if not o.startswith(("--tree", "--node-carriers"))]
    bits = "4294967295"

    def build(name, options, sketch):
        out = os.path.join(CLI, name)
        return run_limited("uniqsketch", options + ["-t", "1", "-b", bits, "-o", sketch, "-f", out + "/outdir",
                                                    "-r", out + "/db.tsv", "@list.txt"], name)

    def told(said, level):
        got = errors(said)
        want = "Error: not enough memory for the Bloom filter of the distinct k-mers%s (" % level
        return len(got) == 1 and got[0].startswith(want) and (": %s bits, -b, for each of " % bits) in got[0], got

    name = "no_memory_flat"
    shutil.rmtree(os.path.join(work, CLI, name), ignore_errors=True)
    os.makedirs(os.path.join(work, CLI, name))
    rc, said = build(name, flat, os.path.join(CLI, name, "sketch_uniq.tsv"))
    ok, got = told(said, "")
    left = sorted(os.listdir(os.path.join(work, CLI, name)) + os.listdir(os.path.join(work, CLI, name, "outdir")))
    check("CLI", "-", "a flat build with -b %s, in 768 MB of address space, ends for want of memory: exit status 1, one "
          "line that names the Bloom filter of the distinct k-mers and -b, no sketch and nothing in the output "
          "directory" % bits, rc == 1 and ok and left == ["outdir"],
          "exit %d; %d Error line(s): %s; left: %s" % (rc, len(got), " | ".join(got)[:300], ", ".join(left) or "nothing"))

    name = "no_memory_over"
    top = os.path.join(work, CLI, name)
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(top)
    shutil.copy(os.path.join(work, "idx", "sketch_uniq.tsv"), top)
    before = holds(top)
    rc, said = build(name, flat, os.path.join(CLI, name, "sketch_uniq.tsv"))
    ok, got = told(said, "")
    kept = holds(top).get("sketch_uniq.tsv") == before["sketch_uniq.tsv"]
    check("CLI", "-", "the same build over the sketch of an earlier build: exit status 1, the line, and the earlier sketch, "
          "which the build has not touched, is there with its bytes and is not said to be removed",
          rc == 1 and ok and kept and "removed" not in said,
          "exit %d; %d Error line(s): %s; the earlier sketch %s%s" %
          (rc, len(got), " | ".join(got)[:300], "is as it was" if kept else "is gone or written again",
           "; a removal is named" if "removed" in said else ""))

    name = "no_memory_tree"
    top = earlier_index(work, name)
    out = os.path.join("variants", name)
    sketch = os.path.join(out, "sketch_uniq.tsv")
    rc, said = run_limited("uniqsketch", BUILD + ["-t", "1", "-b", bits, "-o", sketch, "-f", out + "/outdir",
                                                  "-r", out + "/db.tsv", "@list.txt"], name)
    ok, got = told(said, " of tree level 0")
    removed = removal(sketch, out + "/outdir") in said
    there = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.endswith(".tsv"))
    sketches = [f for f in there if f.startswith("sketch_")]
    qrc, _ = run_limited("querysketch", ["-t", "2", "--tree=" + out + "/outdir", "--ref", sketch, "--r1", "reads/S01_X2.fq",
                                         "--out", os.path.join(CLI, name + ".tsv")], name + "_query")
    check("CLI", "-", "a tree build with -b %s into a copy of the index's directory, the earlier leaf sketch as -o: exit "
          "status 1, one line that names the Bloom filter of the distinct k-mers of tree level 0 and -b; the tree is "
          "written, no level sketch is left, the leaf sketch is removed and said to be, and a query of what is left is "
          "refused" % bits,
          rc == 1 and ok and removed and not os.path.exists(os.path.join(top, "sketch_uniq.tsv")) and
          "tree_index.tsv" in there and not sketches and qrc == 1 and not os.path.exists(os.path.join(work, CLI, name + ".tsv")),
          "exit %d; %d Error line(s): %s; the leaf sketch %s, the removal %s; sketches left in the directory: %s; "
          "tree_index.tsv %s; the query: exit %d" %
          (rc, len(got), " | ".join(got)[:300], "is there" if os.path.exists(os.path.join(top, "sketch_uniq.tsv")) else "is gone",
           "said" if removed else "not said", ", ".join(sketches) or "none", "there" if "tree_index.tsv" in there else "not there",
           qrc))

    name = "no_memory_input"
    out = os.path.join("variants", name)
    given = os.path.join(CLI, name)
    with open(os.path.join(work, "list.txt")) as fh:
        listed = fh.read().split()
    kept = []
    for what, file, is_input in (("a reference", "U.fa", "the reference file %s"), ("the list", "list.txt", "the list file %s"),
                                 ("the tree of --tree-file", "tree_index.tsv", "the tree file %s (--tree-file)")):
        top = earlier_index(work, name)
        shutil.rmtree(os.path.join(work, given), ignore_errors=True)
        os.makedirs(os.path.join(work, given))
        shutil.copy(os.path.join(work, "genomes", "U.fa"), os.path.join(work, given))
        shutil.copy(os.path.join(work, TREE_FILE_ARG), os.path.join(work, given))
        with open(os.path.join(work, given, "list.txt"), "w") as fh:
            fh.write("".join((given + "/U.fa" if f == "genomes/U.fa" else f) + "\n" for f in listed))
        under = os.path.join(given, file)
        before = holds(os.path.join(work, given)), holds(top)
        tree = ["--tree-file=%s/tree_index.tsv" % given] if file == "tree_index.tsv" else []
        rc, said = run_limited("uniqsketch", BUILD + tree + ["-t", "1", "-b", bits, "-o", under, "-f", out + "/outdir",
                                                             "-r", out + "/db.tsv", "@%s/list.txt" % given],
                               "%s_%s" % (name, file.split(".")[0]))
        got = errors(said)
        want = SKETCH_IS_INPUT % (under, is_input % under)
        now = holds(os.path.join(work, given)), holds(top)
        kept.append((rc == 1 and got == [want] and now == before,
                     "%s: exit %d, %d Error line(s): %s; the file and the other inputs %s, the earlier index %s" %
                     (what, rc, len(got), " | ".join(got)[:300],
                      "are as they were" if now[0] == before[0] else "ARE NOT AS THEY WERE",
                      "is whole, no file of it removed or written" if now[1] == before[1] else "is not as it was")))
    check("CLI", "-", "a tree build with -b %s whose -o names a file the build reads (a reference, the list, the tree of "
          "--tree-file), into a copy of the index's directory, is refused before it asks for memory or makes its tree: "
          "exit status 1 and the one line of that -o, none of the filter of tree level 0; the file has its bytes and "
          "the earlier index is whole, no file of it removed or written" % bits,
          all(ok for ok, _ in kept), "; ".join(("" if ok else "NOT SO: ") + what for ok, what in kept))

    name = "no_memory_compare"
    shutil.rmtree(os.path.join(work, CLI, name), ignore_errors=True)
    os.makedirs(os.path.join(work, CLI, name))
    rc, said = run_limited("comparesketch", ["-t", "2", "-k%d" % KMER, "-b", "2147483647", "-o", os.path.join(CLI, name, "sim.tsv"),
                                             PAIR, PAIR], name)
    got = errors(said)
    want = "Error: not enough memory for the Bloom filter that each thread has ("
    table = cli_file(work, name, "sim.tsv")
    check("CLI", "-", "comparesketch -t 2 -b 2147483647, in 768 MB of address space, ends for want of memory: exit status 1, "
          "one line that names the Bloom filter each thread has and -b, no row written",
          rc == 1 and len(got) == 1 and got[0].startswith(want) and ": 2147483647 bits per element, -b" in got[0] and not table,
          "exit %d; %d Error line(s): %s; the table: %s" %
          (rc, len(got), " | ".join(got)[:300], "none or empty" if not table else "%d bytes" % len(table)))

    # The requests that are not a filter's: the limit alone refuses them.
    small = 128 << 10
    if run_limited("uniqsketch", ["--version"], kilobytes=1 << 10)[0] == 0 or \
            any(run_limited(tool, ["--version"], kilobytes=small)[0] != 0 for tool in ("uniqsketch", "comparesketch")):
        return
    with open(os.path.join(work, "list.txt")) as fh:
        files = fh.read().split()

    name = "no_memory_counter"
    top = earlier_index(work, name)
    out = os.path.join("variants", name)
    sketch = os.path.join(out, "sketch_uniq.tsv")
    shutil.rmtree(os.path.join(work, CLI, name), ignore_errors=True)
    os.makedirs(os.path.join(work, CLI, name))
    bases = 2800000
    large = os.path.join(CLI, name, "U.fa")
    with open(os.path.join(work, large), "wb") as fh:
        fh.write(b">U %d bases\n" % bases)
        fh.write(random.Random(4242).getrandbits(8 * bases).to_bytes(bases, "little").translate(bytes(b"ACGT"[i & 3] for i in range(256))))
        fh.write(b"\n")
    with open(os.path.join(work, CLI, name, "list.txt"), "w") as fh:
        fh.write("".join((large if f == "genomes/U.fa" else f) + "\n" for f in files))
    rc, said = run_limited("uniqsketch", BUILD + ["--tree-file=" + TREE_FILE_ARG, "-t", "1", "-o", sketch, "-f", out + "/outdir",
                                                  "-r", out + "/db.tsv", "@%s/%s/list.txt" % (CLI, name)], name, small)
    got = errors(said)
    want = "Error: not enough memory for the count of the genomes that hold each k-mer, which carried node signatures need (128 MB: "
    removed = removal(sketch, out + "/outdir") in said
    there = sorted(f for f in os.listdir(os.path.join(top, "outdir")) if f.endswith(".tsv"))
    sketches = [f for f in there if f.startswith("sketch_")]
    written = "tree_index.tsv" in there and large in open(os.path.join(top, "outdir", "tree_index.tsv")).read()
    check("CLI", "-", "a tree build from a tree file into a copy of the index's directory, a genome of %d bases in the place "
          "of U, in 128 MB of address space: exit status 1, one line that names the count of the genomes that hold each "
          "k-mer, its 128 MB and --node-carriers=0; the tree is written, no level sketch is left, the earlier leaf sketch "
          "is removed and said to be" % bases,
          rc == 1 and len(got) == 1 and got[0].startswith(want) and "--node-carriers=0" in got[0] and removed and
          not os.path.exists(os.path.join(top, "sketch_uniq.tsv")) and written and not sketches,
          "exit %d; %d Error line(s): %s; the leaf sketch %s, the removal %s; sketches left in the directory: %s; "
          "this build's tree_index.tsv %s" %
          (rc, len(got), " | ".join(got)[:300], "is there" if os.path.exists(os.path.join(top, "sketch_uniq.tsv")) else "is gone",
           "said" if removed else "not said", ", ".join(sketches) or "none", "there" if written else "not there"))

    name = "no_memory_reference"
    shutil.rmtree(os.path.join(work, CLI, name), ignore_errors=True)
    os.makedirs(os.path.join(work, CLI, name))
    with open(os.path.join(work, CLI, name, "long.fa"), "wb") as fh:
        fh.write(b">long\n")
        fh.truncate(70 << 20)           # the line: 70 MB that take no room in the file system
    with open(os.path.join(work, CLI, name, "list1.txt"), "w") as fh:
        fh.write("".join(f + "\n" for f in files + files) + "%s/%s/long.fa\n" % (CLI, name))
    rc, said = run_limited("comparesketch", ["-t", "1", "-k%d" % KMER, "-o", os.path.join(CLI, name, "sim.tsv"),
                                             os.path.join(CLI, name, "list1.txt"), "list.txt"], name, small)
    got = errors(said)
    want = ("Error: not enough memory for the comparison; fewer bits per element (-b, --fpr), fewer elements (-g), fewer "
            "threads, each of which has a filter, or a smaller budget for the cached genomes (-m) need less")
    table = cli_file(work, name, "sim.tsv")
    check("CLI", "-", "comparesketch -t 1 on the fixture's genomes, listed twice, and a file with a line of 70 MB, in 128 MB "
          "of address space, ends for want of memory when the rows of the genomes before the file are written: exit "
          "status 1, the comparison's general line and nothing else, a table of no byte",
          rc == 1 and got == [want] and table == b"",
          "exit %d; %d Error line(s): %s; the table: %s" %
          (rc, len(got), " | ".join(got)[:300], "none" if table is None else "%d bytes" % len(table)))

    name = "no_memory_small"
    least, starts = 1 << 10, small                  # kB of address space: the tool does not start, it starts
    while starts - least > 256:
        middle = (least + starts) // 2
        if run_limited("uniqsketch", ["--version"], kilobytes=middle)[0] == 0:
            starts = middle
        else:
            least = middle
    # The same genomes as gzip files, and their index: the one a run of the second walk has to build if it completes.
    zipped = os.path.join(CLI, name + "_gz")
    shutil.rmtree(os.path.join(work, zipped), ignore_errors=True)
    os.makedirs(os.path.join(work, zipped))
    for f in files:
        with open(os.path.join(work, f), "rb") as fh, open(os.path.join(work, zipped, os.path.basename(f) + ".gz"), "wb") as gz:
            gz.write(gzip.compress(fh.read()))
    with open(os.path.join(work, zipped, "list.txt"), "w") as fh:
        fh.write("".join("%s/%s.gz\n" % (zipped, os.path.basename(f)) for f in files))
    whole_gz = os.path.join("variants", name + "_gz_whole")
    shutil.rmtree(os.path.join(work, whole_gz), ignore_errors=True)
    os.makedirs(os.path.join(work, whole_gz))
    built = run([os.path.join(bindir, "uniqsketch")] + BUILD + ["-t", "1", "-o", whole_gz + "/sketch_uniq.tsv", "-f",
                 whole_gz + "/outdir", "-r", whole_gz + "/db.tsv", "@%s/list.txt" % zipped], work,
                os.path.join(work, whole_gz, "build.log"))
    ends = []                                       # of each run: is it as it has to be, and what it was
    after_tree = 0
    for walk, listed, whole in ((name, "list.txt", "idx"), (name + "_gz", zipped + "/list.txt", whole_gz)):
        top = os.path.join(work, "variants", walk)
        out = os.path.join("variants", walk)
        sketch = os.path.join(out, "sketch_uniq.tsv")
        kind = "gzip, " if walk != name else ""
        if walk != name and built != 0:
            ends.append((False, "the index of the gzip genomes was not built: exit %d" % built))
            break
        completed = False
        for above in (1, 4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 64, 96, 128):
            shutil.rmtree(top, ignore_errors=True)
            os.makedirs(os.path.join(top, "outdir"))
            shutil.copy2(os.path.join(work, whole, "sketch_uniq.tsv"), top)
            for f in sorted(set(QUERY_FILES + REMOVED)):
                shutil.copy2(os.path.join(work, whole, "outdir", f), os.path.join(top, "outdir"))
            before = holds(top)
            rc, said = run_limited("uniqsketch", BUILD + ["-t", "1", "-o", sketch, "-f", out + "/outdir", "-r", out + "/db.tsv",
                                                          "@" + listed], "%s_%d" % (walk, above), starts + (above << 10))
            if rc == 0:
                differ, total = index_differences(os.path.join(work, whole), top)
                ends.append((not differ, "%s+%d MB: complete, %d of %d files differ from the whole index%s" %
                             (kind, above, len(differ), total, (": " + ", ".join(differ[:4])) if differ else "")))
                completed = True
                break
            got = errors(said)
            asked = got[0][len("Error: not enough memory for "):][:60] if got else ""
            ours = rc == 1 and len(got) == 1 and got[0].startswith("Error: not enough memory for ")
            left = holds(top)
            if not got and any(line.startswith("libgomp: ") for line in said.splitlines()):
                ends.append((True, "%s+%d MB: libgomp's own ending, exit %d" % (kind, above, rc)))
            elif left.get("outdir/tree_index.tsv") == before["outdir/tree_index.tsv"]:      # not written again: no tree yet
                ends.append((ours and left == before and "uniqsketch: removed" not in said,
                             "%s+%d MB: exit %d, %d Error line(s), before the tree, the index %s%s (%s)" %
                             (kind, above, rc, len(got), "as it was" if left == before else "not as it was",
                              "; a removal is named" if "uniqsketch: removed" in said else "", asked)))
            else:
                gone = not os.path.exists(os.path.join(top, "sketch_uniq.tsv"))
                removed = removal(sketch, out + "/outdir") in said
                ends.append((ours and gone and removed, "%s+%d MB: exit %d, %d Error line(s), after the tree, the sketch %s, "
                             "the removal %s (%s)" % (kind, above, rc, len(got), "gone" if gone else "left",
                                                      "said" if removed else "not said", asked)))
                after_tree += ours and gone and removed
        if not completed:
            ends.append((False, "%sno run completed up to 128 MB above that" % kind))
    check("CLI", "-", "a tree build over what a query reads of the index, from 1 MB of address space above the least in "
          "which the tool starts up to the first limit that lets it complete, of the genomes and of gzip copies of them, "
          "ends for want of memory at each limit below that one: exit status 1 and one line; before its tree the earlier "
          "index is as it was, after it no sketch is left under -o and the removal is said; one run at least ends after "
          "its tree, and the run that completes has built the whole index",
          all(ok for ok, _ in ends) and after_tree > 0,
          "the tool starts in %d kB; %s" % (starts, "; ".join(("" if ok else "NOT SO: ") + what for ok, what in ends)))


def cli_checks(bindir, work, G, R, reads, far):
    """The checks of this block: the K_ cases among the queries, then every command line, in WORKDIR/cli."""
    cli_samples_without_kmers(R, reads)
    cli_query_sketches(bindir, work)
    if not os.path.exists(os.path.join(bindir, "comparesketch")):
        check("CLI", "-", "comparesketch is in the directory of the binaries", False, "not found in %s" % bindir)
        return
    cli_option_values(bindir, work, G)
    cli_flat_build_values(bindir, work)
    cli_entropy_threshold(bindir, work)
    cli_leaf_summary(work)
    cli_no_signature(bindir, work)
    cli_entropy_with_run_margin(bindir, work, G, far)
    cli_tree_twice(bindir, work)
    cli_seeded_bytes(bindir, work, G)
    cli_compare_inputs(bindir, work, G)
    cli_build_unreadable(bindir, work)
    cli_cluster_member_unreadable(bindir, work)
    cli_gzip_input(bindir, work, G)
    cli_sketch_names_input(bindir, work)
    cli_no_memory(bindir, work)


def main():
    ap = argparse.ArgumentParser(description="Rule-stack test of the tree query (see the header of this file).")
    ap.add_argument("bindir", help="directory holding uniqsketch, querysketch and comparesketch")
    ap.add_argument("workdir", nargs="?", default=os.path.join(HERE, "..", "tree_rules_work"),
                    help="where the genomes, index, reads and outputs go; emptied first [test/tree_rules_work]")
    ap.add_argument("--jobs", type=int, default=2, help="queries run side by side [2]")
    ap.add_argument("--query-threads", type=int, default=2, help="threads of each query [2]")
    ap.add_argument("--build-threads", type=int, default=4, help="threads of the index build [4]")
    ap.add_argument("--reuse", action="store_true", help="keep the index and reads of an earlier run in WORKDIR")
    ap.add_argument("--out", default="out", help="sub-directory of WORKDIR for the query outputs [out]")
    ap.add_argument("--index-digest", metavar="FILE", help="also write a sha256 line per index file, for comparing builds")
    ap.add_argument("-v", "--verbose", action="store_true", help="list every check, not only the failures")
    args = ap.parse_args()
    bindir = os.path.abspath(args.bindir)
    work = os.path.abspath(args.workdir)
    for tool in ("uniqsketch", "querysketch"):
        if not os.path.exists(os.path.join(bindir, tool)):
            sys.exit("%s not found in %s (build the tools first)" % (tool, bindir))

    reuse = args.reuse and os.path.exists(os.path.join(work, "reads", "EMPTY.fq"))
    rebuilt = 0                 # exit status of the rebuild from the index's own tree
    sized = {}                  # exit statuses of the builds with --minhash-size
    used = {}                   # exit statuses of the builds into a used and into an empty directory
    unnamed = 0                 # exit status of the build with a header line that holds no name
    clustered = 0               # exit status of the --cluster build
    split = 0                   # exit status of the build of the split lineage
    split_top = 0               # exit status of the build of the split lineage with its two nodes at the first level
    split_one = 0               # exit status of the build of the split lineage with one threshold
    split_skipped = 0           # exit status of the build of the split lineage under a level that has no sketch
    split_three = 0             # exit status of the build of the split lineage among three level sketches
    margins = {}                # exit statuses of the builds of list_run.txt (the pair H1 and H2), without and with --run-margin
    if reuse:
        B, G = gen_fixture.build()
        G = dict(G, **gen_fixture.extras(B))
    else:
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        G = build_index(bindir, work, args.build_threads)
        make_variants(work)
        rebuilt = rebuild_from_tree(bindir, work, args.build_threads)
        sized = rebuild_with_sizes(bindir, work, args.build_threads)
        used = rebuild_into_used(bindir, work, args.build_threads)
        unnamed = build_without_name(bindir, work, args.build_threads)
        clustered = build_cluster(bindir, work, args.build_threads)
        split = build_split(bindir, work, args.build_threads)
        split_top = build_split_top(bindir, work, args.build_threads)
        split_one = build_split_one(bindir, work, args.build_threads)
        split_skipped = build_split_skipped(bindir, work, args.build_threads)
        split_three = build_split_three(bindir, work, args.build_threads)
        margins = build_run_margin(bindir, work, args.build_threads)
    group_line_variants(work)
    refused = damaged_variants(work)
    tree_file_check(work, rebuilt)
    tree_file_refusal(bindir, work)
    direct_pass_compiled(bindir)
    header_line_refusal(bindir, work)
    minhash_size_checks(work, sized)
    tiny = cardinality_memory_check(bindir, work, args.build_threads)
    leaf_size_checks(bindir, work, args.build_threads, reuse, tiny)
    small_reference_check(work, tiny)
    failed_write_checks(bindir, work, args.build_threads)
    written_file_checks(bindir, work, args.build_threads)
    used_directory_check(work, used)
    in_the_way_checks(bindir, work)
    flat_build_check(bindir, work, args.build_threads)
    no_name_check(work, unnamed)
    cluster_checks(work, clustered)
    sp = split_checks(work, split)
    st = split_top_checks(work, split_top)
    so = split_one_checks(work, split_one)
    sk = split_skipped_checks(work, split_skipped)
    s3 = split_three_checks(work, split_three)
    run_margin_checks(work, margins)
    if args.index_digest:
        index_digest(work, os.path.abspath(args.index_digest))
    ix = index_checks(work, G)
    facts = gen_reads.write_all(work, G, os.path.join(work, "idx"), files=not reuse) if ix is not None else {}
    cli_reads = cli_inputs(work, G) if ix is not None else {}

    cases = load_cases()
    if ix is not None:
        shutil.rmtree(os.path.join(work, args.out), ignore_errors=True)
        os.makedirs(os.path.join(work, args.out))
        with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            list(pool.map(lambda c: query(bindir, work, args.out, args.query_threads, c), cases))
        R = {c["id"]: Result(work, args.out, c) for c in cases}
        for c in cases:
            r = R[c["id"]]
            ok = c["rc"] == c["exit"]
            detail = "exit %d, expected %d" % (c["rc"], c["exit"])
            if ok and c["rows"].startswith("="):
                other = R[c["rows"][1:]]
                ok = os.path.exists(r.table) and os.path.exists(other.table) and open(r.table).read() == open(other.table).read()
                detail = "table differs from that of %s" % c["rows"][1:]
            elif ok and c["rows"] != "*":
                want = set() if c["rows"] == "-" else set(c["rows"].split(","))
                ok = os.path.exists(r.table) and r.kinds() == want
                detail = "got %s; expected %s" % (", ".join(sorted(r.kinds())) or "no rows", ", ".join(sorted(want)) or "no rows")
            check("ROWS", c["id"], c["pins"], ok, detail)
        rule_checks(R, facts, ix)
        if sp is not None:
            split_rule_checks(R, sp)
        if st is not None:
            split_top_rule_checks(R, st)
        if so is not None:
            split_one_rule_checks(R, so)
        if sk is not None:
            split_skipped_rule_checks(R, sk)
        if s3 is not None:
            split_three_rule_checks(R, s3)
        for built in (sp, st, so, sk, s3):
            if built is not None:
                form_rule_checks(R, cases, built)
        run_length_checks(work, R, facts, G, ix)
        run_margin_rule(R)
        stale_levels_rule(R)
        group_line_checks(work, R)
        damaged_checks(work, R, refused)
        cli_checks(bindir, work, G, R, cli_reads, ix["far"])

    failed = [c for c in checks if not c[3]]
    for stage, case, what, ok, detail in checks:
        if args.verbose or not ok:
            print("%-4s %-5s %-18s %s%s" % ("ok" if ok else "FAIL", stage, case, what, "" if ok or not detail else "\n       [" + detail + "]"))
    if ix is None:
        print("the index does not hold the fixture's structures; no query was run")
    print("tree_rules: %d checks passed, %d failed (%d queries)" % (len(checks) - len(failed), len(failed), len(cases) if ix is not None else 0))
    sys.exit(1 if failed or ix is None else 0)


if __name__ == "__main__":
    main()
