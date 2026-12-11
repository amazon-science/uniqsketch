# UniqSketch

**Sensitive, resource-efficient strain-level detection and abundance estimation in metagenomes.**

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/uniqsketch/README.html)
[![conda version](https://img.shields.io/conda/vn/bioconda/uniqsketch.svg)](https://anaconda.org/bioconda/uniqsketch)
[![conda downloads](https://img.shields.io/conda/dn/bioconda/uniqsketch.svg)](https://anaconda.org/bioconda/uniqsketch)
[![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Give UniqSketch a set of reference genomes and a sequencing sample; it reports which
references are present and at what relative abundance. It is built for the case where
the candidates are closely related — strains of the same species that differ across a
small fraction of their sequence.

## How it works

Strain-level assignment is hard because near-identical genomes share almost all of
their sequence. Most reads are therefore consistent with several references at once,
and deciding which one they came from is guesswork.

UniqSketch avoids that ambiguity rather than trying to resolve it. It considers only
**signatures**: k-mers that occur in exactly one reference across the entire database.
A read carrying a signature is unambiguous evidence for that single reference, so
counting signature hits gives a direct read-out of which references are present. Two
choices make this work in practice — a long k (81 bp by default), which makes a
coincidental match between unrelated genomes vanishingly unlikely, and Bloom filters
in place of hash tables, which track k-mer frequencies in a fraction of the space
storing every k-mer would require.

The workflow has two stages:

* **Indexing** (`uniqsketch`) scans the reference set, finds the k-mers unique to each
  reference, and filters the candidates for qualities that make a signature
  trustworthy — discarding low-complexity sequence, and optionally long homopolymer
  tracts (`--max-homopolymer`) or k-mers lying only one substitution away from another
  reference (`--min-margin`). Surviving candidates are sampled across the genome so
  coverage is even, producing the sketch index.

* **Querying** (`querysketch`) streams the reads and matches their k-mers against the
  index. A cascading Bloom filter can first drop k-mers seen only once (`--solid`),
  which removes most sequencing-error artefacts before they reach the index. Hits are
  tallied per reference, thresholded to suppress spurious calls, and reported as a
  ranked table of references with relative abundances.

A third utility, `comparesketch`, measures pairwise similarity within a reference set
— useful for deciding which references are too close to separate and should be
clustered before indexing.

![The UniqSketch workflow: optional pre-clustering, indexing, querying](docs/img/us_workflow.png)

*The flat workflow. Pre-clustering is optional (`comparesketch` measures the pairwise
distances, `uniqsketch --cluster=N` merges and picks representatives). Indexing keeps
the k-mers seen once across the references, filters them for complexity and, with
`--min-margin`, for distance from every other reference, then spreads `-c` of them
along each genome. Querying looks every read k-mer up in the index, with the
distinct/solid cascade only under `--solid`.*

### Tree index

With `--tree`, `uniqsketch` builds a hierarchical index instead of a flat one. The
references are clustered by the number of k-mers that separate them, at several
thresholds, into nested groups; every group gets a sketch of its own (k-mers of its
representative that no genome outside the group carries), and every reference keeps
its leaf sketch. Two further signature sets cover what global uniqueness leaves out in
a dense reference set: within-group signatures for the leaves (k-mers unique among a
group's members but carried by other genomes of the index, each recorded with its
carriers) and carried node signatures for groups whose own pool runs short. The query
walks the tree from the coarsest level down, scoring a group's signatures before its
members', and reports a reference as a strain when its own evidence suffices and as a
*family* row (the group, with its members listed) when it does not. A signature that a
present genome outside its group also carries is set aside for that sample, so
sharing never credits the wrong genome. The details, with the measurements behind
each rule, are under [uniqsketch](#uniqsketch-1) and [querysketch](#querysketch-1).

![The tree index and its query](docs/img/tree_workflow.png)

*The tree workflow, one coarse level shown; a build has one for each `--tree` threshold
(four in the E. coli validation index; there is no default list), plus the
within-group and carried signatures described below. Near-identical references share a
group (L0₄) and are told apart within it, where their few distinguishing k-mers are
not diluted by the rest of the index.*

## Installation

### conda installation (recommended)
```bash
conda install -c bioconda -c conda-forge uniqsketch
```

### Using CMake
```bash
git clone https://github.com/amazon-science/uniqsketch
cd uniqsketch
cmake -S . -B build
cmake --build build
```
Binaries are placed in `build/bin/`; `cmake --install build --prefix DIR` copies them to `DIR/bin`
(CMake 3.15 or later).

### Using Make
```bash
git clone https://github.com/amazon-science/uniqsketch
cd uniqsketch
make
```
Binaries are placed in `bin/`; `make install PREFIX=DIR` copies them to `DIR/bin` (`/usr/local/bin`
without `PREFIX`; `DESTDIR` is honoured).

### Verifying installation
```bash
uniqsketch --help
```

### Running Tests
```bash
# CMake
cmake --build build --target test

# Make
make test
```
Both run the seven unit suites and the tree query's rule-stack test (`test/tree_rules/`), which builds a
small synthetic tree index with the freshly built binaries and checks 275 queries against
`test/tree_rules/expected.tsv`; that test needs `python3` and takes about 28 s on the validation
machine (g++ 7.3.1, four OpenMP threads, idle).

## Quick Start

UniqSketch consists of three utilities:
* `uniqsketch`: build a signature index from a reference/target database
* `querysketch`: query input read files against a constructed index
* `comparesketch`: compute pairwise similarity between two sets of reference genomes

1. Construct a sketch index of size `81bp` from three references and store it in `sketch_index.tsv`:
```bash
uniqsketch --sensitive -k81 -o sketch_index.tsv ref_1.fa ref_2.fa ref_3.fa
```

2. Cluster nearly identical references and build a sketch from representatives only:
```bash
uniqsketch --cluster=2000 --sensitive -k81 -o sketch_index.tsv @refs.txt
```
References with fewer than 2000 unique k-mers between them are merged into clusters, and only one representative per cluster is indexed. Note that the other members of a cluster then disappear from the output: a sample containing one of them is reported under the representative's name, or not at all when its genome carries too few of the representative's signatures (see [Choosing parameters](#choosing-parameters)). Use `--tree` (example 3) if you need results at individual-reference resolution. A `clusters.tsv` file is written to the output directory mapping each reference to its cluster representative. Clustering uses a near-linear MinHash strategy by default; add `--exact` for the exact O(n^2) method on small reference sets.

3. Build a hierarchical (multi-resolution) tree index and query it. The full-resolution leaf sketch goes to `-o`; the tree structure and per-level sketches go to the output directory (`-f`):
```bash
uniqsketch --tree=5000,1000 --sensitive -k81 -o sketch_index.tsv -f tree_out @refs.txt
querysketch --r1 r1.fq.gz --r2 r2.fq.gz --ref sketch_index.tsv --tree tree_out --out out_sample.tsv
```
The query narrows candidates from the coarsest level down to individual references. Tree builds select signatures with `--min-margin=2 --strict-margin` by default, and the query then reports single-read calls (`--rcutoff=0`); see [querysketch](#querysketch-1) for why. For trace-level (0.01%) detection use `-c500` or `--very-sensitive` instead of `--sensitive`.

4. Query a metagenomics sample against a flat index with read files `r1.fq.gz` and `r2.fq.gz`:
```bash
querysketch --r1 r1.fq.gz --r2 r2.fq.gz --ref sketch_index.tsv --out out_sample.tsv
```

## Output

### uniqsketch
* `sketch_uniq.tsv`: primary output — tab-separated file storing the final set of signatures for each reference.
* `outdir_uniqsketch/`: folder containing a file per reference (`<name>.cand`) with all signature candidates: the positions of the reference's unique k-mers, per contig, in a compact binary form (`UQSKCAND` header, then per contig its name, length and a `uint32` position list). Scratch for the build, about 4 bytes per candidate; a 120-genome tree index writes under 1 GB of it, a 5493-genome one 6.4 GB in 24119 files (45 % of the `-f` directory, 41 % of the index with its leaf sketch), the nodes' `.carried` pools among them. Nothing reads them after selection and no query opens them: `--discard-candidates` removes each one once its signatures are selected, and deleting `*.cand` and `*.carried` from an existing index directory is equally safe.
* `db_uniq_count.tsv`: tab-separated summary of all references and total number of candidate signatures.
* `clusters.tsv` (when `--cluster` is used): tab-separated file mapping each reference to its cluster representative, with columns: `cluster_id`, `representative`, `member`, `num_kmers`.
* With `--tree`, inside the `-f` output directory: `tree_index.tsv` (the hierarchy), `sketch_level_<L>.tsv` (one coarse sketch per level: the six signature columns, then `carriers`, the leaf ids of the genomes outside the node that contain the k-mer or `-`; the column is absent when the index was built with `--node-carriers=0`), `build_params.tsv` (how signatures were selected, `node_carriers` and `node_representative` included; read by `querysketch --tree`), `node_representatives.tsv` (per node: level, name, leaves, the genome the tree named, the member its signatures come from, whether it moved, the rule that chose it, `reached`, `fill`, and the pool estimates), `sketch_group.tsv` (within-group leaf signatures: `seq`, `refId`, `refName`, `numRef`, `contig`, `pos`, `carriers` as comma-separated refIds or `-`, `node`; absent with `--no-group-signatures`), `groups/g<i>/` with each group's candidate files, and two tables on what each reference can be reported through: `reachability.tsv` (per reference: leaf and within-group signature counts, its ancestor node at every level with how many of that node's signatures its genome carries, and a status `own`, `group`, `family` or `none`) and `ancestor_signatures.tsv` (the same per (reference, ancestor node) pair). Both count the lines of the node in the level sketch whose k-mer the genome holds; a line whose k-mer an earlier node of the level lists is among them and is no signature of the node to `querysketch`, which takes such lines from a member's count (see "Node signatures with carriers" under [querysketch](#querysketch-1)). A reference with status `none` carries no signature at any level and cannot be reported by any query; the build names them on stderr.

### querysketch
* `out_sample.tsv`: primary output reporting references and their abundance within the sample:

```
ref         abundance   count   reads   sigs_hit   sigs_total   resolution   members
ref_1       0.7862      3033    2871    100        100          strain       -
ref_2       0.1993      769     751     98         100          strain       -
ref_3       0.01426     55      7       27         100          strain       -
```

Reading this table:

* `count` is the number of signature k-mer hits observed for that reference.
* `abundance` is the reference's hits per signature (`count / sigs_total`) divided by
  the sum of that quantity over all **reported** references. Hits per signature is
  proportional to coverage; the raw `count` is not once references carry different
  numbers of signatures, which happens whenever a reference's whole candidate pool
  is smaller than `-c` (near-identical strains routinely have only a few hundred
  unique k-mers). When every reference has the same number of signatures the two
  definitions agree exactly, so results on such indexes are unchanged. Rows are
  sorted by descending `count`.
* `reads` is the number of distinct reads that contributed at least one hit.
* `sigs_hit` / `sigs_total` is how many of the reference's signatures were observed
  at least once, out of those in use for the sample. In a flat query that is how many
  it has. In a tree query within-group and carried signatures are in use or set aside
  sample by sample, so `sigs_total` differs between samples and can exceed `-c`: over
  the 280 mixtures of the 120-genome *E. coli* sweep one reference takes 49 values
  from 4238 to 5102 at `-c5000`.
* `resolution` is `strain` for an individually resolved reference. With a `--tree`
  index it may also be `family` — see [querysketch](#querysketch-1) below.
* `members` is `-` on a strain row. On a family row it lists every reference the
  family covers, `|`-separated and complete, so whether a given strain is covered
  by the call can be read from this file alone.

The first three columns are unchanged from earlier versions; the rest are appended,
so existing parsers keep working.

Two consequences worth knowing. First, `abundance` is a *relative* figure: it sums
to 1.0 across the rows that clear the hit, read and breadth thresholds, which are the
rows in the file unless `-a` removes some of them afterwards (the abundances are not
rescaled then: on one sample of the test fixture two rows left of four by `-a 0.2`
summed to 0.74), so it answers "of the material I could identify, what fraction is
this reference?" — not "what fraction of the sample is this reference?" Reads from
organisms absent from your index, and reads filtered out by the thresholds below, are
not in the denominator. Second, references failing any reporting threshold are omitted
entirely rather than listed with a zero, so an absent row means "not called", which is
not the same as "not present".

**Judging a call.** `abundance` says how much; the remaining columns say how much to
trust it, which the abundance figure alone hides — two references can share an
abundance while one rests on thousands of reads and the other on three. Read them
together:

* **`reads` is per-call evidence. Do not compare it across references.** A read
  overlapping several signatures at once counts once in `reads` but several times in
  `count`, and how often that happens depends on how tightly a reference's signatures
  are packed along its genome. Near-identical strains have their few unique k-mers
  concentrated in the short regions where they differ, so a single read can carry 20
  of their signatures, while a distinct genome's signatures are spread out and a read
  carries about one. At the same depth these two references show similar `count` but
  `reads` figures 20-fold apart. `count` is the right basis for abundance precisely
  because this packing effect cancels in expectation; `reads` does not, which is why
  it is reported as evidence rather than used for abundance.
* **`count / reads` is the per-read multiplicity.** A high ratio means a clustered
  signature region, so one read there contributes many hits. That is what a genuine
  read from a near-identical strain looks like, and also what an error-carrying read
  from an abundant relative looks like; which one you are seeing depends on the
  index. On a strict-margin index (the `--tree` default) a foreign read needs two
  coincident errors to hit a signature, so `count=60, reads=1` is ordinarily a real
  read on a divergent locus. On a margin-1 index a single error suffices, and at
  high coverage of a relative such reads are common, so the same row deserves
  suspicion. `count=60, reads=55` is independent evidence either way.
* **`sigs_hit` low relative to `sigs_total`, with a high `count`,** means many hits on
  few signatures — the pattern of a repeat or a cross-mapping rather than genuine
  presence. Support spread across most of a reference's signatures is what a real
  detection looks like. The tree query applies this as a rule (`--tree-breadth`,
  see [querysketch](#querysketch-1)) and withholds such rows, and so does a flat query
  (`--breadth`, 0.5 by default); with the floor at 0 they are reported and this column
  is how to see them.
* Every call has already cleared `--hit` (on `count`) and `--rcutoff` (on `reads`).
  These columns let you see how far above those floors a call sits: `reads=3` is one
  read above the flat-index cutoff; `reads=1` is the floor on a strict-margin tree
  index; `reads=30000` is unimpeachable.

* `log_out_sample.tsv`: detailed log showing for each reference the total number of assigned reads and all `signature:count` pairs.
* `logread_out_sample.tsv`: read-level log listing all matched read IDs per reference.

### comparesketch
* `reference_similarity.tsv`: one row for every pair of a LIST2 genome and a LIST1 genome.
  For each LIST1 genome `comparesketch` puts the genome's k-mers into a Bloom filter and
  counts, for each LIST2 genome, the k-mer positions it does not find there. The rows are
  in list order: the LIST1 genomes in their order and, for each, the LIST2 genomes in theirs.

| column | content |
|---|---|
| `ref1` | the LIST2 genome: the one whose k-mers are counted |
| `ref2` | the LIST1 genome: the one whose Bloom filter they are looked up in |
| `uniq_ref1` | k-mer positions of `ref1` whose k-mer is not found in `ref2` |
| `all_ref1` | k-mer positions of `ref1` |
| `similarity` | (`all_ref1` − `uniq_ref1`) / `all_ref1`: the share of `ref1` found in `ref2` |

Reading this table:

* The header numbers the two genomes of a row, not the two lists: `ref1` is the genome
  from LIST2. With one list given twice every pair is there in both directions; with two
  different lists the first column holds the names of LIST2.
* A row is one direction. The row of A in B counts the positions of A whose k-mer B
  lacks and the row of B in A those of B whose k-mer A lacks: two numbers, and two
  values of `similarity`. Among 120 complete *E. coli* genomes no pair has the same
  count in both directions, and one has 0 in one and 189926 in the other.
* The counts are k-mer positions, not distinct k-mers: a k-mer that occurs three times in
  `ref1` is three positions of `all_ref1` and, when `ref2` lacks it, three of `uniq_ref1`.
  A window that holds a character other than A, C, G or T (in either case) is skipped,
  k-mers do not span FASTA records, and a k-mer and its reverse complement are one k-mer.
* `uniq_ref1` is never too high, and it is too low by the filter's false-positive rate: a
  Bloom filter finds every k-mer it holds and takes a share of the others for present.
  Every LIST1 genome gets a filter of the same size (`-b` bits for each of `-g` elements,
  `-d` hash functions), so the rate grows with the genome. At the defaults, on 120 × 120
  complete *E. coli* genomes, the counts are 0.55 % low in total, from 0.39 % where the
  LIST1 genome has 4.5 M distinct k-mers to 0.71 % where it has 5.6 M, and `similarity`
  is up to 0.006 too high. `-g`, `--auto-gsize` and `--auto` set the number of elements,
  `-b` and `--fpr` the bits for each; more of either lowers the rate.

## Usage

### uniqsketch
```
Usage: uniqsketch [OPTION] @LIST_FILES (or FILES)
Creates unique sketch from a list of fasta reference files (plain or gzip).
A list of files containing file names in each row can be passed with @ prefix.

 Options:

  -t, --threads=N       use N parallel threads [1]
  -k, --kmer=N          the length of kmer [81]
  -b, --bit=N           use N bits per element in Bloom filter [128]
  -d, --hash1=N         distinct Bloom filter hash number [5]
  -s, --hash2=N         repeat Bloom filter hash number [5]
  -c, --cov=N           number of unique k-mers to represent a reference [100]
  -f, --outdir=STRING   dir for universe unique k-mers [outdir_uniqsketch]
  -o, --out=STRING      the output sketch file name [sketch_uniq.tsv]
  -r, --stat=STRING     the output unique kmer stat file name [db_uniq_count.tsv]
  -e, --entropy=F       sets the aggregate entropy rate threshold [0.65]
      --cluster=N       cluster similar references with N unique k-mer threshold [0=off]
      --tree=T1,T2,..   build hierarchical tree index with comma-separated thresholds
                        (k-mer counts as plain integers, e.g. 1000000,300000; the list is required)
      --tree-file=FILE  take the tree from FILE, in the format of <outdir>/tree_index.tsv, instead of
                        clustering the references (with --tree, whose thresholds then only name the levels);
                        a node's name and path in FILE are not read, a node with one child is refused (see below)
      --exact           use exact O(n^2) clustering instead of MinHash (with --cluster)
      --minhash-size=N  hashes in each reference's MinHash sketch, from which --tree and --cluster (without
                        --exact) estimate distances [2000]. A hash stands for 1/N of a genome's k-mers (2 500
                        of 5 Mb at 2000, 250 at 20000). Another N can give another tree, hence another
                        index (see below); keep N below the distinct k-mers of the smallest reference
      --min-margin=N    min Hamming distance of signatures to other refs (1=off, 2) [1; 2 with --tree]
      --max-homopolymer=N  drop signatures with a homopolymer run > N bp (0=off) [0]
      --strict-margin   enforce --min-margin as a hard requirement (no margin-1 fallback; may yield fewer signatures) [on with --tree unless --min-margin=1]
      --run-margin=N    drop signatures that a read of another reference shows after one base gained or lost in
                        a single-base run of N bp or more of that reference (0=off; N from 2 to k-1; see below) [0]
      --circular        references are circular: also take the k-1 k-mers spanning each contig's end-to-start join
      --no-group-signatures  do not build within-group leaf signatures (with --tree)
      --node-carriers=N fill a tree node's signature quota, when its node-unique k-mers leave it short,
                        from k-mers carried by up to N genomes outside the node (recorded; the query
                        sets them aside when a carrier is present) [min(50, leaves/10); 0=off]
      --node-representative=WHICH  the member a tree node's signatures come from: central (the one whose
                        node-unique k-mers the other members carry) or largest [central]
      --discard-candidates  remove each reference's candidate file (<name>.cand, .carried under -f) once its
                        signatures are selected; they are scratch for the build and no query reads them
      --sensitive       sets sensitivity parameter c to 100 (an explicit -c wins)
      --very-sensitive  sets sensitivity parameter c to 1000 (an explicit -c wins)
      --help            display this help and exit
      --version         output version information and exit
```

With `--min-margin=2`, `uniqsketch` prefers signatures that lie at least 2 bases
(Hamming distance) away from every k-mer in the other references, so a single
sequencing substitution cannot turn a foreign k-mer into one of a reference's
signatures (a source of false-positive hits). It is a soft preference with
fallback — when a genomic region has no such signature, a normal one is used —
so per-reference signature counts are preserved. The default `--min-margin=1`
leaves selection unchanged. Pass `--strict-margin` to remove that fallback: slots
with no 2-safe candidate are left empty, so every signature meets the requested
margin, at the cost of a smaller sketch.

`--tree` builds default to `--min-margin=2 --strict-margin`, and a margin of 2
spelled out is strict there too (pass `--min-margin=1` to opt out); flat builds
keep `--min-margin=1`. The reason is measured rather than
theoretical. A tree index exists to separate close relatives, and a margin-1
signature of one relative is hit by every read of an abundant sibling that carries a
sequencing error at the distinguishing base. With the sibling at ~2700× coverage and
a 0.3% per-base error rate, each such site yields a few error reads, which is more
than the entire contribution of a member present at 0.01%: its ~300 reads leave at
most a handful on its distinguishing loci. Across 28 such mixtures on the 8-genome
test set, margin-1 signatures collected 60 error reads on the true low-abundance
member against 31 genuine ones, and 2093 reads on members that were not in the
sample at all, producing 42 false strain calls. Requiring two substitutions cut the
reads on absent members from 2093 to 2 and kept 25 of the 31 genuine reads, while
the close members retained 62–99% of their candidate pools; the tree's coarse
levels, whose representatives compete only with distant genomes, lose almost
nothing. The selection parameters are recorded in `<outdir>/build_params.tsv`, which
`querysketch --tree` reads to choose its read cutoff (see
[querysketch](#querysketch-1)).

`-o, --out=STRING` names the sketch, which a build writes late and over whatever is
under that name. It cannot name a file the same build reads: an `-o` that is a
reference, a list of references or the tree of `--tree-file` is refused before
anything is written, with exit status 1 and one line, `Error: the sketch file (-o)
<file> is the reference file <file>, which this build reads; nothing was written`
(or `the list file <file>`, or `the tree file <file> (--tree-file)`). The file is
told by its device and inode: another spelling of its path, a hard link and a
symbolic link to it are refused as well, and a copy of it is another file. A path
that leads to the file through the output directory (`-f D -o D/../list.txt`) names
it only once that directory is there: a build that has made the directory asks once
more, and takes the directory away again when it refuses. A build with such an `-o`
used to run and write its sketch over that file. Only a regular file is asked about,
so `-o /dev/null` stays what it was.

`-e, --entropy=F` is the threshold of the low-complexity filter. A candidate is
dropped when its aggregate entropy rate is at or below F: the Shannon entropies of
its 1-mer to 5-mer spectra, taken over the whole k-mer and added up, as a share of
12 + log2(k-3) + log2(k-4) bits (24.55 at k=81). No k-mer has that many bits, so
the rate stays below 1: at most 0.9969 at k=81 and 0.9457 at k=31. A threshold above
that highest rate would drop every candidate, and `uniqsketch` refuses it for the
`-k` in use before it reads a reference (`-e 1`, or `-e 0.9969` at k=81); a build
with it used to run to an index without a signature. The refusal begins a millionth
of a millionth of that rate above it, which is more than the rounding of the sums
comes to: a threshold closer to the rate than that is taken and left to the build.
The default
0.65 is in range from k=7 to k=138253; at `-k 6`, where no rate is above 0.6051, it
takes a smaller `-e`, and below `-k 6` the filter passes nothing at all, so `-k` is
refused there. A negative F drops nothing and switches the filter off. A `--tree`
build that ends without a signature in its leaf sketch and in every level sketch is
an error, as a flat build with an empty sketch is, also when its within-group sketch
holds signatures: `querysketch` takes no index without a signature in the leaf
sketch or in a level sketch. The tree build reads that from the sizes of its sketch
files, and a leaf sketch that is no regular file (`-o /dev/null`) is not taken for
an empty one.

`--max-homopolymer=N` drops signature candidates containing a single-base run
longer than N bp — a run of exactly N is kept, N+1 is rejected. It is off by
default (`0`), and no value is recommended: what follows is what was measured.

What it is for: long homopolymer tracts are the least reliable part of a read.
Sequencers lose track of run length in them, so the same genomic tract is reported
as different lengths in different reads. An insertion or deletion inside a
signature shifts every base after it, and the k-mer no longer matches, which costs
real hits on a reference that is genuinely present. The entropy filter does not
catch this, because it scores complexity across the whole k-mer: at k=81 a run of
exactly 37 bases set into random sequence passes the default threshold four times
in five (in samples of 40000 random 81-mers, half with a run of A and half with one
of G, nearly every one passes with a run of up to 30 bases and hardly any with one
of 40). `--max-homopolymer` is a direct gate on the local run length instead.

What a cap refuses depends on base composition, because runs do. The share of the
k-mer positions (k=81) of a set of genomes whose k-mer holds a run above the cap:

| genomes | `--max-homopolymer=6` | `--max-homopolymer=8` |
|---|---|---|
| 120 *E. coli* | 2.10 % | 0.045 % |
| 300 genomes of 300 species | 3.21 % | 0.115 % |
| of these, the 21 below 30 % GC | 11.8 % | 0.53 % |
| the 25 at 50 to 55 % GC | 2.12 % | 0.069 % |
| the 10 from 70 % GC | 0.29 % | 0.015 % |
| *Buchnera aphidicola* (25 % GC), the most refused at 6 | 34.4 % | 6.2 % |
| *Candidatus* Karelsulcia muelleri (24 % GC), the most refused at 8 | 30.7 % | 9.8 % |

A position refused is not a signature lost. Selection takes the next usable
candidate of the same stretch of genome where there is one, and a reference among
unrelated ones has candidates to spare: in an index of 380 references of 110
species that *Buchnera* genome loses 1714 of its 5000 leaf signatures at a cap of
6 and gets 1699 in their place (4985). Close strains have few: what the margin
leaves them lies in a few places, and a candidate refused there is seldom replaced.
On the 120-genome *E. coli* tree index a cap of 6 removes 18202 of the 373001 leaf
signatures and adds 6244 (3.2 % fewer; 26 of the 119 references with leaf
signatures lose over 5 %, the worst 16.9 %), and on its 280 mixtures one of the 39
contaminants reported as a strain at 0.01 % is lost, a row that stood on one read;
no row is gained.

What a cap buys was measured for a cap of 8 on simulated reads that carry run-length
errors (below); for a cap of 6, for real reads and for the 5493 genomes it is not
known. Neither the validation mixtures nor the one real
sample looked at shows a gain from one: the mixtures are simulated without
insertions or deletions, so they read every run as the assembly has it, and in
that sample (SRR061226, a human gut
metagenome of 100-base reads, on a multi-species index of 720 references) the 513
signatures with a run of 7 or more of the three strains reported with one hit a
signature or more (of eight) collected 0.98 of the hits of their neighbours without
one (0.88 to 1.08).

The long runs are another matter, and `--max-homopolymer=8` is the value that
removes them alone. Selection favours them: a run of 9 or more is in 0.045 % of
*E. coli* k-mer positions and in 0.41 %, 0.71 % and 0.93 % of the leaf signatures
of the 120-, 1000- and 5493-genome indexes. A cap of 8 takes those and little
else: on the 120 genomes 1545 leaf signatures go and 318 come (0.33 % fewer, no
reference loses over 5 %); on the 1000, 14315 go and 1040 come (0.66 % fewer; 34
references lose over 5 %, one all 41 of its leaf signatures, and 16 references
instead of 13 are left with a family row only). No row of either 280-mixture sweep
is gained or lost; the counts move (60 and 61 of the 280 tables are byte-identical).
Whether those signatures mislead on real reads was not measured either, and no
index of the 5493 genomes or of several species was built with a cap of 8.

On simulated reads that carry run-length errors at the rates of real reads of a
phage, the reads of "Choosing N" under `--run-margin` below, a cap of 8 was measured
outside the repository (2 December 2026): one *E. coli* genome alone at about 165 to
185x, 8 genomes. Over the 8 there are 17 false strain rows on the 120-genome tree
index built without a cap and 8 on the one built with `--max-homopolymer=8` (10 of
the 17 gone, one new), 65 and 51 on the 1000-genome indexes (15 gone, one new); the
column "false strain rows left" of the table there has what `--run-margin` leaves of
the same 17 and 65. The measurement reaches no further. It has no index with a cap
of 6 and none of the 5493 genomes with a cap; its two indexes with a cap alone were
built and queried with the tools of commit `b85ff9b`, which is before
`--run-margin`, and not with the tools as they are; its reads are simulated and, for
these figures, of one draw of the errors; and the rates of their errors are measured
ones for runs of up to 7 bases alone: for runs of 8 bases or more, from which a read
shows the runs of 9 or more that a cap of 8 refuses, they rest on one run of 10
bases of the phage, interpolated below it and assumed above.

The filter applies wherever signatures are selected, so it covers clustered
(`--cluster`) builds and every level of a `--tree` build on the same terms.

`--run-margin=N` refuses a signature that a read of another reference shows after one
base gained or lost in a single-base run of N bases or more of that reference. It is the
counterpart of `--min-margin=2` for the insertion or deletion that a sequencer makes by
habit: a run of one base read a base too long or too short, the more often the longer the
run. `--min-margin=2` does not see it. A k-mer that tells two close genomes apart by the
length of a run is unique, no k-mer of the other genome is one substitution away from it,
and it is what a read of the other genome shows when it misreads that run.

N counts the bases of the run as the other reference has it, the run that is misread,
because the rate of the error goes with that length. A candidate with a run of n bases
that has a base of the candidate on either side is refused when the references hold

- the candidate's sequence with that run one base longer, and n + 1 >= N (a read of it
  that loses a base of the run shows the candidate), or
- the candidate's sequence with that run one base shorter, and n - 1 >= N (a read of it
  that gains a base in the run shows the candidate).

A candidate whose first or last n bases are a run, with n - 1 >= N, is refused when the
references hold it with that first or last base replaced by another: the other
reference's run of n - 1 then ends one base before the k-mer does, and a read that gains
a base in it shows the candidate. (`--min-margin=2` refuses this one by itself, the two
k-mers being one substitution apart.) So `--run-margin=5` asks of a run of 4 or 5 bases
of a candidate whether the references hold it with 5 or 6, and of a run of 6 or more
whether they hold it one base longer or one base shorter. Nothing else is asked: not a
base gained or lost that is no step of a run of N or more (N = 1, every base, is not
taken), not a unit of a tandem repeat, not a run that begins or ends a contig of the
other reference or lies in a contig of it shorter than k.

"The references hold" is asked of the Bloom filter of all their k-mers, as for
`--min-margin`: the sequence one base longer through its two k-mers, the one a base
shorter through the eight k-mers that have it behind a base or before one. The answer
therefore errs towards refusing: a neighbour inside the candidate's own reference
refuses it too, and at a level of a tree so does one inside its own node.

The option is off by default (`0`) and takes N from 2 to k - 1. It holds wherever
signatures are selected: for the leaf sketch, the node levels with their carried pools
and the within-group signatures of a `--tree` build, and in flat and `--cluster` builds,
whatever `--min-margin` and `--strict-margin` are. It is a requirement and not a
preference: a window whose candidates all have such a neighbour gets no signature, and a
reference whose unique k-mers all have one gets none of its own (in a tree index it is
then reported through within-group signatures or a family row, or by no query
when it has neither, as when the thresholds join it with no other reference;
the build's `Reachability` line and `reachability.tsv` say which, and a `--tree`
build that ends without a signature in its leaf sketch and in every level sketch
is an error, as the paragraph on `-e` above says). A flat build cannot report such
a reference: its warning `no signatures selected from <n> unique k-mer(s)` names the run
margin among the filters that consumed the pool, and the build's last line says what
would reach the references without signatures, a larger `--run-margin` or none before
the rest. Neither line knows which filter consumed a pool: the last line names the
remedies of the margins that are in force, and with the option on a larger
`--run-margin` or none whenever a reference that had unique k-mers ends without a
signature. That is named also where the entropy filter, the homopolymer filter or the
substitution margin took them all, where a larger N reaches nothing, and at N = k - 1,
above which there is no N. A tree build records the
option in `build_params.tsv` as a line `run_margin`, written only when it is given, which
`querysketch` reads back; no rule of the query depends on it.

**Choosing N.** Measured outside the repository on the validation sets (3 December 2026)
with reads that carry run-length errors at the rates of real NextSeq 2000 reads of a
phage: per read that spans a run of 4, 5, 6 and 7 bases, a base lost in 2.2e-05, 9.7e-05,
2.2e-04 and 7.8e-04 of them and a base gained in 3.7e-06, 1.5e-05, 1.1e-04 and 3.1e-04.
One *E. coli* genome alone at about 165x then has 17, 65 and 131 false strain rows over 8
genomes on the 120-, 1000- and 5493-genome tree indexes built without the option, and
none when its reads carry no such error. With the option (120 / 1000 / 5493 genomes; a
dash where no index was built or queried):

| `--run-margin` | leaf signatures lost | references that keep no signature of their own | false strain rows left | strain rows lost over the 280 validation mixtures, whose reads carry no such error |
|---|---|---|---|---|
| 4 | 2.2 % / 5.7 % / - | 0 / 9 / - | 0 / 1 / - | 1 / 1 / - |
| 5 | 1.8 % / 4.4 % / 6.1 % | 0 / 8 / 39 | 0 / 1 / 7 | 1 / 1 / 57 |
| 6 | 1.3 % / 2.8 % / 3.5 % | 0 / 5 / 32 | 0 / 8 / 25 | 0 / 0 / 0 |
| 7 | 0.8 % / 1.5 % / 1.7 % | 0 / 4 / 24 | 0 / 11 / 48 | 0 / 0 / 0 |

On the 120 and 1000 genomes 5 leaves the false rows that 4 leaves (0 and 1) for fewer
signatures. On the 5493 genomes no index was built at 4; 5 leaves 7 of the 131 there,
three of them made by a base lost in a run of four, which 4 asks about and 5 does not,
and 6 leaves 25. 6 leaves 8 on the 1000 genomes where 5 leaves 1, and what separates
the two values is a run of 5 bases misread. 5 is also where a strain can lose its row.
The 57 rows lost on the 5493 genomes are those of one genome
of the mixtures, whose 74 leaf signatures there all hold one run of four bases where
another reference has five; 38 of the 57 are answered by a family row. At 6 and at 7 that
genome keeps its signatures, and no row of the 280 mixtures is lost on any of the three
sets. Real NextSeq 2000 reads of phage AWS_Ec112, queried on the 8-phage index, have one
false strain row without the option and at 7, from one read that gained a base in a run
of 6, and none at 4, 5 and 6. What the option takes are the signatures that tell close
references apart by the length of a run, so its cost grows with the density of the set,
and a reference told from a relative by nothing else keeps a family row only. Selection
does about the same work with the option as without: on 120 genomes its phases take
9.2 s at 5 for 8.9 s, and at three node levels of the 5493 genomes it examines 1.2 to
1.4 % more candidates at 5.

With `--tree=T1,T2,...`, `uniqsketch` builds a hierarchical index instead of a flat
sketch: references are clustered at each threshold (sorted descending, so the first
is the coarsest level) into a nested tree. The tree is written to
`<outdir>/tree_index.tsv`, a coarse sketch per level to
`<outdir>/sketch_level_<L>.tsv`, the selection parameters (`k`, `-c`, margin,
homopolymer filter, thresholds, Bloom filter layout, the entropy threshold in a
line `entropy` when it is not the default, and the run margin in a line
`run_margin` when `--run-margin` is given) to `<outdir>/build_params.tsv`, and the
full-resolution leaf sketch to `-o`. Query it with `querysketch --tree=DIR`
(pointing at that output directory) together with `--ref` set to the leaf sketch;
the query narrows candidates from the coarsest level down to individual references.
The layout of these files has a number, the index's format. The present layout is
format 1, and `build_params.tsv` names a format in a line `index_format` only from
format 2 on: an index without the line is format 1, so the file of a build is the one
it always was, and `querysketch --tree` refuses an index of a format it does not read
(see [querysketch](#querysketch-1)).
A tree build into the directory of an earlier tree index first removes that index's
level sketches, `sketch_group.tsv` and `node_representatives.tsv`, or stops if it may
not (see the end of the paragraph on `--tree-file` below).

**What a level's groups are.** The levels are built from the finest threshold up. A
level joins the groups it finds, each standing in the merges by its largest genome,
wherever two of those genomes are estimated closer than its threshold, and it joins
transitively: single linkage over the current representatives (the member a group's
signatures come from is chosen afterwards, see below). A threshold therefore bounds the
step from one representative to the next, not the width of a group. On the tree of the
5493-genome *E. coli* index, 266 of the 1143 nodes hold two genomes estimated at
their level's threshold or more apart, the widest at four thresholds, and the nodes,
counted at each level they span, are in 1485 cases of 1533 the groups that plain
single linkage over all genomes makes of the same estimates. Which genomes share a
group depends on the thresholds to within a few per cent, and on the reference set:
with every threshold 3 % higher, 254 of the 1000 *E. coli* of the validation set and
1545 of the 5493 are at level 0 in a group, or alone, with other members than
before (none of the 120), and 5 of the 232 groups of the 1000-genome tree are split
in the 5493-genome tree. The estimate of a pair follows the k-mers its larger genome
has and the smaller lacks (see the MinHash sketch size, below).

**References smaller than a threshold.** A threshold is a number of k-mers, the same
for every genome, and the estimate of a pair that shares one hash of the MinHash
sketches is the k-mer positions of its smaller genome less one part in the hashes of
the smaller sketch: 999500 for a genome of 1000000 positions with the default 2000
hashes. A reference for which that number is below a threshold, one with fewer k-mer
positions than the threshold or with up to one part in 1999 more, is therefore below
the threshold from every reference with which it shares one hash of its sketch, and
the level merges it with all of them, however little else the genomes have in common;
where it shares no hash it stays alone, because such a pair is not compared. The build
says so in one line on stderr, with the number of such references for each threshold:
`Warning: 8 of 300 references are smaller than a --tree threshold (8 below 1000000, 1
below 300000), ...` on 300 genomes of 300 species with the thresholds of the *E. coli*
validation trees. Four of those eight are in three of that tree's six nodes, each of
which joins different species, and one of them three families through a genome of
641374 k-mers that shares a single sketch hash with each of the other two. The line
changes nothing in the index and is not written when no reference is that small, which
is the case of the validation sets, nor when fewer than two references have a k-mer:
there is none to be merged with. A threshold given twice is counted once. Thresholds
below the smallest reference by more than one part in the sketch size, or a tree of
one's own given with `--tree-file`, keep such nodes out of an index.

**More than 20000 references.** Up to 20000 references a level takes its groups in the
order of a hash table of the C++ runtime, and the tree of a set is the one it always
was. Above 20000 the pairs of references are counted directly, each reference against
every later one, and a level takes its groups in the order of their first member: the
nodes are numbered level by level from the finest and, within a level, by their first
reference in the list; a node's children are listed in that order; and where
representatives tie for the most k-mers, the one of the first child stands for the node
in the merges, as in a tree read with `--tree-file` (below). `tree_index.tsv` is then
decided by the references, their order in the list and the thresholds alone. The index
of such a set is not, file for file, the one that a build before this rule (up to
commit `b7a7892`) made of it. The leaves and the leaf sketch are the same. Where no two
k-mer counts tie, the nodes are the same by level, leaf set and representative, under
other numbers and with their children in another order, and what is numbered after the
tree differs with them: on 21000 generated genomes of 5 kb in 420 unrelated families
(`--tree=2000,700,200 -c100 -k81`), `tree_index.tsv`, `node_representatives.tsv`,
`sketch_group.tsv` and the three level sketches are other files, and the 3328
directories `groups/g<i>/` hold the same candidate files under other numbers, while the
leaf sketch, `leaves.tsv`, `build_params.tsv`, `reachability.tsv` and
`ancestor_signatures.tsv` are the same files, the 3748 nodes have the same names, the
level sketches hold the same signatures under other numbers, and a query returns the
same table. Where counts tie, another member can stand for a node, and the groups can
differ. A list that grows past 20000 references changes rule: 20001 generated genomes
of 2.3 kb whose k-mer counts tie within a family keep 4650 of the 4652 nodes of the
tree of their first 20000, 885 of them under another representative. No set of real
genomes of that size has been built; the largest validated index has 5493 references.

At every level, each reference is represented by the cluster that spans that level
on its path to the root, or by itself if it never clustered, so a level's sketch
covers every reference in the index. A cluster's signatures are k-mers that occur
once in its representative and in no genome outside the cluster (members of other
clusters included), which keeps a genome hidden inside one cluster from feeding
another cluster's family call. The single-copy requirement is the one the leaf
level applies too: a k-mer repeated inside the representative sits in a mobile
element, so it is liable to turn up in an organism missing from the index and
collect that organism's reads for the cluster. Levels whose clustering is
identical to the next finer level are not written; the query walks the level files
that exist for the levels above the leaves.

**Which member stands for a cluster.** A cluster's signatures come from its *central*
member, the one whose node-unique k-mers the other members carry. Before 2.0 it was
the largest member, and the largest member is the one with the most accessory
sequence, which is exactly what the others lack: its node-unique pool is its private
plasmids and prophages, and a member's reads hit few of the signatures drawn from it.
On 5493 *E. coli* genomes a member carried a median 61 % of its node's signatures
with the largest member as representative (lower quartile 26 %, 1.6 % of member–node
pairs carried none). The choice is made on 1 in 64 of every genome's k-mers, sampled
by hash so every genome contributes the same k-mers: for each member, the sampled
k-mers that are node-unique (absent from every genome outside the node, the rule the
scan applies) are its would-be signatures, and for each other member the share of
them it contains, scaled to the signatures the member would get, is what that member
would carry. The score is the number of members served, each counted as
min(carried, 500)/500: a member is served once it carries 500 signatures, so a
representative that gives 100 members 300 each beats one that gives a 20-member
sub-clade 1800 each (the mean containment, tried first, picked the sub-clade; a
MinHash medoid could not tell near-identical members apart). Ties go to the member
with the least private sequence among its signatures, then to the smaller genome.
When no member's node-unique k-mers are carried by any other, the node's shared
identity is in its carried pool (see carriers below), and the representative is the
member whose node-unique pool leaves that fill the most room; on 5493 genomes 72
nodes are decided this way, and where keeping the genome the tree named was measured
against it, the member with the smaller node-unique pool was the better choice in
every node. The merges still use the largest genome, so the tree, its nodes and their
members are unchanged; the node is renamed after the member its signatures come from,
at every level it spans (`tree_index.tsv` is rewritten after the level scans), and
`<outdir>/node_representatives.tsv` records per node the genome the tree named, the
one chosen, the rule and the estimates behind it. On 5493 genomes 818 of 1143
representatives moved; the carried fraction went from 26 %/61 % (lower
quartile/median) to 41 %/83 %, on 1000 genomes from 38 %/71 % to 60 %/87 %; the
sampling adds 8 s and the choice 10 s to the 5493-genome build.
`--node-representative=largest` restores the old choice (the index then rebuilds
byte-identical); `build_params.tsv` records it as `node_representative`.

**A tree from a file.** `--tree-file=FILE`, given with `--tree=T1,T2,...`, takes the
tree from FILE instead of clustering the references, so that another grouping of the
same references (another linkage, another distance estimate) can be put through the
same build and queried. The file has the format of `tree_index.tsv`: the header line,
then one tab-separated row per node with its id, name, level, parent id (`-1` for
none), `yes` or `no` for a leaf, the ids of its children separated by commas, and a
path. The numbers are plain integers, a leaf's row may end after its fifth column,
and a carriage return before the line feed is part of the line ending. Its leaves must
be the references of the build, each once: leaf *i* is the *i*-th reference of the
list (from 0) under its name, the file name without directory and extension, at level
N when `--tree` gives N thresholds. A node above them is at a level below N and has
two or more children, each at a deeper level and each naming it as its parent. A group
that is the same at several levels is one node, at the finest of them, so a chain of
nodes with one child each is refused. A file that does not fit is refused before any
genome is read or anything is written, with a message that names the file and what in
it does not fit, and the line where it is one line. The thresholds are not used to
merge: they name the levels and are recorded as before, and `build_params.tsv` gains a
line `tree_file` with the path as given. Only the grouping is taken from the file,
with its node ids and the order of each node's children. A node's name and path in the
file are not read, so the file cannot say which member stands for a node: that is
decided as for a tree the tool clusters itself, by the rule of the merges and then by
the level builds, and the nodes are named accordingly. A leaf's path is not read
either: its genome is the one in the list. The `tree_index.tsv` of an existing index,
given back with the same references and options, therefore rebuilds that index byte
for byte, `build_params.tsv` apart (the 8-phage and 120-genome indexes: 27 and 653
files). An index built from another tree is another index: its nodes and their
signatures, the within-group signatures of its leaves and its family rows are not
those of the default tree, so its query results cannot be compared with the default
tree's row for row. It can be built into the directory of an earlier index: when its
tree is made, and before it writes anything, a tree build removes the level sketches,
`sketch_group.tsv` and `node_representatives.tsv` it finds in `-f`, which it writes
only for some trees and options, and names them on stderr, so that nothing of the
earlier build is read as part of the new index. If one of them is write-protected,
is a symbolic link or is not a regular file, or `-f` cannot be listed, it removes none
of them, writes nothing and ends with exit status 1, naming it: a link is neither
removed nor written through. The earlier build's candidate files stay; no query reads
them.

**Within-group signatures.** A tree build also writes `<outdir>/sketch_group.tsv`,
a second signature set for the leaves (turn it off with `--no-group-signatures`).
A leaf's ordinary signatures are its k-mers that occur in no other genome of the
index. For a strain with close relatives that pool is small, and mostly for a
reason that has nothing to do with the relatives: most of what the strain does
not share with its siblings it does share with some unrelated genome elsewhere in
the index, so global uniqueness discards it. On 120 *E. coli* genomes the k-mers
of a strain absent from its siblings but present somewhere else outnumbered its
globally unique k-mers by a median of 3.2×, and by 26× for the strain with the
smallest global pool. Those k-mers still separate the strain from its siblings
whenever the genomes that carry them are not in the sample. So for every leaf,
`uniqsketch` also selects k-mers unique *within its group* (the leaves under its
parent node), with the same margin and filters as ordinary signatures, and
records for each one its *carriers*: the other genomes of the index that contain
it. `querysketch --tree` uses a within-group signature only when none of its
carriers is a candidate for the sample (see [querysketch](#querysketch-1)); the
globally unique signatures stay in use throughout, so the extra set can add
evidence but never remove any. Building it took about 4 s of the 36 s of a 120-genome
*E. coli* build at 32 threads (one build at `b7a7892`, whose within-group phases print
0.1, 2.3, 0.9 and 0.8 s; the group builds run as one parallel job list, so many small
groups keep the machine busy) and about 150 MB more candidate scratch under
`<outdir>/groups/`. Query time is unchanged.

**Node signatures with carriers.** The same idea, one level up, for the nodes. A
node's signatures are its representative's k-mers that no genome outside the node
carries, and in a dense reference set a lineage is often split across nodes (the
thresholds count unique k-mers, so a few insertions put a close relative over one).
Then nothing of the lineage's core is unique to any one node, what is left is the
representative's private sequence, and the other members carry none of it: on
5493 *E. coli* genomes the 102-leaf K-12 node (MG1655, BW25113 and their
derivatives) had 1407 candidates, 100 of its 102 members carried none of the
signatures drawn from them, 56 references carried no signature of any kind at any
level, and 10x of pure MG1655 gave an empty table. So beside each node's pool of
node-unique k-mers the build writes a second pool: the representative's k-mers that
occur once in it, are carried by at least half the node's members (one of them not
the representative) and, as the build counts them, by at most `--node-carriers`
genomes outside the node (default `min(50, leaves/10)`: 50 on a thousand genomes or
more, 12 on 120, 0 on 8). The build's count is an estimate, taken from a counting
Bloom filter over every genome's distinct k-mers: above the number of genomes that
hold a k-mer where counters collide, and below it where a genome's own filter took
the k-mer for one already counted. So a few lines of the level sketches name more
carriers than the cap: 22 of the 49941 lines that name carriers on the 120 genomes
(13 to 16, the cap being 12), 130 of 474326 on the 1000 and 160 of 2526497 on the
5493 (51 to 63 and 51 to 90, the cap being 50). The carriers of a line are not that
estimate: they are found exactly and written in full, the query counts the signature
for its node only when each of them is absent, and no wrong row is known to come
from such a line. The node's signatures are selected from the first pool exactly as
before; only
when they fall short of `-c` is the remainder selected from the second, under the
same margin, entropy and spread rules, and each such signature is recorded with
its carriers in the level sketch's seventh column. Filling a shortfall rather than
widening every pool is deliberate: every unreachable reference of the 5493-genome
index sits under nodes that end below quota (what the strict margin leaves of a
dense lineage's core lies in few places: on 120 genomes one node's 293778 carried
candidates hold 125940 that pass it, in 304 loci, and yielded 2864 signatures of
the 4335 the node was short; on 5493 genomes none of the K-12 node's 914 is
selected), while a node already at quota from its own k-mers gains nothing from
signatures that stop counting whenever one of a few outside genomes is present.
`querysketch --tree` counts a carried signature for its node only when every one of
its carriers is absent, see [querysketch](#querysketch-1). Two nodes of one level can
both be filled from sequence they share: where the thresholds split a lineage, what
one node shares with a few genomes outside it the other shares with a few outside
itself, and each of the two selects from it. The level sketch then holds such a k-mer
on a line of each node, the other node's members among that line's carriers: 1718
second lines on the 120-genome index, 75418 on the 1000-genome one and 370550 on the
5493-genome one (1.7 % of its level lines, up to 62 % of one node's), none on the 8
phages, which are built without carriers. The query counts such a k-mer for the node
of its first line alone, and does not count the other node's line among that node's
signatures or among those its members carry. The counting pass over the
genomes costs 32 to 64 bytes of memory per distinct k-mer of the index (2 GB on 120
genomes, 16 GB on 5493) and, with the member scans and the second selection, took
about 40 % more build time when it was added (83 → 110 s on 120 genomes, 7.8 → 10.7
min on 1000, 43 → 61 min on 5493; the build has been shortened since, to 36 s on the
120 genomes and to 20 min on the 5493 at 32 threads with the carriers, and the share
was not measured again); `--node-carriers=0` turns the whole thing off and produces
today's index byte for byte.

The distinction from `--cluster` matters: clustering is used here only to *guide*
the search, and the final scoring runs against the leaf sketch, so **the output
names individual references rather than cluster representatives.** That is the
reason to prefer `--tree` over `--cluster` whenever strain identity matters — you
get the narrowing without giving up resolution. See
[Choosing parameters](#choosing-parameters) for a direct comparison of the three
index layouts.

By default `--cluster` uses a near-linear MinHash method; `--exact` selects the
exact O(n^2) method for small reference sets.

**The MinHash sketch size.** `--tree` and `--cluster` (without `--exact`) estimate the
number of k-mers that separate two references from a MinHash sketch of each, its 2000
smallest distinct k-mer hashes; `--minhash-size=N` takes N hashes instead. The
estimate is formed the same way whatever N is. It moves in steps of one sketch hash,
which stands for the smaller genome's k-mers divided by N: on the 120 *E. coli*
genomes 2507 k-mers at 2000 (2264 to 2840 over the pairs) and 251 at 20000, where
the finest threshold of the *E. coli* validation trees is 10000. A larger sketch
decides the fine levels on more hashes, and the tree depends less on which k-mers the
hash function puts into the sketches: measured on the 5493 *E. coli* of the
validation set, outside the repository, two trees of the same genomes built with
different hash functions had about 75 % of their nodes in common at 2000 and about
90 % at 20000. No gain was found there in what the nodes hold or in which references
can be reported, and nothing was measured there on detection. On the 120 genomes one
sweep was run: the index built at 20000 gives the default index's detection table on
the 280 validation mixtures (the contaminant as a strain row in 39 of 56 mixtures at
0.01 % and as a family row in 11 more, in 56 of 56 from 0.1 % up, no false row; the
same rows in every table, 273 tables identical byte for byte). That sweep does not put
the larger sketch to the test: the eight genomes it mixes have the same entry at every
level of both trees. What a larger sketch does to detection where it regroups the
genomes of a sample is not measured: that takes an index of the 1000 or the 5493
genomes built with another size, and its sweep. The cost is in the tree step: on
the 120 genomes the sketch pass takes 35 to 37 ms per genome at 2000 and 56 to 62 at
20000 on one thread, the pair counting 0.02 s and 0.21 to 0.24 s, and the whole step
0.64 to 0.66 s and 1.22 to 1.26 s at 8 threads, of a build of 67 to 69 s; a sketch is
8 bytes a hash, 16 and 160 kB per reference. On the 5493 genomes the pair counting
took 7.5 to 7.8 s and 26 to 30 s at 8 threads (measured outside the repository). A
reference with fewer distinct k-mers than N is sketched whole, and its estimates then
mean something else. Between two full sketches the estimate follows the k-mers the
larger genome has and the smaller lacks; when both are sketched whole it is the k-mers
the smaller has and the larger lacks, and a value in between with one of them whole. A
3000-base genome that is part of a 5000-base one (k = 21, in `treesketchtest`) is
estimated at about 1200 k-mers from it at 2000, at 600 at 4000 and at 0 at 10000,
where the two merge under any threshold. So N should stay below the number of distinct
k-mers of the smallest reference, about its length in bases. With another N than
2000 the build says on stderr how many references it sketches whole; at the default,
where this concerns references of less than 2 kb, it says nothing. An index built
with another N is another index. Its tree can differ (on the 120 genomes the tree at
20000 has 22 of the default tree's 27 nodes, by level and leaf set, and 5 others, all
at the two coarsest levels; on the 8 phages it is the same tree), and with the tree
the nodes' signatures, the within-group signatures and the family rows, so the results
of a sweep on such an index cannot be compared with the default index's row for row.
The `build_params.tsv` of a tree index gains a line `minhash_size` when N is not 2000,
and the build then names the size on stderr (a `--cluster` build has no such file and
names it there only); with 2000 spelled out the build is the default one, byte for
byte. The option has no effect, and the build says so, in a flat build without
`--cluster`, with `--cluster --exact` and with `--tree-file`.

### querysketch
```
Usage: querysketch [OPTIONS] [ARGS]
Identify references and their abundance in FILE(S).

Acceptable file formats: fastq or fasta, plain or gzip-compressed.

 Options:

  -t, --threads=N       use N parallel threads [1]
  -b, --bit=N           use N bits per element in Bloom filter [64]
  -o, --out=STRING      the output file name [out_sketch.tsv]
  -l, --r1=STRING       input read 1
  -r, --r2=STRING       input read 2
  -g, --ref=STRING      input uniqsketch reference
  -h, --hit=N           number of uniqsketch hits to call a reference [10]
  -a, --acutoff=N       abundance cutoff to report [0.0]
  -s, --rcutoff=N       read cutoff to report [2; 0 with --tree on a strict-margin index]
      --sensitive       sets sensitivity parameter h=10 (an explicit -h wins)
      --very-sensitive  sets sensitivity parameter h=5 (an explicit -h wins)
      --solid           only use solid k-mers in reads
      --breadth=F       min breadth of a call: distinct signatures hit, as a fraction of
                        what its hit count would spread over if the genome were present;
                        below it the hits sit in one locus and the call is withheld
                        (flat query; --tree-breadth governs --tree) [0.5; 0=off]
      --tree=DIR        hierarchical query using a --tree index directory
      --tree-prune=N    min coarse-level hits to keep a sub-tree in play (with --tree) [1]
      --tree-breadth=F  min breadth of a call: distinct signatures hit, as a fraction of
                        what its hit count would spread over if the genome were present;
                        below it the hits sit in one locus and the call is withheld (with --tree;
                        family rows judged against the signatures a member carries) [0.5; 0=off]
      --no-group-signatures  leaf level uses globally unique signatures only (with --tree)
      --help            display this help and exit
      --version         version information and exit
```

Reads may be paired or single-end. Pass both `--r1` and `--r2` for paired data; pass
`--r1` alone for single-end. `--ref` takes the sketch file produced by `uniqsketch`
(the `-o` output), and `k` is read from that file rather than supplied again.

**How a reference gets called.** A reference is reported only if it clears all four
thresholds:

| flag | default | meaning |
|---|---|---|
| `-h, --hit=N` | 10 | needs **at least** N signature k-mer hits |
| `-s, --rcutoff=N` | 2 (0 with `--tree` on a strict-margin index) | needs **more than** N distinct matching reads |
| `-a, --acutoff=F` | 0.0 | needs relative abundance **greater than** F |
| `--breadth=F` (`--tree-breadth=F` with `--tree`) | 0.5 | needs its hits spread over **at least** F of the signatures the count would reach if the genome were present (**Breadth**, below) |

Note for anyone carrying an `-a` threshold over from 1.x: abundance changed definition
in 2.0 (hits per signature, not raw count). The two agree only when every reference holds
the same number of signatures, which `--strict-margin` on close references makes the
exception rather than the rule. Re-measure the threshold rather than assuming it.

The first two are the ones that matter in practice. `--hit` guards against a
reference being called on a handful of stray k-mer matches, and `--rcutoff` guards
against many hits that all came from a single read — which is what a chimeric or
low-quality read looks like. Lower values make detection more sensitive at low
abundance and raise the false-positive rate; higher values do the reverse.
`--sensitive` sets `h=10` (the same as the default) and `--very-sensitive` sets
`h=5`, so reach for `--very-sensitive` when hunting trace-level organisms.

**Why the read cutoff depends on the index.** Whether one read is trustworthy
depends on how the signatures were selected. On a strict-margin index every
signature is two or more substitutions from every k-mer of every other reference,
so a read from another organism needs two coincident sequencing errors to hit one.
A single read that does hit is then ordinarily a real read, and at the detection
floor it is often all the evidence a sample holds: a member at 0.01% in 3 million
reads (1.5 million pairs) contributes ~300 reads, of which 0–4 land on its
distinguishing loci. `querysketch --tree` therefore reads the index's
`build_params.tsv` and, when the index was built with `--min-margin=2 --strict-margin`
(the `--tree` default), lowers the read cutoff to 0 so single-read calls are reported.
An explicit `--rcutoff` always wins, and indexes built without a strict margin or by
an earlier version keep the cutoff at 2, with a note on stderr saying so. A carriage
return before a line feed in `build_params.tsv` is part of the line ending: a copy of
the file saved with CRLF line endings is read as the file. A file that names an entropy
threshold (a line `entropy`, which a build with another `-e` than the default leaves)
has the query say that threshold on stderr; the index is read as any other. A line that
holds anything but the number as a build writes it is passed over. On the 8-genome test set
this took strain-level detection of close members at 0.01% from 3 of 28 mixtures to 16
of 28, which is every mixture whose reads carried any evidence at all, at the price of
2 false calls in 280 mixtures, one on one read and one on two (both below 0.1%
abundance, both with `count` ≤ 20 where genuine single-read calls carried 24–71). Flat
indexes keep `--rcutoff=2`: they are usually built without a margin, and at a
sibling's coverage of thousands, single-error reads on margin-1 signatures are
routine.

**The index's format.** Before it reads anything else of a tree index,
`querysketch --tree` asks `build_params.tsv` for the index's format: an index without
the file, or with a file that has no `index_format` line, is format 1, the layout
this version writes and reads, and a line whose value is not a plain integer from 1 to
the highest format the binary reads (1) ends the query with exit status 1 and a
message naming the file, the value and that format. An index of a later layout would
otherwise be read as far as this version understands it, with exit status 0 and wrong
rows: on a copy of the 1000-genome index without the level-sketch lines that repeat a
leaf signature, a `querysketch` without the check gave other numbers in 19 of 20
tables, strain rows down by up to 61 % of their hits, and said nothing. A
`build_params.tsv` that is there and cannot be opened, or cannot be read to its end,
ends the query in the same way, with the system's reason: its index may be of any
format, and what the query takes from the build is in that file too.

**Line endings of the sketches.** The sketches a query reads, of a tree index and of
a flat one, may have LF or CRLF line endings: a carriage return before the line feed
is part of the line ending, as in `build_params.tsv`, and a sketch copied with CRLF
line endings gives the tables of the sketch as built; the lines of its `log_` file can
come in another order. A carriage return anywhere else in a sketch line ends the query
with exit status 1 and a message that names the file and the line.

**`--solid`** discards the first occurrence of every k-mer in the sample and queries
only k-mers seen at least twice. A sequencing error creates a k-mer that almost
never recurs, so this removes most error-induced k-mers before they can be matched
against the index. It is worth enabling on real data of reasonable depth. The
trade-off is coverage-dependent: at very low coverage a genuine signature may
legitimately appear only once, so `--solid` can suppress a true low-abundance call.
Measured on a flat margin-1 index of the 120 *E. coli* genomes (`-c5000`; 40 mixtures
of 3 M reads, 4 threads): the first sighting of a signature is not counted and one hit
is given back per reference, so a 1 % contaminant is reported at 0.38 %; the
contaminant keeps its row in 8 of 8 mixtures at 1 % and above, in 2 of 8 at 0.1 % and
in none of 8 at 0.01 %; and the false rows of those tables fall from 3599 to 92.
Prefer it for typical-depth samples, and leave it off when chasing organisms near
the detection floor.

**Tree queries and family-level calls.** With `--tree=DIR`, the query walks the
hierarchy from the coarsest level down and reports at the finest level it can
resolve. Each row's `resolution` column says which:

* `strain` — an individual reference, resolved at the leaf level. Identical in
  meaning to a flat-index call.
* `family` — a group of near-identical references that the coarse level detected
  confidently but none of whose members could be told apart at the leaf level. The
  `ref` column carries the group's node name from the index's `tree_index.tsv`
  (e.g. `cluster_L1_AWS_Ec112`); the `members` column lists the references it
  stands for.

Family rows exist because the coarse level is far more sensitive than the leaf
level for near-identical strains. A cluster representative competes only with
distant genomes, so its signatures are drawn from a pool orders of magnitude larger
than any member's (94321 vs 151 candidates in the 8-genome test set), and it stays
detectable at abundances where no individual member has enough unique sequence to
be separated. Rather than report nothing, the query reports the family. A family
row is a reliable presence flag, and its abundance is that of the group as a whole,
since the representative's signatures are shared by every member; read it as "one
or more of these is here, at about this level". On the 8-genome test set a close
member at 0.01% that could not be resolved was reported as its family at
0.009–0.012%; on 120 *E. coli* genomes, a member of a 4-strain family at 0.01% was
reported as that family in 11 of the 17 mixtures where it could not be resolved,
at 0.003–0.013%. A family row is not emitted when a member reported as a strain can
account for the group's evidence: the build records how many of a node's signatures
each member's genome carries (`<outdir>/ancestor_signatures.tsv`, a count of the
node's lines in the level sketch, from which the query takes the lines that are
another node's signatures, see "Node signatures with carriers" below), and the row is
dropped unless the node's distinct signatures hit exceed what its resolved members
carry by more than 10% of the node's signatures in use (and at least 50). A member hidden
behind a resolved sibling therefore still surfaces as a family row when its reads hit
signatures the sibling does not have; a sibling at the detection floor does not
(at 0.1x it hits about 7% of what it carries). Indexes built before the table keep
the plain rule: a resolved member suppresses the row. A group is reported once (at
the finest level that detected it), and a group is not reported when one of its
sub-groups is. A group whose lineage the
walk dropped at a coarser level is still reported when its own representative
clears the hit threshold on two or more reads: a node's signatures are its
representative's k-mers absent outside the node, which a member need not carry,
so a member's reads can miss every signature of one ancestor and hit most of
another's. The stderr line for the level says how many such nodes rejoined.

**Node signatures with carriers.** A node whose node-unique k-mers fall short of
`-c` is filled by the build with k-mers its members share with a few genomes
outside the node, each recorded with those carriers (see
[uniqsketch](#uniqsketch-1)). A hit on such a signature says that the node or one
of its carriers is present, and before the walk the query settles every one of
them. It counts for its node only when every carrier is absent. A carrier is
*present* when anything of its own was hit: a leaf signature, a within-group
signature none of whose carriers may be present, or a representative covering it
at some level that does not also cover the node and clears the reporting
threshold on two or more reads (a common ancestor says nothing about which of the
two is there). An unseen carrier is *excluded* when, at the coverage the node's hits
imply for it, its own signature loci would have collected eight or more reads; the
test counts loci, not signatures, because a strain one to three substitutions from
its relatives has all its signatures at those sites and is seen only when a read
covers one of them without error (one such strain on the 5493-genome index had
146 signatures in three sites, 15494 hits from 304 reads at 99 % abundance and
none at 1 %). An unseen carrier that cannot be excluded *may be present* and
blocks what it carries. One with no signatures of any kind cannot be seen or
excluded: it is absent when a lineage of its own (a representative covering it
but not the node) was silent, and may be present when that lineage shows any
trace or when it has no lineage apart from the node's, a signature-less leaf
beside the node under one parent, for which nothing in the index can speak (on
a 928-genome mock community such a leaf at 10x had put a 78-read family row on
its 20-leaf sibling node through the 45 filled signatures it carries; it now
gets the parent's row, which covers it). A signature that is blocked is set
aside, hits and all,
and leaves the node's signature set for this sample, so the node is judged on the
signatures that can speak for it; the ambiguous evidence is not lost, because the
parent node, which contains the node and its sibling carriers alike, sees the
same reads on its own signatures, and that is the row reported. A carried k-mer
that the level sketch holds on a line of two nodes (see
[uniqsketch](#uniqsketch-1)) is settled once, under the carriers of its first line,
and counts for the node of that line when they are absent. It is no signature of
the other node, on whose line no hit can be counted: left among that node's
signatures it would stand in the `sigs_total` of its family row, which the row's
abundance is divided by and its breadth is judged against, and lower both by the
share of such lines. Nor is it among the signatures a member of that node carries:
the build's table counts the node's lines (`ancestor_signatures.tsv`), and the query
takes from a member's count the lines of this kind whose k-mer the member holds,
which the carriers of the first line say. Left in the count, a member that is
resolved as a strain and holds the shared sequence carried more than its node has
signatures in use, and a second member beside it that has no signature of its own was
reported nowhere. The carriers name a member by its number, which `leaves.tsv` holds.
In an index that has lost that file a member without a line in the leaf sketch has no
number and its count keeps such lines; a family call of its node can then be withheld
where the complete index reports it, and the query says on stderr how many leaves
have no number. That share is 3 % of the signatures in use for the one family
of the 120-genome sweep, 6 % on 1000 genomes and 6 to 18 % for 105 of the 115
family rows on 5493; it is 62 to 70 % for three families of a 720-genome index of
several species (measured in review), whose rows stood at 0.12 to 0.51 of their
true abundance with the lines counted and stand at 0.39 to 1.22 without them; for
a strain at 24x the call of one of them fell under the breadth floor, and the
30-member row of its species was reported in its place. On 5493 *E. coli*
genomes this brings the K-12 core (MG1655, BW25113 and their derivatives, 42
references whose every k-mer is shared with another K-12 genome) within reach of a
family row: 10x of pure MG1655 or of a K-12 derivative, an empty table before, is
the 345-member level-1 family row, and 56 references that carried no signature at
any level now carry one (`docs/v2.0-validation.md`, "Dense lineages"). The build
measures what remains: `<outdir>/reachability.tsv` gives every reference's status
(`own`, `group`, `family`, `none`) and the stderr summary names the `none`
references, so what an index cannot see is known before the first query; the
query's stderr says how many carried signatures were in use, how many were set
aside and why.

`--tree-prune=N` controls how eagerly sub-trees are dropped during the walk. A
sub-tree stays in play if its representative gathers at least N hits and one read
at the coarse level; the default of 1 is deliberately permissive, because a sub-tree
pruned here can never be recovered at a finer level. Raising it cannot shorten the
load of the index or the search of the reads, since the option is read after them, and
did not shorten a query on the 120-genome index (one mixture, three rounds on a loaded
machine: 10.8 to 12.9 s at the default, 11.2 to 12.1 s at 50); it can cost sensitivity
at the detection floor.

**A leaf with evidence of its own is never lost to pruning.** A node's signatures
are its representative's k-mers, and in a dense reference set (hundreds of close
genomes) a member often carries few or none of them: on 5493 *E. coli* genomes
44 % of leaves had an ancestor whose signatures they carry none of, so pruning on
the representative's evidence alone dropped genomes at 90 % abundance. At the leaf
level a leaf therefore also stays in play when its own globally unique signatures
clear the reporting thresholds (`--hit`, `--rcutoff`), or when the within-group
signatures of its own that no other genome carries do. One read is enough for
this only if the leaf's lineage is attested, that is if at some coarse level a
representative covering it cleared `--hit` on two or more reads; otherwise the
leaf needs two reads of its own, whatever `--rcutoff` says. The reason is that
across thousands of close genomes a read of the dominant organism carrying two
coincident errors does now and then reproduce a run of 10–40 consecutive signature
k-mers of an unrelated genome, while a genuine member's family has evidence of its
own (hundreds of reads on its node, in the validation sweeps): on the 5493-genome
*E. coli* index this rule took the false strain rows of the 280-mixture sweep from
43 to 13 and kept every true single-read row (one three-read row at 0.01 % was
lost, 10 → 9 of 56). A stray hit on an ancestor
would not do as support: nearly every lineage collects one from a few million
error-carrying reads of the dominant genome, and gating on that removed 2 of the
43. stderr reports how many leaves the narrowing kept, how many came back on their
own evidence, and how many of those came back on one read.

**Within-group signatures at the leaf level.** If the index has a
`sketch_group.tsv` (every `uniqsketch --tree` build writes one unless told not to;
see [uniqsketch](#uniqsketch-1)), the leaf level also scores each candidate leaf's
within-group signatures: k-mers unique among the leaves of its group but present in
some other genome of the index, each recorded with those *carriers*. A signature is
used only if none of its carriers may be present, so a read from a carrier that is
present can never be credited to the leaf; the cost of a carrier being present is a
smaller supplementary set, never a wrong hit. "May be present" is deliberately
wide: a carrier blocks if it is in play at the leaf level, or if at *any* coarse
level a representative covering it had one hit and one read, whether or not the
narrowing later dropped it, and whether or not it has any signatures of its own (an
index written by this version names every leaf in `leaves.tsv`, so a genome with no
unique k-mers left can still be recognised as a carrier). What remains is a genome
present below that floor, whose few reads at the shared loci then count for the
leaf; on a strict-margin index that needs a genome too rare for a single read to
reach one of its group's several thousand coarse signatures. The globally unique
signatures are always scored, so this adds evidence and cannot take any away. On
the 120-genome *E. coli* set it raised strain-level resolution of close members at
0.01 % from 8/28 to 11/28 with no new false calls; stderr reports how many
within-group signatures were used and how many were withheld because a carrier may
be present. `--no-group-signatures` ignores the file, which is useful for comparing
the two on a sample.

**Breadth: a strain call must come from more than one locus.** `--tree-breadth=F`
(default 0.5) withholds a strain row whose hits sit on too few distinct
signatures for its count. Reads of a present genome fall all over it, so with
λ = `count`/`sigs_total` hits per signature about `sigs_total`·(1−e^−λ) distinct
signatures should be hit; the ratio of `sigs_hit` to that expectation is near 1 for
presence and far below it when the sample carries one locus of the genome in some
other organism (a mobile element, a plasmid). Over the 2029 true strain rows of the
four stored validation sweeps the lowest ratio is 0.645, and four rows are below 0.73;
a human gut metagenome with no *Escherichia* in it covered a 785-bp insertion of one
*E. coli* genome at 137×, hit its 80 signatures there 2732 times, and scored 0.035.
Withheld calls are listed on stderr with their numbers; `--tree-breadth=0` reports
them. A read-limited call is not affected where its reads hit distinct signatures: at
λ ≪ 1 the expectation is the count itself, so the ratio is then about 1 however few
reads there are. Reads that lie over the same signatures lower it: the lowest true row
measured (below) has 26 hits of 2 reads on 14 signatures. A family row is held to the
same floor, judged against the signatures
a member carries rather than the node's total: a node's signatures are its
representative's, a member carries part of them (`ancestor_signatures.tsv` records how
many), and a present member can hit only that part, so the expectation is computed for
the member the row fits best (the one carrying the fewest). This needs the
representative to be the member the others carry (the default since 2.0, see "Which
member stands for a cluster" under [uniqsketch](#uniqsketch-1)): with the largest
member as representative a member carried a median 61 % of its node's signatures on
5493 *E. coli* and less than a tenth in one member–node pair of six, and 11 of the
sweep's 152 true family rows fell below 0.5 by this measure, so an index built with
`--node-representative=largest` keeps its family rows unjudged (stderr says so). In
the validation sweeps every true family row scored 0.638 or above by this measure
(pure MG1655's 345-member row 1.107, where the ratio against the node's total is
0.378), and every row that chromosome reads of ten genomes outside the species
produced on the 120-, 1000- and 5493-genome indexes, 148 rows of shared mobile or
conserved sequence hitting 2 to 40 of a node's signatures, scored 0.264 or below and
is withheld. A k-mer that two nodes of a level list has since left the second node's
signatures and what its members carry of them (see "Node signatures with carriers"
above), which makes the set a call is judged against smaller and can only raise a
ratio. The reads of those ten genomes have 216 family calls withheld on the three
stored indexes, counted as the query lists them on stderr (they make 95 family rows
with the floor off), and the largest is now at 0.277. That control is of indexes of
one species. On an index of several the floor has less room: on 670 references of a
multi-species set (measured in review, with 565 samples, 493 of which hold an organism
that is no reference, alone or beside references) five family calls that the floor
withheld at 0.303 to 0.499 are at 0.500 to 0.614 and are reported, among 528 family
rows that name no reference of their sample where there were 523. Two are the
2-member *Chlamydia trachomatis* row for reads of *C. suis* at 10× (1543 of the 3857
signatures the node had in use before, 629 of them second lines, 0.444; 1543 of the
3228 that can be hit, 0.510),
two the 8-member row that holds the nearest relative of a *C. trachomatis* strain
that is no reference, and one a 2-member *E. coli* row on 49 reads in a sample of 20
other species. Inside the species, family rows are also protected by the build's repeat
exclusion (see [uniqsketch](#uniqsketch-1)).

Three higher floors were measured outside the repository (10 December 2026): the 565
samples above, 46 samples on the 720-genome index of several species and the four
validation sweeps were queried at the default and with `--tree-breadth` at 0.52, 0.53
and 0.54. At the default the six sets have 3879 true rows; rows that name no reference
of their sample are 13 strain rows in the sweeps and, on the 565 samples, 3226 strain
rows beside the 528 family rows. The three floors withhold no true row that the
default reports and change no table of the sweeps and of the 720 genomes; the default
itself withholds 14 strain calls and 7 family calls that name a reference of their
sample (the highest at 0.431), and each of the three floors withholds the same ones.
On the 565 samples the floors withhold 169, 229 and 305 of the 3226 strain rows (100,
149 and 198 of them in the 23 samples that hold organisms that are no references at
2.4 to 3.0×; in the samples of the 14 simulations named below that hold them under
0.77× the floors withhold 3, 3 and 6 of 1331 such rows, and in those that hold them at
6.5× or more 0, 0 and 3 of 63) and four of the five calls above; the 528 family rows
become 510, 495 and 495, of which 8, 12 and 18 are new, each in the place of a row
that the floor withholds; rows that name no reference stay in 373, 373 and 372 of the
375 samples that have one. The lowest true row, a family row of 26 hits on 14
signatures by 2 reads on the 720 genomes, is at 0.5499, so that the floors lie 0.030,
0.020 and 0.010 under it; the same reads give 0.5500 on the 670 references, and every
other true row is at 0.636 or above. That margin is of one row: one more hit on its 14
signatures would put it at 0.5299 and two more at 0.5114 (computed, not measured), and
a call whose signatures are each hit twice, which a floor of 0.5 never withholds, is
under 0.52, 0.53 and 0.54 while it hits less than about 3.9, 5.9 and 7.8 % of the
signatures it is judged against. The measurement reaches no further: its reads are all
simulated, and no real sample was queried at these floors; no true row of the six sets
has few of its signatures hit and each of them twice, as the two mates of a short
fragment or a read and its duplicate would hit them, and where a strain row stands on
the two mates of one pair (28 rows) no signature is hit by both; organisms that are no
references were queried on one index, and its 565 samples are not separate cases (14
simulations at up to 12 depths, 9 of them also beside references, and 56 pairs of 8
genomes at 5 shares make 553 of them); it has no other floor; and it was made with the
querysketch of commit `5393010`, before the tools read gzip input with a reader of
their own, and not with the tools as they are (at the default these give the same 1731
tables on the six sets, byte for byte; the three floors were not run with them). The
default is 0.5, and no other value is recommended.

The same test applies to flat queries as `--breadth=F`, also 0.5 by default. What it
catches there is a reference that is wrong or oddly rendered in a single window: a
circular genome linearized at an origin its relatives do not share (see `--circular`),
an assembly whose consensus is wrong at a cos junction, a mobile element. Each of
those can make a reference's whole apparent signal come from a handful of its
signatures — breadth 0.02 and 0.28 on two real phage QC cases — where a genuine call,
including one carried by sixteen reads, scores 0.66 or better. Measured before the
default moved off 0: on the 120-genome *E. coli* and 8-phage 280-mixture flat sweeps a
0.5 floor withheld no row (every output byte-identical), and on the gut metagenome
above, which the flat query otherwise reports a false *E. coli* strain for on 119 of
2613 signatures (breadth 0.061), it withholds that row and the table is empty. A
sample whose coverage is confined to one locus by design, an amplicon for instance,
will be withheld too; pass `--breadth=0` for those.

### comparesketch
```
Usage: comparesketch [OPTION] LIST1 LIST2
Compare two sets of fasta reference files |LIST1|*|LIST2|.
Two lists of files containing file paths in each row.

 Output: one row per pair of a LIST2 genome and a LIST1 genome, tab-separated,
 in list order (the LIST1 genomes in their order and, for each, LIST2 in its order):
  ref1          the LIST2 genome, whose k-mers are counted
  ref2          the LIST1 genome, whose Bloom filter they are looked up in
  uniq_ref1     k-mer positions of ref1 not found in ref2 (a repeated k-mer counts
                at each of its positions); never too high, and too low by the filter's
                false-positive rate (0.55% on 120 x 120 E. coli at the defaults)
  all_ref1      k-mer positions of ref1
  similarity    (all_ref1 - uniq_ref1) / all_ref1

 Options:

  -t, --threads=N       use N parallel threads [1]
  -k, --kmer=N          the length of kmer [81]
  -b, --bit=N           use N bits per element in Bloom filter [16]
  -d, --hash=N          Bloom filter hash number [3]
  -g, --gsize=N         approximate size for reference sequence [5000000]
  -o, --out=STRING      the output similarity file name [reference_similarity.tsv]
  -m, --mem=N           memory budget in GB for reference caching (0 = stream) [64]
      --auto-gsize      size the Bloom filter from the largest input genome
      --auto            size the Bloom filter from an ntCard cardinality estimate
      --fpr=F           target Bloom-filter false-positive rate (sets bits; e.g. 0.001)
      --low-mem         alias for --mem 0 (stream: minimal memory, more I/O)
      --help            display this help and exit
      --version         output version information and exit
```

The columns are described under [Output](#comparesketch).

The k-mers of the LIST2 genomes are held in memory, 8 bytes per k-mer position (one
hash value; the filter derives a k-mer's other hash values from it), and each thread
holds one Bloom filter (10 MB at the defaults) and, while it loads a LIST2 genome, that
genome's sequence and a second array of its hash values for the sort: about 0.08 GB a
thread for *E. coli* (120 × 120 at `-m 1`: 1.02 GB at one thread, 1.62 GB at eight). The
`-m, --mem=N` budget (GB, default 64) bounds the first: LIST2 is taken in batches of as
many genomes as fit the budget, each genome counted as 8 bytes per byte of the largest
LIST2 file, and LIST1 is read once per batch. The default takes 1717 genomes of
5000000 bytes in one batch. `--mem 0` (equivalently `--low-mem`) takes one LIST2 genome
at a time: minimal memory, and LIST1 is read once for every LIST2 genome.

The table is the same file whatever the budget and the thread count. Its rows are in
list order: the LIST1 genomes in their order and, for each, the LIST2 genomes in
theirs. With one batch the rows of a LIST1 genome are written as soon as those of the
genomes before it are, so the file grows as the run goes; with several batches a
genome is complete only in the last one, the counts are kept until then (8 bytes per
pair, 0.24 GB for 5493 × 5493, beside the budget) and the rows are written during
the last batch. A run with several batches that is stopped before the last one
therefore leaves an empty file.

## Choosing parameters

The defaults are sensible for bacterial-scale references and typical short-read
samples. The knobs below are the ones worth reaching for, roughly in order of how
often they matter.

**`-k, --kmer` (default 81).** A long k is what makes signatures specific: the
chance of an 81-mer occurring in an unrelated genome by coincidence is negligible,
so a match is strong evidence. The cost is that k must fit inside your reads, and
every sequencing error invalidates the k-mers overlapping it — with k=81, one error
knocks out up to 81 k-mer positions. Keep 81 for 100 bp+ reads. Lower it for shorter
reads, accepting that specificity drops with it. `k` is baked into the index, so the
same value is used automatically at query time.

**Number of signatures per reference (`-c`, `--sensitive`, `--very-sensitive`,
default 100).** This sets how many signatures represent each reference. More
signatures means more chances to hit a low-abundance organism, at the cost of a
larger index and slower queries. `--sensitive` selects 100 — identical to the
default — and `--very-sensitive` selects 1000, which is the setting to use when you
care about trace-level detection. Signatures are spread along the genome: it is cut
into `-c` windows of equal length and the first usable candidate of each window is
taken, so a higher count also buys robustness against uneven coverage. Windows that
have nothing to offer (no unique k-mer, or none that passes the margin) do not pass
their place on; what remains of the quota goes to the windows that did supply, each
its share of all the reference's candidates (rounded up), capped at a common level
when the shares exceed `-c`. A reference with unique sequence everywhere therefore
ends up with one signature per window, and one with fewer candidates than `-c`
keeps the usable ones. A reference with more candidates than `-c` usually ends
below it, so `-c` is a ceiling and not a count: the candidates of the windows that
supplied nothing are part of the total, so the shares add up to `-c` times the
supplying windows' part of the candidates (a median 0.80, 0.58 and 0.47 of `-c` over
the references of the 120-, 1000- and 5493-genome *E. coli* indexes at `-c5000`;
0.80, 0.60 and 0.46 over all the selections of those tree builds), and a stretch of a
window's candidates that all fail the margin gives nothing (about 0.8 of the shares
become signatures). At `-c5000` no reference of the first two indexes and one of the
third holds 5000 signatures (median 3108, 1952 and 1231), although 112, 835 and
3469 have 5000 candidates or more. Below the quota a locus rich in candidates (a
plasmid, an insertion) supplies in proportion to them, which is why the query has a
[breadth floor](#querysketch-1). `sigs_total` in the output of a flat query, and
`reachability.tsv` of a tree index, say how many signatures a reference has.

The detection floor this sets is easy to estimate. A reference at abundance *a* in
*N* reads of length *L* has coverage *a·N·L/G* for genome size *G*, and each
signature is hit by roughly coverage × (L−k+1)/L × P(error-free k-mer) reads: about
0.1 hits per signature for a 170 kb genome at 0.01% in 3 million reads of
151 bp with k=81. With `-h 10` that needs ~100 signatures to reach the threshold on
average and ~500 to reach it reliably. On the 8-genome test set at 0.01%, `-c50`
detected 7 of 28 distant contaminants, the default 100 detected 20 (measured on a
flat index; for distant references the layout makes no difference), and `-c500` all
28. Raising `-c` past a near-identical strain's candidate pool (typically a few
hundred k-mers) cannot add signatures, but it does take the whole pool, and the
strain's detection is then bounded by how many reads land on those loci rather than
by the index. Index size and query memory grow linearly with `-c`.

**Index layout: flat, `--cluster=N`, or `--tree`.** This is the choice that most
affects what your results mean, so it is worth understanding before picking one.

A flat index (the default) holds every reference at full resolution and reports each
one by name. Query cost grows with the size of the whole reference set, since every
signature is in play.

`--cluster=N` merges references that lie within N distinguishing k-mers of each
other and indexes a single representative per cluster. This makes the index smaller
and the query cheaper, and it stops near-identical references from splitting each
other's abundance. The cost is easy to understate: **the members of a cluster stop
existing as far as the output is concerned.** If the organism in your sample is a
cluster member that is not the representative, it is reported under the
representative's name, and only as far as its genome carries the representative's
signatures. In an 8-genome test set where four near-identical references clustered
under one representative, samples containing each of the three non-representative
members were all reported as the representative, at the correct ~90% abundance. That
is a confident wrong identification rather than a missing one, which is worse if
strain identity is what you care about. On 120 *E. coli* genomes at `--cluster=1000000
-c5000` (61 members behind their representatives) a member carries a median 70 % of
its representative's signatures, 21 of the 61 carry under half, and every one carries
signatures of other representatives (60 to 1944, median 734): of seven such members
sampled alone as error-free reads tiled at 20x, four got no row, their hits being
withheld by the breadth floor, and three were reported under their representative.
Check `clusters.tsv` to see exactly which references were folded together, and only
use `--cluster` when resolution within a cluster genuinely does not matter to you.

`--tree=T1,T2,...` is the option to reach for when you want both. It clusters
internally to build a hierarchy and uses it to narrow the search coarse-to-fine, but
the final query runs against the full-resolution leaf sketch, so **results come back
as individual references, not representatives.** On the same test set, tree mode
resolved all three non-representative members to their own names at the correct
abundance. On the 120-genome *E. coli* set, at matched signature count and margin, the
tree query was the more sensitive of the two at the detection floor: on its 280
mixtures a flat index built with `-c5000 --min-margin=2 --strict-margin` reports the
0.01 % contaminant as a strain in 27 of 56 mixtures (35 with `--rcutoff=0`) and the
0.1 % one in 50 (56), where the tree query reports 39, with 11 more as family rows,
and 56; from 1 % up both report 56 of 56, and neither has a false row. On the 8-phage
set a flat index of the same `-c500` and margin reports 44 of 56 at 0.01 % with
`--rcutoff=0`, as many strain rows as the tree query, which adds 7 family rows.

In short: flat for full resolution on a reference set small enough to query
directly, `--tree` for full resolution with the search narrowed, and `--cluster`
only when you accept representative-level answers.

**`--max-homopolymer`, `--min-margin` and `--run-margin`.** All three are
described in detail above. `--min-margin` and `--run-margin` harden signatures
against read errors, and `--max-homopolymer` is meant to;
`--run-margin` is off by default, and the table under it says what each value
cost and removed on the validation sets. `--max-homopolymer` is off by
default and no value is recommended: a cap of 6 costs 3.2 % of the leaf signatures
of the 120-genome *E. coli* index and one of 39 detections at 0.01 %, far more
k-mer positions in AT-rich genomes, and neither the validation mixtures nor the one
real sample looked at has shown what it buys; a cap
of 8 removes the runs of 9 bases or more alone and gained or lost no row of the 120-
and 1000-genome sweeps; on simulated reads that carry run-length errors the index
with a cap of 8 had 8 false strain rows where the one without had 17 on the 120
genomes, and 51 where it had 65 on the 1000 (one measurement; the section above
gives it with what it does not reach).
`--min-margin=2 --strict-margin` is the default for `--tree`
builds; add it to flat builds too when your references include close relatives,
since it removes the error-driven cross-hits that otherwise appear at the 0.01–0.1%
level whenever one relative is abundant.

**`-t, --threads`.** Set this to your core count for both indexing and querying;
both stages parallelize well. An index is the same file for file whatever the
thread count: the Bloom filter scans split the k-mers by hash so that every
thread replays the serial order on its own slice (`GroupScanner` in
`include/UniqSketchUtil.hpp`), and selection has no cross-thread state. A
query's floor is the reading of its input: each
read file is decompressed and parsed by one thread, about 3 s per 900 MB of
FASTQ when gzipped and 0.5 s when plain, however many threads hash; with the
hashing beside it, the read pass over two such files took 4.1–4.2 s gzipped and
1.5 s plain at 32 threads on a 120-genome index. Linking against
[zlib-ng](https://github.com/zlib-ng/zlib-ng) in compat mode (or `LD_PRELOAD`ing
it) decompressed 1.5× faster and took a gzipped query of 3 M reads from 5.4 s to
4.0 s at 32 threads, with the same output, when it was measured (October 2026);
the tools read gzip through zlib's `gzread` then. They call the library's
`inflate` themselves now, and zlib-ng has not been tried since. Threads waiting
for input sleep, so a 32-thread query no longer costs 32 threads of CPU.

## Troubleshooting

**`Error: insufficient k-mer content for Bloom filter construction`.** The sample or
reference set does not contain enough distinct k-mers to size the Bloom filters. The
usual cause is reads shorter than `k`: with the default k=81, 75 bp reads yield no
k-mers at all. Check your read length and, if it is short, rebuild the index with a
smaller `-k`. Near-empty or truncated input files produce the same error.

**`Error: not enough memory for ...` from `uniqsketch` or `comparesketch`.** The
machine refused a request for memory, and the run ends there with exit status 1. The
line names what the request was for and its size where the tool knows them, and what
would need less. In a tree build that is the count of the genomes that hold each
k-mer, from which the carried node signatures are decided: 32 bytes for each distinct
k-mer of the references, rounded up to a power of two, so 2 GB on 120 *E. coli*
genomes, 16 GB on 5493 and 32 GB on 300 genomes of 300 species;
`--node-carriers=0` builds without it and without those signatures. Or it is a Bloom
filter: in a build `-b` bits for each distinct k-mer, in a comparison `-b` bits for
each of `-g` elements, once for every thread. Or what the reading of a reference
needs, the record of the file it opens and the buffers it reads and inflates through;
the two lines call them zlib's, as they did while zlib's own functions asked for them
(`... for zlib to open <file>, in the build; ...`, `... for zlib's buffers
for reading <file> (3072 kB), in the build; ...`). Any other request of the tool's own
code, the sequence a reference is read into included, gets the general line (`... for
the build; fewer bits per element (-b), ...`), on whatever thread it is refused.
The size of a reference is taken before the file is read, and that of a gzip file
whose last bytes do not state it (one of several members, as `bgzip` writes) is
counted by decompressing the file: a request refused there ends the run with one of
these lines too, where the file was sized by its compressed bytes and nothing was
said. A limit on the address space of the process (`ulimit -v`) refuses what the
machine would give. Not every refusal comes to the tool. The OpenMP runtime, refused
a thread or memory of its own, ends the run itself with its own line (`libgomp: Thread
creation failed: Resource temporarily unavailable`, `libgomp: Out of memory allocating
16 bytes`) and exit status 1, and nothing of what follows is done then. A file that
the C++ library cannot open for want of memory is to the tool a file that is not
there, except where a reference is sized: there the run ends with the general line,
for a plain reference as for a gzip one. Elsewhere the run ends with the line of a
file that is missing, cannot be written or is not what the build wrote (`Error:
reference file not found: ...`, `Error: could not write ...`, `Error: <file>: not a
uniqsketch candidate file`) or, where the list of references is opened for its
names, with `Error: no reference files provided.`, and exit status 1, with nothing
of what follows done; or, where the
file is one the build wrote and reads back line by line, the build goes on without
what was in it and can end with exit status 0 and another index. A tree build of 8
gzip genomes on one thread, without `-e` and `--run-margin`, opens 99 files so:
refused each in turn, it ended with
the tool's line for 15, with one of these lines for 59, and completed with the
whole index for 18 and with another for 7, as before (a level sketch or the leaf
sketch of 0 bytes, or a group sketch, ancestor signatures or a reachability table
that are not the whole index's). With `-e 0.9 --run-margin=4` it opens 101,
`build_params.tsv` once more for the line of each option, and ended in these ways
for 15, 61, 18 and 7. The same 8 genomes as plain files gave the same counts: there
the 15 that are opened for a reference's size end with the tool's line as well, 7 of
them after the tree is written, where the build used to complete with the whole index.
A line of a list, or of a file the build reads
back, that the C++ library is refused the room for ends that file there, as if it
had no more lines, and nothing is said either (a list with a line of 96 MB in a
process that may have 128 MB: both tools go on with the references before that line
and end with exit status 0, as before). And a build that the kernel ends because the
memory it was given cannot be had after all says nothing. A tree build that ends
with the tool's
line after it has written its tree leaves `tree_index.tsv`, `build_params.tsv`,
`leaves.tsv`, the level sketches it has finished and its candidate files in `-f`,
and from its node levels on a `node_representatives.tsv` that is not whole while
they last (0 bytes in builds of the rule-stack test's 19 genomes that a limit on the
address space ended there, December 2026; a build with
`--node-representative=largest` writes none),
none of which a query reads without the leaf sketch, and removes the sketch under
`-o`, its own or an earlier build's, saying so (`uniqsketch: removed <sketch> (-o):
the tree this build made in <directory> (-f) is not a whole index, ...`): beside that
tree a query would read it as a whole index. It is removed whatever index it was the
leaf sketch of: given as `-o` with another directory as `-f`, the sketch of a whole
index elsewhere goes as well, as it would have at the end of the build, which writes
its own sketch over it. What is removed is the name under `-o`: where that is a
symbolic link, the file it named stays and the line says so, and a removal that fails
is said as well (`uniqsketch: could not remove <sketch> (-o), <reason>: ...`); in both
cases the sketch is still there and must not be queried with that directory. A file
the build reads is not under `-o` then: an `-o` that names a reference, the list or
the tree of `--tree-file` is refused before the build writes anything (see
[uniqsketch](#uniqsketch-1)). A flat
build removes a sketch it has begun and leaves one it has not touched, as a tree build
does that ends before its tree; `comparesketch` leaves its table without a row.

**`Warning: <file>: no k-mers of length 81 ...` or `... no unique k-mers ...`
during a build.** The first means the file yielded nothing to index: it is empty,
holds header lines only, or every sequence in it is shorter than `k` or has no `k`
bases A, C, G, T in a row. A file that is not FASTA is refused before that, with
`Error: <file>: sequence precedes the first header line ...` and exit status 1, when
its first line with text is neither a header line nor a comment line. The second means
every k-mer of that reference also occurs in another reference, which is what a
duplicate genome under two names looks like. In both cases the reference gets no
signatures and can never be reported; fix the input or drop the file. Two references
whose file names differ only in directory or extension (`a/x.fa` and `b/x.fa`) are
refused outright, because the reference is named by its base name.

**No references reported (output has only the header).** Nothing cleared the
reporting thresholds. Confirm the sample really should contain something in your
index, then retry with `--very-sensitive` (`h=5`) and without `--solid`, which is the
most permissive combination. Inspect `log_out_sample.tsv` — it lists per-signature
counts regardless of whether the reference was reported, so it shows whether there
were hits that merely fell short of the thresholds. If stderr has
`Warning: the sample has no k-mer of length <k>: <N> read(s) read, none of them holds one`,
the query had nothing to look at, and the table and the exit status are those of a
sample without the references: N is 0 for an empty file and for a file that holds
neither `>` nor `@`; a file that is not reads but holds one of them counts as one read
or a few. Otherwise every read is shorter than the index's `k` (rebuild the index with
a smaller `-k`) or holds no `k` bases A, C, G, T in a row.

**Abundances do not match expectations across similar strains.** Near-identical
references split each other's signatures. Run `comparesketch` on the reference set to
quantify how similar they are, then use `--cluster=N` to collapse the ones that are
too close to separate reliably.

**A reference gets called that should not be there.** Check `log_out_sample.tsv` for
how many distinct signatures carried the hits. Many hits concentrated on one or two
signatures suggests cross-mapping or a repeat, rather than genuine presence. Raising
`-s, --rcutoff`, enabling `--solid`, or rebuilding with `--min-margin=2` all reduce
this class of false positive. `--max-homopolymer` is not known to do so where the
reads carry no run-length error: the 11 false rows
of the 1000- and 5493-genome *E. coli* sweeps rest on 193 signatures, of which 2
hold a run of 7 bases or more. On simulated reads that carry such errors the index
with a cap of 8 had 8 false strain rows where the one without had 17 on the 120
genomes, and 51 where it had 65 on the 1000, in one measurement; the section on the
option gives it with what it does not reach, and the table under `--run-margin` has
what that option leaves of the same 17 and 65.

## Dependencies

UniqSketch vendors the following libraries:
* [ntHash](https://github.com/bcgsc/ntHash) — recursive nucleotide hashing
* [ntCard](https://github.com/bcgsc/ntCard) — streaming k-mer cardinality estimation
* [kseq.h](https://github.com/lh3/seqtk) — fast FASTA/FASTQ parsing (Heng Li)

System requirements:
* C++17 compiler (GCC 7+, Clang 5+)
* zlib
* OpenMP (optional, for multi-threading)

## License

UniqSketch is released under the [MIT License](LICENSE), an OSI-approved open-source
license. The same license applies to the archived releases on Zenodo.

## Citation

If you use UniqSketch, please cite:

> Mohamadi H, Turner KH, Schmieder R, Hurwitz BL. UniqSketch: sensitive and
> resource-efficient strain-level detection in metagenomes. *Genome Biology* (2026).
> https://doi.org/10.1186/s13059-026-04325-2

The source code is archived on Zenodo at
[10.5281/zenodo.23046441](https://doi.org/10.5281/zenodo.23046441). That is the concept
DOI, so it always resolves to the latest archived release; each release also has its own
version DOI. A machine-readable citation is in [`CITATION.cff`](CITATION.cff).
