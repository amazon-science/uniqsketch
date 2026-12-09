#!/usr/bin/env python3
"""Synthetic genomes for the tree query's rule-stack test (run_tree_rules.py).

usage: gen_fixture.py WORKDIR

Writes WORKDIR/genomes/<name>.fa (19 genomes, 13 to 40 kb, 504 kb in all) and
WORKDIR/list.txt. The list holds paths relative to WORKDIR, and the index is
built from inside WORKDIR, so the path strings the build sees are the same
wherever the repository is checked out (the leaf numbering follows them). No
randomness beyond a fixed-seed xorshift64*, so the files are byte-identical on
every run; nothing generated is committed. Two more genomes, H1 and H2 (14 kb
each), and WORKDIR/list_run.txt, the list with them in the place of H6 and H7,
are for the builds with --run-margin; the index of the 19 does not hold them.

Blocks are independent random sequences; a genome is a concatenation of blocks
or slices of them. Each structure is there for one rule of the query (see
expected.tsv for the samples that use it). Sizes in bases.

 lineage PP  (level 0)          X3  = CXa CXb CXc                 core only: no signature of any kind
   node X    (level 1)          X2  = CXa CXb CXc P2              resolvable member (P2 private)
     node N2 (level 2)          X1  = CXa CXb CXc P1              one substitution apart: neither has
                                X1s = X1 with one substitution    a signature (strict margin)
   sibling leaf                 SB  = SBp1 CXa SBp2               carries CXa; own signatures at 2 loci
   sibling leaf, no signatures  SL  = tail(CXa) CXb head(CXc)     carries CXb; a substring of X3
 lineage Y   (level 1, orphan)  Y1  = YC CXc Y1p                  carries CXc; own signatures at 1 locus
                                Y2  = YC CXc                      carries CXc; no signatures; has a lineage
 lineage R   (level 0)
   node QA   (level 1)          A1  = RC QA a1p ; A2 = RC QA      A2 without signatures
   node QB   (level 1)          B1  = RC QB b1p ; B2 = RC QB      B2 without signatures
 decoy                          D   = Dp RC'                      RC' = RC with a substitution every 81 bases:
                                                                  every k-mer of RC then has a Hamming-1
                                                                  neighbour in the index and fails the margin,
                                                                  so node R's signatures are QB's and the A
                                                                  lineage carries none of them (rejoin)
 node WV     (level 1)          W   = WC Z                        Z and its junction also in U: no global
                                                                  signatures, within-group ones carried by U
                                V   = WC Vp Z2                    Vp private, Z2 also in U: its within-group
                                                                  selection draws Vp k-mers the global one did
                                                                  not (carrier-free) and Z2 k-mers (carrier U)
 unrelated                      U   = Up tail(WC) Z tail(Vp) Z2
 unrelated                      T   = Tp tail(Z2)                 the second half of Z2: V's within-group
                                                                  signatures there have two carriers (U and
                                                                  T), those in the first half one (U)
 node H      (level 1, orphan)  H6  = HC H6p                      HC holds one planted run of six T, and H7
                                H7  = HC' H7p                     has it one base longer (HC' = HC with seven
                                                                  T there): a read of either genome that has
                                                                  the run one base off towards the other's
                                                                  length holds the other's k-mers across it.
                                                                  H6p and H7p are private, so that each keeps
                                                                  signatures away from the run
 not indexed                    NEG = random                      negative control (reads only)
 in list_run.txt only           H1  = Hp1 r r r Hp2 t t t t Hp3   one sequence but for two runs: the first has
                                H2  = Hp1 r r r r Hp2 t t t Hp3   three bases in H1 and four in H2, the second
                                                                  four in H1 and three in H2. Each is told from
                                                                  the other by the k-mers that hold one of the
                                                                  runs, which a read of the other shows after
                                                                  one base lost from its run of four
                                                                  (uniqsketch --run-margin=4 refuses them) or
                                                                  gained in its run of three (it keeps them).
                                                                  Hp1, Hp2 and Hp3 are one block, Hp, up to
                                                                  the first run, between the two and behind
                                                                  the second

Node X is the settlement case: its representative X1 has 517 node-unique
signatures (P1) and the quota is filled with 483 carried ones, whose carriers
are a sibling with signatures (SB), a sibling without (SL) and a pair in
another lineage (Y1, Y2).

Seven more genomes, 5.4 to 7.6 kb and 42 kb in all, are an index of their own
(split(); run_tree_rules.py builds it under variants/ with thresholds and a
quota of its own, once more with the finer threshold alone, as a tree of one
level, and a third time with two thresholds that part the genomes alike, as a
tree of two levels with a sketch for the second alone): a lineage that the
finest threshold splits into two nodes, each with less sequence of its own
than the quota asks for.

 lineage EF  (level 0)
   node E    (level 1)          E1  = C S Ep ; E2 = C S Ep e2     both nodes are filled from S, which the
   node F    (level 1)          F1  = C S Fp ; F2 = C S Fp f2     members of the other node carry, and take all
                                                                  of it: every carried signature of the one is a
                                                                  carried signature of the other, on a line of
                                                                  its own in the level sketch
                                F3  = C S head(Fp) f3             a third member of node F with 300 of the
                                                                  node's 500 bases and 100 of its own: it is
                                                                  resolved as a strain, and carries part of the
                                                                  node's own signatures and all of S
 unrelated                      G   = Ga C Gb                     C has four carriers outside E and outside F,
 unrelated                      H   = Ha C Hb                     one more than the build allows, and fills
                                                                  neither; G and H have their signatures at two
                                                                  loci each

Those seven and two more, 55 kb in all, are a third index (split_top(); built
with thresholds that leave the two nodes at the first of two levels, with no
node above them, and once more with three thresholds, as an index of three
level sketches with the two nodes at the second level and the six genomes of
the lineage as one node above them; what follows is of the first build, and
in the second the lines of the node of the six bear F4's name and F4 has no
line in the leaf sketch):

   node F    (level 0)          F4  = C S head(Fp)                a fourth member of node F with 100 of the
                                                                  node's 500 bases and nothing of its own: it has
                                                                  no line in any sketch, so that leaves.tsv alone
                                                                  numbers it, and of the node's own signatures
                                                                  it carries those of the 100 bases, with all of S
 node GG     (level 1)          G2  = G g2                        G and ten bases more: the two are the one node
                                                                  of the second level, which the lineage has no
                                                                  node at
"""
import os
import sys

MASK = (1 << 64) - 1
NAMES = ["X1", "X1s", "X2", "X3", "SB", "SL", "Y1", "Y2", "A1", "A2", "B1", "B2", "D", "W", "V", "U", "T", "H6", "H7"]
SPLIT_NAMES = ["E1", "E2", "F1", "F2", "F3", "G", "H"]
SPLIT_TOP_NAMES = SPLIT_NAMES + ["F4", "G2"]
RUN_BASE = "T"             # the run H6 and H7 differ by the length of: RUN of this base in H6, RUN + 1 in H7,
RUN = 6                    # at RUN_AT in both (their sequence is the same up to there)
RUN_AT = 10000
RUN_NAMES = ["H1", "H2"]            # the genomes of list_run.txt beside the 17
RUN_MARGIN = 4                      # the --run-margin their two runs are made for: three bases against four
RUN_SITES = (5000, 9500)            # where the runs are written into block Hp
# The 17 are the genomes of list.txt but H6 and H7, which list_run.txt leaves out. Those two differ by a run
# themselves, of RUN bases against RUN + 1, and a build with --run-margin=RUN_MARGIN selects for neither a
# signature across it: with them in the list, the lines of the genomes other than H1 and H2 would not be the
# lines they were, which is what run_tree_rules.py holds the builds of list_run.txt to (run_margin_checks).
# What such a build selects for that pair is held on a build of list.txt (cli_run_margin_pair there). No case
# joins the run margin with the pair: that build is not queried.
RUN_LIST_WITHOUT = ["H6", "H7"]


class Rng:
    def __init__(self, seed):
        self.x = (seed * 0x9E3779B97F4A7C15 + 0x1234567) & MASK or 1

    def next(self):
        x = self.x
        x ^= (x >> 12)
        x ^= (x << 25) & MASK
        x ^= (x >> 27)
        self.x = x
        return (x * 0x2545F4914F6CDD1D) & MASK


def rand_dna(n, seed):
    r = Rng(seed)
    return "".join("ACGT"[(r.next() >> 33) & 3] for _ in range(n))


def substitute(seq, pos):
    b = seq[pos]
    return seq[:pos] + "CGTA"["ACGT".index(b)] + seq[pos + 1:]


def plant_run(seq, pos, base, n):
    """seq with a run of exactly n `base` at pos, in the place of as many bases: its neighbours are made other bases."""
    def other(b):
        return b if b != base else "CGTA"["ACGT".index(base)]
    return seq[:pos - 1] + other(seq[pos - 1]) + base * n + other(seq[pos + n]) + seq[pos + n + 1:]


def build():
    """The blocks and the genomes, as {name: sequence}."""
    # A block's seed is its place in this list: a new block goes at the end, or every
    # block after it would be another sequence.
    B = {}
    for name, n in [("CXa", 15000), ("CXb", 13000), ("CXc", 6000), ("P1", 600), ("P2", 600),
                    ("SBp1", 500), ("SBp2", 500), ("YC", 30000), ("Y1p", 1000),
                    ("RC", 20000), ("QA", 5000), ("QB", 2000), ("a1p", 1000), ("b1p", 1000),
                    ("Dp", 20000), ("WC", 16000), ("Z", 600), ("Vp", 2200), ("Up", 30000), ("NEG", 20000), ("Z2", 500),
                    ("Tp", 20000), ("HC", 20000), ("H6p", 600), ("H7p", 600), ("Hp", 14000)]:
        B[name] = rand_dna(n, 1000 + len(B))
    rcp = B["RC"]
    for p in range(40, len(rcp), 81):
        rcp = substitute(rcp, p)
    cx = B["CXa"] + B["CXb"] + B["CXc"]
    x1 = cx + B["P1"]
    hc = plant_run(B["HC"], RUN_AT, RUN_BASE, RUN)
    G = {
        "X1": x1,
        "X1s": substitute(x1, len(cx) + 300),
        "X2": cx + B["P2"],
        "X3": cx,
        "SB": B["SBp1"] + B["CXa"] + B["SBp2"],
        "SL": B["CXa"][-100:] + B["CXb"] + B["CXc"][:100],
        "Y1": B["YC"] + B["CXc"] + B["Y1p"],
        "Y2": B["YC"] + B["CXc"],
        "A1": B["RC"] + B["QA"] + B["a1p"],
        "A2": B["RC"] + B["QA"],
        "B1": B["RC"] + B["QB"] + B["b1p"],
        "B2": B["RC"] + B["QB"],
        "D": B["Dp"] + rcp,
        "W": B["WC"] + B["Z"],
        "V": B["WC"] + B["Vp"] + B["Z2"],
        "U": B["Up"] + B["WC"][-100:] + B["Z"] + B["Vp"][-100:] + B["Z2"],
        "T": B["Tp"] + B["Z2"][-250:],
        "H6": hc + B["H6p"],
        "H7": hc[:RUN_AT] + RUN_BASE + hc[RUN_AT:] + B["H7p"],
    }
    assert list(G) == NAMES
    return B, G


def split_blocks():
    """The blocks of the split lineage, as {name: sequence}."""
    # Seeds of their own, apart from those of build() and of the reads (gen_reads.py); a new block goes at the end.
    B = {}
    for name, n in [("C", 4000), ("S", 1000), ("Ep", 400), ("Fp", 500), ("e2", 30), ("f2", 30), ("Ga", 1800), ("Gb", 1800),
                    ("f3", 100), ("Ha", 1800), ("Hb", 1800), ("g2", 10)]:
        B[name] = rand_dna(n, 5001 + len(B))
    return B


def split():
    """The genomes of the split lineage, as {name: sequence}."""
    B = split_blocks()
    G = {
        "E1": B["C"] + B["S"] + B["Ep"],
        "E2": B["C"] + B["S"] + B["Ep"] + B["e2"],
        "F1": B["C"] + B["S"] + B["Fp"],
        "F2": B["C"] + B["S"] + B["Fp"] + B["f2"],
        "F3": B["C"] + B["S"] + B["Fp"][:300] + B["f3"],
        "G": B["Ga"] + B["C"] + B["Gb"],
        "H": B["Ha"] + B["C"] + B["Hb"],
    }
    assert list(G) == SPLIT_NAMES
    return G


def split_top():
    """The genomes of the split lineage and two more, for the index with its two nodes at the first level."""
    B = split_blocks()
    G = split()
    G["F4"] = B["C"] + B["S"] + B["Fp"][:100]
    G["G2"] = G["G"] + B["g2"]
    assert list(G) == SPLIT_TOP_NAMES
    return G


def run_layout():
    """The two runs written into H1 and H2, as {name: [(start, bases), (start, bases)]} in the genome's coordinates.

    RUN_MARGIN - 1 bases and then RUN_MARGIN in H1, the other way round in H2, at
    RUN_SITES of block Hp.
    """
    layout = {}
    for name, lengths in zip(RUN_NAMES, ((RUN_MARGIN - 1, RUN_MARGIN), (RUN_MARGIN, RUN_MARGIN - 1))):
        runs, shift = [], 0
        for site, n in zip(RUN_SITES, lengths):
            runs.append((site + shift, n))
            shift += n
        layout[name] = runs
    return layout


def run_pair(B):
    """H1 and H2: block Hp with the runs of run_layout(), each of a base that neither base beside its site is."""
    hp = B["Hp"]
    seqs = {}
    for name, runs in run_layout().items():
        seq, last = "", 0
        for site, (start, n) in zip(RUN_SITES, runs):
            seq += hp[last:site]
            assert len(seq) == start
            seq += next(c for c in "ACGT" if c not in (hp[site - 1], hp[site])) * n
            last = site
        seqs[name] = seq + hp[last:]
    return seqs


def extras(B):
    """The sequences that are not in list.txt: NEG (reads only), and H1 and H2 (list_run.txt)."""
    return dict(run_pair(B), NEG=B["NEG"])


def write_genomes(work, G, unlisted=None):
    """WORKDIR/genomes/<name>.fa for each genome of G and of `unlisted`, and WORKDIR/list.txt, which names those of
    G in G's order."""
    os.makedirs(os.path.join(work, "genomes"), exist_ok=True)
    for name, seq in list(G.items()) + list((unlisted or {}).items()):
        with open(os.path.join(work, "genomes", name + ".fa"), "w") as fh:
            fh.write(">%s synthetic\n" % name)
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")
    with open(os.path.join(work, "list.txt"), "w") as fh:
        fh.write("".join("genomes/%s.fa\n" % name for name in G))


def write(work):
    """Write the genomes and the two lists; return {name: sequence} including NEG, H1 and H2."""
    B, G = build()
    more = extras(B)
    write_genomes(work, G, {name: more[name] for name in RUN_NAMES})
    with open(os.path.join(work, "list_run.txt"), "w") as fh:
        fh.write("".join("genomes/%s.fa\n" % name for name in list(G) + RUN_NAMES if name not in RUN_LIST_WITHOUT))
    return dict(G, **more)


def write_split(work):
    """Write the genomes of the split lineage and their list; return {name: sequence}."""
    G = split()
    write_genomes(work, G)
    return G


def write_split_top(work):
    """Write the nine genomes of split_top() and their list; return {name: sequence}."""
    G = split_top()
    write_genomes(work, G)
    return G


if __name__ == "__main__":
    genomes = write(sys.argv[1])
    print("genomes: %d, bases: %d" % (len(NAMES), sum(len(genomes[n]) for n in NAMES)))
