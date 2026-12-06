#!/usr/bin/env python3
"""Reads for the tree query's rule-stack test (run_tree_rules.py).

Called after the index is built: a few samples are made of reads that hold
exactly one chosen signature, read from the index's own sketch files, so that a
threshold can be approached from either side without depending on which k-mers
the build happened to select.

Reads are 150 bases tiled at a fixed stride on alternating strands, and
error-free but for the samples of run_length_samples, in which chosen reads
have one base more or one base fewer than the genome at a chosen place. The
only random numbers are the flanks of the one-signature reads (fixed-seed
xorshift64*, as in gen_fixture.py), so the files are the same on every run for
a given index.
"""
import gzip
import os

from gen_fixture import RUN, RUN_AT, RUN_BASE, RUN_SITES, rand_dna

READ = 150
K = 81
FLANK = 12              # bases of the genome that a read with an error holds on either side of it (misread)
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def starts(length, cov):
    """Where the reads that cover `length` bases at depth cov begin: evenly spaced, the last one READ bases before the end."""
    n = max(2, int(round(cov * length / READ)))
    return [i * (length - READ) // (n - 1) for i in range(n)]


def tile(name, seq, cov, begin=0, end=None):
    """Reads covering seq[begin:end] at depth cov, evenly spaced, alternating strands."""
    end = len(seq) if end is None else end
    out = []
    for i, start in enumerate(starts(end - begin, cov)):
        r = seq[begin + start:begin + start + READ]
        if i % 2:
            r = revcomp(r)
        out.append(("%s_%d" % (name, i), r))
    return out


def across(seq, cov, lo, hi):
    """The reads of tile(name, seq, cov), by number, that hold seq[lo:hi] and FLANK bases or more on either side of it,
    one base to spare for a base put in: the one that has it nearest its middle first, the others after it in order."""
    begin = starts(len(seq), cov)
    span = [i for i, b in enumerate(begin) if b + FLANK <= lo and hi + FLANK + 1 <= b + READ]
    middle = min(span, key=lambda i: abs(2 * begin[i] + READ - lo - hi))
    return [middle] + [i for i in span if i != middle]


def misread(name, seq, cov, errors):
    """tile(name, seq, cov) in which some reads have an insertion or a deletion.

    errors: (read number, position, bases taken out, bases put in, tag). Such a read is
    what an instrument gives that reads one base too many or too few there: READ bases of
    the sequence with that change, from the position in the genome at which the tile's
    read starts on the forward strand. The bases above the change stand one place higher
    or lower than they do in the genome, so that the read holds one base of the genome
    fewer or more than the tile's at its upper end. A read with an odd number is written
    as the reverse complement, as in the tile: its upper end is the beginning of what is
    written. Its name ends with the tag.
    """
    reads = tile(name, seq, cov)
    begin = starts(len(seq), cov)
    for i, pos, out, put, tag in errors:
        assert begin[i] + FLANK <= pos and pos + out + len(put) + FLANK <= begin[i] + READ, (name, i, pos)
        r = (seq[:pos] + put + seq[pos + out:])[begin[i]:begin[i] + READ]
        reads[i] = ("%s_%d_%s" % (name, i, tag), revcomp(r) if i % 2 else r)
    return reads


def lone_base(seq, pos, step):
    """The first place from pos on (step 1) or back from it (step -1) where three bases in a row are three different
    ones. Without the middle one, or with the fourth base put in before it, no single-base run is longer or shorter."""
    while len(set(seq[pos - 1:pos + 2])) < 3:
        pos += step
    return pos


def run_length_samples(G):
    """Samples of H6 and H7 in which reads carry one insertion or deletion; ({sample: reads}, {sample: names of those reads}).

    H6 and H7 are the same sequence up to their private blocks but for the length of one
    run (gen_fixture: RUN of RUN_BASE at RUN_AT in H6, one more in H7). The reads are
    those of the tile at 20x, and the ones with an error are among those that hold the run
    with FLANK bases on either side of everything changed here:
      T7, T6      one read, the one with the run nearest its middle, has the run one base
                  off towards the relative's length: a read of H6 with seven T is, across
                  the run, a read of H7, and a read of H7 with six T one of H6;
      T5, T8      every third of those reads has the run one base off away from the
                  relative's length, which is the run of no reference;
      beside      every third has an insertion or a deletion (by turns) a few bases from
                  the run, where it changes the length of no run: a base put in that is
                  neither of its neighbours, and a base taken out from between two others
                  that differ;
      T8 beside D the T8 reads of H7 with reads of genome D at a twentieth of their depth,
                  1x: a read of D every 150 bases, which hits about half of D's signatures
                  once each, so that the hits per signature of D are not its hits per
                  signature hit.
    """
    h6, h7 = G["H6"], G["H7"]
    # The genomes are what is said above: the run between two other bases, and H7 the sequence of H6 with one
    # base more in it.
    assert h6[RUN_AT:RUN_AT + RUN] == RUN_BASE * RUN and RUN_BASE not in (h6[RUN_AT - 1], h6[RUN_AT + RUN])
    assert h7[:RUN_AT + 2 * READ] == (h6[:RUN_AT] + RUN_BASE + h6[RUN_AT:])[:RUN_AT + 2 * READ]
    longer = (RUN_AT, 0, RUN_BASE)          # the run with one base more
    shorter = (RUN_AT, 1, "")               # and with one base fewer
    gone = lone_base(h6, RUN_AT - 3, -1)    # a base to take out, before the run
    at = lone_base(h6, RUN_AT + RUN + 3, 1)     # a place to put a base in, after it
    put = (set("ACGT") - set(h6[at - 1:at + 2])).pop()
    assert RUN_AT - FLANK < gone and at < RUN_AT + RUN + FLANK
    # The reads, by number, that hold the run of either genome and everything changed here, with their flanks.
    holding = across(h6, 20, RUN_AT - FLANK, RUN_AT + RUN + 1 + FLANK)
    assert holding == across(h7, 20, RUN_AT - FLANK, RUN_AT + RUN + 1 + FLANK) and len(holding) >= 9
    third = sorted(holding)[::3]
    S, names = {}, {}

    def sample(key, genome, errors):
        S[key] = misread(genome, G[genome], 20, errors)
        names[key] = ["%s_%d_%s" % (genome, e[0], e[4]) for e in errors]

    def run_of(n):                          # the tag of a read that has the run with n bases
        return ("%s%d" % (RUN_BASE, n),)

    sample("S44_H6_T7", "H6", [(holding[0],) + longer + run_of(RUN + 1)])
    sample("S45_H7_T6", "H7", [(holding[0],) + shorter + run_of(RUN)])
    sample("S46_H6_T5", "H6", [(i,) + shorter + run_of(RUN - 1) for i in third])
    sample("S47_H7_T8", "H7", [(i,) + longer + run_of(RUN + 2) for i in third])
    sample("S48_H6_beside", "H6", [(i, gone, 1, "", "del") if j % 2 else (i, at, 0, put, "ins") for j, i in enumerate(third)])
    S["S49_H7_T8_D"] = S["S47_H7_T8"] + tile("D", G["D"], 1)
    names["S49_H7_T8_D"] = names["S47_H7_T8"]
    return S, names


def window(name, seq, start, copies, length=READ):
    return [("%s_w%d_%d" % (name, start, i), seq[start:start + length]) for i in range(copies)]


def sketch(path):
    """A sketch file as (sequence, name, carriers) rows; carriers is '-' when the column is absent."""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], f[2], f[6] if len(f) > 6 else "-"))
    return rows


def locate(genome, sig):
    """Position of a signature in a genome, whichever strand the sketch stores."""
    p = genome.find(sig)
    return p if p >= 0 else genome.find(revcomp(sig))


def one_signature_read(name, genome, sig, seed):
    """A read holding one k-mer of the genome and nothing else of it.

    The k-mer sits between random flanks whose bases next to it differ from the
    genome's, so the neighbouring k-mers, which in these dense sketches are
    usually signatures too, are not reproduced: the read is one hit, exactly.
    """
    p = locate(genome, sig)
    assert p >= 0, "signature of %s not found in its genome" % name
    left, right = rand_dna(30, seed), rand_dna(READ - K - 30, seed + 500)
    if p > 0 and left[-1] == genome[p - 1]:
        left = left[:-1] + "CGTA"["ACGT".index(left[-1])]
    if p + K < len(genome) and right[0] == genome[p + K]:
        right = "CGTA"["ACGT".index(right[0])] + right[1:]
    return ("%s_sig%d" % (name, seed), left + genome[p:p + K] + right)


def spread(items, n):
    """n items taken evenly across a list (fewer if the list is shorter)."""
    step = max(1, len(items) // n)
    return items[::step][:n]


def write(path, reads, gz=False):
    op = gzip.open if gz else open
    with op(path, "wt") as fh:
        for name, seq in reads:
            fh.write("@%s\n%s\n+\n%s\n" % (name, seq, "I" * len(seq)))


def samples(G, idx):
    """({sample: reads}, facts). G: genomes by name; idx: the index directory (sketch_uniq.tsv and outdir/).

    facts are numbers about the index-dependent reads that the test asserts on, so
    that a sample which no longer approaches its threshold as designed is reported
    as that and not as a rule failure.
    """
    def cov(g, c):
        return tile(g, G[g], c)

    leaf = sketch(os.path.join(idx, "sketch_uniq.tsv"))
    lvl0 = sketch(os.path.join(idx, "outdir", "sketch_level_0.tsv"))
    lvl1 = sketch(os.path.join(idx, "outdir", "sketch_level_1.tsv"))
    grp = sketch(os.path.join(idx, "outdir", "sketch_group.tsv"))

    # V's within-group signatures that no other genome carries, for the within-group rescue:
    # twelve reads, each holding one of them between random flanks, so that nothing else of V is hit.
    free = [s for s, name, car in grp if name == "V" and car == "-"]
    v_rescue = [("Vgrp_%d" % i, rand_dna(30, 9000 + i) + sig + rand_dna(39, 9100 + i))
                for i, sig in enumerate(spread(free, 12))]

    # Node WV is scored at levels 0 and 1. Three hits at each (the same three
    # signatures when both levels drew them, as they do today): enough to survive
    # the permissive pruning (one hit), short of --tree-prune=5 and far from a call.
    w0 = set(s for s, name, car in lvl0 if name == "W")
    w1 = set(s for s, name, car in lvl1 if name == "W")
    both = sorted(w0 & w1)
    picks = spread(both, 3) if len(both) >= 3 else spread(sorted(w0 - w1), 3) + spread(sorted(w1 - w0), 3)
    w_trace = [one_signature_read("W", G["W"], s, 9200 + i) for i, s in enumerate(picks)]
    w_hits = (sum(1 for s in picks if s in w0), sum(1 for s in picks if s in w1))

    # The 150-base window of A2 holding the most level-1 signatures of node QA: one read
    # that clears the hit threshold for the node by itself.
    a2 = G["A2"]
    at = sorted(locate(a2, s) for s, name, car in lvl1 if name == "A2")
    best = max(at, key=lambda p: (sum(1 for q in at if p <= q <= p + READ - K), -p))
    a2_read = window("A2", a2, best, 1)
    a2_hits = sum(1 for q in at if best <= q <= best + READ - K)

    # 85 bases of X2's private block: five k-mers, every one a leaf signature of X2.
    x2 = G["X2"]
    x2sig = set(locate(x2, s) for s, name, car in leaf if name == "X2")
    start = next(p for p in range(len(x2) - 350, len(x2) - K - 4) if all(q in x2sig for q in range(p, p + 5)))
    x2_short = window("X2", x2, start, 1, length=K + 4)

    # SL at a quarter of 1x: its reads reach a few dozen of lineage PP's level-0
    # signatures, the ones SB does not carry.
    sl_low = cov("SL", 0.25)
    pp_in_sl = [p for p in (locate(G["SL"], s) for s, name, car in lvl0 if name == "X3") if p >= 0]
    sl_hits = sum(1 for p in pp_in_sl if any(G["SL"].find(r if i % 2 == 0 else revcomp(r)) <= p <=
                                             G["SL"].find(r if i % 2 == 0 else revcomp(r)) + READ - K
                                             for i, (_, r) in enumerate(sl_low)))

    b1 = G["B1"]
    S = {
        "S01_X2": cov("X2", 20),
        "S02_X3": cov("X3", 20),
        "S03_X3_low": cov("X3", 3),
        "S04_SL": cov("SL", 20),
        "S05_SB": cov("SB", 20),
        "S06_SB_X3": cov("SB", 20) + cov("X3", 20),
        "S07_Y2": cov("Y2", 20),
        "S08_A2": cov("A2", 20),
        "S09_B2": cov("B2", 20),
        "S10_A1": cov("A1", 20),
        "S11_X1": cov("X1", 20),
        "S12_W": cov("W", 20),
        "S13_W_U": cov("W", 20) + cov("U", 20),
        "S14_U": cov("U", 20),
        "S15_V_amplicon": window("V", G["V"], 16400, 60),
        "S16_PP_locus": window("X3", G["X3"], 2000, 100),
        "S17_B2_b1read": cov("B2", 20) + window("B1", b1, 22400, 1),
        "S18_D_b1read": cov("D", 20) + window("B1", b1, 22400, 1),
        "S19_D_b1read2": cov("D", 20) + window("B1", b1, 22400, 1) + window("B1", b1, 22600, 1),
        "S20_NEG": cov("NEG", 20),
        "S22_mix": cov("X2", 20) + cov("A1", 10) + cov("U", 5) + cov("D", 5),
        "S23_V_grouprescue": v_rescue,
        "S24_X2_X3": cov("X2", 20) + cov("X3", 20),
        "S26_A2_a1read": cov("A2", 20) + window("A1", G["A1"], 25400, 1),
        "S27_D_vread": cov("D", 20) + window("V", G["V"], 16400, 1),
        "S28_X3_A2": cov("X3", 20) + cov("A2", 20),
        "S29_X2_12x": cov("X2", 12),
        "S30_W_trace": tile("Wz", G["W"], 20, begin=len(G["W"]) - 700) + w_trace,
        "S31_X3_x2short": cov("X3", 20) + x2_short,
        "S32_D_a2read": cov("D", 20) + a2_read,
        "S33_SB_sl_low": cov("SB", 20) + sl_low,
        "S34_X3_sbread": cov("X3", 20) + window("SB", G["SB"], 100, 1),
        "S36_D_b2read": cov("D", 20) + window("B2", G["B2"], 20500, 1),
        "S38_X2_X3x3": cov("X2", 20) + cov("X3", 60),
        "S39_B1_a1read": cov("B1", 20) + window("A1", G["A1"], 25400, 1),
        "S40_D_b1read_qbread": cov("D", 20) + window("B1", b1, 22400, 1) + window("B2", G["B2"], 20500, 1),
        "S41_V": cov("V", 20),
        "S42_V_T": cov("V", 20) + cov("T", 20),
        "S43_V_U": cov("V", 20) + cov("U", 20),
        # H2 with one read that lost a base of the run of four at the first site of the pair, which is H1's
        # sequence there, and H1 with one read that gained a base in its run of three, which is H2's.
        "S50_H2_lost": cov("H2", 20) + window("H1", G["H1"], RUN_SITES[0] - 60, 1),
        "S51_H1_gained": cov("H1", 20) + window("H2", G["H2"], RUN_SITES[0] - 60, 1),
        "EMPTY": [],
    }
    misreads, names = run_length_samples(G)
    S.update(misreads)
    facts = dict(w_trace_hits=w_hits, a2_read_signatures=a2_hits, sl_low_signatures=sl_hits, misread=names)
    return S, facts


def split_samples(G):
    """{sample: reads} for the index of the split lineage (gen_fixture.split); G: its genomes by name.

    At 40x, so that a carrier with its signatures at one locus is excluded with room
    to spare: the settlement asks for eight reads on a carrier's own loci at the
    coverage of the node's hits, and 20x gives one locus nine.
    """
    f1, e1, f3 = (tile(g, G[g], 40) for g in ("F1", "E1", "F3"))
    return {
        "P01_F1": f1,
        "P02_F1_G": f1 + tile("G", G["G"], 40),
        "P03_E1": e1,
        "P04_E1_F1": e1 + f1,
        "P05_F3_F1": f3 + f1,
        "P06_F3": f3,
    }


def split_top_samples(G):
    """{sample: reads} for the index of gen_fixture.split_top(); G: its genomes by name.

    The member that has no line in any sketch, alone. The other queries of that
    index take samples of split_samples(): the genomes they are made of are the same.
    """
    return {"P09_F4": tile("F4", G["F4"], 40)}


def write_all(work, G, idx, files=True):
    """Write WORKDIR/reads/*.fq (unless files is False) and return the facts of samples()."""
    S, facts = samples(G, idx)
    if not files:
        return facts
    rdir = os.path.join(work, "reads")
    os.makedirs(rdir, exist_ok=True)
    for name, reads in S.items():
        write(os.path.join(rdir, name + ".fq"), reads)
    # the same mixture as two files (two reader threads), and one sample gzip-compressed
    mix = S["S22_mix"]
    write(os.path.join(rdir, "S21_mix_R1.fq"), mix[0::2])
    write(os.path.join(rdir, "S21_mix_R2.fq"), mix[1::2])
    write(os.path.join(rdir, "S25_X3.fq.gz"), S["S02_X3"], gz=True)
    # Two reads of B1 named as the mates of one fragment, beside D: R1 holds D and
    # the first mate, R2 the second.
    b1 = G["B1"]
    write(os.path.join(rdir, "S37_D_b1mates_R1.fq"), S["S18_D_b1read"][:-1] + [("frag_B1/1", b1[22400:22400 + READ])])
    write(os.path.join(rdir, "S37_D_b1mates_R2.fq"), [("frag_B1/2", revcomp(b1[22600:22600 + READ]))])
    return facts
