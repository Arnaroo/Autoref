#!/usr/bin/env python3
import argparse, bisect, os, random, subprocess, sys
from collections import defaultdict


LENGTHS   = [200, 350, 500, 900, 1500, 2500, 4000, 6000]
COVERAGES = [2, 3, 5, 8, 12, 20, 30, 50]
COVERAGES_DEEP = [80, 150, 300]
STABILITY = ["clean", "mild", "degraded"]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N",
        "a": "t", "c": "g", "g": "c", "t": "a", "n": "n"}


def revcomp(s):
    return "".join(COMP.get(b, "N") for b in reversed(s))


def faidx(genome, chrom, start, end):
    reg = f"{chrom}:{start}-{end}"
    out = subprocess.run(["samtools", "faidx", genome, reg],
                         capture_output=True, text=True, check=True).stdout
    return "".join(l.strip() for l in out.splitlines()[1:]).upper()


def load_faidx_names(genome):
    fai = genome + ".fai"
    if not os.path.exists(fai):
        subprocess.run(["samtools", "faidx", genome], check=True)
    names = {}
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            names[f[0]] = int(f[1])
    return names


class Tx:
    __slots__ = ("tid", "chrom", "strand", "exons", "cls", "source",
                 "scenario", "canonical", "target_cov", "integrity",
                 "edit_rate", "synth_seq", "retained_introns", "split", "frag_mode",
                 "rotate_exon", "mate_chrom", "mate_strand", "mate_exons",
                 "gene", "mate_gene", "variant", "insert_seq")

    def __init__(self, tid, chrom, strand, exons):
        self.tid = tid
        self.chrom = chrom
        self.strand = strand
        self.exons = sorted(exons)
        self.cls = self.source = self.scenario = ""
        self.canonical = True
        self.target_cov = 0
        self.integrity = "clean"
        self.edit_rate = 0.0
        self.synth_seq = None
        self.retained_introns = ""
        self.split = "test"
        self.frag_mode = "drs3p"
        self.rotate_exon = None
        self.mate_chrom = None
        self.mate_strand = None
        self.mate_exons = []
        self.gene = ""
        self.mate_gene = ""
        self.variant = ""
        self.insert_seq = ""

    def is_trans_contig(self):
        return self.mate_chrom is not None

    def length(self):
        if self.synth_seq is not None:
            return len(self.synth_seq)
        n = sum(e - s + 1 for s, e in self.exons)
        return n + sum(e - s + 1 for s, e in self.mate_exons) + len(self.insert_seq)

    def n_exons(self):
        return len(self.exons) + len(self.mate_exons)

    def coords(self):
        return ",".join(f"{s}-{e}" for s, e in self.exons)

    def mate_coords(self):
        return ",".join(f"{s}-{e}" for s, e in self.mate_exons)

    def exon_lengths_tx_order(self):
        lens = [e - s + 1 for s, e in self.exons]
        return lens[::-1] if self.strand == "-" else lens

    def sequence(self, genome):
        if self.synth_seq is not None:
            return self.synth_seq
        seq = "".join(faidx(genome, self.chrom, s, e) for s, e in self.exons)
        if self.strand == "-":
            seq = revcomp(seq)
        if not self.rotate_exon:
            return seq
        k = sum(self.exon_lengths_tx_order()[:self.rotate_exon])
        return seq[k:] + seq[:k]

    def sequence_trans(self, genome):
        assert self.is_trans_contig()
        assert self.synth_seq is None and not self.rotate_exon
        a = "".join(faidx(genome, self.chrom, s, e) for s, e in self.exons)
        b = "".join(faidx(genome, self.mate_chrom, s, e) for s, e in self.mate_exons)
        if self.strand == "-":
            a = revcomp(a)
        if self.mate_strand == "-":
            b = revcomp(b)
        return a + self.insert_seq + b


def parse_gtf(gtf, gene_index=None):
    tx_exons = defaultdict(list)
    tx_meta = {}
    gene_spans = defaultdict(list)
    gene_rows, tx_gene = {}, {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, feat, s, e, strand, attr = f[0], f[2], f[3], f[4], f[6], f[8]
            if feat == "gene":
                gene_spans[chrom].append((int(s), int(e)))
                if gene_index is not None:
                    gid = _attr(attr, "gene_id") or _attr(attr, "ID")
                    if gid:
                        gene_rows[gid] = (chrom, strand, int(s), int(e))
            elif feat == "exon":
                tid = _attr(attr, "transcript_id")
                if tid:
                    tx_exons[tid].append((int(s), int(e)))
                    tx_meta[tid] = (chrom, strand)
                    if gene_index is not None:
                        gid = _attr(attr, "gene_id")
                        if gid:
                            tx_gene[tid] = gid
    txs = {}
    for tid, ex in tx_exons.items():
        chrom, strand = tx_meta[tid]
        txs[tid] = Tx(tid, chrom, strand, ex)
    for c in gene_spans:
        gene_spans[c].sort()
    if gene_index is not None:
        for tid, gid in tx_gene.items():
            if gid not in gene_rows:
                t = txs[tid]
                lo = min(s for s, _ in t.exons)
                hi = max(e for _, e in t.exons)
                gene_rows[gid] = (t.chrom, t.strand, lo, hi)
            else:
                c, st, lo, hi = gene_rows[gid]
                t = txs[tid]
                if t.chrom == c:
                    gene_rows[gid] = (c, st, min(lo, min(s for s, _ in t.exons)),
                                      max(hi, max(e for _, e in t.exons)))
        gene_index["gene"] = gene_rows
        gene_index["tx_gene"] = tx_gene
    return txs, gene_spans


def _attr(attr, key):
    for sep in (' "', '="'):
        i = attr.find(key + sep)
        if i >= 0:
            j = attr.find('"' if sep == ' "' else ';', i + len(key) + len(sep))
            v = attr[i + len(key) + len(sep): j if j >= 0 else None]
            return v.split(";")[0].strip().strip('"')
    return ""


def sc_exon_skip(ex):
    if len(ex) < 3:
        return None, True
    drop = len(ex) // 2
    return ex[:drop] + ex[drop + 1:], True


def sc_intron_retention(ex):
    if len(ex) < 2:
        return None, True
    i = len(ex) // 2 - 1
    merged = (ex[i][0], ex[i + 1][1])
    return ex[:i] + [merged] + ex[i + 2:], True


def sc_alt5(ex):
    if len(ex) < 2:
        return None, True
    i = 1
    s, e = ex[i]
    if e - s < 40:
        return None, True
    return ex[:i] + [(s + 20, e)] + ex[i + 1:], False


def sc_alt3(ex):
    if len(ex) < 2:
        return None, True
    i = len(ex) - 2
    s, e = ex[i]
    if e - s < 40:
        return None, True
    return ex[:i] + [(s, e - 20)] + ex[i + 1:], False


def sc_microexon(ex):
    if len(ex) < 2:
        return None, True
    i = 0
    gap_s, gap_e = ex[i][1] + 1, ex[i + 1][0] - 1
    if gap_e - gap_s < 60:
        return None, True
    mid = (gap_s + gap_e) // 2
    return ex[:i + 1] + [(mid - 3, mid + 3)] + ex[i + 1:], False


def sc_microintron(ex):
    for i, (s, e) in enumerate(ex):
        if e - s > 80:
            mid = (s + e) // 2
            return ex[:i] + [(s, mid - 8), (mid + 8, e)] + ex[i + 1:], False
    return None, True


SPLICE = {"exon_skip": sc_exon_skip, "intron_retention": sc_intron_retention,
          "alt5": sc_alt5, "alt3": sc_alt3,
          "microexon": sc_microexon, "microintron": sc_microintron}


def intergenic_regions(gene_spans, chrom_len, margin=5000):
    gaps = []
    prev = 1
    for s, e in gene_spans:
        if s - prev > 2 * margin:
            gaps.append((prev + margin, s - margin))
        prev = max(prev, e)
    if chrom_len - prev > 2 * margin:
        gaps.append((prev + margin, chrom_len - margin))
    return gaps


def random_chain(rng, target_len):
    n_ex = rng.choice([1, 2, 3])
    exons, pos = [], 1
    per = max(30, target_len // n_ex)
    for _ in range(n_ex):
        exons.append((pos, pos + per - 1))
        pos += per + rng.randint(80, 400)
    return exons


RANDOM_BASES = "ACGT"


def rand_seq(rng, n):
    return "".join(rng.choice(RANDOM_BASES) for _ in range(n))


def apply_editing(rng, seq, rate):
    if rate <= 0:
        return seq, 0
    out = list(seq)
    n = 0
    for i, b in enumerate(out):
        r = rng.random()
        if b == "A" and r < rate:
            out[i] = "G"
            n += 1
        elif b == "C" and r < rate:
            out[i] = "T"
            n += 1
    return "".join(out), n


def sc_altend(ex, strand, rng):
    ex = [list(p) for p in ex]
    delta = rng.choice([30, 60, 90])
    if strand == "+":
        ex[-1][1] = ex[-1][1] + delta
    else:
        ex[0][0] = max(1, ex[0][0] - delta)
    return [tuple(p) for p in ex]


def in_bounds(exons, chrom, chrom_len):
    lo = min(s for s, _ in exons)
    hi = max(e for _, e in exons)
    if lo < 1:
        return False
    if chrom in chrom_len and hi > chrom_len[chrom]:
        return False
    return True


def assign_grid(rng, t):
    t.target_cov = rng.choice(COVERAGES)
    t.integrity = rng.choice(STABILITY)
    return t


def build_novels(rng, txs, chrom_len, n_target, edit_frac):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 3),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi:
        if len(out) >= n_target:
            break
        names = sorted(SPLICE) + ["altend"]
        rng.shuffle(names)
        for name in names:
            if len(out) >= n_target:
                break
            if name == "altend":
                new_ex = sc_altend(base.exons, base.strand, rng)
                canon = False
            else:
                new_ex, canon = SPLICE[name](base.exons)
            if not new_ex or not in_bounds(new_ex, base.chrom, chrom_len):
                continue
            t = Tx(f"novel|{base.tid}|{name}", base.chrom, base.strand, new_ex)
            t.cls = "novel_isoform"
            t.source = "human"
            t.scenario = name
            t.canonical = canon
            assign_grid(rng, t)
            if rng.random() < edit_frac:
                t.edit_rate = rng.choice([0.003, 0.005, 0.010])
                t.scenario += "+edit"
            out.append(t)
    return out


def build_pos(rng, chrom_len, gene_spans, n_target):
    out = []
    chroms = sorted(c for c in gene_spans if c in chrom_len)
    tries = 0
    while chroms and len(out) < n_target and tries < n_target * 60 + 200:
        tries += 1
        c = rng.choice(chroms)
        gaps = intergenic_regions(gene_spans[c], chrom_len[c])
        if not gaps:
            continue
        gs, ge = rng.choice(gaps)
        L = rng.choice(LENGTHS)
        if ge - gs < L + 2000:
            continue
        start = rng.randint(gs, ge - L - 1000)
        placed = [(start + s - 1, start + e - 1)
                  for s, e in random_chain(rng, L)]
        if not in_bounds(placed, c, chrom_len):
            continue
        t = Tx(f"pos|{c}|{start}", c, rng.choice(["+", "-"]), placed)
        t.cls = "pos"
        t.source = "human"
        t.scenario = "intergenic"
        t.canonical = True
        assign_grid(rng, t)
        out.append(t)
    return out


def assert_is_assembly(names, path):
    if not names:
        return
    longest = max(names.values())
    if longest < 10_000_000:
        raise SystemExit(
            f"[syntheval] FATAL: {path} has {len(names)} sequences, the longest "
            f"{longest:,} bp. No chromosome is that short, so this is a "
            "transcriptome or a contig-level draft, not a genome assembly.\n"
            "  decoy_species draws WINDOWS and never inspects the sequence, so the "
            "class is only a negative if the source is mostly non-coding. Built from "
            "cDNA it is a false-negative class, much of which aligns back to the "
            "target genome.\n"
            "  Pass a primary-assembly FASTA, or screen the emitted windows against "
            "the target genome with --target-screen-genome.")


def build_species(rng, nh_names, n_target, screen=None):
    out = []
    chroms = sorted(nh_names)
    tries = 0
    want = n_target if screen is None else n_target * screen["oversample"]
    while chroms and len(out) < want and tries < want * 60 + 200:
        tries += 1
        c = rng.choice(chroms)
        clen = nh_names[c]
        L = rng.choice(LENGTHS)
        if clen < L + 2000:
            continue
        start = rng.randint(1000, clen - L - 1000)
        if rng.random() < 0.5:
            placed = [(start, start + L - 1)]
        else:
            h = L // 2
            placed = [(start, start + h - 1), (start + h + 150, start + L + 149)]
        t = Tx(f"species|{c}|{start}", c, rng.choice(["+", "-"]), placed)
        t.cls = "decoy_species"
        t.source = "nonhuman"
        t.scenario = "nonhuman_region"
        t.canonical = True
        assign_grid(rng, t)
        out.append(t)
    if screen is not None:
        out = _screen_species(out, n_target, screen)
        return warn_short("decoy_species", out, n_target,
                          "Cause: the human-alignment screen rejected more windows than "
                          "the oversample allowed for; raise --species-oversample.")
    return out


def _screen_species(cands, n_target, screen):
    import tempfile
    nonhuman, genome, minimap2 = screen["nonhuman"], screen["genome"], screen["minimap2"]
    min_ident, threads = screen["min_ident"], screen["threads"]
    with tempfile.TemporaryDirectory(prefix="syntheval_species_") as wd:
        fa = os.path.join(wd, "cand.fa")
        with open(fa, "w") as fh:
            for t in cands:
                fh.write(">%s\n%s\n" % (t.tid, t.sequence(nonhuman)))
        paf = os.path.join(wd, "cand.paf")
        cmd = [minimap2, "-cx", "splice", "-t", str(threads), "--secondary=no", genome, fa]
        with open(paf, "w") as out, open(os.path.join(wd, "minimap2.log"), "w") as err:
            rc = subprocess.call(cmd, stdout=out, stderr=err)
        if rc != 0:
            raise SystemExit("[syntheval] FATAL: minimap2 exited %d inside the decoy_species "
                             "screen (%s); the class cannot be screened and is NOT emitted "
                             "unscreened" % (rc, " ".join(cmd)))
        best = {}
        with open(paf) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 11:
                    continue
                q, nmatch, blen = f[0], int(f[9]), int(f[10])
                if blen <= 0:
                    continue
                if q not in best or nmatch > best[q][0]:
                    best[q] = (nmatch, nmatch / float(blen))
    hits = {q for q, (_n, ident) in best.items() if ident >= min_ident}
    kept = [t for t in cands if t.tid not in hits][:n_target]
    sys.stderr.write("[syntheval] species screen: %d windows drawn, %d with a target record "
                     "at any identity, %d rejected at >= %.2f identity, %d kept of %d "
                     "wanted (minimap2 -cx splice vs %s)\n"
                     % (len(cands), len(best), len(hits), min_ident, len(kept), n_target,
                        genome))
    return kept


def build_random(rng, n_target):
    out = []
    for i in range(n_target):
        L = rng.choice(LENGTHS)
        placed = random_chain(rng, L)
        t = Tx(f"random|{i:04d}", "synthetic_random", "+", placed)
        t.cls = "decoy_random"
        t.source = "random"
        t.scenario = "random_chain"
        t.canonical = False
        t.synth_seq = rand_seq(rng, sum(e - s + 1 for s, e in placed))
        assign_grid(rng, t)
        out.append(t)
    return out


def build_degraded(rng, txs, n_target):
    out = []
    cand = sorted((t for t in txs.values() if t.n_exons() >= 2),
                  key=lambda t: t.tid)
    rng.shuffle(cand)
    for i, base in enumerate(cand[:n_target]):
        t = Tx(f"degraded|{base.tid}", base.chrom, base.strand, list(base.exons))
        t.cls = "decoy_degraded"
        t.source = "human"
        t.scenario = "ref_transcript"
        t.canonical = True
        t.target_cov = rng.choice(COVERAGES_DEEP if (i % 3 == 0) else COVERAGES)
        t.integrity = "degraded"
        out.append(t)
    return out


def build_degraded_3p(rng, txs, n_target):
    out = []
    cand = sorted((t for t in txs.values() if t.n_exons() >= 2),
                  key=lambda t: t.tid)
    rng.shuffle(cand)
    for i, base in enumerate(cand[:n_target]):
        mode = "trunc3p_hard" if (i % 2 == 0) else "trunc3p_soft"
        t = Tx(f"degraded3p|{base.tid}", base.chrom, base.strand, list(base.exons))
        t.cls = "decoy_degraded_3p"
        t.source = "human"
        t.scenario = "ref_transcript_3p"
        t.canonical = True
        t.target_cov = rng.choice(COVERAGES if (i % 3 == 0) else COVERAGES_DEEP)
        t.integrity = "degraded"
        t.frag_mode = mode
        out.append(t)
    return out


def retain_introns(ex, retain_set):
    out = []
    cur_s, cur_e = ex[0]
    for i in range(1, len(ex)):
        if (i - 1) in retain_set:
            cur_e = ex[i][1]
        else:
            out.append((cur_s, cur_e))
            cur_s, cur_e = ex[i]
    out.append((cur_s, cur_e))
    return out


def build_splice_intermediate(rng, txs, chrom_len, n_target):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 4),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi:
        if len(out) >= n_target:
            break
        n_int = base.n_exons() - 1
        if n_int < 3:
            continue
        tx_order = list(range(n_int)) if base.strand == "+" \
            else list(range(n_int - 1, -1, -1))
        max_k = min(n_int - 1, 3)
        for k in range(1, max_k + 1):
            if len(out) >= n_target:
                break
            retain_set = set(tx_order[n_int - k:])
            new_ex = retain_introns(base.exons, retain_set)
            if len(new_ex) == base.n_exons() \
                    or not in_bounds(new_ex, base.chrom, chrom_len):
                continue
            t = Tx(f"intermediate|{base.tid}|k{k}", base.chrom, base.strand, new_ex)
            t.cls = "splice_intermediate"
            t.source = "human"
            t.scenario = f"cotx_intermediate_k{k}"
            t.canonical = True
            t.retained_introns = ",".join(str(i) for i in sorted(retain_set))
            assign_grid(rng, t)
            out.append(t)
        if len(out) < n_target:
            retain_set = {tx_order[0]}
            new_ex = retain_introns(base.exons, retain_set)
            if len(new_ex) != base.n_exons() \
                    and in_bounds(new_ex, base.chrom, chrom_len):
                t = Tx(f"intermediate|{base.tid}|detained",
                       base.chrom, base.strand, new_ex)
                t.cls = "splice_intermediate"
                t.source = "human"
                t.scenario = "detained_intron"
                t.canonical = True
                t.retained_introns = ",".join(str(i) for i in sorted(retain_set))
                assign_grid(rng, t)
                out.append(t)
    return out


COMPOSABLE = ["exon_skip", "intron_retention", "alt5", "alt3",
              "microexon", "microintron"]


def build_novels_combo(rng, txs, chrom_len, n_target):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 5),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi:
        if len(out) >= n_target:
            break
        names = list(COMPOSABLE)
        rng.shuffle(names)
        k = rng.choice([2, 2, 3])
        ex = list(base.exons)
        applied, canon = [], True
        for name in names:
            if len(applied) >= k:
                break
            new_ex, c = SPLICE[name](ex)
            if not new_ex or new_ex == ex \
                    or not in_bounds(new_ex, base.chrom, chrom_len):
                continue
            ex = new_ex
            applied.append(name)
            canon = canon and c
        if len(applied) < 2 or ex == base.exons:
            continue
        t = Tx(f"combo|{base.tid}|{'+'.join(applied)}", base.chrom, base.strand, ex)
        t.cls = "novel_isoform"
        t.source = "human"
        t.scenario = "combo:" + "+".join(applied)
        t.canonical = canon
        assign_grid(rng, t)
        out.append(t)
    return out


def build_fusion(rng, txs, chrom_len, n_target):
    pool = sorted((t for t in txs.values() if t.n_exons() >= 3),
                  key=lambda t: t.tid)
    rng.shuffle(pool)
    by_group = defaultdict(list)
    for t in pool:
        by_group[(t.chrom, t.strand)].append(t)
    groups = sorted(by_group)
    out = []
    k = 0
    while len(out) < n_target:
        served = False
        for chrom, strand in groups:
            genes = by_group[(chrom, strand)]
            i = 2 * k
            if i + 1 >= len(genes):
                continue
            served = True
            a, b = genes[i], genes[i + 1]
            a_end = max(e for _, e in a.exons)
            b_start = min(s for s, _ in b.exons)
            lo, hi = (a, b) if a_end < b_start else (b, a)
            up, dn = (lo, hi) if strand == "+" else (hi, lo)
            if strand == "+":
                ca = up.exons[: max(1, up.n_exons() // 2)]
                cb = dn.exons[dn.n_exons() // 2:]
            else:
                ca = up.exons[up.n_exons() // 2:]
                cb = dn.exons[: max(1, dn.n_exons() // 2)]
            ca_lo, ca_hi = min(s for s, _ in ca), max(e for _, e in ca)
            cb_lo, cb_hi = min(s for s, _ in cb), max(e for _, e in cb)
            if not (ca_hi < cb_lo or cb_hi < ca_lo):
                continue
            fex = sorted(ca + cb)
            if not in_bounds(fex, chrom, chrom_len):
                continue
            t = Tx(f"fusion|{up.tid}__{dn.tid}", chrom, strand, fex)
            t.cls = "fusion"
            t.source = "human"
            t.scenario = "gene_fusion"
            t.canonical = True
            assign_grid(rng, t)
            out.append(t)
            if len(out) >= n_target:
                break
        if not served:
            break
        k += 1
    return out


def build_antisense(rng, txs, chrom_len, n_target):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 2),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi[:n_target]:
        anti = "+" if base.strand == "-" else "-"
        ex = list(base.exons)
        if len(ex) >= 3 and rng.random() < 0.5:
            ex = ex[1:] if rng.random() < 0.5 else ex[:-1]
        if not in_bounds(ex, base.chrom, chrom_len):
            continue
        t = Tx(f"antisense|{base.tid}", base.chrom, anti, ex)
        t.cls = "antisense"
        t.source = "human"
        t.scenario = "antisense_overlap"
        t.canonical = True
        assign_grid(rng, t)
        out.append(t)
    return out


def build_circular(rng, txs, chrom_len, n_target):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 5),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi:
        if len(out) >= n_target:
            break
        n = base.n_exons()
        i = rng.randint(1, n - 4)
        j = rng.randint(i + 2, n - 2)
        ex = list(base.exons[i:j + 1])
        if len(ex) < 3 or not in_bounds(ex, base.chrom, chrom_len):
            continue
        t = Tx(f"circular|{base.tid}|e{i}-{j}", base.chrom, base.strand, ex)
        t.cls = "circular"
        t.source = "human"
        t.scenario = "backsplice"
        t.canonical = True
        t.retained_introns = f"bsj:{i}-{j}"
        assign_grid(rng, t)
        out.append(t)
    return out


def build_nearmiss(rng, txs, chrom_len, n_target):
    multi = sorted((t for t in txs.values() if t.n_exons() >= 3),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi[:n_target]:
        ex = [list(p) for p in base.exons]
        i = rng.randint(1, len(ex) - 1)
        wob = rng.choice([-8, -5, -3, -2, 2, 3, 5, 8])
        ns = ex[i][0] + wob
        if ns <= ex[i - 1][1] + 1 or ns >= ex[i][1] - 20:
            continue
        ex[i][0] = ns
        placed = [tuple(p) for p in ex]
        if not in_bounds(placed, base.chrom, chrom_len):
            continue
        t = Tx(f"nearmiss|{base.tid}|j{i}{'+' if wob > 0 else ''}{wob}",
               base.chrom, base.strand, placed)
        t.cls = "decoy_nearmiss"
        t.source = "human"
        t.scenario = "junction_wobble"
        t.canonical = False
        assign_grid(rng, t)
        out.append(t)
    return out


def build_partial_ortholog(rng, txs, chrom_len, genome, n_target):
    cand = sorted((t for t in txs.values() if 2 <= t.n_exons() <= 6),
                  key=lambda t: t.tid)
    rng.shuffle(cand)
    out = []
    for base in cand[:n_target]:
        seq = "".join(faidx(genome, base.chrom, s, e) for s, e in base.exons)
        if base.strand == "-":
            seq = revcomp(seq)
        div = rng.choice([0.10, 0.15, 0.20])
        b = list(seq)
        for idx in range(len(b)):
            if b[idx] in "ACGT" and rng.random() < div:
                b[idx] = rng.choice([x for x in "ACGT" if x != b[idx]])
        t = Tx(f"portho|{base.tid}", base.chrom, base.strand, list(base.exons))
        t.cls = "decoy_partial_ortholog"
        t.source = "human"
        t.scenario = f"diverged_{int(div * 100)}pct"
        t.canonical = True
        t.synth_seq = "".join(b)
        assign_grid(rng, t)
        out.append(t)
    return out


def build_chimera(rng, txs, chrom_len, genome, n_target):
    pool = sorted((t for t in txs.values() if t.n_exons() >= 2),
                  key=lambda t: t.tid)
    rng.shuffle(pool)
    out = []
    for i in range(0, len(pool) - 1, 2):
        if len(out) >= n_target:
            break
        a, b = pool[i], pool[i + 1]
        sa = faidx(genome, a.chrom, a.exons[0][0], a.exons[0][1])
        sb = faidx(genome, b.chrom, b.exons[-1][0], b.exons[-1][1])
        if len(sa) < 60 or len(sb) < 60:
            continue
        cut_a = rng.randint(30, len(sa) - 10)
        cut_b = rng.randint(10, len(sb) - 30)
        seq = sa[:cut_a] + sb[cut_b:]
        L = len(seq)
        placed = [(a.exons[0][0], a.exons[0][0] + L - 1)]
        if not in_bounds(placed, a.chrom, chrom_len):
            continue
        t = Tx(f"chimera|{a.tid}__{b.tid}", a.chrom, "+", placed)
        t.cls = "decoy_chimera"
        t.source = "human"
        t.scenario = "cross_locus_midexon"
        t.canonical = False
        t.synth_seq = seq
        assign_grid(rng, t)
        out.append(t)
    return out


def _span_contained_index(txs):
    idx = defaultdict(list)
    for t in sorted(txs.values(), key=lambda x: x.tid):
        lo = min(s for s, _ in t.exons)
        hi = max(e for _, e in t.exons)
        idx[(t.chrom, t.strand)].append((lo, hi))
    for k in idx:
        idx[k].sort()
    return idx


def build_premrna(rng, txs, chrom_len, n_target, max_span, span_idx):
    if n_target <= 0:
        return []
    cand = sorted((t for t in txs.values() if t.n_exons() >= 3),
                  key=lambda t: t.tid)
    rng.shuffle(cand)
    out = []
    for base in cand:
        if len(out) >= n_target:
            break
        lo = min(s for s, _ in base.exons)
        hi = max(e for _, e in base.exons)
        if hi - lo + 1 > max_span:
            continue
        maximal = True
        for olo, ohi in span_idx.get((base.chrom, base.strand), ()):
            if ohi < lo or olo > hi:
                continue
            if olo < lo or ohi > hi:
                maximal = False
                break
        if not maximal:
            continue
        n_int = base.n_exons() - 1
        new_ex = retain_introns(base.exons, set(range(n_int)))
        if len(new_ex) != 1 or not in_bounds(new_ex, base.chrom, chrom_len):
            continue
        t = Tx(f"premrna|{base.tid}", base.chrom, base.strand, new_ex)
        t.cls = "premrna"
        t.source = "human"
        t.scenario = "unspliced_full"
        t.canonical = True
        t.retained_introns = f"all:{n_int}"
        t.target_cov = rng.choice(COVERAGES)
        t.integrity = "clean"
        out.append(t)
    return out


def build_scattered_intermediate(rng, txs, chrom_len, n_target):
    if n_target <= 0:
        return []
    cand = sorted((t for t in txs.values() if t.n_exons() >= 5),
                  key=lambda t: t.tid)
    rng.shuffle(cand)
    out = []
    for base in cand:
        if len(out) >= n_target:
            break
        n_int = base.n_exons() - 1
        if n_int < 4:
            continue
        i = rng.randint(0, n_int - 3)
        j = rng.randint(i + 2, n_int - 1)
        retain_set = {i, j}
        new_ex = retain_introns(base.exons, retain_set)
        if len(new_ex) == base.n_exons() or len(new_ex) < 2 \
                or not in_bounds(new_ex, base.chrom, chrom_len):
            continue
        t = Tx(f"scattered|{base.tid}|i{i}j{j}", base.chrom, base.strand, new_ex)
        t.cls = "splice_intermediate"
        t.source = "human"
        t.scenario = "scattered_retention"
        t.canonical = True
        t.retained_introns = ",".join(str(x) for x in sorted(retain_set))
        assign_grid(rng, t)
        out.append(t)
    return out


def build_circular_wrap(rng, txs, chrom_len, n_target, min_tail):
    if n_target <= 0:
        return []
    multi = sorted((t for t in txs.values() if t.n_exons() >= 5),
                   key=lambda t: t.tid)
    rng.shuffle(multi)
    out = []
    for base in multi:
        if len(out) >= n_target:
            break
        n = base.n_exons()
        i = rng.randint(1, n - 4)
        j = rng.randint(i + 2, n - 2)
        ex = list(base.exons[i:j + 1])
        if len(ex) < 3 or not in_bounds(ex, base.chrom, chrom_len):
            continue
        t = Tx(f"circwrap|{base.tid}|e{i}-{j}", base.chrom, base.strand, ex)
        lens = t.exon_lengths_tx_order()
        total = sum(lens)
        m, tail = 0, 0
        for idx, L in enumerate(lens[:-1]):
            tail += L
            if tail >= min_tail:
                m = idx + 1
                break
        if m == 0 or tail * 2 > total:
            continue
        t.cls = "circular_wrap"
        t.source = "human"
        t.scenario = "backsplice_wrap"
        t.canonical = True
        t.rotate_exon = m
        t.retained_introns = f"bsjwrap:{i}-{j}@{m}"
        assign_grid(rng, t)
        out.append(t)
    return out


TRANS_TRIES = 8


def warn_short(cls, out, n_target, cause=None):
    if n_target > 0 and len(out) < n_target:
        sys.stderr.write(
            f"[syntheval] SHORT: {cls} emitted {len(out)} of {n_target} requested rows. "
            "Every proportion reported for this class is over the SMALLER denominator. "
            + (cause or "Cause is usually the micro-homology filter exhausting TRANS_TRIES "
                        "on an annotation with fewer usable contig pairs than GRCh38.")
            + "\n")
    return out


def ordered_contig_pairs(contigs, by_chrom):
    n = len(contigs)
    orders = []
    for d in range(1, n // 2 + 1):
        for xi in range(n):
            if 2 * d == n and xi >= n // 2:
                continue
            cx, cy = contigs[xi], contigs[(xi + d) % n]
            orders.append((by_chrom[cx], by_chrom[cy], cx, cy))
            orders.append((by_chrom[cy], by_chrom[cx], cy, cx))
    return orders


def build_fusion_trans(rng, txs, chrom_len, genome, n_target):
    if n_target <= 0:
        return []
    pool = sorted((t for t in txs.values()
                   if t.n_exons() >= 3 and t.strand == "+"),
                  key=lambda t: t.tid)
    rng.shuffle(pool)
    by_chrom = defaultdict(list)
    for t in pool:
        by_chrom[t.chrom].append(t)
    contigs = sorted(by_chrom)
    if len(contigs) < 2:
        sys.stderr.write(
            "[syntheval] WARNING: fusion_trans requested but the annotation spans "
            f"only {len(contigs)} contig(s); the class needs >= 2 and emits 0 rows. "
            "A number on this class measures the collection, not a tool.\n")
        return []
    out = []
    orders = ordered_contig_pairs(contigs, by_chrom)
    depth = max(len(d) for d, _acc, _cd, _ca in orders)
    for k in range(depth):
        for q in range(0, len(orders), 2):
            if len(out) >= n_target:
                return out
            got = []
            for donor, acceptor, cd, ca_ in (orders[q], orders[q + 1]):
                pick = None
                for r in range(TRANS_TRIES):
                    j = k + q + r
                    a = donor[j % len(donor)]
                    b = acceptor[j % len(acceptor)]
                    ex_a = a.exons[: max(1, a.n_exons() // 2)]
                    ex_b = b.exons[b.n_exons() // 2:]
                    if not ex_a or not ex_b:
                        continue
                    if not in_bounds(ex_a, cd, chrom_len) or \
                       not in_bounds(ex_b, ca_, chrom_len):
                        continue
                    donor_end = max(e for _, e in ex_a)
                    acc_start = min(s for s, _ in ex_b)
                    if acc_start < 2 or donor_end + 1 > chrom_len.get(cd, 0):
                        continue
                    if faidx(genome, cd, donor_end, donor_end) == \
                       faidx(genome, ca_, acc_start - 1, acc_start - 1):
                        continue
                    if faidx(genome, cd, donor_end + 1, donor_end + 1) == \
                       faidx(genome, ca_, acc_start, acc_start):
                        continue
                    pick = (a, b, ex_a, ex_b, cd, ca_, donor_end, acc_start)
                    break
                if pick is None:
                    break
                got.append(pick)
            if len(got) != 2:
                continue
            for a, b, ex_a, ex_b, cd, ca_, donor_end, acc_start in got:
                t = Tx(f"fustrans|{a.tid}__{b.tid}", cd, "+", ex_a)
                t.mate_chrom = ca_
                t.mate_strand = "+"
                t.mate_exons = sorted(ex_b)
                t.cls = "fusion_trans"
                t.source = "human"
                t.scenario = "fusion_trans_contig"
                t.canonical = True
                t.retained_introns = f"transchrom:{cd}@{donor_end}->{ca_}@{acc_start}"
                assign_grid(rng, t)
                out.append(t)
                if len(out) >= n_target:
                    return out
    return warn_short("fusion_trans", out, n_target)


def build_chimera_trans(rng, txs, chrom_len, genome, n_target, min_offset):
    if n_target <= 0:
        return []
    pool = sorted((t for t in txs.values()
                   if t.n_exons() >= 3 and t.strand == "+"),
                  key=lambda t: t.tid)
    rng.shuffle(pool)
    by_chrom = defaultdict(list)
    for t in pool:
        by_chrom[t.chrom].append(t)
    contigs = sorted(by_chrom)
    if len(contigs) < 2:
        sys.stderr.write(
            "[syntheval] WARNING: chimera_trans requested but the annotation spans "
            f"only {len(contigs)} contig(s); the class needs >= 2 and emits 0 rows. "
            "Precision on a planted cross-contig decoy cannot be measured on this "
            "collection.\n")
        return []
    out = []
    orders = ordered_contig_pairs(contigs, by_chrom)
    depth = max(len(d) for d, _acc, _cd, _ca in orders)
    span = 2 * min_offset + 1
    for k in range(depth):
        for q in range(0, len(orders), 2):
            if len(out) >= n_target:
                return out
            got = []
            for donor, acceptor, cd, ca_ in (orders[q], orders[q + 1]):
                pick = None
                for r in range(TRANS_TRIES):
                    j = k + q + r
                    a = donor[j % len(donor)]
                    b = acceptor[j % len(acceptor)]
                    ex_a = a.exons[: max(1, a.n_exons() // 2)]
                    ex_b = b.exons[b.n_exons() // 2:]
                    if not ex_a or not ex_b:
                        continue
                    ds, de = ex_a[-1]
                    as_, ae = ex_b[0]
                    if de - ds + 1 < span or ae - as_ + 1 < span:
                        continue
                    donor_end = rng.randint(ds + min_offset, de - min_offset)
                    acc_start = rng.randint(as_ + min_offset, ae - min_offset)
                    ex_a = ex_a[:-1] + [(ds, donor_end)]
                    ex_b = [(acc_start, ae)] + ex_b[1:]
                    if not in_bounds(ex_a, cd, chrom_len) or \
                       not in_bounds(ex_b, ca_, chrom_len):
                        continue
                    if acc_start < 2 or donor_end + 1 > chrom_len.get(cd, 0):
                        continue
                    if faidx(genome, cd, donor_end, donor_end) == \
                       faidx(genome, ca_, acc_start - 1, acc_start - 1):
                        continue
                    if faidx(genome, cd, donor_end + 1, donor_end + 1) == \
                       faidx(genome, ca_, acc_start, acc_start):
                        continue
                    pick = (a, b, ex_a, ex_b, cd, ca_, donor_end, acc_start)
                    break
                if pick is None:
                    break
                got.append(pick)
            if len(got) != 2:
                continue
            for a, b, ex_a, ex_b, cd, ca_, donor_end, acc_start in got:
                t = Tx(f"chimtrans|{a.tid}__{b.tid}", cd, "+", ex_a)
                t.mate_chrom = ca_
                t.mate_strand = "+"
                t.mate_exons = sorted(ex_b)
                t.cls = "decoy_chimera_trans"
                t.source = "human"
                t.scenario = "chimera_trans_contig"
                t.canonical = False
                t.retained_introns = f"transchrom:{cd}@{donor_end}->{ca_}@{acc_start}"
                assign_grid(rng, t)
                out.append(t)
                if len(out) >= n_target:
                    return out
    return warn_short("decoy_chimera_trans", out, n_target)


MINTIE_MIN_EXONS = 3
MINTIE_INDEL = (7, 49)
MINTIE_BLOCK = (30, 199)
MINTIE_PAD = 10
MINTIE_DECOY_INDEL = (3, 6)
MINTIE_DECOY_WOBBLE = (1, 2)
MINTIE_UNP_TRIES = 50
MINTIE_SHORT_CAUSE = ("Cause: the shared gene pool ran dry (read the `mintie pool` lines: "
                      "every class after the dry point reports 0), or every remaining gene "
                      "failed this class's constraints (an exon-free window, an unannotated "
                      "junction, an intron under --mintie-ri-max-intron).")
NE_FLANK_SHIFTS = [0] + [s for k in range(1, 31) for s in (k, -k)]


MINTIE_POSITIVE = ("fus_canonical", "fus_ee", "fus_ne", "fus_ins", "fus_unpartnered",
                   "tsv_del", "tsv_ins", "tsv_itd", "tsv_ptd", "tsv_inv",
                   "nsv_ee", "nsv_ne", "nsv_ri", "nsv_te", "nsv_us")
MINTIE_DECOY = ("decoy_tsv_del", "decoy_tsv_ins", "decoy_tsv_itd",
                "decoy_nsv_ee", "decoy_nsv_te")


def faidx_regions(genome, regions):
    if not regions:
        return {}
    out = subprocess.run(["samtools", "faidx", genome] + list(regions),
                         capture_output=True, text=True, check=True).stdout
    seqs, name, buf = {}, None, []
    for line in out.splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def _merge_intervals(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]:
                out[-1] = (out[-1][0], e)
        else:
            out.append((s, e))
    return out


def _overlaps_any(merged, lo, hi):
    i = bisect.bisect_right(merged, (hi, float("inf"))) - 1
    return i >= 0 and merged[i][1] >= lo


def _tx_order(t):
    ex = list(t.exons)
    return ex[::-1] if t.strand == "-" else ex


def _tx3(exon, strand):
    return exon[1] if strand == "+" else exon[0]


def _tx5(exon, strand):
    return exon[0] if strand == "+" else exon[1]


def _gpos(exon, strand, off):
    return exon[0] + off if strand == "+" else exon[1] - off


def _ginterval(exon, strand, off, length):
    a = _gpos(exon, strand, off)
    b = _gpos(exon, strand, off + length - 1)
    return (min(a, b), max(a, b))


def _downstream(exon, strand, gap, length):
    s, e = exon
    if strand == "+":
        return (e + gap + 1, e + gap + length)
    return (s - gap - length, s - gap - 1)


def _vstr(pairs):
    return ";".join("%s=%s" % (k, v) for k, v in pairs)


def parse_variant(s):
    out = {}
    for part in (s or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


class MintieCtx:
    def __init__(self, txs, gene_index, chrom_len, genome, min_exons):
        self.txs = txs
        self.chrom_len = chrom_len
        self.genome = genome
        self.gene = gene_index["gene"]
        self.tx_gene = gene_index["tx_gene"]
        self.gene_txs = defaultdict(list)
        for tid in sorted(txs):
            t = txs[tid]
            if t.n_exons() >= min_exons and t.chrom in chrom_len:
                g = self.tx_gene.get(tid, "")
                if g and g in self.gene:
                    self.gene_txs[g].append(t)
        ex_by_chrom, gn_by_chrom = defaultdict(list), defaultdict(list)
        for t in txs.values():
            ex_by_chrom[t.chrom].extend(t.exons)
        for gid in sorted(self.gene):
            c, _s, lo, hi = self.gene[gid]
            gn_by_chrom[c].append((lo, hi, gid))
        self.exons_by_chrom = {c: _merge_intervals(l) for c, l in ex_by_chrom.items()}
        self.genes_by_chrom = {c: _merge_intervals([(lo, hi) for lo, hi, _ in l])
                               for c, l in gn_by_chrom.items()}
        over = set()
        for c, lst in gn_by_chrom.items():
            lst.sort()
            cur_hi, cur_g = -1, None
            for lo, hi, gid in lst:
                if lo <= cur_hi:
                    over.add(gid)
                    over.add(cur_g)
                if hi > cur_hi:
                    cur_hi, cur_g = hi, gid
        self.overlapping = over
        self.eligible = sorted(g for g in self.gene_txs if g not in over)
        self.junctions, self.boundaries = set(), set()
        for t in txs.values():
            for s, e in t.exons:
                self.boundaries.add((t.chrom, s))
                self.boundaries.add((t.chrom, e))
            for a, b in zip(t.exons, t.exons[1:]):
                self.junctions.add((t.chrom, a[1], b[0]))
        self.pool, self.pool_i = [], 0

    def shuffle_pool(self, rng, used):
        self.pool = [g for g in self.eligible if g not in used]
        rng.shuffle(self.pool)
        self.pool_i = 0

    def next_gene(self):
        if self.pool_i >= len(self.pool):
            return None
        g = self.pool[self.pool_i]
        self.pool_i += 1
        return g

    def exons_free(self, chrom, lo, hi):
        return lo >= 1 and hi <= self.chrom_len.get(chrom, 0) and \
            not _overlaps_any(self.exons_by_chrom.get(chrom, []), lo, hi)

    def genes_free(self, chrom, lo, hi):
        return not _overlaps_any(self.genes_by_chrom.get(chrom, []), lo, hi)

    def junction_annotated(self, chrom, a, b):
        return (chrom, min(a, b), max(a, b)) in self.junctions

    def boundary_annotated(self, chrom, pos):
        return (chrom, pos) in self.boundaries

    def locus(self, gid):
        c, _s, lo, hi = self.gene[gid]
        return "%s:%d-%d" % (c, lo, hi)

    def seq(self, chrom, lo, hi):
        if lo < 1 or hi > self.chrom_len.get(chrom, 0) or hi < lo:
            return None
        return faidx(self.genome, chrom, lo, hi)

    def exon_seqs(self, t):
        regions = ["%s:%d-%d" % (t.chrom, s, e) for s, e in t.exons]
        d = faidx_regions(self.genome, regions)
        seqs = [d[r] for r in regions]
        if t.strand == "-":
            seqs = [revcomp(x) for x in reversed(seqs)]
        return seqs


def stamp_genes(corpus, tx_gene):
    used = set()
    for t in corpus:
        if t.gene:
            used.add(t.gene)
            if t.mate_gene:
                used.add(t.mate_gene)
            continue
        parts = t.tid.split("|")
        if len(parts) < 2:
            continue
        base = parts[1].split("__")
        g = [tx_gene.get(b.split(".dup")[0], "") for b in base]
        if g and g[0]:
            t.gene = g[0]
            used.add(g[0])
        if len(g) > 1 and g[1]:
            t.mate_gene = g[1]
            used.add(g[1])
    return used


def _assign_mintie_grid(rng, t, cov):
    assign_grid(rng, t)
    if cov > 0:
        t.target_cov = cov
    return t


def _pick_exon_with_room(rng, lens, need):
    k = rng.randrange(len(lens))
    for i in [k] + [i for i in range(len(lens)) if i != k]:
        if lens[i] >= need:
            return i
    return None


def _ne_search(ctx, chrom, strand, anchor, gap, size):
    win_lo, win_hi = _downstream(anchor, strand, 0, 2 * (MINTIE_BLOCK[1] + 1))
    if not ctx.exons_free(chrom, win_lo, win_hi):
        return None
    w = ctx.seq(chrom, win_lo - 2, win_hi + 2)
    if w is None:
        return None

    def base(p):
        return w[p - (win_lo - 2)]

    def acc_ok(p5):
        if strand == "+":
            return base(p5 - 2) + base(p5 - 1) == "AG"
        return revcomp(base(p5 + 1) + base(p5 + 2)) == "AG"

    def don_ok(p3):
        if strand == "+":
            return base(p3 + 1) + base(p3 + 2) == "GT"
        return revcomp(base(p3 - 2) + base(p3 - 1)) == "GT"
    for sh in NE_FLANK_SHIFTS:
        g = gap + sh
        if g < MINTIE_BLOCK[0] or g > MINTIE_BLOCK[1]:
            continue
        p5 = _tx3(anchor, strand) + (g + 1 if strand == "+" else -(g + 1))
        if not (win_lo <= p5 <= win_hi) or ctx.boundary_annotated(chrom, p5) \
                or not acc_ok(p5):
            continue
        for sh2 in NE_FLANK_SHIFTS:
            s = size + sh2
            if s < MINTIE_BLOCK[0] or s > MINTIE_BLOCK[1]:
                continue
            p3 = p5 + (s - 1 if strand == "+" else -(s - 1))
            lo, hi = min(p5, p3), max(p5, p3)
            if lo < win_lo or hi > win_hi or ctx.boundary_annotated(chrom, p3) \
                    or not don_ok(p3):
                continue
            if "N" in "".join(base(p) for p in range(lo, hi + 1)):
                continue
            return (lo, hi), g, s, "AG|GT"
    return None


def _ext_search(ctx, chrom, strand, anchor, size):
    win_lo, win_hi = _downstream(anchor, strand, 0, MINTIE_BLOCK[1] + 1)
    if not ctx.exons_free(chrom, win_lo, win_hi):
        return None
    lo, hi = _downstream(anchor, strand, 0, size)
    s = ctx.seq(chrom, lo, hi)
    if s is None or "N" in s:
        return None
    new_end = hi if strand == "+" else lo
    if ctx.boundary_annotated(chrom, new_end):
        return None
    return (lo, hi)


def build_tsv_indel(rng, ctx, n_target, kind, cls, size_range, cov):
    if n_target <= 0:
        return []
    lo_s, hi_s = size_range
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        base = ctx.gene_txs[gid][0]
        ex = _tx_order(base)
        lens = [e - s + 1 for s, e in ex]
        need = 2 * MINTIE_PAD if kind == "INS" else lo_s + 2 * MINTIE_PAD
        k = _pick_exon_with_room(rng, lens, need)
        if k is None:
            continue
        L = lens[k]
        if kind == "INS":
            size = rng.randint(lo_s, hi_s)
            pos = rng.randint(MINTIE_PAD, L - MINTIE_PAD)
        else:
            size = rng.randint(lo_s, min(hi_s, L - 2 * MINTIE_PAD))
            pos = rng.randint(MINTIE_PAD, L - size - MINTIE_PAD)
        strand, chrom = base.strand, base.chrom
        exon = ex[k]
        pairs = [("type", kind), ("size", size)]
        chain = list(base.exons)
        synth = None
        if kind == "DEL":
            glo, ghi = _ginterval(exon, strand, pos, size)
            left = (exon[0], glo - 1)
            right = (ghi + 1, exon[1])
            chain = sorted([x for x in base.exons if x != exon] + [left, right])
            pairs += [("del", "%s:%d-%d" % (chrom, glo, ghi)),
                      ("bp", "%s:%d->%s:%d" % (chrom, glo - 1, chrom, ghi + 1))]
        else:
            seqs = ctx.exon_seqs(base)
            if kind == "INS":
                ins = rand_seq(rng, size)
                seqs[k] = seqs[k][:pos] + ins + seqs[k][pos:]
                a = _gpos(exon, strand, pos - 1)
                b = _gpos(exon, strand, pos)
                pairs += [("seq", ins),
                          ("bp", "%s:%d->%s:%d" % (chrom, min(a, b), chrom, max(a, b)))]
            else:
                seg = seqs[k][pos:pos + size]
                seqs[k] = seqs[k][:pos] + seg + seqs[k][pos:]
                glo, ghi = _ginterval(exon, strand, pos, size)
                pairs += [("dup", "%s:%d-%d" % (chrom, glo, ghi)),
                          ("bp", "%s:%d->%s:%d" % (chrom, _tx3((glo, ghi), strand),
                                                   chrom, _tx5((glo, ghi), strand)))]
            synth = "".join(seqs)
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        pairs += [("exon", k + 1), ("tx", base.tid), ("gene", gid), ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d" % (cls.replace("_", ""), base.tid, k + 1), chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_%s" % kind if not cls.startswith("decoy_") else "nearmiss_%s" % kind
        t.canonical = kind != "DEL"
        t.synth_seq = synth
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_tsv_block(rng, ctx, n_target, kind, cls, max_exons, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        base = ctx.gene_txs[gid][0]
        ex = _tx_order(base)
        n = len(ex)
        k_dup = rng.randint(1, min(max_exons, n - 1))
        i = rng.randint(0, n - k_dup - 1)
        strand, chrom = base.strand, base.chrom
        seqs = ctx.exon_seqs(base)
        block = ex[i:i + k_dup]
        blo = min(s for s, _ in block)
        bhi = max(e for _, e in block)
        pairs = [("type", kind), ("exons", "%d-%d" % (i + 1, i + k_dup)),
                 ("n_exons", k_dup), ("size", sum(e - s + 1 for s, e in block))]
        if kind == "PTD":
            seqs = seqs[:i + k_dup] + seqs[i:i + k_dup] + seqs[i + k_dup:]
            pairs += [("dup", "%s:%d-%d" % (chrom, blo, bhi)),
                      ("bp", "%s:%d->%s:%d" % (chrom, _tx3(block[-1], strand),
                                               chrom, _tx5(block[0], strand)))]
        else:
            inv = revcomp("".join(seqs[i:i + k_dup]))
            seqs = seqs[:i] + [inv] + seqs[i + k_dup:]
            pairs += [("inv", "%s:%d-%d" % (chrom, blo, bhi))]
            if i > 0:
                pairs.append(("bp", "%s:%d->%s:%d" % (chrom, _tx3(ex[i - 1], strand),
                                                     chrom, _tx3(block[-1], strand))))
            pairs.append(("bp2", "%s:%d->%s:%d" % (chrom, _tx5(block[0], strand),
                                                  chrom, _tx5(ex[i + k_dup], strand))))
        pairs += [("tx", base.tid), ("gene", gid), ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d-%d" % (cls.replace("_", ""), base.tid, i + 1, i + k_dup),
               chrom, strand, list(base.exons))
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_%s" % kind
        t.canonical = True
        t.synth_seq = "".join(seqs)
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def _mintie_exon_order(rng, n):
    idx = list(range(n - 1))
    rng.shuffle(idx)
    return idx


def build_nsv_ee(rng, ctx, n_target, cls, size_range, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        placed = None
        for base in ctx.gene_txs[gid]:
            ex = _tx_order(base)
            for k in _mintie_exon_order(rng, len(ex)):
                size = rng.randint(*size_range)
                ext = _ext_search(ctx, base.chrom, base.strand, ex[k], size)
                if ext is not None:
                    placed = (base, k, size, ext)
                    break
            if placed:
                break
        if not placed:
            continue
        base, k, size, (lo, hi) = placed
        strand, chrom = base.strand, base.chrom
        ex = _tx_order(base)
        exon, nxt = ex[k], ex[k + 1]
        new_exon = (exon[0], hi) if strand == "+" else (lo, exon[1])
        chain = sorted([x for x in base.exons if x != exon] + [new_exon])
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        pairs = [("type", "EE"), ("size", size), ("ext", "%s:%d-%d" % (chrom, lo, hi)),
                 ("bp", "%s:%d->%s:%d" % (chrom, _tx3(new_exon, strand),
                                          chrom, _tx5(nxt, strand))),
                 ("exon", k + 1), ("tx", base.tid), ("gene", gid),
                 ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d" % (cls.replace("_", ""), base.tid, k + 1), chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_EE" if not cls.startswith("decoy_") else "nearmiss_EE"
        t.canonical = False
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_nsv_ne(rng, ctx, n_target, cls, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        placed = None
        for base in ctx.gene_txs[gid]:
            ex = _tx_order(base)
            for k in _mintie_exon_order(rng, len(ex)):
                gap = rng.randint(*MINTIE_BLOCK)
                size = rng.randint(*MINTIE_BLOCK)
                hit = _ne_search(ctx, base.chrom, base.strand, ex[k], gap, size)
                if hit is not None:
                    placed = (base, k, size, hit)
                    break
            if placed:
                break
        if not placed:
            continue
        base, k, _drawn, ((lo, hi), gap, size, flanks) = placed
        strand, chrom = base.strand, base.chrom
        chain = sorted(list(base.exons) + [(lo, hi)])
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        ex = _tx_order(base)
        pairs = [("type", "NE"), ("size", size), ("gap", gap),
                 ("ne", "%s:%d-%d" % (chrom, lo, hi)), ("flanks", flanks),
                 ("bp", "%s:%d->%s:%d" % (chrom, _tx3(ex[k], strand),
                                          chrom, _tx5((lo, hi), strand))),
                 ("bp2", "%s:%d->%s:%d" % (chrom, _tx3((lo, hi), strand),
                                           chrom, _tx5(ex[k + 1], strand))),
                 ("after_exon", k + 1), ("tx", base.tid), ("gene", gid),
                 ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d" % (cls.replace("_", ""), base.tid, k + 1), chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_NE"
        t.canonical = True
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_nsv_ri(rng, ctx, n_target, cls, max_intron, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        placed = None
        for base in ctx.gene_txs[gid]:
            ex = _tx_order(base)
            for k in _mintie_exon_order(rng, len(ex)):
                a, b = ex[k], ex[k + 1]
                lo, hi = (a[1] + 1, b[0] - 1) if base.strand == "+" else (b[1] + 1, a[0] - 1)
                if hi < lo or hi - lo + 1 > max_intron:
                    continue
                if not ctx.exons_free(base.chrom, lo, hi):
                    continue
                s = ctx.seq(base.chrom, lo, hi)
                if s is None or "N" in s:
                    continue
                placed = (base, k, lo, hi)
                break
            if placed:
                break
        if not placed:
            continue
        base, k, lo, hi = placed
        strand, chrom = base.strand, base.chrom
        ex = _tx_order(base)
        a, b = ex[k], ex[k + 1]
        merged = (min(a[0], b[0]), max(a[1], b[1]))
        chain = sorted([x for x in base.exons if x not in (a, b)] + [merged])
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        gidx = sorted(base.exons).index(min(a, b))
        pairs = [("type", "RI"), ("size", hi - lo + 1),
                 ("intron", "%s:%d-%d" % (chrom, lo, hi)),
                 ("exons", "%d-%d" % (k + 1, k + 2)), ("tx", base.tid),
                 ("gene", gid), ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|i%d" % (cls.replace("_", ""), base.tid, gidx), chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_RI"
        t.canonical = True
        t.retained_introns = str(gidx)
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_nsv_te(rng, ctx, n_target, cls, size_range, cov):
    if n_target <= 0:
        return []
    lo_s, hi_s = size_range
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        base = ctx.gene_txs[gid][0]
        ex = _tx_order(base)
        strand, chrom = base.strand, base.chrom
        lens = [e - s + 1 for s, e in ex]
        ks = list(range(len(ex) - 1))
        rng.shuffle(ks)
        placed = None
        for k in ks:
            need = lo_s + MINTIE_PAD + 1
            if lens[k] < need or lens[k + 1] < need:
                continue
            t1 = rng.randint(lo_s, min(hi_s, lens[k] - MINTIE_PAD - 1))
            t2 = rng.randint(lo_s, min(hi_s, lens[k + 1] - MINTIE_PAD - 1))
            a, b = ex[k], ex[k + 1]
            if strand == "+":
                na, nb = (a[0], a[1] - t1), (b[0] + t2, b[1])
                cut_a, cut_b = (a[1] - t1 + 1, a[1]), (b[0], b[0] + t2 - 1)
            else:
                na, nb = (a[0] + t1, a[1]), (b[0], b[1] - t2)
                cut_a, cut_b = (a[0], a[0] + t1 - 1), (b[1] - t2 + 1, b[1])
            if ctx.boundary_annotated(chrom, _tx3(na, strand)) or \
               ctx.boundary_annotated(chrom, _tx5(nb, strand)):
                continue
            placed = (k, t1, t2, a, b, na, nb, cut_a, cut_b)
            break
        if not placed:
            continue
        k, t1, t2, a, b, na, nb, cut_a, cut_b = placed
        chain = sorted([x for x in base.exons if x not in (a, b)] + [na, nb])
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        pairs = [("type", "NEJ"), ("size", "%d|%d" % (t1, t2)),
                 ("trunc", "%s:%d-%d|%d-%d" % (chrom, cut_a[0], cut_a[1], cut_b[0], cut_b[1])),
                 ("bp", "%s:%d->%s:%d" % (chrom, _tx3(na, strand), chrom, _tx5(nb, strand))),
                 ("exons", "%d-%d" % (k + 1, k + 2)), ("tx", base.tid), ("gene", gid),
                 ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d-%d" % (cls.replace("_", ""), base.tid, k + 1, k + 2),
               chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_NEJ" if not cls.startswith("decoy_") else "nearmiss_NEJ"
        t.canonical = False
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_nsv_us(rng, ctx, n_target, cls, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        gid = ctx.next_gene()
        if gid is None:
            break
        placed = None
        for base in ctx.gene_txs[gid]:
            ex = _tx_order(base)
            n = len(ex)
            pairs_ij = [(i, j) for i in range(n) for j in range(i + 1, n)]
            rng.shuffle(pairs_ij)
            for i, j in pairs_ij:
                if j < i + 2:
                    continue
                d, a = _tx3(ex[i], base.strand), _tx5(ex[j], base.strand)
                if ctx.junction_annotated(base.chrom, d, a):
                    continue
                placed = (base, i, j)
                break
            if placed:
                break
        if not placed:
            continue
        base, i, j = placed
        strand, chrom = base.strand, base.chrom
        ex = _tx_order(base)
        keep = ex[:i + 1] + ex[j:]
        skipped = ex[i + 1:j]
        chain = sorted(keep)
        if not in_bounds(chain, chrom, ctx.chrom_len):
            continue
        slo = min(s for s, _ in skipped)
        shi = max(e for _, e in skipped)
        pairs = [("type", "US"), ("n_skipped", j - i - 1),
                 ("skip", "%s:%d-%d" % (chrom, slo, shi)),
                 ("bp", "%s:%d->%s:%d" % (chrom, _tx3(ex[i], strand), chrom, _tx5(ex[j], strand))),
                 ("exons", "%d-%d" % (i + 2, j)), ("tx", base.tid), ("gene", gid),
                 ("locus", ctx.locus(gid))]
        t = Tx("%s|%s|e%d-%d" % (cls.replace("_", ""), base.tid, i + 1, j + 1),
               chrom, strand, chain)
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_US"
        t.canonical = True
        t.gene = gid
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_mintie_fusion(rng, ctx, n_target, form, cls, fx, cov):
    if n_target <= 0:
        return []
    out = []
    while len(out) < n_target:
        ga = ctx.next_gene()
        if ga is None:
            break
        ta = ctx.gene_txs[ga][0]
        exa = _tx_order(ta)
        part1 = list(exa[:fx])
        sa, ca = ta.strand, ta.chrom
        pairs = [("type", form)]
        extra_exon, insert = None, ""
        if form == "FUS_EE":
            size = rng.randint(*MINTIE_BLOCK)
            ext = _ext_search(ctx, ca, sa, part1[-1], size)
            if ext is None:
                continue
            lo, hi = ext
            last = part1[-1]
            part1[-1] = (last[0], hi) if sa == "+" else (lo, last[1])
            pairs += [("size", size), ("ext", "%s:%d-%d" % (ca, lo, hi))]
        elif form == "FUS_NE":
            gap = rng.randint(*MINTIE_BLOCK)
            size = rng.randint(*MINTIE_BLOCK)
            hit = _ne_search(ctx, ca, sa, part1[-1], gap, size)
            if hit is None:
                continue
            (lo, hi), gap, size, flanks = hit
            extra_exon = (lo, hi)
            pairs += [("size", size), ("gap", gap), ("ne", "%s:%d-%d" % (ca, lo, hi)),
                      ("flanks", flanks)]
        elif form == "FUS_INS":
            size = rng.randint(*MINTIE_INDEL)
            insert = rand_seq(rng, size)
            pairs += [("size", size), ("seq", insert)]
        donor_chain = sorted(part1 + ([extra_exon] if extra_exon else []))
        if not in_bounds(donor_chain, ca, ctx.chrom_len):
            continue
        donor_last = extra_exon if extra_exon else part1[-1]
        if form == "FUS_UNP":
            block = None
            clen = ctx.chrom_len.get(ca, 0)
            for _try in range(MINTIE_UNP_TRIES):
                size = rng.randint(*MINTIE_BLOCK)
                if clen < size + 2:
                    break
                start = rng.randint(1, clen - size)
                bstrand = rng.choice(["+", "-"])
                if not ctx.genes_free(ca, start, start + size - 1):
                    continue
                s = ctx.seq(ca, start, start + size - 1)
                if s is None or "N" in s:
                    continue
                block = ((start, start + size - 1), bstrand, size)
                break
            if block is None:
                continue
            (blo, bhi), bstrand, size = block
            mate_chrom, mate_strand, mate_ex, gb, tb = ca, bstrand, [(blo, bhi)], "", None
            pairs += [("size", size), ("block", "%s:%d-%d(%s)" % (ca, blo, bhi, bstrand))]
        else:
            gb = ctx.next_gene()
            if gb is None:
                break
            tb = ctx.gene_txs[gb][0]
            exb = _tx_order(tb)
            part2 = list(exb[-fx:])
            mate_chrom, mate_strand, mate_ex = tb.chrom, tb.strand, sorted(part2)
            if not in_bounds(mate_ex, mate_chrom, ctx.chrom_len):
                continue
        acc_first = min(mate_ex) if mate_strand == "+" else max(mate_ex)
        pairs += [("bp", "%s:%d(%s)->%s:%d(%s)" % (
            ca, _tx3(donor_last, sa), sa, mate_chrom, _tx5(acc_first, mate_strand), mate_strand)),
            ("exons5", len(donor_chain)), ("exons3", len(mate_ex)),
            ("tx", ta.tid), ("gene", ga), ("locus", ctx.locus(ga))]
        if tb is not None:
            pairs += [("tx2", tb.tid), ("gene2", gb), ("locus2", ctx.locus(gb))]
        tid = ("%s|%s__%s" % (cls.replace("_", ""), ta.tid, tb.tid) if tb
               else "%s|%s|unp" % (cls.replace("_", ""), ta.tid))
        t = Tx(tid, ca, sa, donor_chain)
        t.mate_chrom, t.mate_strand, t.mate_exons = mate_chrom, mate_strand, mate_ex
        t.mate_gene = gb
        t.insert_seq = insert
        t.cls = cls
        t.source = "human"
        t.scenario = "mintie_%s" % form
        t.canonical = form in ("FUS", "FUS_NE")
        t.gene = ga
        t.variant = _vstr(pairs)
        _assign_mintie_grid(rng, t, cov)
        out.append(t)
    return warn_short(cls, out, n_target, MINTIE_SHORT_CAUSE)


def build_wt_twins(rows, ctx, wt_cov):
    if wt_cov == 0:
        return []
    out, seen = [], set()
    for t in rows:
        v = parse_variant(t.variant)
        for key in ("tx", "tx2"):
            tid = v.get(key, "")
            if not tid or tid in seen or tid not in ctx.txs:
                continue
            seen.add(tid)
            base = ctx.txs[tid]
            gid = ctx.tx_gene.get(tid, "")
            w = Tx("wt|%s|%s" % (tid, t.cls), base.chrom, base.strand, list(base.exons))
            w.cls = "wt_allele"
            w.source = "human"
            w.scenario = "wt_of:%s" % t.cls
            w.canonical = True
            w.target_cov = t.target_cov if wt_cov < 0 else wt_cov
            w.integrity = t.integrity
            w.gene = gid
            w.variant = _vstr([("type", "WT"), ("of", t.tid), ("tx", tid),
                               ("gene", gid), ("locus", ctx.locus(gid) if gid in ctx.gene else "")])
            out.append(w)
    return out


def assign_split(corpus, rng, calib_frac):
    strata = defaultdict(list)
    for t in sorted(corpus, key=lambda x: x.tid):
        strata[(t.cls, t.integrity)].append(t)
    for key in sorted(strata):
        grp = strata[key]
        idx = list(range(len(grp)))
        rng.shuffle(idx)
        n_calib = int(round(len(grp) * calib_frac))
        calib_ids = set(idx[:n_calib])
        for j, t in enumerate(grp):
            t.split = "calib" if j in calib_ids else "test"


LABEL_COLS = ("transcript_id", "class", "source", "scenario", "length",
              "n_exons", "canonical", "target_cov", "integrity", "chr", "coords",
              "retained_introns", "split", "frag_mode",
              "mate_chr", "mate_coords",
              "strand", "mate_strand",
              "gene", "mate_gene", "variant")


def uniquify_tids(corpus):
    seen = {}
    renames = []
    for t in corpus:
        n = seen.get(t.tid, 0) + 1
        seen[t.tid] = n
        if n > 1:
            old = t.tid
            t.tid = "%s.dup%d" % (old, n)
            renames.append((old, t.tid))
    for old, new in renames:
        sys.stderr.write("[syntheval] duplicate transcript_id %r -> %r\n" % (old, new))
    return renames


def write_corpus(corpus, genome, nonhuman, out_dir, rng):
    os.makedirs(out_dir, exist_ok=True)
    corpus = sorted(corpus, key=lambda t: t.tid)
    uniquify_tids(corpus)
    fa = open(os.path.join(out_dir, "truth_transcripts.fasta"), "w")
    gff = open(os.path.join(out_dir, "truth.gff3"), "w")
    lab = open(os.path.join(out_dir, "labels.tsv"), "w")
    gff.write("##gff-version 3\n")
    ncol = len(LABEL_COLS) if any(t.variant for t in corpus) else len(LABEL_COLS) - 3
    lab.write("\t".join(LABEL_COLS[:ncol]) + "\n")
    for t in corpus:
        src_genome = nonhuman if t.source == "nonhuman" else genome
        seq = t.sequence_trans(src_genome) if t.is_trans_contig() \
            else t.sequence(src_genome)
        if t.edit_rate > 0:
            seq, _ = apply_editing(rng, seq, t.edit_rate)
        fa.write(f">{t.tid}\n")
        for i in range(0, len(seq), 80):
            fa.write(seq[i:i + 80] + "\n")
        s0 = min(s for s, _ in t.exons)
        e0 = max(e for _, e in t.exons)
        attr = f"ID={t.tid};class={t.cls};scenario={t.scenario}"
        if t.retained_introns:
            attr += f";retained_introns={t.retained_introns}"
        if t.is_trans_contig():
            attr += f";mate={t.tid}.mate;mate_chrom={t.mate_chrom}"
        if t.variant:
            attr += f";gene={t.gene}"
            for k, v in parse_variant(t.variant).items():
                attr += f";var_{k}={v}"
        gff.write(f"{t.chrom}\tsyntheval\ttranscript\t{s0}\t{e0}\t.\t"
                  f"{t.strand}\t.\t{attr}\n")
        for j, (s, e) in enumerate(t.exons):
            gff.write(f"{t.chrom}\tsyntheval\texon\t{s}\t{e}\t.\t"
                      f"{t.strand}\t.\tParent={t.tid};exon={j}\n")
        if t.is_trans_contig():
            ms0 = min(s for s, _ in t.mate_exons)
            me0 = max(e for _, e in t.mate_exons)
            gff.write(f"{t.mate_chrom}\tsyntheval\ttranscript\t{ms0}\t{me0}\t.\t"
                      f"{t.mate_strand}\t.\tID={t.tid}.mate;class={t.cls};"
                      f"scenario={t.scenario};mate_of={t.tid}"
                      + (f";gene={t.mate_gene}" if (t.variant and t.mate_gene) else "")
                      + "\n")
            for j, (s, e) in enumerate(t.mate_exons, start=len(t.exons)):
                gff.write(f"{t.mate_chrom}\tsyntheval\texon\t{s}\t{e}\t.\t"
                          f"{t.mate_strand}\t.\tParent={t.tid}.mate;exon={j}\n")
        lab.write("\t".join([str(x) for x in (
            t.tid, t.cls, t.source, t.scenario, t.length(), t.n_exons(),
            int(t.canonical), t.target_cov, t.integrity, t.chrom, t.coords(),
            t.retained_introns, t.split, t.frag_mode,
            t.mate_chrom or "", t.mate_coords(),
            t.strand, t.mate_strand or "",
            t.gene, t.mate_gene, t.variant
        )][:ncol]) + "\n")
    fa.close()
    gff.close()
    lab.close()
    return len(corpus)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Plant transcripts on a genome and write a synthetic collection's planted set.")
    ap.add_argument("--target-genome", dest="genome", required=True,
                    help="target genome primary-assembly FASTA, samtools-faidx indexed")
    ap.add_argument("--target-gtf", dest="gtf", required=True,
                    help="target annotation GTF or GFF3")
    ap.add_argument("--foreign-genome", dest="nonhuman",
                    help="foreign genome ASSEMBLY FASTA, the decoy_species source; an assembly, "
                         "not a cDNA or transcriptome FASTA, since decoy_species draws windows "
                         "without inspecting the sequence and cDNA aligns back to the target")
    ap.add_argument("--target-screen-genome", dest="species_screen_genome", default="",
                    help="target genome FASTA to screen the decoy_species windows against "
                         "(minimap2 -cx splice); a window that aligns at or above "
                         "--species-screen-ident is dropped (default: no screen)")
    ap.add_argument("--minimap2", default="minimap2",
                    help="minimap2 executable for the decoy_species screen")
    ap.add_argument("--species-screen-ident", type=float, default=0.80,
                    help="identity floor of the screen; equal to check_species_decoys.py "
                         "--min-ident (default 0.80)")
    ap.add_argument("--species-oversample", type=int, default=3,
                    help="windows drawn per decoy_species row wanted when the screen is on; "
                         "the first survivors are kept in draw order (default 3)")
    ap.add_argument("--species-screen-threads", type=int, default=8)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--n-novel", type=int, default=160)
    ap.add_argument("--n-combo", type=int, default=80,
                    help="combinatorial multi-event novel isoforms")
    ap.add_argument("--n-pos", type=int, default=60)
    ap.add_argument("--n-fusion", type=int, default=40, help="gene-fusion positives")
    ap.add_argument("--n-antisense", type=int, default=40, help="antisense positives")
    ap.add_argument("--n-circular", type=int, default=40, help="back-splice circular positives")
    ap.add_argument("--n-species", type=int, default=60)
    ap.add_argument("--n-random", type=int, default=60)
    ap.add_argument("--n-degraded", type=int, default=60)
    ap.add_argument("--n-degraded-3p", type=int, default=60,
                    help="3'-truncation decoys (5'-anchored reads, hard cut and soft taper "
                         "about half each; two rows in three deep, one in three shallow)")
    ap.add_argument("--n-nearmiss", type=int, default=60, help="near-miss junction decoys")
    ap.add_argument("--n-portho", type=int, default=40, help="diverged partial-ortholog decoys")
    ap.add_argument("--n-chimera", type=int, default=40, help="cross-locus chimera decoys")
    ap.add_argument("--n-intermediate", type=int, default=60,
                    help="splice intermediates (co-transcriptional ladders and detained introns)")
    ap.add_argument("--n-premrna", type=int, default=60,
                    help="fully unspliced pre-mRNA; 0 disables the class and draws no random number")
    ap.add_argument("--premrna-max-span", type=int, default=12000,
                    help="skip pre-mRNA loci whose genomic span exceeds this many bp")
    ap.add_argument("--n-scattered", type=int, default=40,
                    help="non-contiguous retained-intron intermediates; 0 disables the class "
                         "and draws no random number")
    ap.add_argument("--n-circular-wrap", type=int, default=40,
                    help="wrap-around circular templates, opened at an exon boundary so that the "
                         "back-splice junction lies inside the molecule; 0 disables the class "
                         "and draws no random number")
    ap.add_argument("--circular-wrap-min-tail", type=int, default=200,
                    help="shortest 3'-side tail (bp) of a wrap-around template")
    ap.add_argument("--n-fusion-trans", type=int, default=40,
                    help="fusions between contigs: 5' exons of a gene on one contig joined to "
                         "3' exons of a gene on another; 0 disables the class and draws no "
                         "random number")
    ap.add_argument("--n-chimera-trans", type=int, default=40,
                    help="cross-contig library chimera decoys, joined mid-exon on both sides; "
                         "0 disables the class and draws no random number")
    ap.add_argument("--chimera-trans-min-offset", type=int, default=50,
                    help="shortest distance (bp) from a chimera_trans breakpoint to either "
                         "native boundary of the exon it cuts")
    for name, dflt, hlp in (
            ("fus-canonical", 100, "MINTIE canonical fusion: first 2 exons of gene A + last 2 of gene B"),
            ("fus-ee", 100, "MINTIE fusion with the 5' partner's last exon extended 30..199 bp"),
            ("fus-ne", 100, "MINTIE fusion with a 30..199 bp novel exon at the junction (AG..GT flanks)"),
            ("fus-ins", 100, "MINTIE fusion with 7..49 random bases at the junction"),
            ("fus-unpartnered", 100, "MINTIE unpartnered fusion: 5' half + a 30..199 bp intergenic block"),
            ("tsv-del", 100, "MINTIE deletion of 7..49 bp inside one exon"),
            ("tsv-ins", 100, "MINTIE insertion of 7..49 bp inside one exon"),
            ("tsv-itd", 100, "MINTIE internal tandem duplication of 7..49 bp inside one exon"),
            ("tsv-ptd", 100, "MINTIE partial tandem duplication of 1..3 whole exons"),
            ("tsv-inv", 100, "MINTIE inversion of 1..3 whole exons"),
            ("nsv-ee", 100, "MINTIE extended exon: 30..199 intronic bp appended to an exon"),
            ("nsv-ne", 100, "MINTIE novel exon: 30..199 bp intronic exon, 30..199 bp past an exon"),
            ("nsv-ri", 100, "MINTIE retained intron (one intron, free of annotated exons)"),
            ("nsv-te", 100, "MINTIE truncated exon: both exons at one junction cut 30..199 bp"),
            ("nsv-us", 100, "MINTIE unannotated splice: a junction no annotated transcript has"),
            ("decoy-tsv-del", 40, "near-miss decoy: a 3..6 bp deletion"),
            ("decoy-tsv-ins", 40, "near-miss decoy: a 3..6 bp insertion"),
            ("decoy-tsv-itd", 40, "near-miss decoy: a 3..6 bp tandem duplication"),
            ("decoy-nsv-ee", 40, "near-miss decoy: an exon extended 1..2 bp"),
            ("decoy-nsv-te", 40, "near-miss decoy: both exons at a junction cut 1..2 bp")):
        ap.add_argument("--n-" + name, type=int, default=dflt,
                        help=hlp + "; 0 disables the class and draws no random number")
    ap.add_argument("--mintie-cov", type=int, default=50,
                    help="fixed target_cov of every MINTIE-class row; 0 draws from the coverage "
                         "grid as every other class does (the grid draw is made either way)")
    ap.add_argument("--mintie-wt-cov", default="same",
                    help="wild-type twin of every MINTIE-class row: `same` = the variant's own "
                         "depth and integrity, `off` = no twins, or an integer depth")
    ap.add_argument("--mintie-fusion-exons", type=int, default=2,
                    help="exons taken from each fusion partner")
    ap.add_argument("--mintie-max-exons", type=int, default=3,
                    help="largest partial tandem duplication or inversion block, in whole exons")
    ap.add_argument("--mintie-min-exons", type=int, default=MINTIE_MIN_EXONS,
                    help="a gene is eligible only through a transcript of at least this many exons")
    ap.add_argument("--mintie-ri-max-intron", type=int, default=5000,
                    help="longest intron nsv_ri may retain")
    ap.add_argument("--edit-frac", type=float, default=0.25,
                    help="fraction of novel isoforms carrying base edits")
    ap.add_argument("--calib-frac", type=float, default=0.5,
                    help="fraction of each (class, integrity) stratum given split `calib`; "
                         "the rest are `test`")
    args = ap.parse_args(argv)

    rng = random.Random(args.seed)
    corpus = []
    chrom_len = load_faidx_names(args.genome)
    gene_index = {}
    txs, gene_spans = parse_gtf(args.gtf, gene_index)
    nh_names = load_faidx_names(args.nonhuman) if args.nonhuman else {}
    if args.nonhuman:
        assert_is_assembly(nh_names, args.nonhuman)
    elif args.n_species:
        ap.error(
            "--foreign-genome is required for the %d decoy_species rows: without it "
            "build_species emits nothing and the class leaves the collection silently. "
            "Pass a foreign primary assembly, or --n-species 0 to drop the class."
            % args.n_species)

    corpus += build_novels(rng, txs, chrom_len, args.n_novel, args.edit_frac)
    corpus += build_novels_combo(rng, txs, chrom_len, args.n_combo)
    corpus += build_pos(rng, chrom_len, gene_spans, args.n_pos)
    corpus += build_fusion(rng, txs, chrom_len, args.n_fusion)
    corpus += build_antisense(rng, txs, chrom_len, args.n_antisense)
    corpus += build_circular(rng, txs, chrom_len, args.n_circular)
    species_screen = None
    if args.species_screen_genome and args.nonhuman and args.n_species > 0:
        species_screen = dict(nonhuman=args.nonhuman, genome=args.species_screen_genome,
                              minimap2=args.minimap2, min_ident=args.species_screen_ident,
                              oversample=args.species_oversample,
                              threads=args.species_screen_threads)
    corpus += build_species(rng, nh_names, args.n_species, species_screen)
    corpus += build_random(rng, args.n_random)
    corpus += build_degraded(rng, txs, args.n_degraded)
    corpus += build_nearmiss(rng, txs, chrom_len, args.n_nearmiss)
    corpus += build_partial_ortholog(rng, txs, chrom_len, args.genome,
                                     args.n_portho)
    corpus += build_chimera(rng, txs, chrom_len, args.genome, args.n_chimera)
    corpus += build_splice_intermediate(rng, txs, chrom_len, args.n_intermediate)
    corpus += build_degraded_3p(rng, txs, args.n_degraded_3p)
    span_idx = _span_contained_index(txs)
    corpus += build_premrna(rng, txs, chrom_len, args.n_premrna,
                            args.premrna_max_span, span_idx)
    corpus += build_scattered_intermediate(rng, txs, chrom_len, args.n_scattered)
    corpus += build_circular_wrap(rng, txs, chrom_len, args.n_circular_wrap,
                                  args.circular_wrap_min_tail)
    corpus += build_fusion_trans(rng, txs, chrom_len, args.genome,
                                 args.n_fusion_trans)
    corpus += build_chimera_trans(rng, txs, chrom_len, args.genome,
                                  args.n_chimera_trans,
                                  args.chimera_trans_min_offset)
    used_genes = stamp_genes(corpus, gene_index["tx_gene"])
    mintie_counts = [args.n_fus_canonical, args.n_fus_ee, args.n_fus_ne,
                     args.n_fus_ins, args.n_fus_unpartnered,
                     args.n_tsv_del, args.n_tsv_ins, args.n_tsv_itd,
                     args.n_tsv_ptd, args.n_tsv_inv,
                     args.n_nsv_ee, args.n_nsv_ne, args.n_nsv_ri,
                     args.n_nsv_te, args.n_nsv_us,
                     args.n_decoy_tsv_del, args.n_decoy_tsv_ins,
                     args.n_decoy_tsv_itd, args.n_decoy_nsv_ee,
                     args.n_decoy_nsv_te]
    if any(n > 0 for n in mintie_counts):
        wt = args.mintie_wt_cov.strip().lower()
        wt_cov = -1 if wt == "same" else (0 if wt == "off" else int(wt))
        ctx = MintieCtx(txs, gene_index, chrom_len, args.genome,
                        args.mintie_min_exons)
        sys.stderr.write("[syntheval] mintie pool: %d eligible genes (>= %d exons, "
                         "non-overlapping), %d excluded as used by the other classes\n"
                         % (len(ctx.eligible), args.mintie_min_exons,
                            len([g for g in ctx.eligible if g in used_genes])))
        ctx.shuffle_pool(rng, used_genes)
        cov, fx = args.mintie_cov, args.mintie_fusion_exons
        new_rows = []

        def emit(cls, rows):
            before = emit.mark
            emit.mark = ctx.pool_i
            sys.stderr.write("[syntheval] mintie %-18s %4d rows from %4d genes\n"
                             % (cls, len(rows), ctx.pool_i - before))
            new_rows.extend(rows)
        emit.mark = ctx.pool_i
        for form, cls, n in (("FUS", "fus_canonical", args.n_fus_canonical),
                             ("FUS_EE", "fus_ee", args.n_fus_ee),
                             ("FUS_NE", "fus_ne", args.n_fus_ne),
                             ("FUS_INS", "fus_ins", args.n_fus_ins),
                             ("FUS_UNP", "fus_unpartnered", args.n_fus_unpartnered)):
            emit(cls, build_mintie_fusion(rng, ctx, n, form, cls, fx, cov))
        emit("tsv_del", build_tsv_indel(rng, ctx, args.n_tsv_del, "DEL", "tsv_del",
                                        MINTIE_INDEL, cov))
        emit("tsv_ins", build_tsv_indel(rng, ctx, args.n_tsv_ins, "INS", "tsv_ins",
                                        MINTIE_INDEL, cov))
        emit("tsv_itd", build_tsv_indel(rng, ctx, args.n_tsv_itd, "ITD", "tsv_itd",
                                        MINTIE_INDEL, cov))
        emit("tsv_ptd", build_tsv_block(rng, ctx, args.n_tsv_ptd, "PTD", "tsv_ptd",
                                        args.mintie_max_exons, cov))
        emit("tsv_inv", build_tsv_block(rng, ctx, args.n_tsv_inv, "INV", "tsv_inv",
                                        args.mintie_max_exons, cov))
        emit("nsv_ee", build_nsv_ee(rng, ctx, args.n_nsv_ee, "nsv_ee", MINTIE_BLOCK, cov))
        emit("nsv_ne", build_nsv_ne(rng, ctx, args.n_nsv_ne, "nsv_ne", cov))
        emit("nsv_ri", build_nsv_ri(rng, ctx, args.n_nsv_ri, "nsv_ri",
                                    args.mintie_ri_max_intron, cov))
        emit("nsv_te", build_nsv_te(rng, ctx, args.n_nsv_te, "nsv_te", MINTIE_BLOCK, cov))
        emit("nsv_us", build_nsv_us(rng, ctx, args.n_nsv_us, "nsv_us", cov))
        emit("decoy_tsv_del", build_tsv_indel(rng, ctx, args.n_decoy_tsv_del, "DEL",
                                              "decoy_tsv_del", MINTIE_DECOY_INDEL, cov))
        emit("decoy_tsv_ins", build_tsv_indel(rng, ctx, args.n_decoy_tsv_ins, "INS",
                                              "decoy_tsv_ins", MINTIE_DECOY_INDEL, cov))
        emit("decoy_tsv_itd", build_tsv_indel(rng, ctx, args.n_decoy_tsv_itd, "ITD",
                                              "decoy_tsv_itd", MINTIE_DECOY_INDEL, cov))
        emit("decoy_nsv_ee", build_nsv_ee(rng, ctx, args.n_decoy_nsv_ee, "decoy_nsv_ee",
                                          MINTIE_DECOY_WOBBLE, cov))
        emit("decoy_nsv_te", build_nsv_te(rng, ctx, args.n_decoy_nsv_te, "decoy_nsv_te",
                                          MINTIE_DECOY_WOBBLE, cov))
        corpus += new_rows
        corpus += build_wt_twins(new_rows, ctx, wt_cov)
        sys.stderr.write("[syntheval] mintie pool: %d of %d genes consumed\n"
                         % (ctx.pool_i, len(ctx.pool)))

    assign_split(corpus, rng, args.calib_frac)
    n = write_corpus(corpus, args.genome, args.nonhuman, args.out_dir, rng)
    by_cls = defaultdict(int)
    for t in corpus:
        by_cls[t.cls] += 1
    sys.stderr.write(f"[syntheval] wrote {n} transcripts to {args.out_dir}\n")
    for c in sorted(by_cls):
        sys.stderr.write(f"[syntheval]   {c}: {by_cls[c]}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
