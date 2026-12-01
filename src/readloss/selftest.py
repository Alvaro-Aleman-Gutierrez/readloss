"""Detectability of each gene under the assignment rule (``readloss selftest``).

The ratio assumes that every read of the candidate and of the controls can be
assigned to its gene. That fails when family members are nearly identical, as
homeologs of an allopolyploid or recent duplicates: a read that does not cover a
position where they differ cannot be told apart and is discarded. If this happens
more to the candidate than to the controls, the ratio is biased, and if the
candidate can hardly ever be assigned, an absence call means nothing.

selftest measures this before any real run. It cuts every protein of the candidate
and of the controls into overlapping fragments the length of a read (50 aa for
150 nt reads), optionally adds substitutions to mimic a divergent species (one rate for all genes or
one per gene, since a gene on its way to loss often evolves faster than its controls, and
gamma-distributed rates across sites), searches
them against the whole family with the settings of the real search and applies the
same rule. For each gene it reports the fraction of fragments assigned back to it.
That fraction is the assignable fraction used by ``--assignable`` to correct the
expected count:

    expected = sum(control reads) / sum(control length x assignable) x candidate length x assignable

Reads simulated in another way, for example at the nucleotide level, can be given
instead as a hit table whose read identifiers start with the gene of origin,
``GENE::anything``.
"""
import os
import random
import tempfile
from collections import Counter

from . import assign, pipeline

AA = "ACDEFGHIKLMNPQRSTVWY"
SEP = "::"


def read_fasta(path):
    seqs, k = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                k = line[1:].split()[0]
                seqs[k] = []
            elif k is not None:
                seqs[k].append(line)
    return {a: "".join(b) for a, b in seqs.items()}


RATE_BLOCK = 20          # sites per block of shared rate (domains and linkers are contiguous)


def site_rates(n, alpha, rng, block=RATE_BLOCK):
    """Relative substitution rates of ``n`` sites, gamma distributed with mean 1 and shape ``alpha``.

    Real proteins mix conserved domains with fast, often disordered regions, and both are
    stretches of contiguous sites, so one rate is drawn per block of ``block`` sites; alpha
    around 0.5 to 1 is typical. ``alpha`` None or <= 0 gives equal rates.
    """
    if not alpha or alpha <= 0:
        return [1.0] * n
    out = []
    while len(out) < n:
        out += [rng.gammavariate(alpha, 1 / alpha)] * block
    return out[:n]


def mutate(seq, rate, rng, rates=None):
    if rate <= 0:
        return seq
    rates = rates or [1.0] * len(seq)
    return "".join(rng.choice(AA.replace(c, "")) if c in AA and rng.random() < min(1.0, rate * r) else c
                   for c, r in zip(seq, rates))


def fragments(family, seqs, length=50, step=5, divergence=0.0, seed=1, gene_divergence=None, alpha=None):
    """Fragments of every candidate and control protein, as (id, sequence); id is GENE::protein::start.

    The whole protein is mutated once, with ``gene_divergence[gene]`` (or ``divergence``) and
    gamma-distributed site rates, and then cut, so that fragments share the pattern of
    conserved and fast regions of the protein.
    """
    rng = random.Random(seed)
    tested = [family.candidate, *family.controls]
    gd = gene_divergence or {}
    out = []
    for pid, gene in family.protein_gene.items():
        if gene not in tested:
            continue
        if pid not in seqs:
            raise KeyError(f"protein {pid!r} of proteins.tsv is missing from the family FASTA")
        s = mutate(seqs[pid], gd.get(gene, divergence), rng, site_rates(len(seqs[pid]), alpha, rng))
        starts = range(0, max(1, len(s) - length + 1), step)
        for i in starts:
            out.append((f"{gene}{SEP}{pid}{SEP}{i + 1}", s[i:i + length]))
    return out


def read_divergence(path):
    """Table gene <tab> divergence (fraction of residues), with header."""
    import csv
    with open(path, newline="") as fh:
        return {r["gene"]: float(r["divergence"]) for r in csv.DictReader(fh, delimiter="\t")}


def origin(read_id):
    return read_id.split(SEP, 1)[0]


def evaluate(hits, family, rule, totals):
    """Per tested gene: where its fragments went under the rule.

    ``hits`` is the output of assign.read_hits; ``totals`` maps gene -> fragments made,
    including those without any hit, which count as not assignable.
    """
    by_origin = {}
    for q in hits:
        by_origin.setdefault(origin(q), set()).add(q)
    rows = []
    for g in [family.candidate, *family.controls]:
        ids = by_origin.get(g, set())
        c = assign.assign(hits, family, rule, reads=ids) if ids else assign.Counts()
        n = totals.get(g, len(ids))
        own = c.by_gene.get(g, 0)
        to_cand = c.by_gene.get(family.candidate, 0) if g != family.candidate else own
        to_ctrl = sum(c.by_gene.get(x, 0) for x in family.controls if x != g)
        counted = sum(v for k, v in c.by_gene.items() if k != assign.DISCARDED)
        discarded = len(ids) - counted
        rows.append({
            "gene": g,
            "role": "candidate" if g == family.candidate else "control",
            "fragments": n,
            "with_hits": len(ids),
            "assigned_self": own,
            "assigned_candidate": to_cand if g != family.candidate else 0,
            "assigned_other_controls": to_ctrl,
            "assigned_other_genes": counted - own - (to_cand if g != family.candidate else 0) - to_ctrl,
            "discarded": discarded,
            "no_hit": n - len(ids),
            "assignable_fraction": own / n if n else 0.0,
        })
    return rows


def leave_species_out(hits_tsv, family, rule, max_targets=None):
    """Candidate fragments by species, and their hits without the candidate of their own species.

    The fragments of each candidate protein are assigned again after dropping their hits to the
    candidate proteins of the same species, while that species' controls stay. This is a specimen
    whose own lineage has the controls in the family but not the candidate (an unannotated gene),
    whose candidate reads can only match the orthologs of other species. ``max_targets`` keeps the
    best hits of each fragment after the drop, as the search of real reads does.
    """
    def own_species(q, s):
        parts = q.split(SEP)
        return (len(parts) > 1 and family.protein_gene.get(s) == family.candidate
                and family.species_of(s) == family.species_of(parts[1]))
    hits = assign.read_hits(hits_tsv, family, rule, exclude=own_species, max_targets=max_targets)
    by_sp = {}
    for q in hits:
        parts = q.split(SEP)
        if parts[0] == family.candidate and len(parts) > 1:
            by_sp.setdefault(family.species_of(parts[1]), set()).add(q)
    return by_sp, hits


def loo_fractions(hits_tsv, family, rule, totals_by_species, max_targets=None):
    """{species: assignable fraction of the candidate without its own species}."""
    by_sp, hits = leave_species_out(hits_tsv, family, rule, max_targets)
    out = {}
    for sp, n in totals_by_species.items():
        ids = by_sp.get(sp, set())
        c = assign.assign(hits, family, rule, reads=ids) if ids else assign.Counts()
        out[sp] = c.by_gene.get(family.candidate, 0) / n if n else 0.0
    return out


def add_loo(rows, fractions):
    """Write the leave-species-out result on the candidate row: median over species and, per species,
    the value that ``test`` uses for the candidate species closest to the specimen."""
    cand = [r for r in rows if r["role"] == "candidate"][0]
    v = sorted(fractions.values())
    cand["assignable_loo"] = (v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2) \
        if v else ""
    cand["assignable_loo_by_species"] = ";".join(f"{k}:{fractions[k]:.3f}" for k in sorted(fractions))
    for r in rows:
        if r is not cand:
            r.setdefault("assignable_loo", "")
            r.setdefault("assignable_loo_by_species", "")
    return rows


def _candidate_totals(frags, family):
    t = Counter()
    for i, _ in frags:
        parts = i.split(SEP)
        if parts[0] == family.candidate and family.species_of(parts[1]):
            t[family.species_of(parts[1])] += 1
    return t


def run_protein(family, family_faa, rule, db=None, length=50, step=5, divergence=0.0, seed=1,
                threads=4, workdir=None, gene_divergence=None, alpha=None):
    """Fragment the proteins, search them with DIAMOND and evaluate the rule."""
    wd = workdir or tempfile.mkdtemp(prefix="readloss_selftest_")
    os.makedirs(wd, exist_ok=True)
    frags = fragments(family, read_fasta(family_faa), length, step, divergence, seed, gene_divergence, alpha)
    q = os.path.join(wd, "fragments.faa")
    with open(q, "w") as fh:
        for i, s in frags:
            fh.write(f">{i}\n{s}\n")
    if not db:
        db = pipeline.makedb(family_faa, os.path.join(wd, "family"))
    tsv = pipeline.search_proteins(q, db, os.path.join(wd, "fragments.hits.tsv"), threads=threads,
                                   max_targets=rule.max_targets)
    totals = Counter(origin(i) for i, _ in frags)
    rows = evaluate(assign.read_hits(tsv, family, rule), family, rule, totals)
    if not family.species_known():
        return rows
    # leave-species-out: candidate fragments searched again keeping every hit, so that dropping the
    # candidate of their own species leaves the next best ones, then cut to the targets of a real search
    qc = os.path.join(wd, "fragments_candidate.faa")
    with open(qc, "w") as fh:
        for i, s in frags:
            if origin(i) == family.candidate:
                fh.write(f">{i}\n{s}\n")
    tsv2 = pipeline.search_proteins(qc, db, os.path.join(wd, "fragments_loo.hits.tsv"), threads=threads,
                                    max_targets=len(family.protein_gene))
    return add_loo(rows, loo_fractions(tsv2, family, rule, _candidate_totals(frags, family),
                                       max_targets=rule.max_targets or None))


def run_hits(family, hits_tsv, rule, totals=None):
    """Evaluate the rule on an existing hit table of simulated reads named GENE::...

    Reads named GENE::protein::... also give the leave-species-out fraction of the candidate.
    """
    rows = evaluate(assign.read_hits(hits_tsv, family, rule), family, rule, totals or {})
    if not family.species_known():
        return rows
    t = Counter()
    with open(hits_tsv) as fh:
        seen = set()
        for line in fh:
            q = line.split("\t", 1)[0]
            parts = q.split(SEP)
            if q not in seen and parts[0] == family.candidate and len(parts) > 2 and parts[1] in family.protein_gene \
                    and family.species_of(parts[1]):
                seen.add(q)
                t[family.species_of(parts[1])] += 1
    return add_loo(rows, loo_fractions(hits_tsv, family, rule, t)) if t else rows


NT = "ACGT"


def mutate_nt(seq, rate, rng):
    if rate <= 0:
        return seq
    return "".join(rng.choice(NT.replace(c, "")) if c in NT and rng.random() < rate else c for c in seq.upper())


def reads_nt(family, seqs, length=150, step=10, error=0.002, divergence=0.0, seed=1, gene_divergence=None):
    """Simulated reads of the candidate and control coding sequences, as (id, sequence).

    Each sequence is mutated once with its divergence (a divergent specimen), then cut into
    reads of ``length`` nt every ``step`` nt, on both strands, each with sequencing errors.
    """
    rng = random.Random(seed)
    tested = [family.candidate, *family.controls]
    gd = gene_divergence or {}
    comp = str.maketrans("ACGT", "TGCA")
    out = []
    for pid, gene in family.protein_gene.items():
        if gene not in tested:
            continue
        if pid not in seqs:
            raise KeyError(f"sequence {pid!r} of proteins.tsv is missing from the coding-sequence FASTA")
        s = mutate_nt(seqs[pid], gd.get(gene, divergence), rng)
        for i in range(0, max(1, len(s) - length + 1), step):
            r = mutate_nt(s[i:i + length], error, rng)
            if (i // step) % 2:
                r = r.translate(comp)[::-1]
            out.append((f"{gene}{SEP}{pid}{SEP}{i + 1}", r))
    return out


def run_nt(family, cds_fna, rule, length=150, step=10, error=0.002, divergence=0.0, seed=1, threads=4,
           workdir=None, gene_divergence=None):
    """Nucleotide selftest: simulated reads aligned with bwa-mem2 -a to the coding sequences."""
    wd = workdir or tempfile.mkdtemp(prefix="readloss_selftest_nt_")
    os.makedirs(wd, exist_ok=True)
    rs = reads_nt(family, read_fasta(cds_fna), length, step, error, divergence, seed, gene_divergence)
    q = os.path.join(wd, "reads.fa")
    with open(q, "w") as fh:
        for i, s in rs:
            fh.write(f">{i}\n{s}\n")
    db = pipeline.makedb_nt(cds_fna, os.path.join(wd, "family.fna"))
    tsv = pipeline.search_nt(q, db, os.path.join(wd, "reads.hits.tsv"), threads=threads)
    totals = Counter(origin(i) for i, _ in rs)
    rows = evaluate(assign.read_hits(tsv, family, rule), family, rule, totals)
    if not family.species_known():
        return rows
    # bwa-mem2 -a reports every alignment, so the same table serves for the leave-species-out
    return add_loo(rows, loo_fractions(tsv, family, rule, _candidate_totals(rs, family)))
