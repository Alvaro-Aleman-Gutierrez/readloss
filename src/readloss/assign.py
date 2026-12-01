"""Assignment of reads to the best hit among the gene family.

Input is DIAMOND blastx tabular output with the columns
qseqid sseqid pident length bitscore [sstart send]. The two position columns are
optional; with them the coverage along the candidate protein is reported.

Two rules are available. Both ignore alignments shorter than ``min_aln`` aa.

symmetric (default)
  * each read goes to the gene of its best hit (highest bitscore);
  * a read of the candidate counts only if it beats the best hit to any other gene
    by at least ``margin`` bits and has at least ``min_identity`` percent identity;
  * a read of a control counts only if it beats the best hit to the candidate by at
    least ``margin`` bits; against the other genes the best hit is enough;
  * a tie never counts for the candidate or a control, whatever the gene names; a
    tie between the candidate and a control is recorded as discarded on both sides.
  Reads that cannot tell the candidate from a control are thus removed from both
  sides, so the ratio is not biased when they are nearly identical (homeologs,
  recent duplicates). The controls keep the reads they share with their own
  orthologs or paralogs labelled other, as in the census.

census (the rule of the doublecortin census)
  * each read goes to the gene of its best hit, ties broken by gene label;
  * only a read whose best hit is the candidate has to pass the margin and the
    identity; reads of the controls count without them.
  This rule reproduces the published census. It underestimates the ratio when the
  candidate and a control are nearly identical, because reads that do not tell them
  apart count for the control and not for the candidate.

The unit is the query identifier. fastq-dump with --split-spot writes both mates
of a spot under the same identifier, so the two mates of a pair are pooled and
count once, as in the original census.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import hashlib

from scipy.stats import poisson

from . import diagnostics, stats

DISCARDED = "_candidate_discarded"


SYMMETRIC = "symmetric"
CENSUS = "census"


@dataclass
class Rule:
    min_aln: int = 30
    margin: float = 5.0
    min_identity: float = 75.0
    mode: str = SYMMETRIC
    max_targets: int = 0        # targets per read the search reported (DIAMOND -k); 0 = all

    def __post_init__(self):
        if self.mode not in (SYMMETRIC, CENSUS):
            raise ValueError(f"unknown rule {self.mode!r}; use {SYMMETRIC!r} or {CENSUS!r}")


@dataclass
class Counts:
    by_gene: Counter = field(default_factory=Counter)
    candidate_identity: list = field(default_factory=list)
    identity: dict = field(default_factory=lambda: defaultdict(list))     # gene -> identities of assigned reads
    candidate_spans: list = field(default_factory=list)                   # (start, end) on the candidate protein
    discarded_identity: list = field(default_factory=list)                # identity of discarded candidate reads
    control_discarded: Counter = field(default_factory=Counter)           # control -> reads discarded (symmetric)
    discarded_spans: list = field(default_factory=list)                   # spans of discarded candidate reads
    candidate_reads: list = field(default_factory=list)                   # ids of counted candidate reads
    identity_only_spans: list = field(default_factory=list)               # discarded only for low identity: the
    #                                     read beats every known member, so its source may be missing from the family
    stops: Counter = field(default_factory=Counter)                       # gene -> counted reads with a stop codon
    with_seq: Counter = field(default_factory=Counter)                    # gene -> counted reads with a sequence
    gc: dict = field(default_factory=lambda: defaultdict(list))           # gene -> GC of counted reads
    read_len: list = field(default_factory=list)                          # length (nt) of counted reads
    spans: dict = field(default_factory=lambda: defaultdict(list))        # gene -> spans of counted reads
    margins: list = field(default_factory=list)                           # (gene, margin, identity, kept) of reads
    #                                     whose best hit is the candidate or a control (margin over the competitor)
    control_species: Counter = field(default_factory=Counter)             # species of the best hit of counted
    #                                     control reads: the reference species closest to the specimen
    masked: dict = field(default_factory=dict)                            # gene -> aa masked as a pile-up
    masked_reads: Counter = field(default_factory=Counter)                # gene -> reads removed with them
    truncated: int = 0                                                    # reads whose margin used the floor

    @property
    def discarded(self):
        return self.by_gene.get(DISCARDED, 0)


def _gc(seq):
    s = seq.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    return (s.count("G") + s.count("C")) / acgt if acgt else float("nan")


class Hits(dict):
    """{read: [hits]} with ``floor``: {read: lowest listed bitscore} for reads whose hit list may be cut.

    A search that reports at most k targets per read hides every hit below the k-th. When all k listed
    hits are the candidate (or one control), the best hit to the other side is unknown, but it cannot
    score more than the lowest listed hit; the rule uses that bound as the competitor's score.
    """
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.floor = {}


def read_hits(path, family, rule=Rule(), info=None, exclude=None, max_targets=None, truncated_at=None):
    """Group hits by read: {read: [(bitscore, gene, pident, sstart, send, species), ...]}.

    Positions are None for tables with five columns. The tuple order keeps the tie
    rule of the original census: bitscore, then gene label, then identity.

    ``exclude(read, protein)`` drops hits before anything else, and ``max_targets`` then keeps
    the best hits of each read, as a search against a database without the excluded proteins
    would (used by the leave-species-out selftest).

    ``truncated_at`` is the number of targets the search reported per read (DIAMOND -k); a read with
    that many hits may have lost the rest, and its lowest bitscore bounds the hits not listed
    (``Hits.floor``). ``max_targets`` implies the same bound.

    Tables written by readloss add two columns, the translated aligned
    read (qseq_translated) and the whole read (full_qseq). If ``info`` is a dict, it is
    filled with {(read, gene): (has_stop, gc, length_nt)} for the best hit of each gene,
    used for the pseudogene, GC and read-length diagnostics.
    """
    raw = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split()
            if exclude is not None and exclude(f[0], f[1]):
                continue
            raw[f[0]].append(f)
    cut = max_targets or truncated_at or rule.max_targets
    hits = Hits()
    for q, rows in raw.items():
        if max_targets and len(rows) > max_targets:
            rows = sorted(rows, key=lambda f: -float(f[4]))[:max_targets]
        if cut and len(rows) >= cut:
            hits.floor[q] = min(float(f[4]) for f in rows)
        for f in rows:
            s, pid, ln, bs = f[1:5]
            st, en = (int(f[5]), int(f[6])) if len(f) >= 7 else (None, None)
            if int(float(ln)) < rule.min_aln:
                continue
            g, b = family.gene_of(s), float(bs)
            if st is not None and family.coords:
                st, en = family.to_reference(s, st), family.to_reference(s, en)
            hits.setdefault(q, []).append((b, g, float(pid), st, en, family.species_of(s)))
            if info is not None and len(f) >= 9 and f[8] != "*":
                k = (q, g)
                if k not in info or b > info[k][0]:
                    info[k] = (b, "*" in f[7], _gc(f[8]), len(f[8]))
    if info is not None:
        for k, v in info.items():
            if len(v) == 4:
                info[k] = v[1:]
    return hits


PILE_BIN = 30       # aa per bin of the pile-up mask
PILE_MIN = 50       # reads in one bin needed to call a pile-up
PILE_FOLD = 20      # ... and more than this many times the gene's median bin (plus one)


def mask_pileups(hits, family, reads=None):
    """Bins of a gene that collect far more reads than the rest of it: ({gene: [bins]}, {gene: reads}).

    Some RefSeq isoforms carry a segment derived from a repeat (an Alu-derived exon in primate KDM5B,
    USP9Y and KDM5D): the hundreds of thousands of copies of the repeat in the genome land there and
    swamp the count of that gene. A bin of PILE_BIN aa whose reads (by the start of the best hit of the
    read) exceed PILE_MIN and PILE_FOLD times the median bin of the gene, plus one, is masked: its reads
    are removed and its length is taken off the gene. Needs positions; reads without them are kept.
    """
    best = {}
    per = defaultdict(Counter)
    for q, h in hits.items():
        if reads is not None and q not in reads:
            continue
        b = max(h, key=lambda x: x[0])
        if b[3] is None or b[4] is None or b[1] not in family.lengths:
            continue
        k = int((min(b[3], b[4]) - 1) // PILE_BIN)
        best[q] = (b[1], k)
        per[b[1]][k] += 1
    masked = {}
    for g, cnt in per.items():
        nb = max(1, int(-(-family.lengths[g] // PILE_BIN)))
        vals = sorted([cnt.get(i, 0) for i in range(nb)] + [v for i, v in cnt.items() if i >= nb or i < 0])
        med = vals[len(vals) // 2]
        lim = max(PILE_MIN, PILE_FOLD * (med + 1))
        bad = sorted(i for i, v in cnt.items() if v > lim)
        if bad:
            masked[g] = bad
    removed = Counter()
    if masked:
        for q, (g, k) in best.items():
            if k in masked.get(g, ()):
                removed[g] += 1
    return masked, removed, {q for q, (g, k) in best.items() if k in masked.get(g, ())}


def _record(c, info, q, gene):
    if not info:
        return
    x = info.get((q, gene))
    if x is None:
        return
    stop, gc, ln = x
    c.with_seq[gene] += 1
    if stop:
        c.stops[gene] += 1
    if gc == gc:
        c.gc[gene].append(gc)
    c.read_len.append(ln)


def _unique_best_species(h, gene, allowed=None):
    """Species of the best hit of a read to ``gene``, or None when species tie for it.

    Conserved controls give the same score with the orthologs of many species; such a read says
    nothing about which species is closest, and taking the first hit would follow the database order.
    """
    by = {}
    for x in h:
        if x[1] == gene and len(x) > 5 and x[5] and (allowed is None or x[5] in allowed):
            by[x[5]] = max(by.get(x[5], 0.0), x[0])
    if not by:
        return None
    top = max(by.values())
    sp = [k for k, v in by.items() if v == top]
    return sp[0] if len(sp) == 1 else None


def _tally_species(c, h, gene, family):
    """Closest reference species of a counted control read (reads with tied species are not counted)."""
    sp = _unique_best_species(h, gene)
    if sp:
        c.control_species[sp] += 1


def _best_per_gene(h):
    """Best hit of each gene for one read: {gene: (bitscore, pid, sstart, send, species)}."""
    per = {}
    for x in h:
        bs, g, pid, st, en = x[:5]
        sp = x[5] if len(x) > 5 else ""
        if g not in per or (bs, pid) > (per[g][0], per[g][1]):
            per[g] = (bs, pid, st, en, sp)
    return per


def _assign_symmetric(hits, family, rule, reads, info=None, drop=(), floor=None):
    c = Counts()
    floor = floor or {}
    cand, ctrls = family.candidate, set(family.controls)
    for q, h in hits.items():
        if reads is not None and q not in reads:
            continue
        if q in drop:
            continue
        per = _best_per_gene(h)
        fl = floor.get(q, 0.0)
        top_score = max(v[0] for v in per.values())
        tied = [g for g, v in per.items() if v[0] == top_score]
        if len(tied) > 1:
            tc = sorted(g for g in tied if g in ctrls)
            if cand in tied and tc:                       # candidate and control cannot be told apart
                c.by_gene[DISCARDED] += 1
                c.discarded_identity.append(per[cand][1])
                c.margins.append((cand, 0.0, per[cand][1], False))
                for g in tc:
                    c.margins.append((g, 0.0, per[g][1], False))
                if per[cand][2] is not None:
                    c.discarded_spans.append((min(per[cand][2], per[cand][3]), max(per[cand][2], per[cand][3])))
                for g in tc:
                    c.control_discarded[g] += 1
                continue
            # any other tie is ambiguous and counts for neither the candidate nor a control
            others = sorted(g for g in tied if g != cand and g not in ctrls)
            if others:
                c.by_gene[others[0]] += 1
            continue
        else:
            gene = tied[0]
        bs, pid, st, en, _ = per[gene]
        if gene == cand:
            # with a cut hit list and no other gene listed, the competitor scores at most the floor
            second = max((v[0] for g, v in per.items() if g != cand), default=fl)
            if q in floor and len(per) == 1:
                c.truncated += 1
            c.margins.append((cand, bs - second, pid, bs - second >= rule.margin and pid >= rule.min_identity))
            if bs - second < rule.margin or pid < rule.min_identity:
                c.by_gene[DISCARDED] += 1
                c.discarded_identity.append(pid)
                if st is not None:
                    c.discarded_spans.append((min(st, en), max(st, en)))
                    if bs - second >= rule.margin:
                        c.identity_only_spans.append((min(st, en), max(st, en)))
                continue
            c.candidate_identity.append(pid)
            c.candidate_reads.append(q)
            if st is not None:
                c.candidate_spans.append((min(st, en), max(st, en)))
        elif gene in ctrls:
            cand_score = per[cand][0] if cand in per else fl
            c.margins.append((gene, bs - cand_score, pid, bs - cand_score >= rule.margin))
            if bs - cand_score < rule.margin:             # cannot be told from the candidate
                c.control_discarded[gene] += 1
                continue
            _tally_species(c, h, gene, family)
        c.by_gene[gene] += 1
        c.identity[gene].append(pid)
        if st is not None:
            c.spans[gene].append((min(st, en), max(st, en)))
        _record(c, info, q, gene)
    return c


def assign(hits, family, rule=Rule(), reads=None, info=None):
    """Count reads per gene. ``reads`` restricts counting to a subset of read ids.

    ``info`` is the dict filled by read_hits; with it the counts also hold the GC, stop
    codons and length of the counted reads.
    """
    masked, removed, drop = mask_pileups(hits, family, reads)
    floor = getattr(hits, "floor", {})
    if rule.mode == SYMMETRIC:
        c = _assign_symmetric(hits, family, rule, reads, info, drop, floor)
    else:
        c = _assign_census(hits, family, rule, reads, info, drop, floor)
    c.masked = {g: min(family.lengths[g], len(b) * PILE_BIN) for g, b in masked.items()}
    c.masked_reads = removed
    return c


def _assign_census(hits, family, rule, reads, info, drop, floor):
    c = Counts()
    cand = family.candidate
    for q, h in hits.items():
        if reads is not None and q not in reads:
            continue
        if q in drop:
            continue
        best = max(h)                       # same order as sorting (bitscore, gene, pid) descending
        fl = floor.get(q, 0.0)
        if best[1] in family.controls:
            cs = max((x[0] for x in h if x[1] == cand), default=fl)
            c.margins.append((best[1], best[0] - cs, best[2], True))
        if best[1] == cand:
            other = max([x[0] for x in h if x[1] != cand] + [fl])
            if q in floor and not any(x[1] != cand for x in h):
                c.truncated += 1
            c.margins.append((cand, best[0] - other, best[2], best[0] - other >= rule.margin and
                              best[2] >= rule.min_identity))
            if best[0] - other < rule.margin or best[2] < rule.min_identity:
                c.by_gene[DISCARDED] += 1
                c.discarded_identity.append(best[2])
                if best[3] is not None:
                    c.discarded_spans.append((min(best[3], best[4]), max(best[3], best[4])))
                    if best[0] - other >= rule.margin:
                        c.identity_only_spans.append((min(best[3], best[4]), max(best[3], best[4])))
                continue
            c.candidate_identity.append(best[2])
            c.candidate_reads.append(q)
            if best[3] is not None:
                c.candidate_spans.append((min(best[3], best[4]), max(best[3], best[4])))
        c.by_gene[best[1]] += 1
        if best[1] in family.controls:
            _tally_species(c, h, best[1], family)
        c.identity[best[1]].append(best[2])
        if best[3] is not None:
            c.spans[best[1]].append((min(best[3], best[4]), max(best[3], best[4])))
        _record(c, info, q, best[1])
    return c


def summarise(counts, family, th=stats.Thresholds(), alpha=0.05, rule=None, sex="unknown", cds_gc=None,
              gc_correct=False, species=None):
    """One result row: counts, ratio, limits, copy-number state and diagnostics.

    sex          sex of the specimen (female, male or unknown); unknown is inferred from markers
    cds_gc       {gene: GC of its coding sequence}, used for the GC diagnostics
    gc_correct   multiply the expected count by the GC factor estimated from the panel
    species      species of the specimen, as named in the family (identifier prefix or species column);
                 without it the species is inferred from the control reads when they agree
    """
    from . import extras, family as fam
    cand = family.candidate
    sex, sex_source = fam.norm_sex(sex), "given"
    ctrl = [counts.by_gene.get(g, 0) for g in family.controls]
    marker_ratio = float("nan")
    if sex == "unknown":
        sex_source = "unknown"
        auto = [g for g in family.controls if not family.sex_linked(g)]
        al = sum(family.eff_length(g) for g in auto)
        rate = sum(counts.by_gene.get(g, 0) for g in auto) / al if al else float("nan")
        s_, marker_ratio = extras.infer_sex(counts, family, rate)
        if s_ != "unknown":
            sex, sex_source = s_, "markers"
    def unmasked(g):           # share of the gene left after the pile-up mask
        L = family.lengths.get(g, 0)
        return 1.0 - counts.masked.get(g, 0) / L if L else 1.0
    eff = [family.eff_length(g, sex) * unmasked(g) for g in family.controls]
    lc = family.eff_length(cand, sex) * unmasked(cand)
    exp = stats.expected_reads(ctrl, eff, lc) if sum(eff) > 0 else 0.0
    # GC and panel
    gc_c = (cds_gc or {}).get(cand, extras._mean(counts.gc.get(cand, [])))
    gk = [(cds_gc or {}).get(g) for g in family.controls]
    gc_k = extras._mean([x for x in gk if x is not None]) if any(x is not None for x in gk) else \
        extras._mean([x for g in family.controls for x in counts.gc.get(g, [])])
    prate, npanel = extras.panel_rate(counts, family) if family.panel else (float("nan"), 0)
    curve = extras.gc_curve(counts, family) if family.panel else []
    fc, fk = extras.curve_at(curve, gc_c), extras.curve_at(curve, gc_k)
    gc_factor = fc / fk if fc == fc and fk == fk and fk > 0 else float("nan")
    if gc_correct and gc_factor == gc_factor:
        exp *= gc_factor
    obs = counts.by_gene.get(cand, 0)
    res = stats.evaluate(obs, exp, th, alpha)
    ac = family.assignable.get(cand)
    if ac is not None and ac < diagnostics.ASSIGNABLE_MIN:
        res.status = stats.UNINFORMATIVE    # the rule cannot see the candidate, so no call is possible
    if lc <= 0:
        res.status = stats.UNINFORMATIVE    # the candidate is not expected in this sex
    # false candidate reads expected from the controls (selftest): a presence call needs more than that
    bg, p_leak = float("nan"), float("nan")
    if family.leak:
        bg = sum(counts.by_gene.get(g, 0) / family.assignable[g] * family.leak.get(g, 0.0)
                 for g in family.controls if family.assignable.get(g, 0) > 0)
        p_leak = float(poisson.sf(obs - 1, bg)) if obs > 0 and bg > 0 else (1.0 if obs == 0 else 0.0)
    leaked = obs > 0 and p_leak == p_leak and p_leak > diagnostics.LEAK_P and \
        res.status in (stats.PRESENT, stats.INTERMEDIATE)
    if leaked:
        res.status = stats.UNINFORMATIVE    # the candidate reads could all be misassigned control reads
    lk = sum(eff) * (1 / gc_factor if gc_correct and gc_factor == gc_factor and gc_factor > 0 else 1)
    clo, chi, cp = stats.conditional(obs, sum(ctrl), lc, lk, alpha)
    cn, cn_lr, _ = stats.copy_number_states(obs, sum(ctrl), lc, lk)
    out = {"candidate": cand}
    if rule is not None:
        out["rule"] = rule.mode
    out.update({f"reads_{g}": n for g, n in zip(family.controls, ctrl)})
    out["candidate_discarded"] = counts.discarded
    out["control_discarded"] = sum(counts.control_discarded.values())
    out.update(res.as_dict())
    out.update({"ci_low_cond": clo, "ci_high_cond": chi, "p_cond_if_present": cp,
                "copy_state": cn, "copy_state_log10_lr": cn_lr})
    ids = counts.candidate_identity
    out["mean_identity_candidate"] = sum(ids) / len(ids) if ids else 0.0
    ctx = {"sex": sex, "sex_source": sex_source, "marker_ratio": marker_ratio, "gc_candidate": gc_c,
           "gc_controls": gc_k, "gc_factor": gc_factor, "panel_rate": prate, "panel_genes": npanel,
           "expected": exp, "lc": lc, "min_identity": rule.min_identity if rule is not None else 0.0}
    out.update(diagnostics.run(counts, family, res, th, ctx))
    out["expected_if_absent"] = bg if bg == bg else ""
    out["p_leakage"] = p_leak if p_leak == p_leak else ""
    fl = [x for x in out["flags"].split(",") if x]
    if leaked:
        fl.append("leakage_explains_candidate")
    # a presence carried by reads that look like an unlisted family member (bunched in one region and less
    # similar than the controls) is not evidence for the candidate: human UTY in women, protein mode
    if out["status"] == stats.PRESENT and "possible_missing_paralog" in fl and "divergent_candidate" in fl:
        out["status"] = stats.UNINFORMATIVE
        fl.append("presence_from_unlisted_paralog")
    # nucleotide mode with a candidate sequence of another species: true reads are lost, so a low ratio is not
    # evidence of absence; a presence still is
    if "candidate_reference_divergent" in fl and out["status"] in (stats.ABSENT, stats.INTERMEDIATE):
        out["status"] = stats.UNINFORMATIVE
    # the candidate has no sequence of the specimen's species: its reads, if any, would match a more
    # distant ortholog while the controls of the specimen's own species compete for them, and they can be
    # lost (held-out validation: KDM5D of bovids and camelids with human and dog references only). An
    # absence is then trusted only if the selftest assigns the candidate without its own species
    # (assignable_loo, smallest over the species of the family, or over --loo-species) at ASSIGNABLE_MIN or more
    if counts.masked:
        fl.append("repeat_pileup_masked")
    out["masked_aa"] = ";".join(f"{g}:{n}" for g, n in sorted(counts.masked.items()))
    out["masked_reads"] = sum(counts.masked_reads.values())
    out["truncated_hit_lists"] = counts.truncated
    sp, basis, has = specimen_species(counts, family, species)
    out["specimen_species"] = sp
    out["specimen_species_basis"] = basis
    out["candidate_in_specimen_species"] = "" if has is None else ("yes" if has else "no")
    by = family.loo_by_species
    if by and family.loo_species:
        by = {k: v for k, v in by.items() if k in family.loo_species}
        if not by:
            raise ValueError("none of --loo-species (%s) has a leave-species-out fraction in the selftest table "
                             "(species: %s)" % (",".join(family.loo_species), ",".join(sorted(family.loo_by_species))))
    loo = min(by.values()) if by else family.assignable_loo
    out["assignable_loo"] = "" if loo is None else loo
    if family.species_known() and has is not True:
        fl.append("candidate_absent_from_specimen_species" if has is False else "specimen_species_unknown")
        # without a leave-species-out selftest (no table, or one without assignable_loo) only the flag is set
        if loo is not None and loo < diagnostics.ASSIGNABLE_MIN and out["status"] in (stats.ABSENT, stats.INTERMEDIATE):
            out["status"] = stats.UNINFORMATIVE
            fl.append("candidate_reference_distant")
    # nucleotide mode with a candidate sequence of the specimen's own species: true candidate reads match it
    # almost exactly, so a presence carried by reads that match it below NT_OWN_SPECIES comes from another,
    # unannotated copy of the family (marmoset females, DDX3Y)
    if has is True and "candidate_reference_divergent" in fl and out["status"] == stats.PRESENT:
        out["status"] = stats.UNINFORMATIVE
        fl.append("presence_from_unannotated_copy")
    out["flags"] = ",".join(fl)
    return out


SPECIES_MIN_READS = 10      # control reads with a unique best species needed to infer the specimen's species


def specimen_species(counts, family, species=None):
    """(species, basis, candidate present) for the specimen.

    A given species is used as it is (basis "given"). Otherwise the species is the one giving the unique
    best hit of most control reads, if it holds more than half of at least SPECIES_MIN_READS such reads
    (basis "inferred"); conserved controls tie between species and leave few reads, so the inference is
    often impossible (basis "", candidate present None).
    """
    cs = family.candidate_species()
    if species:
        return species, "given", species in cs
    if not family.species_known():
        return "", "", None
    n = sum(counts.control_species.values())
    if n < SPECIES_MIN_READS:
        return "", "", None
    top, k = counts.control_species.most_common(1)[0]
    if k <= n / 2:
        return "", "", None
    return top, "inferred", top in cs


def subsample_ids(hits, fraction, seed=1):
    """Deterministic thinning of reads: keeps each read with probability ``fraction``.

    Reads without hits never enter the table, but thinning all spots uniformly
    thins the reads with hits in the same way, so a hit table can be subsampled
    without downloading the reads again.
    """
    lim = int(fraction * 2**64)
    salt = str(seed).encode()
    return {q for q in hits
            if int.from_bytes(hashlib.blake2b(q.encode(), digest_size=8, key=salt).digest(), "big") < lim}
