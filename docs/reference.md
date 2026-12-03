# readloss reference

Every option, column and flag. For a first run see the [README](../README.md).

## The gene family

`genes.tsv`

    gene    role       length_aa
    DCX     candidate  357
    dclk1a  control    770
    dclk2a  control    826
    dclk3   other      0

`proteins.tsv` lists every protein in the family FASTA and the gene it belongs to.
Include all paralogs, also those that are neither candidate nor control. A conserved domain
otherwise makes fragments of a missing paralog count for the candidate. Add the proteins of the
closest relative with an assembly, so that paralogs specific to the lineage are represented.

When the controls carry a domain shared with genes outside the family (a kinase, helicase or
zinc-finger domain), reads of those genes have no better target and are counted for the
controls. Add the closest of them as `other` genes (any gene name, role `other`, length 0).
The flag `controls_collect_distant_reads` points to this case.

Two optional columns of `genes.tsv` describe the genome being tested:

- `copies`: copies per haploid genome expected in the lineage [1]. After a genome duplication
  (teleosts, salmonids, carp and goldfish, many plants) a control may be kept in two copies; say
  so, or the expected count is doubled and the candidate looks half present. When a batch mixes
  lineages with different copy numbers, give them per run in a `copies` column of `runs.tsv`
  (`dclk1a=2,dclk2a=2`) or with `--copies` for a single test.
- `location`: `autosome`, `X`, `Y`, `Z` or `W` [autosome]. Sex-linked genes are scaled by their
  dosage in the sex of the specimen, given with `--sex`, in a `sex` column of `runs.tsv`, read
  from the SRA metadata, or inferred from markers.

### Species of the proteins and of the specimen

An absence is only as good as the candidate sequence the reads are compared with. When the
family has no candidate sequence of the specimen's species (an unannotated gene, or a gene
annotated in a few model species), the specimen's own controls are in the family but its
candidate reads, if any, can only match a more distant ortholog: they tie with the controls and
are discarded, and the gene looks absent.

readloss therefore needs to know the species of each protein and of the specimen:

- proteins: a `species` column in `proteins.tsv`, or the identifier prefix before the first
  underscore (`Bostau_KDM5C_XP_024843522.1` -> `Bostau`); bare RefSeq accessions carry no species;
- specimen: `--species Bostau` (or a `species` column in `runs.tsv`), named as in the family.
  Without it the species is inferred from the control reads when more than half of at least ten
  reads with a unique best species agree; conserved controls tie between species and often leave
  it unknown.

When the specimen's species has no candidate sequence, or is unknown, an absent or intermediate
call needs `assignable_loo` of `selftest` (below) to be at least 0.5; otherwise it is scored
uninformative (`candidate_reference_distant`). The smallest fraction is taken over every species with a candidate
sequence, or, with `--loo-species` (comma-separated, named as in the family), over the species that
stand for the specimens. A family that includes distant outgroups for completeness should name the
specimens' relatives here: in the doublecortin family the elephant shark gives 0.47, while the
fishes give 0.58 (*Carassius*) and 0.69 (*Astyanax*). Give the species rather than
relying on inference, and add the candidate of the closest annotated relatives.

A gene with role `marker` and location X or Z, present in both sexes, tells the sex of a specimen
whose sex was not reported: its reads relative to the autosomal controls are about 1 in the
homogametic sex and 0.5 in the heterogametic sex.

## Use

    readloss makedb --family family.faa --out fam
    readloss test  --run SRR11971489 --db fam.dmnd --genes genes.tsv --proteins proteins.tsv
    readloss batch --runs runs.tsv   --db fam.dmnd --genes genes.tsv --proteins proteins.tsv --out results.tsv
    readloss subsample --hits run.hits.tsv --genes genes.tsv --proteins proteins.tsv
    readloss calibrate --samples known.tsv --genes genes.tsv --proteins proteins.tsv

With `--stream` the download goes straight into DIAMOND through a named pipe, so no reads are
written to disk; only the table of reads that hit the family is kept, and every later analysis
(another rule, the nucleotide mode, figures, subsampling) can start from it with `--hits`.

**Local data.** Reads already on disk are tested without the SRA:

    readloss test --reads sample_R1.fq.gz sample_R2.fq.gz --db fam.dmnd --genes genes.tsv --proteins proteins.tsv --sex female
    readloss test --reads sample.fasta ...           # single reads, or both mates interleaved
    readloss test --sam sample.bam --nt ...          # own alignments to the coding sequences
    readloss test --hits sample.hits.tsv ...         # an existing DIAMOND table

FASTA and FASTQ, plain or gzip, are accepted. The two mates of a pair (two files, or one file with
names ending in /1 and /2) are counted as one spot, as for SRA runs. In `batch`, a `reads` column
in `runs.tsv` (one path, or two separated by a comma, relative to `runs.tsv`) replaces the
accession. Local runs have no SRA metadata, so the library type is not checked and the sex has
to be given (`--sex` or a `sex` column).

## What is checked before and during a run

- **Library type.** The SRA metadata of each run are read first, including whether the library
  was made without PCR (`pcr_free`: yes, no or unknown, from the library description), which makes
  GC bias much weaker. Runs that are not random
  whole-genome libraries (RNA-seq, exome or UCE capture, RAD-seq, amplicons) are scored
  uninformative with the flag `library_not_wgs`, because a gene that was not captured would look
  absent. Pools of several individuals are flagged `pooled_sample`. Use `--metadata skip` offline.
- **Aligned submissions.** Some runs (for example the 1000 Genomes high-coverage set) were
  submitted as BAM or CRAM and are stored sorted by position, so the first spots, or a few blocks,
  come from a few chromosomes only. Others are marked as aligned in the SRA but kept in sequencing
  order. When the SRA record marks a run as aligned and `--spots` covers only part of it, readloss
  tests the reads and then checks their order. Each read goes to the protein of its first hit; for
  each protein with reads from at least 10 spots, the interquartile range of their spot numbers is
  divided by the number of spots tested, and the smallest value is kept (`spot_spread`). In a run
  sorted by position the reads of one locus lie within a few thousand spots of each other (about
  0.0001 or less); in sequencing order they spread over millions (0.06 or more in the validation
  runs). Below 0.005, or when no protein has 10 spots, the call is uninformative with
  `aligned_sorted_run`; otherwise it stands, with `aligned_run_checked`.
- **Short reads.** When the SRA reports reads shorter than 100 nt (museum or ancient DNA), the
  minimum alignment drops to 60% of the read length in codons (at least 15 aa) unless `--min-aln`
  is given; `min_aln_used` reports the value. Rerun `selftest --length` with that read length.
- **Where the spots come from.** `--blocks 4` takes the spots in four blocks spread along the run
  instead of from its start, closer to a random sample when a run merges lanes or libraries.
- **Read sequences.** Hit tables keep the translated alignment and the whole read, so each result
  reports stop codons in candidate and control reads, the GC and the length of the reads. A
  DIAMOND that does not support these columns is detected once and the seven basic columns are
  used, leaving those diagnostics blank.
- **Complete hit lists.** DIAMOND reports every protein of the family a read
  aligns to (`--max-targets 0`). With a cut list (DIAMOND `-k 5`, as in the doublecortin census) a family
  with more orthologs of the candidate than targets fills the list with them, the control drops out
  and the margin is taken as passed. Tables made with a cut list should be searched again; reading
  them with `--max-targets k` bounds the missing competitor by the lowest listed hit, which is
  conservative but can bias the expected count when a control has many near-identical orthologs.
- **Repeat-derived segments.** Some RefSeq isoforms carry a segment derived from a repeat (an
  Alu-derived exon in primate KDM5B, USP9Y and KDM5D) that collects the reads of every copy of the
  repeat in the genome. A 30 aa stretch of a gene whose reads exceed 50 and 20 times the gene's
  median stretch (plus one) is masked: its reads are removed and its length is taken off the gene
  (`masked_aa`, `masked_reads`, flag `repeat_pileup_masked`).

## Panel of single-copy genes and GC

A panel of unrelated single-copy genes gives a second, independent expectation and the relation
between GC and coverage in each run:

    readloss panel --faa busco_ancestral.faa --n 200 --variant-sep _ --out panel.faa
    readloss makedb --family family.faa --panel panel.faa --out fam      # writes fam.panel.tsv
    readloss test --run SRR... --db fam.dmnd --genes genes.tsv --proteins proteins.tsv \
        --panel fam.panel.tsv --cds cds.fna

- `expected_panel` and `control_vs_panel` compare the family controls with the panel. Controls
  in two copies give about 2 (flag `controls_copy_number`), and a status that changes with the
  panel expectation is flagged `panel_disagrees`.
- With `--cds` (coding sequences of candidate and controls, ids as gene or protein ids), a large
  GC difference is flagged `gc_mismatch`. Illumina libraries made with PCR under-cover GC-rich
  DNA, the main cause of genes missing from short-read assemblies, and the same bias lowers the
  reads of a GC-rich candidate. `gc_factor` is the coverage the panel predicts at the GC of the
  candidate over that at the GC of the controls; outside 0.7 to 1.4 it is flagged `gc_bias`, and
  `--gc-correct` applies it to the expected count.

The panel makes the search slower in proportion to its size; 100 to 200 genes are enough.

## Statistics

- `ci_low`, `ci_high`: exact Poisson limits of the candidate count over the expected count, as in
  the published census.
- `ci_low_cond`, `ci_high_cond`, `p_cond_if_present`: exact limits of the ratio of the two read
  rates conditional on the total, so the uncertainty of the control count is included. With few
  control reads these are noticeably wider.
- `copy_state`, `copy_state_log10_lr`: the ratio state, among 0 (absent), 0.5 (one copy where
  the controls have two, a heterozygous deletion or a hemizygous gene), 1 and 2 (duplicated),
  with the highest likelihood, and how much more likely it is than the second best, in log10 units.

## Nucleotide mode

Homeologs of an allopolyploid and recent duplicates can encode the same protein and differ at a
few nucleotides only, so a protein search cannot tell them apart. In nucleotide mode the family
is a FASTA of coding sequences (ids as in `proteins.tsv`) and reads are aligned with bwa-mem2
keeping all alignments:

    readloss makedb --family cds.fna --nt --out fam                     # bwa-mem2 index
    readloss selftest --family cds.fna --nt --genes genes.tsv --proteins proteins.tsv --out st.tsv
    readloss test --run SRR... --nt --db fam.fna --genes genes.tsv --proteins proteins.tsv \
        --assignable st.tsv
    readloss test --sam aligned.bam --genes genes.tsv --proteins proteins.tsv   # own alignments

The margin is in alignment-score points (with bwa-mem2 defaults one mismatch costs 5, so the
default margin of 5 asks for one difference; with minimap2 `-x sr` use 10), and the default
minimum identity is 95%. `selftest --nt` simulates reads of each coding sequence with sequencing
errors (`--error`) and, if asked, divergence. 

## Sensitive mode

    readloss sensitive --run SRR11971489 --queries queries.faa --family family.faa \
        --genes genes.tsv --proteins proteins.tsv

tBLASTn of the candidate and control proteins against the reads, then BLASTx of every read
with a hit against the whole family. It finds more divergent reads and suits distant queries
or runs with few reads. It counts reads rather than spots, applies no alignment filters, and
counts a tie between the candidate and another member for the candidate, which is
conservative for a test of absence. The genome tests of the doublecortin study used this mode with
`--rule census`, which reproduces their counts exactly; the default symmetric rule applies the
margin and identity of the DIAMOND mode, so paralog fragments no longer count for the candidate.
`--assignable` and `--copies` work here too; the fractions of `selftest` describe the DIAMOND
search, so for this mode they are an approximation.

## Choosing the depth

The reads needed depend on genome size and read length, and in the doublecortin example they
range from 0.5 to 4.9 expected candidate reads per million spots. Estimate the yield of a run
with a short streamed pilot and download what reaches the minimum of expected reads; put the
recommended number in a `spots` column of `runs.tsv` and `batch` uses it for that run:

    readloss depth --run SRR23104325 --db fam.dmnd --genes genes.tsv --proteins proteins.tsv

With too few reads the test returns `uninformative` rather than a wrong call. The recommendation
aims at a call (10 expected reads, times the safety factor). To also exclude a partial presence,
for example to bring the upper limit of an absence below 0.10, aim at about 40 expected reads
(`readloss depth --min-expected 25`, with the default safety factor; keep the default in `test` and `batch`). `depth` also reads the SRA metadata and
gives no recommendation for runs that are not whole-genome libraries.

## Diagnostics and warnings

Every result carries diagnostics computed from the same hit table, and a `flags` column that is
empty when nothing looks wrong.

| Column | Meaning |
|---|---|
| `control_fold`, `control_p` | Agreement between controls in reads per aa, and a chi-square test |
| `ratio_loo_min`, `ratio_loo_max` | Ratio recomputed leaving out each control |
| `p_miss_one_copy` | Chance of an absence call if the candidate were present in one copy |
| `discarded_fraction`, `discarded_identity` | Candidate reads removed by the rule, and how similar they were |
| `identity_gap` | Identity of control reads that pass the candidate threshold, minus candidate identity |
| `expected_if_absent`, `p_leakage` | Candidate reads expected from control reads the rule misassigns (selftest), and the chance of the observed reads from that alone |
| `breadth`, `breadth_expected`, `largest_gap_aa` | Coverage along the candidate protein |

| Flag | What to do |
|---|---|
| `controls_disagree` | One control may not be single copy or may collect foreign reads; check it or replace it |
| `call_depends_on_one_control` | Treat the call with caution; add a control |
| `low_power_for_one_copy` | Download more spots before trusting an absence |
| `rule_may_discard_true_reads` | Close paralogs; calibrate the margin and identity for this family |
| `divergent_candidate` | Use queries from a closer species or the sensitive mode |
| `possible_partial_loss` | Part of the gene may be missing; inspect where the reads fall |
| `low_assignable_fraction` | The rule can assign under half of the candidate reads (from `selftest`); the status is set to uninformative. Use the nucleotide mode |
| `leakage_explains_candidate` | The candidate reads are no more than control reads misassigned to it (from `selftest`); the status is set to uninformative |
| `possible_pseudogene` | Many candidate reads carry stop codons: a pseudogene or a processed retrocopy may give reads although the gene is lost |
| `possible_missing_paralog` | Candidate reads beat every known member yet look like another gene, bunched in one domain; add the missing paralog |
| `gc_mismatch`, `gc_bias` | Candidate and controls differ in GC; use controls of similar GC, a panel and `--gc-correct` |
| `controls_copy_number` | Controls collect reads at a rate unlike the panel; set `copies` or choose other controls |
| `panel_disagrees` | The panel gives another status; check the controls |
| `short_reads` | Reads are short for 30 aa alignments (museum or ancient DNA); lower `--min-aln` and rerun `selftest --length` |
| `sex_unknown_for_sex_linked_gene` | Give the sex or add a marker |
| `not_expected_in_this_sex` | A Y or W gene in the homogametic sex: nothing to test |
| `library_not_wgs` | Not a random whole-genome library; the status is uninformative |
| `library_selection_pcr` | A WGS run recorded with selection PCR, often an amplified random library; check that it is not an amplicon |
| `controls_collect_distant_reads` | Over half of the control reads are far from the controls: genes outside the family share a domain with them (kinases, helicases, zinc fingers). Add the closest of those genes to the family as `other` |
| `aligned_sorted_run` | Submitted as aligned reads and the reads tested cluster by position; test the whole run or the original FASTQ |
| `aligned_run_checked` | Submitted as aligned reads, but the reads tested are in sequencing order (`spot_spread` at least 0.005); the call stands |
| `pooled_sample` | Several individuals in one run; the ratio is a mixture |
| `candidate_absent_from_specimen_species` | The family has no candidate sequence of the specimen's species; an absence needs `assignable_loo` of at least 0.5 |
| `specimen_species_unknown` | The species was not given and the control reads do not point to one; give `--species` |
| `candidate_reference_distant` | No candidate sequence of the specimen's species (or unknown species) and `assignable_loo` below 0.5: a low ratio is scored uninformative. Add candidate sequences of closer species, name the specimens' relatives with `--loo-species` if a distant outgroup gives the smallest fraction, or use a specimen known to carry the gene to check |
| `presence_from_unannotated_copy` | Nucleotide mode: the family holds the candidate of the specimen's own species, yet the reads match it below 98.5%; they come from another copy not in the family, and the presence is uninformative. Find the copy (`readloss reads` writes the candidate reads; BLAST them) and add it as `other` if it is annotated |
| `repeat_pileup_masked` | A stretch of a gene collected far more reads than the rest of it, usually a repeat-derived exon, and was masked; check `masked_aa`, and prefer isoforms without the repeat |
| `possible_contamination` | A few candidate reads far closer to the queries than the control reads: DNA of another species (contamination, index hopping, reference DNA) |

`readloss report --results results.tsv --plot ratios.pdf` summarises calls and warnings for a batch.

When a call looks wrong, `readloss reads --hits run.hits.tsv --genes genes.tsv --proteins proteins.tsv
--out cand.fa` (or `--sam` in nucleotide mode) writes the reads counted for the candidate. BLAST them
against a nucleotide database or the genome of the closest species: reads of a gene missing from
the family point to it, and it can then be added as `other`.

## Figures to decide what to trust

`readloss plot` draws one figure per decision and writes, next to each image, a TSV with the values
drawn (`selftest.data.tsv` for `selftest.png`), so it can be redrawn in R or Python.

| Figure | Question | Command |
|---|---|---|
| `selftest` | Before a screen: can the rule assign each gene's reads to it, and where do the rest go? | `readloss plot selftest --selftest selftest.tsv --out selftest.png` |
| `power` | After a screen: which calls rest on too few expected reads? | `readloss plot power --results results.tsv --out power.png` |
| `coverage` | One run: do the candidate reads cover the whole protein, or bunch in one domain? | `readloss plot coverage --results results.tsv --run SRR... --genes genes.tsv --proteins proteins.tsv --family-fasta family.faa --out cov.png` |
| `margins` | One run: how many reads sit near the margin and identity limits of the rule? | as `coverage`, with `margins` |
| `identity` | One run: are candidate reads as similar to the queries as control reads? | as `coverage`, with `identity` |

The family includes orthologs of several species with different lengths, so read positions are
only comparable after mapping them to one reference protein per gene (the one whose length is
closest to `length_aa`). Give `--family-fasta family.faa` to `test`, `batch` and `plot`: coverage,
`breadth`, `largest_gap_aa` and `possible_partial_loss` are then exact; without it they are approximate.

## Large screens with Snakemake

    snakemake -s workflow/Snakefile --configfile workflow/config.yaml --cores 16

Each run is an independent job, so the same workflow runs on a cluster with the executor of the
scheduler (for example `--executor slurm --jobs 50`). Failed downloads are retried, and the
results are gathered into one table with the report and a figure.

## Assignment rule

Alignments of at least 30 aa. Each read goes to the gene of its best hit.

- A read of the candidate counts only if it beats the best hit to any other gene by at least
  5 bits and has at least 75% identity.
- A read of a control counts only if it beats the best hit to the candidate by at least 5 bits.
- A tie never counts for the candidate or a control, whatever the gene names.

This is the `symmetric` rule, the default. Reads that cannot tell the
candidate from a control are removed from both sides, so the ratio is not biased when the two
are nearly identical, as homeologs of an allopolyploid or recent duplicates. The rule of the
doublecortin census, under which only candidate reads had to pass the margin and ties went to the
gene with the later name, is kept as `--rule census` and reproduces the doublecortin census
exactly. With a candidate nearly identical to its control the census rule can call a present
gene absent.

The rule is set with `--rule`, `--min-aln`, `--margin` and `--min-identity` and can be
calibrated with `readloss calibrate` on species of known status.

## Detectability: selftest

The ratio assumes that reads of the candidate and of the controls can be assigned to their
genes. Run `selftest` once per family to check it:

    readloss selftest --family family.faa --genes genes.tsv --proteins proteins.tsv --out selftest.tsv
    readloss test --run SRR11971489 --db fam.dmnd --genes genes.tsv --proteins proteins.tsv \
        --assignable selftest.tsv

`selftest` cuts every candidate and control protein into fragments the length of a read
(`--length 50` aa for 150 nt reads), can add random substitutions to mimic a divergent species
(`--divergence 0.1`), searches them against the family with the settings of the real search (give the
same `--max-targets`) and
applies the same rule. It reports, for each gene, the fraction of fragments assigned back to it.
With `--assignable` the expected count uses those fractions,

    expected = control reads / sum(control length x assignable) x candidate length x assignable

and a candidate with an assignable fraction below 0.5 is scored uninformative. The threshold comes from the validation ([validation.md](validation.md)). `selftest` also records the fraction of each control's
fragments given to the candidate; the result then reports `expected_if_absent`, the candidate
reads that misassigned control reads alone would produce, and a presence that this leakage
explains (`p_leakage` above 0.05) is scored uninformative. Reads simulated in another way, for example at the nucleotide level for
homeologs, can be evaluated with `selftest --hits`, naming each read `GENE::anything`.

`selftest` also measures how the candidate fares without a sequence of its own species. For each
species with a candidate sequence, its candidate fragments are assigned again after removing
their hits to that species' candidate, while that species' controls stay, as for a specimen whose
candidate is unannotated. The candidate row gives the fraction per species
(`assignable_loo_by_species`) and their median (`assignable_loo`); `test` uses the smallest of them
when the specimen's species has no candidate sequence (see "Species of the proteins and of the
specimen"). The leave-species-out needs proteins with species; in protein mode the candidate
fragments are searched a second time keeping every hit.

A gene on its way to loss often evolves faster than its controls. `--divergence-table` (gene,
divergence) gives each gene its own rate, estimated for example from the identity between
orthologs in related assemblies, and `--gamma-alpha 0.5` makes rates vary along the protein in
blocks of 20 sites, as conserved domains alternate with fast linkers.

## Interpreting a call

- A call is about the specimen sequenced, not the species. Gene presence and absence vary within
  species, a heterozygous deletion gives about 0.5, and a pooled run gives a mixture. Test more
  than one individual before calling a loss for a species.
- Absent means that the coding sequence is missing from the reads. Present means that reads of
  it were found; a pseudogene or a processed retrocopy can give them, so check
  `possible_pseudogene` and, for function, use assembly-based tests of inactivating mutations.
- The test needs whole-genome reads. A gene can also be missed when it is far more divergent than
  its queries; use queries from the closest species and `selftest` with that divergence.

The counting unit is the spot. `fastq-dump --split-spot` writes both mates of a pair under
the same identifier, so a pair whose two mates hit the family counts once.
