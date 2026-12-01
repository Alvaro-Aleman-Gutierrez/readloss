# Validation of readloss

## Design tests

Three tests with a known answer, run blind (every specimen tested under the hypothesis that the gene
is there) on public whole-genome reads, 15 to 30 million spots per run in four blocks:

- **Y gametologs of placental mammals** (truth: the sex of each specimen). DDX3Y, UTY and ZFY are on
  the Y of all placentals studied (Martínez-Pacheco et al. 2020, Genome Biol Evol 12:2015); each has
  an X gametolog 78-96% identical in protein. 28 runs of human, cattle, pig, sheep, dog and horse,
  with the X gametolog and an autosomal paralog (ZNF711 for ZFY) as controls. Horse has no Y
  sequences in RefSeq and was tested with those of the other species.
- **CHD1W of passerine birds** (truth: females ZW carry it, males ZZ do not), 8 runs of 4 species,
  CHD2 and CHD7 as controls and CHD1Z as a listed paralog.
- **PON1 of marine mammals**, inactivated by point lesions but not deleted in cetaceans, sirenians
  and two seals (Meyer et al. 2018, Science 361:591), and intact in walrus, fur seal, hippopotamus
  and five domestic species; 17 runs, PON2 and PON3 as controls. The right call is "present".

These tests were run while the method was being developed, and their results were used to set the
rules; they are summarized here by kind of outcome rather than as a final score (the final test is
below):

- UTY, 78-81% identical in protein to its X gametolog, was assignable in protein mode (selftest
  0.65) and was called correctly in most runs.
- DDX3Y and ZFY (88-96% identity) and CHD1W gave assignable fractions below 0.5 in protein mode
  (0.31-0.34), so every protein call was uninformative. Nucleotide mode resolved them; CHD1W was
  called correctly in all 8 bird runs in nucleotide mode (0 / 0 / 8 in protein mode).
- PON1 was called present in 11 runs and uninformative in 6, never absent.
- Nucleotide mode needs coding sequences of the same species: male horse reads matched the Y
  sequences of other species at 95.6-98.0%, lost about half their reads to the 95% threshold and
  gave false intermediate ratios, now scored uninformative (`candidate_reference_divergent`).
- Point lesions are rarely inside a read, so `possible_pseudogene` fired in one of the nine genes
  inactivated in marine mammals (dugong): presence of reads says nothing about function.
- Four human runs stored as sorted CRAM were not tested (`aligned_sorted_run`; the hit tables of a
  first attempt give a `spot_spread` of 0.000001, against 0.059 or more in 195 runs in sequencing
  order); the same people were tested with their FASTQ submissions. Two pig runs whose WGS
  libraries are recorded with selection PCR were tested with the warning `library_selection_pcr`
  and called correctly.
- Five rules came out of this validation: the assignable threshold of 0.5, the leakage
  expectation (`expected_if_absent`), the identity of control reads filtered like candidate reads,
  presence calls from an unlisted paralog (`presence_from_unlisted_paralog`, human UTY in women in
  protein mode) and the divergent nucleotide reference.

## Tests on new species

The design tests above were used to set the rules they check. Three further rounds used species and
runs never seen before, with the code frozen and the protocol written before any read was searched.
The first two were development tests: each found faults that were then fixed. The third is the
final test of the released code. Protocols, run lists and per-call tables will be deposited with
the paper. Every specimen was tested blind as male; the truth is the recorded sex.

Genes: DDX3Y, UTY, ZFY and KDM5D in all rounds, with EIF1AY in round 4 and USP9Y in rounds 5 and 6.

**Development tests (rounds 4 and 5; 83 runs of 18 species).** Faults found and fixed:

- No candidate sequence close to the specimen (round 4). KDM5D has RefSeq proteins of human and dog
  only, and male bovids and camelids lost their reads to the controls of their own species. Fixed by
  the reference-distance rule (see
  [reference.md](reference.md#species-of-the-proteins-and-of-the-specimen)), which round 5 confirmed:
  no false absence in rabbit, red deer or alpaca, most of whose calls became uninformative.
- Hit lists cut at five targets (round 5), which gave false presences of DDX3Y in females. Fixed by
  reporting every target.
- Alu-derived exons in primate proteins (rounds 4 and 5), which inflated the expected count of KDM5D
  and gave false absences in males. Fixed by masking repeat pile-ups.

**Final test (round 6; 36 runs of marmoset, vervet, baboon, donkey, tiger and ferret).** The six
guinea pig runs picked were reduced-representation libraries and were refused. Calls (correct /
wrong / uninformative), with the species of each specimen given:

| Mode | Females | Males |
|---|---|---|
| Protein | 10 / 2 / 78 | 27 / 0 / 63 |
| Nucleotide | 19 / 1 / 70 | 45 / 0 / 45 |

- No wrong call in males, and none in vervet, baboon, donkey, tiger or ferret.
- In two marmoset females DDX3Y first came out present in nucleotide mode (ratio 0.6-0.9) while every
  other Y gene was absent. Their reads matched the marmoset DDX3Y sequence at 96-97%, against 99% in
  males: they come from another DDX3-like copy that RefSeq does not annotate. Adding the annotated
  marmoset DDX3X-like copies did not solve it (the Y copies took the true reads of males). The rule
  `presence_from_unannotated_copy` was added after this round: in nucleotide mode, a presence whose
  reads match the candidate of the specimen's own species poorly is uninformative. On the three
  rounds it changed four calls: the three marmoset presences of DDX3Y (two above and the third
  female) and one true presence of DDX3Y in a macaque male, all now uninformative. The table above
  includes it; without it, nucleotide mode in females was 19 / 4 / 67.
- The remaining wrong calls are in the third marmoset female, which has a few reads of four Y genes
  (ratios 0.1-0.2): compatible with the blood chimerism of marmoset twins or with contamination,
  unverified.
- The criterion fixed in advance (no wrong call in protein mode, at most 1 in 50 in nucleotide mode)
  was not met in protein mode (2 of 39 informative calls wrong); nucleotide mode met it (1 of 65).
  Without the doubtful female, 0 of 37 and 0 of 64.

**What this means in practice.** Calls are reliable mainly where the family holds candidate and
control sequences of the specimen's species or a close one. Without them readloss mostly declines
to call (donkey, tiger and ferret: 25 to 29 of 30 calls per mode uninformative) rather than calling
wrongly. A copy of the gene missing from the family can still produce a false presence when the
specimen's own candidate sequence is not in the family; read the flags, BLAST the candidate reads
(`readloss reads`), and treat a presence carried by one control or by disagreeing controls as
unconfirmed.
