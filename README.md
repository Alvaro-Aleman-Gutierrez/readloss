# readloss

Test whether a gene is lost from a genome, or only missing from its assembly, using raw
whole-genome reads. Each read is assigned to its best hit among all members of the gene family,
and the reads of the candidate gene are compared with those expected from single-copy paralogs
of the same family:

    expected = (control reads / summed control length in aa) x candidate length
    ratio    = observed / expected

By default a ratio of 0.10 or less is called absent, 0.30 or more present, values in between
intermediate (repeated automatically with more reads), and runs with fewer than 10 expected reads
uninformative. Each call comes with exact confidence limits, the most likely copy-number state
and a list of warnings.

A call of present means that reads of the coding sequence were found; it does not rule out a
pseudogene. A call is about the specimen sequenced, not the species.

## Does readloss fit my gene and data?

- **Gene:** any protein-coding gene with a paralog of the same family that is single copy in
  your group, which serves as the control.
- **Group:** not tied to one; it has been validated in fishes, mammals and birds.
- **Data:** whole-genome short reads, from the SRA or your own. Your own reads (`--reads`,
  `--sam`, `--hits`) are analysed on your computer and are never uploaded; give the sex of the
  specimen for sex-linked genes.

## Install

    conda env create --solver libmamba -f environment.yml      # or: mamba env create -f environment.yml
    conda activate readloss
    pytest

or with Docker

    docker build -t readloss .
    docker run --rm -v "$PWD":/data readloss --help

## Input: the gene family

A protein FASTA with every member of the family, and two tables.

`genes.tsv`

    gene    role       length_aa   location
    DCX     candidate  357         autosome
    dclk1a  control    770         autosome
    dclk2a  control    826         autosome
    dclk3   other      0           autosome

`proteins.tsv`

    protein_id                    gene     species
    Astmex_dclk1a_103021309       dclk1a   Astmex
    ...

- **Include every paralog**, also those that are neither candidate nor control (role `other`).
  Otherwise reads of a missing paralog count for the candidate.
- **Include the candidate and controls of the specimen's species, or of the closest annotated
  relative.** Without a close candidate sequence an absence cannot be trusted; readloss then
  scores it uninformative (see "Species" below).
- **Controls** must be single-copy genes. After a genome duplication give their copy number in an
  optional `copies` column (or per run in `runs.tsv`).
- **`location`** (`autosome`, `X`, `Y`, `Z`, `W`) scales sex-linked genes by the specimen's sex,
  given with `--sex`, read from the SRA metadata, or inferred from a `marker` gene.

### Species

Give the species of each protein (a `species` column, or an identifier prefix before the first
underscore, as above) and of the specimen (`--species Astmex`, or a `species` column in
`runs.tsv`). When the family has no candidate sequence of the specimen's species, a low ratio is
only called absent if `selftest` shows that the candidate is still assignable without its own
sequence (`assignable_loo` ≥ 0.5). By default this is the smallest fraction over every species of
the family; with `--loo-species` it is the smallest over the species that stand for your specimens
(for example the members of their order), so that a distant outgroup in the family does not decide.

## Use

    readloss makedb   --family family.faa --out fam
    readloss selftest --family family.faa --genes genes.tsv --proteins proteins.tsv --out selftest.tsv
    readloss test     --run SRR... --species Astmex --db fam.dmnd \
                      --genes genes.tsv --proteins proteins.tsv --assignable selftest.tsv
    readloss batch    --runs runs.tsv --db fam.dmnd --genes genes.tsv --proteins proteins.tsv \
                      --assignable selftest.tsv --out results.tsv
    readloss report   --results results.tsv --plot ratios.pdf

- `selftest` runs once per family. It checks that the reads of each gene can be told apart from
  those of its paralogs; a candidate with less than half of its reads assignable is scored
  uninformative.
- `--stream` sends the download straight into DIAMOND, so no reads are written to disk. Only the
  table of reads that hit the family is kept; later analyses can start from it with `--hits`.
- `batch` takes a `runs.tsv` with a `run` column and optional `sex`, `species`, `spots`, `copies`
  and `reads` columns.
- `readloss depth --run SRR...` estimates from a short pilot how many spots a run needs.
- `readloss reads --hits run.hits.tsv ...` writes the reads counted for the candidate as FASTA. BLAST
  them when a call looks wrong: reads of a gene missing from the family show up this way.

**Local reads** (FASTA or FASTQ, plain or gzip; give the sex, since there are no SRA metadata):

    readloss test --reads sample_R1.fq.gz sample_R2.fq.gz --sex female --db fam.dmnd ...
    readloss test --sam sample.bam --nt ...          # own alignments to the coding sequences
    readloss test --hits sample.hits.tsv ...         # an existing DIAMOND table

**Nucleotide mode.** When the candidate and a paralog are nearly identical in protein (recent
duplicates, homeologs, X-Y gametologs above ~90% identity), `selftest` reports a low assignable
fraction and protein mode stays uninformative. Use the coding sequences instead (`--nt`, aligned
with bwa-mem2), ideally of the specimen's own species:

    readloss makedb   --family cds.fna --nt --out fam
    readloss selftest --family cds.fna --nt --genes genes.tsv --proteins proteins.tsv --out st.tsv
    readloss test --run SRR... --nt --db fam.fna --genes genes.tsv --proteins proteins.tsv --assignable st.tsv

**Large screens.** `workflow/Snakefile` runs one job per run, locally or on a cluster:

    snakemake -s workflow/Snakefile --configfile workflow/config.yaml --cores 16

## Worked example

`ejemplos/dcx/` holds the doublecortin family and four hit tables of species of known status, so
the commands can be tried offline:

    zcat ejemplos/dcx/hits/Paedocypris_micromegethes_SRR11971489.hits.tsv.gz > paedocypris.hits.tsv
    readloss test --hits paedocypris.hits.tsv --label Paedocypris_micromegethes \
        --genes ejemplos/dcx/genes.tsv --proteins ejemplos/dcx/proteins.tsv

*Paedocypris micromegethes* lacks the gene: 1 candidate read against 72 expected, ratio 0.014,
status `absent`.

With the selftest, as recommended for real screens (the family includes distant vertebrates, so
the leave-species-out fraction is taken over the fishes *Carassius auratus* and *Astyanax mexicanus*):

    readloss selftest --family ejemplos/dcx/family.faa --genes ejemplos/dcx/genes.tsv \
        --proteins ejemplos/dcx/proteins.tsv --out dcx_selftest.tsv
    readloss test --hits paedocypris.hits.tsv --label Paedocypris_micromegethes \
        --genes ejemplos/dcx/genes.tsv --proteins ejemplos/dcx/proteins.tsv \
        --assignable dcx_selftest.tsv --loo-species Caraur,Astmex

## Reading the result

The main columns are `status`, `ratio`, `ci_low`, `ci_high`, `observed`, `expected` and `flags`.
`flags` is empty when nothing looks wrong. The flags you are most likely to see:

| Flag | Meaning |
|---|---|
| `low_assignable_fraction` | The candidate cannot be told from a paralog in this mode; status uninformative. Try nucleotide mode |
| `candidate_reference_distant` | No close candidate sequence in the family; a low ratio is uninformative. Add the candidate of a closer species |
| `controls_disagree`, `call_depends_on_one_control` | The controls do not agree; treat the call as unconfirmed |
| `low_power_for_one_copy` | Too few reads to trust an absence; download more spots |
| `possible_missing_paralog` | Candidate reads look like an unlisted gene; add it to the family |
| `presence_from_unannotated_copy` | Nucleotide mode: the reads do not match the candidate of the specimen's own species; they come from another copy, so the presence is uninformative |
| `possible_pseudogene` | Many candidate reads carry stop codons |
| `library_not_wgs`, `aligned_sorted_run`, `pooled_sample` | The run is not a usable whole-genome sample |

The full list of columns, flags and options is in [docs/reference.md](docs/reference.md).

## Validation

readloss was developed on a census of doublecortin in 243 cypriniform specimens, then tested on
Y-linked genes of mammals, CHD1W of birds and PON1 of marine mammals, where the true answer is
known, and on species and runs not used to write it. In the final test (36 runs of six mammal
species) no male lost a Y gene by mistake and no call was wrong in five of the six species; the
three wrong calls were in one marmoset female whose few Y reads fit male cells from its twin.
Calls are reliable mainly when the family holds sequences of the specimen's species or a close
one; otherwise readloss mostly returns uninformative. Details in
[docs/validation.md](docs/validation.md).

## Citation

If you use readloss, please cite the software:

Alemán-Gutiérrez, A. (2026). readloss (Version 1.0.1) [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.24800854

and the study in which the method was developed:

Alemán-Gutiérrez, A. (2026). Cypriniform fishes lost doublecortin repeatedly despite strong
purifying selection on the gene. EcoEvoRxiv. https://doi.org/10.32942/X2J97B

The validation data are archived at https://doi.org/10.5281/zenodo.24800859.

## License

MIT
