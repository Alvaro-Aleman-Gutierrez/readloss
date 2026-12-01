"""Local reads: FASTA/FASTQ, gzip, pairs in two files, and local paths in batch."""
import csv
import gzip
import os

from readloss import cli, pipeline

EX = os.path.join(os.path.dirname(__file__), "..", "ejemplos", "dcx")
G = ["--genes", os.path.join(EX, "genes.tsv"), "--proteins", os.path.join(EX, "proteins.tsv")]


def fq(path, names, gz=False):
    op = gzip.open if gz else open
    with op(path, "wt") as fh:
        for n in names:
            fh.write(f"@{n}\nACGTACGT\n+\nIIIIIIII\n")
    return str(path)


def test_spot_name_keeps_sra_spots_apart():
    assert pipeline.spot_name("r7/1") == pipeline.spot_name("r7/2") == "r7"
    assert pipeline.spot_name("M01:1:FC:1:1:5:9 1:N:0:1") == pipeline.spot_name("M01:1:FC:1:1:5:9 2:N:0:1")
    assert pipeline.spot_name("SRR1.1") != pipeline.spot_name("SRR1.2")


def test_two_mate_files_count_pairs(tmp_path):
    r1 = fq(tmp_path / "s_R1.fq.gz", ["a/1", "b/1", "c/1"], gz=True)
    r2 = fq(tmp_path / "s_R2.fq.gz", ["a/2", "b/2", "c/2"], gz=True)
    out = tmp_path / "o.fa"
    assert pipeline.write_local_reads([r1, r2], out) == 3
    names = [l[1:].strip() for l in open(out) if l.startswith(">")]
    assert names == ["a", "b", "c", "a", "b", "c"]


def test_interleaved_fasta_counts_spots(tmp_path):
    p = tmp_path / "i.fa"
    p.write_text(">a/1\nACGT\nAC\n>a/2\nGGTT\n>b/1\nTTTT\n>b/2\nAAAA\n")
    out = tmp_path / "o.fa"
    assert pipeline.write_local_reads([str(p)], out) == 2
    assert open(out).read().startswith(">a\nACGTAC\n")


def fake_search(rows):
    def run(query, db, out, threads=4):
        list(open(query))                            # read the pipe to the end, as DIAMOND does
        with open(out, "w") as o:
            o.write(rows)
        return out
    return run


HITS = ("a\tCaraur_LOC113084161_113084161\t99\t50\t100\t1\t50\n"
        "b\tDanrer_dclk1a_558997\t99\t50\t100\t1\t50\n")


def test_test_with_two_local_files(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "_search_fn", lambda a: fake_search(HITS))
    r1 = fq(tmp_path / "x_R1.fastq", ["a/1", "b/1"])
    r2 = fq(tmp_path / "x_R2.fastq", ["a/2", "b/2"])
    out = tmp_path / "r.tsv"
    cli.main(["test", "--reads", r1, r2, "--db", "fake.dmnd", "--workdir", str(tmp_path / "w"),
              "--out", str(out)] + G)
    row = next(csv.DictReader(open(out), delimiter="\t"))
    assert row["label"] == "x" and row["spots"] == "2" and row["observed"] == "1"


def test_batch_reads_column(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "_search_fn", lambda a: fake_search(HITS))
    fq(tmp_path / "y_R1.fq", ["a/1", "b/1"])
    fq(tmp_path / "y_R2.fq", ["a/2", "b/2"])
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\tlabel\treads\n\tmine\ty_R1.fq,y_R2.fq\n")          # paths relative to runs.tsv
    out = tmp_path / "res.tsv"
    args = ["batch", "--runs", str(runs), "--db", "fake.dmnd", "--workdir", str(tmp_path / "w"),
            "--out", str(out)] + G
    cli.main(args)
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert len(rows) == 1 and rows[0]["label"] == "mine" and rows[0]["spots"] == "2"
    cli.main(args)                                                          # resumes: nothing added
    assert len(list(csv.DictReader(open(out), delimiter="\t"))) == 1
