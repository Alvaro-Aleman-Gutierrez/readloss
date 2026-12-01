"""Command line on the example hit tables (no download)."""
import csv
import gzip
import io
import os
import shutil
from contextlib import redirect_stdout

from readloss import cli

EX = os.path.join(os.path.dirname(__file__), "..", "ejemplos", "dcx")
G = ["--genes", os.path.join(EX, "genes.tsv"), "--proteins", os.path.join(EX, "proteins.tsv"), "--rule", "census"]


def unzip(tmp, stem):
    p = tmp / f"{stem}.tsv"
    with gzip.open(os.path.join(EX, "hits", f"{stem}.hits.tsv.gz"), "rt") as a, open(p, "w") as b:
        shutil.copyfileobj(a, b)
    return str(p)


def run(args):
    buf = io.StringIO()
    with redirect_stdout(buf):
        cli.main(args)
    return list(csv.DictReader(io.StringIO(buf.getvalue()), delimiter="\t"))


def test_test_hits(tmp_path):
    r = run(["test", "--hits", unzip(tmp_path, "Paedocypris_micromegethes_SRR11971489")] + G)[0]
    assert r["status"] == "absent" and r["observed"] == "1" and r["expected"] == "74.0"


def test_depth(tmp_path):
    r = run(["depth", "--hits", unzip(tmp_path, "Paramisgurnus_dabryanus_SRR23104325"),
             "--spots", "35000000"] + G)[0]
    assert abs(float(r["expected_per_million_spots"]) - 0.537) < 0.01
    assert r["recommended_spots"] == "28000000"          # 1.5 x 10 / 0.537 per M, rounded up to whole millions


def test_calibrate(tmp_path):
    s = tmp_path / "s.tsv"
    s.write_text("label\thits\tknown_status\n"
                 f"a\t{unzip(tmp_path, 'Danionella_cerebrum_ERR3284980')}\tpresent\n"
                 f"b\t{unzip(tmp_path, 'Paedocypris_micromegethes_SRR11971489')}\tabsent\n")
    rows = run(["calibrate", "--samples", str(s), "--margins", "5", "--identities", "75"] + G)
    sep = [r for r in rows if r["label"] == "SEPARATION"][0]
    assert sep["status"] == "separated" and abs(float(sep["ratio"]) - 0.774) < 1e-3


def test_reads_writes_the_counted_candidate_reads(tmp_path, capsys):
    (tmp_path / "g.tsv").write_text("gene\trole\tlength_aa\ncand\tcandidate\t100\nctrl\tcontrol\t100\n")
    (tmp_path / "p.tsv").write_text("protein_id\tgene\npC\tcand\npK\tctrl\n")
    rows = ["r1\tpC\t99.0\t40\t80.0\t1\t40\tMKV\tACGTACGT",     # counted for the candidate
            "r1\tpK\t70.0\t40\t50.0\t1\t40\tMKV\tACGTACGT",
            "r2\tpC\t99.0\t40\t80.0\t1\t40\tMKV\tGGGGCCCC",     # tie with the control: discarded
            "r2\tpK\t99.0\t40\t80.0\t1\t40\tMKV\tGGGGCCCC",
            "r3\tpK\t99.0\t40\t80.0\t1\t40\tMKV\tTTTTAAAA"]     # a control read
    (tmp_path / "h.tsv").write_text("\n".join(rows) + "\n")
    out = tmp_path / "r.fa"
    cli.main(["reads", "--hits", str(tmp_path / "h.tsv"), "--genes", str(tmp_path / "g.tsv"),
              "--proteins", str(tmp_path / "p.tsv"), "--out", str(out)])
    assert out.read_text() == ">r1\nACGTACGT\n"
    assert capsys.readouterr().err.startswith("1 candidate reads written")
