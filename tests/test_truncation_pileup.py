"""Hit lists cut by the search and reads piled on a repeat-derived segment.

Held-out round 5: with 9 DDX3Y orthologs in the family and DIAMOND -k 5, reads of female primates
listed only DDX3Y orthologs and counted for it; Alu-derived exons of primate KDM5B and KDM5D took
hundreds of thousands of reads and made the expected count of KDM5D absurd.
"""
from readloss import assign, family, stats


def fam(tmp):
    (tmp / "g.tsv").write_text("gene\trole\tlength_aa\tlocation\ncand\tcandidate\t300\tY\n"
                               "ctrl\tcontrol\t300\tX\nauto\tcontrol\t300\tautosome\n")
    ids = {f"S{i}_Y": "cand" for i in range(6)}
    ids.update({"S0_X": "ctrl", "S1_X": "ctrl", "S0_A": "auto"})
    (tmp / "p.tsv").write_text("protein_id\tgene\n" + "".join(f"{p}\t{g}\n" for p, g in ids.items()))
    f = family.load(tmp / "g.tsv", tmp / "p.tsv")
    f.assignable = {"cand": 1.0, "ctrl": 1.0, "auto": 1.0}
    return f


def test_full_list_of_candidate_orthologs_is_not_a_candidate_read(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("".join(f"r\tS{i}_Y\t86\t44\t{84 - i * 0.5}\t1\t44\n" for i in range(5)))
    rule = assign.Rule(max_targets=5)
    c = assign.assign(assign.read_hits(h, f, rule), f, rule)
    assert c.by_gene.get("cand", 0) == 0 and c.discarded == 1 and c.truncated == 1
    # without the cut (k = all) the same list means no competitor at all
    c = assign.assign(assign.read_hits(h, f), f)
    assert c.by_gene["cand"] == 1


def test_full_list_with_a_clear_gap_still_counts(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("r\tS0_Y\t100\t50\t100\t1\t50\n" +
                 "".join(f"r\tS{i}_Y\t80\t50\t{80 - i}\t1\t50\n" for i in range(1, 5)))
    rule = assign.Rule(max_targets=5)
    c = assign.assign(assign.read_hits(h, f, rule), f, rule)
    assert c.by_gene["cand"] == 1


def test_short_list_is_complete(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("r\tS0_Y\t90\t50\t84\t1\t50\nr\tS1_Y\t90\t50\t84\t1\t50\n")
    rule = assign.Rule(max_targets=5)
    c = assign.assign(assign.read_hits(h, f, rule), f, rule)
    assert c.by_gene["cand"] == 1 and c.truncated == 0


def test_control_read_with_cut_list_is_bounded_too(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("r\tS0_X\t99\t50\t100\t1\t50\nr\tS1_X\t98\t50\t99\t1\t50\n")
    rule = assign.Rule(max_targets=2)
    c = assign.assign(assign.read_hits(h, f, rule), f, rule)
    assert c.by_gene.get("ctrl", 0) == 0 and c.control_discarded["ctrl"] == 1


def pile(tmp, n_pile=2000):
    rows = []
    for i in range(300):                     # even coverage of both controls: one read every 3 aa
        p = 1 + (i % 100) * 3
        rows.append(f"x{i}\tS0_X\t99\t50\t100\t{p}\t{p + 49}\n")
        rows.append(f"a{i}\tS0_A\t99\t50\t100\t{p}\t{p + 49}\n")
    for i in range(n_pile):                  # a repeat-derived exon of the autosomal control, aa 211-240
        rows.append(f"alu{i}\tS0_A\t78\t30\t45\t215\t244\n")
    for i in range(30):
        p = 1 + i * 9
        rows.append(f"y{i}\tS0_Y\t99\t50\t100\t{p}\t{p + 49}\nY{i}\tS0_X\t80\t50\t70\t{p}\t{p + 49}\n")
    h = tmp / "h.tsv"
    h.write_text("".join(rows))
    return h


def test_pileup_is_masked_and_length_reduced(tmp_path):
    f = fam(tmp_path)
    c = assign.assign(assign.read_hits(pile(tmp_path), f), f)
    assert c.masked == {"auto": 30} and c.masked_reads["auto"] == 2030     # the pile and the even reads starting in that bin
    assert c.by_gene["auto"] <= 300
    s = assign.summarise(c, f, sex="male")
    assert "repeat_pileup_masked" in s["flags"] and s["masked_aa"] == "auto:30"
    assert s["status"] != stats.ABSENT


def test_without_mask_the_pileup_would_make_an_absence(tmp_path):
    f = fam(tmp_path)
    old = assign.PILE_MIN
    try:
        assign.PILE_MIN = 10 ** 9
        s = assign.summarise(assign.assign(assign.read_hits(pile(tmp_path, 20000), f), f), f, sex="male")
        assert s["status"] == stats.ABSENT
    finally:
        assign.PILE_MIN = old


def test_even_coverage_is_never_masked(tmp_path):
    f = fam(tmp_path)
    c = assign.assign(assign.read_hits(pile(tmp_path, 0), f), f)
    assert c.masked == {}
