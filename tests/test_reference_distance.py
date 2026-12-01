"""Candidate without a sequence in the species closest to the specimen.

Held-out validation: KDM5D has RefSeq proteins of human and dog only; male bovids and camelids,
whose KDM5C is in the family, were called absent. The rule needs the reference species closest to
the specimen (from its control reads) and the leave-species-out selftest.
"""
from readloss import assign, family, selftest, stats


def fam(tmp, species_col=False, ids=None):
    ids = ids or {"Homsap_Y": "cand", "Canlup_Y": "cand", "Homsap_X": "ctrl", "Canlup_X": "ctrl",
                  "Bostau_X": "ctrl", "Homsap_A": "auto", "Bostau_A": "auto"}
    (tmp / "g.tsv").write_text("gene\trole\tlength_aa\tlocation\ncand\tcandidate\t100\tY\n"
                               "ctrl\tcontrol\t100\tX\nauto\tcontrol\t100\tautosome\n")
    head = "protein_id\tgene\tspecies\n" if species_col else "protein_id\tgene\n"
    rows = "".join(f"{p}\t{g}\t{p.split('_')[0][::-1]}\n" if species_col else f"{p}\t{g}\n" for p, g in ids.items())
    (tmp / "p.tsv").write_text(head + rows)
    return family.load(tmp / "g.tsv", tmp / "p.tsv")


def bovine_female(tmp, n=60):
    """Control reads of a bovid: best hit to the bovine control proteins; no candidate reads."""
    rows = []
    for i in range(n):
        rows.append(f"x{i}\tBostau_X\t99\t50\t100\nx{i}\tHomsap_X\t92\t50\t90\nx{i}\tHomsap_Y\t85\t50\t80\n")
        rows.append(f"a{i}\tBostau_A\t99\t50\t100\na{i}\tHomsap_A\t93\t50\t92\n")
    p = tmp / "h.tsv"
    p.write_text("".join(rows))
    return p


def summary(f, h, loo=None, species=None):
    f.assignable = {"cand": 1.0, "ctrl": 1.0, "auto": 1.0}
    f.assignable_loo = loo
    c = assign.assign(assign.read_hits(h, f), f)
    return assign.summarise(c, f, sex="male", species=species)


def test_species_prefix_and_column(tmp_path):
    f = fam(tmp_path)
    assert f.species_of("Homsap_Y") == "Homsap" and f.species_known()
    assert f.candidate_species() == {"Homsap", "Canlup"}
    g = fam(tmp_path, species_col=True)
    assert g.species_of("Homsap_Y") == "pasmoH"


def test_identifiers_without_species_disable_the_rule(tmp_path):
    f = fam(tmp_path, ids={"c1": "cand", "k1": "ctrl", "k2": "auto"})
    assert not f.species_known()
    h = tmp_path / "h.tsv"
    h.write_text("".join(f"x{i}\tk1\t99\t50\t100\n" for i in range(60)) +
                 "".join(f"a{i}\tk2\t99\t50\t100\n" for i in range(60)))
    s = summary(f, h, loo=0.1)
    assert s["specimen_species"] == "" and "candidate_reference_distant" not in s["flags"]
    assert s["status"] == stats.ABSENT


def test_inferred_species_without_candidate_makes_absence_uninformative(tmp_path):
    f = fam(tmp_path)
    s = summary(f, bovine_female(tmp_path), loo=0.2)
    assert (s["specimen_species"], s["specimen_species_basis"], s["candidate_in_specimen_species"]) == \
        ("Bostau", "inferred", "no")
    assert s["status"] == stats.UNINFORMATIVE and "candidate_reference_distant" in s["flags"]


def test_given_species_overrides_inference(tmp_path):
    f = fam(tmp_path)
    s = summary(f, bovine_female(tmp_path), loo=0.2, species="Homsap")
    assert s["specimen_species_basis"] == "given" and s["candidate_in_specimen_species"] == "yes"
    assert s["status"] == stats.ABSENT
    s = summary(f, bovine_female(tmp_path), loo=0.2, species="Caphir")
    assert s["status"] == stats.UNINFORMATIVE and "candidate_absent_from_specimen_species" in s["flags"]


def test_absence_kept_when_selftest_assigns_without_own_species(tmp_path):
    f = fam(tmp_path)
    s = summary(f, bovine_female(tmp_path), loo=0.8)
    assert s["status"] == stats.ABSENT
    assert "candidate_absent_from_specimen_species" in s["flags"] and "candidate_reference_distant" not in s["flags"]


def test_without_loo_only_the_flag(tmp_path):
    f = fam(tmp_path)
    s = summary(f, bovine_female(tmp_path), loo=None)
    assert s["status"] == stats.ABSENT and "candidate_absent_from_specimen_species" in s["flags"]
    assert s["assignable_loo"] == ""


def test_candidate_in_inferred_species_no_flag(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("".join(f"x{i}\tHomsap_X\t99\t50\t100\nx{i}\tBostau_X\t92\t50\t90\n" for i in range(60)) +
                 "".join(f"a{i}\tHomsap_A\t99\t50\t100\n" for i in range(60)))
    s = summary(f, h, loo=0.1)
    assert s["candidate_in_specimen_species"] == "yes" and s["status"] == stats.ABSENT
    assert s["flags"].find("specimen_species") < 0


def test_species_unknown_when_reads_disagree_or_are_few(tmp_path):
    # control reads split between two species, or tied: no inference, so the loo requirement applies
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("".join(f"x{i}\tHomsap_X\t99\t50\t100\nx{i}\tBostau_X\t92\t50\t90\n" for i in range(30)) +
                 "".join(f"y{i}\tBostau_X\t99\t50\t100\ny{i}\tHomsap_X\t92\t50\t90\n" for i in range(30)) +
                 "".join(f"a{i}\tHomsap_A\t99\t50\t100\na{i}\tBostau_A\t99\t50\t100\n" for i in range(60)))
    s = summary(f, h, loo=0.2)
    assert s["specimen_species"] == "" and "specimen_species_unknown" in s["flags"]
    assert s["status"] == stats.UNINFORMATIVE
    s = summary(f, h, loo=0.7)
    assert s["status"] == stats.ABSENT


def test_presence_is_never_changed(tmp_path):
    f = fam(tmp_path)
    h = bovine_female(tmp_path)
    with open(h, "a") as o:
        for i in range(40):
            o.write(f"y{i}\tHomsap_Y\t90\t50\t100\ny{i}\tBostau_X\t85\t50\t80\n")
    s = summary(f, h, loo=0.1)
    assert s["status"] == stats.PRESENT


def test_read_hits_exclude_and_max_targets(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("r\tHomsap_Y\t99\t50\t100\nr\tCanlup_Y\t90\t50\t90\nr\tHomsap_X\t85\t50\t80\n"
                 "r\tBostau_X\t80\t50\t70\n")
    hits = assign.read_hits(h, f, exclude=lambda q, s: s == "Homsap_Y", max_targets=2)
    assert [x[1] for x in hits["r"]] == ["cand", "ctrl"] and hits["r"][0][5] == "Canlup"


def test_leave_species_out_fractions(tmp_path):
    f = fam(tmp_path)
    h = tmp_path / "frag.tsv"
    rows = []
    for i in range(10):          # human candidate fragments: dog ortholog far, human control close
        q = f"cand::Homsap_Y::{i}"
        rows.append(f"{q}\tHomsap_Y\t100\t50\t100\n{q}\tCanlup_Y\t85\t50\t80\n{q}\tHomsap_X\t84\t50\t79\n")
    for i in range(10):          # dog candidate fragments: human ortholog well above the dog control
        q = f"cand::Canlup_Y::{i}"
        rows.append(f"{q}\tCanlup_Y\t100\t50\t100\n{q}\tHomsap_Y\t95\t50\t95\n{q}\tCanlup_X\t70\t50\t60\n")
    h.write_text("".join(rows))
    fr = selftest.loo_fractions(h, f, assign.Rule(), {"Homsap": 10, "Canlup": 10})
    assert fr == {"Homsap": 0.0, "Canlup": 1.0}
    out = selftest.add_loo([{"gene": "cand", "role": "candidate"}, {"gene": "ctrl", "role": "control"}], fr)
    assert out[0]["assignable_loo"] == 0.5 and out[0]["assignable_loo_by_species"] == "Canlup:1.000;Homsap:0.000"
    assert out[1]["assignable_loo"] == ""


def test_load_assignable_reads_loo(tmp_path):
    f = fam(tmp_path)
    t = tmp_path / "st.tsv"
    t.write_text("gene\trole\tfragments\tassigned_candidate\tassignable_fraction\tassignable_loo\n"
                 "cand\tcandidate\t10\t0\t0.9\t0.3\nctrl\tcontrol\t10\t0\t0.95\t\nauto\tcontrol\t10\t0\t1.0\t\n")
    family.load_assignable(t, f)
    assert f.assignable_loo == 0.3 and f.loo_by_species == {}
    t.write_text("gene\trole\tfragments\tassigned_candidate\tassignable_fraction\n"
                 "cand\tcandidate\t10\t0\t0.9\nctrl\tcontrol\t10\t0\t0.95\nauto\tcontrol\t10\t0\t1.0\n")
    family.load_assignable(t, f)
    assert f.assignable_loo is None


def test_smallest_loo_over_species_is_used(tmp_path):
    f = fam(tmp_path)
    f.loo_by_species = {"Homsap": 0.9, "Canlup": 0.3}
    s = summary(f, bovine_female(tmp_path), loo=0.6)
    assert s["assignable_loo"] == 0.3 and s["status"] == stats.UNINFORMATIVE


def test_refseq_accessions_are_not_species(tmp_path):
    f = fam(tmp_path, ids={"NP_1.1": "cand", "XP_2.1": "ctrl", "NP_3.1": "auto"})
    assert f.species_of("NP_1.1") == "" and not f.species_known()


def test_load_assignable_reads_loo_by_species(tmp_path):
    f = fam(tmp_path)
    t = tmp_path / "st.tsv"
    t.write_text("gene\trole\tfragments\tassigned_candidate\tassignable_fraction\tassignable_loo\t"
                 "assignable_loo_by_species\ncand\tcandidate\t10\t0\t0.9\t0.4\tCanlup:0.700;Homsap:0.100\n"
                 "ctrl\tcontrol\t10\t0\t0.95\t\t\nauto\tcontrol\t10\t0\t1.0\t\t\n")
    family.load_assignable(t, f)
    assert f.loo_by_species == {"Canlup": 0.7, "Homsap": 0.1}


def test_species_tied_on_a_conserved_control_are_not_counted(tmp_path):
    # the bovine read matches the human and bovine autosomal control equally: it says nothing;
    # the X control reads, closer to the bovine protein, decide
    f = fam(tmp_path)
    h = tmp_path / "h.tsv"
    h.write_text("".join(f"a{i}\tHomsap_A\t99\t50\t100\na{i}\tBostau_A\t99\t50\t100\n" for i in range(80)) +
                 "".join(f"x{i}\tBostau_X\t99\t50\t100\nx{i}\tHomsap_X\t92\t50\t90\n" for i in range(20)))
    s = summary(f, h, loo=0.1)
    assert s["specimen_species"] == "Bostau" and s["status"] == stats.UNINFORMATIVE


def test_loo_species_keeps_a_distant_outgroup_from_deciding(tmp_path):
    import pytest
    f = fam(tmp_path)
    f.loo_by_species = {"Homsap": 0.70, "Canlup": 0.62, "Calmil": 0.40}   # Calmil: a distant outgroup
    s = summary(f, bovine_female(tmp_path), loo=0.66)
    assert s["status"] == stats.UNINFORMATIVE and "candidate_reference_distant" in s["flags"]   # smallest of all
    f.loo_species = ("Homsap", "Canlup")
    s = summary(f, bovine_female(tmp_path), loo=0.66)
    assert s["status"] == stats.ABSENT and abs(s["assignable_loo"] - 0.62) < 1e-9
    f.loo_species = ("Musmus",)
    with pytest.raises(ValueError):
        summary(f, bovine_female(tmp_path), loo=0.66)
