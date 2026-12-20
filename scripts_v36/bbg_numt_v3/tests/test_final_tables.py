"""Unit tests for final_tables.py (written before the implementation)."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "lib"))
import final_tables as ft  # noqa: E402


def test_read_fasta_multiline_and_uppercase(tmp_path):
    p = tmp_path / "a.fa"
    p.write_text(">s1 desc\nac\ngt\n>s2\nAAAA\n")
    assert ft.read_fasta(str(p)) == {"s1": "ACGT", "s2": "AAAA"}


def test_read_fasta_rejects_duplicate_ids(tmp_path):
    p = tmp_path / "a.fa"
    p.write_text(">s1\nAC\n>s1\nAC\n")
    with pytest.raises(ValueError):
        ft.read_fasta(str(p))


def test_per_animal_qc_counts_n_and_iupac_separately():
    qc = ft.per_animal_qc({"a": "ACNNRY", "b": "ACGTAC"})
    assert qc["a"] == {"n": 2, "iupac": 2, "gaps": 0, "length": 6}
    assert qc["b"] == {"n": 0, "iupac": 0, "gaps": 0, "length": 6}


def test_variable_sites_ignores_ambiguous_and_n():
    seqs = {"a": "AAAA", "b": "AAAG", "c": "ANAR"}
    # site 4: G vs A (R is ambiguous, ignored) -> variable; site 2 N ignored
    assert ft.variable_sites(seqs) == [4]


def test_pi_hand_computed():
    # a/b differ at 1 of 4 sites, a/c at 2 of 4, b/c at 1 of 4 -> mean 0.3333...
    seqs = {"a": "AAAA", "b": "AAAG", "c": "AAGG"}
    assert ft.nucleotide_diversity(seqs) == pytest.approx((0.25 + 0.5 + 0.25) / 3)


def test_pi_pairwise_deletion_of_ambiguous_sites():
    seqs = {"a": "AAAA", "b": "AAAG", "c": "ANNG"}
    # a/b: 1/4 ; a/c: sites 1,4 usable -> A/A, A/G -> 1/2 ; b/c: 1,4 -> A/A,G/G -> 0/2
    assert ft.nucleotide_diversity(seqs) == pytest.approx((0.25 + 0.5 + 0.0) / 3)


def test_pi_mask_excludes_positions_one_based():
    seqs = {"a": "AAAA", "b": "AAAG"}
    assert ft.nucleotide_diversity(seqs, mask=range(4, 5)) == 0.0
    assert ft.nucleotide_diversity(seqs) == pytest.approx(0.25)


def test_haplotypes_use_only_sites_unambiguous_in_all_animals():
    seqs = {"a": "AAAA", "b": "AAAA", "c": "AGAA", "d": "AAAN"}
    # site 4 dropped (N in d): a,b,d identical; c differs at site 2
    groups = ft.haplotype_groups(seqs)
    assert sorted(map(sorted, groups)) == [["a", "b", "d"], ["c"]]


def test_haplotypes_respect_mask_and_drop():
    seqs = {"a": "AAAA", "b": "AAGA", "c": "AAAC"}
    g = ft.haplotype_groups(seqs, mask=[3, 4])
    assert sorted(map(sorted, g)) == [["a", "b", "c"]]


def test_window_depth_ratio():
    depth = {1: 10, 2: 10, 3: 20, 4: 20}
    assert ft.depth_ratio(depth, first=2) == pytest.approx(10 / 20)


def test_diff_sites_between_arms_unambiguous_only():
    d = {"a": "AAGA", "b": "ACGA"}
    p = {"a": "AAAA", "b": "ANGA"}
    # a: site 3 G vs A differs; b: site 2 C vs N ignored
    assert ft.unambiguous_differences(d, p) == [("a", 3, "G", "A")]


def test_unambiguous_differences_requires_same_animals_and_length():
    with pytest.raises(ValueError):
        ft.unambiguous_differences({"a": "AAA"}, {"b": "AAA"})
    with pytest.raises(ValueError):
        ft.unambiguous_differences({"a": "AAA"}, {"a": "AAAA"})


def test_make_tables_writes_expected_files(tmp_path):
    fa = tmp_path / "d.fa"
    fa.write_text(">a\nAAAAAAAA\n>b\nAAAAAAAG\n>c\nAAAAAANN\n")
    out = tmp_path / "out"
    ft.make_tables(str(fa), str(out), window=(7, 8))
    names = sorted(os.listdir(out))
    assert names == ["final_consensus.fasta", "final_summary.tsv",
                     "haplotypes.tsv", "per_animal_qc.tsv", "variable_sites.tsv"]
    summ = dict(line.rstrip("\n").split("\t") for line in open(out / "final_summary.tsv"))
    assert summ["n_animals"] == "3"
    assert summ["pi_window_masked"] == "0.000000"
    assert summ["repeat_window"] == "7-8"


def test_make_tables_refuses_to_overwrite_existing_outdir_files(tmp_path):
    fa = tmp_path / "d.fa"
    fa.write_text(">a\nAAAA\n>b\nAAAG\n")
    out = tmp_path / "out"
    out.mkdir()
    (out / "final_summary.tsv").write_text("keep")
    with pytest.raises(FileExistsError):
        ft.make_tables(str(fa), str(out), window=(4, 4))
    assert (out / "final_summary.tsv").read_text() == "keep"


def test_gap_character_is_not_counted_as_iupac_and_is_missing_for_pi():
    seqs = {"a": "ACGT-ACGT", "b": "ACGTAACGT", "c": "ACGTAACGA"}
    qc = ft.per_animal_qc(seqs)
    assert qc["a"]["iupac"] == 0 and qc["a"]["gaps"] == 1
    assert ft.variable_sites(seqs) == [9]
