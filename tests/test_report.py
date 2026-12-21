from io import StringIO

import pytest
from Bio.Phylo._io import read as read_tree

from mers.common import read_fasta
from mers.report import deposition_conclusion, focus_sets, group_placement, support_text
from mers.validate import mutation_consistency


def row(country: str = "", host: str = "", date: str = "", length: str = "30000",
        loci: str = "N;ORF1ab;S", group: str = "MERS-CoV") -> dict[str, str]:
    return {"group": group, "country": country, "host": host, "date": date, "date_raw": date,
            "length": length, "loci": loci, "loci_partial": "", "bioproject": "", "isolate": ""}


def test_group_placement_reports_exclusivity_and_support():
    metadata = {"kz1": row("Kazakhstan", "Camelus dromedarius", "2025-12-15"),
                "kz2": row("Kazakhstan", "Camelus dromedarius", "2025-12-15"),
                "sa1": row("Saudi Arabia", "Homo sapiens", "2015-01-01"),
                "sa2": row("Saudi Arabia", "Camelus dromedarius", "2015-01-01")}
    together = read_tree(StringIO("((kz1:1,kz2:1)'90/99':1,(sa1:1,sa2:1):1);"), "newick")
    placement = group_placement(together, metadata, {"kz1", "kz2"})
    assert placement["exclusive"] is True
    assert (placement["mrca_sh_alrt"], placement["mrca_ufboot"]) == (90, 99)
    assert placement["mrca_strong"] is True
    apart = read_tree(StringIO("((kz1:1,sa1:1)'90/99':1,(kz2:1,sa2:1):1);"), "newick")
    split = group_placement(apart, metadata, {"kz1", "kz2"})
    assert split["exclusive"] is False
    assert split["other_mrca_members"] == ["sa1", "sa2"]


def test_group_placement_needs_two_tips():
    metadata = {"a": row(), "b": row(), "c": row(), "d": row()}
    tree = read_tree(StringIO("((a:1,b:1):1,(c:1,d:1):1);"), "newick")
    assert group_placement(tree, metadata, {"a"})["status"] == "fewer_than_two_tips"
    assert group_placement(tree, metadata, {"absent"})["tips_in_tree"] == 0


def test_focus_sets_read_deposited_qualifiers_only():
    metadata = {"kz": row("Kazakhstan", "Camelus dromedarius", "2025-12-15"),
                "ir": row("Iran", "camel", "2025"),
                "old": row("Saudi Arabia", "Homo sapiens", "2013-06-01"),
                "ctx": row("China", "bat", "2007", group="Rousettus bat coronavirus HKU9")}
    sets = focus_sets(metadata)
    assert sets["kazakhstan_camel_2025"] == {"kz"}
    assert sets["iran_camel_2025"] == {"ir"}
    assert sets["collected_2024_or_later"] == {"kz", "ir"}
    assert sets["human_host"] == {"old"}
    assert sets["camel_host"] == {"kz", "ir"}
    # A related-virus context record never enters a focus set, whatever its metadata.
    assert all("ctx" not in members for members in sets.values())


def test_support_text_states_missing_support_without_inventing_a_value():
    assert "no shared-ancestor support" in support_text({"tips_in_tree": 1, "status": "fewer_than_two_tips"})
    text = support_text({"tips_in_tree": 4, "mrca_sh_alrt": 100.0, "mrca_ufboot": 97.0,
                         "exclusive": False, "other_mrca_members": ["x", "y"]})
    assert "SH-aLRT 100 / UFBoot 97" in text and "also holding 2" in text


def test_deposition_conclusion_reports_fragment_lengths_and_zero_results():
    manifest = {"case_sequence_checks": {"urumqi_2026": {"uids": [], "checked_at": "2026-12-20"}}}
    kazakhstan = dict(row("Kazakhstan", "Camelus dromedarius", "2025-12-15", length="737", loci=""),
                      accession="PZ019078.1")
    kazakhstan["loci_partial"] = "ORF1ab"
    text = deposition_conclusion([kazakhstan], manifest)
    assert "PZ019078.1 (737 nt" in text
    assert "partial-boundary loci: ORF1ab" in text
    assert "urumqi_2026: 0 results" in text
    assert "does not establish" in text
    assert "No Kazakhstan MERS-CoV nucleotide record" in deposition_conclusion([], manifest)


def test_mutation_replay_includes_root_and_detects_wrong_ancestor():
    dataset = {"tree": {"name": "root", "branch_attrs": {"mutations": {"nuc": ["A1C"]}},
                        "children": [{"name": "tip", "branch_attrs": {"mutations": {"nuc": ["A2G"]}}}]}}
    mutation_consistency(dataset, "AAA", {"tip": "CGA"})
    with pytest.raises(ValueError, match="Inconsistent"):
        mutation_consistency(dataset, "CAA", {"tip": "CGA"})


def test_bare_fasta_header_fails_clearly(tmp_path):
    path = tmp_path / "bad.fasta"
    path.write_text(">\nACGT\n")
    with pytest.raises(ValueError, match="Empty FASTA"):
        read_fasta(path)


def test_gzipped_fasta_round_trips(tmp_path):
    from mers.common import write_fasta
    path = tmp_path / "seq.fasta.gz"
    write_fasta(path, [("a", "ACGT"), ("b", "ACGA")])
    assert read_fasta(path) == {"a": "ACGT", "b": "ACGA"}


def test_placement_copy_mismatch_fails(tmp_path):
    from mers.validate import placement_tree_agreement
    display, placement = tmp_path / 'display.json', tmp_path / 'placement.json'
    display.write_text('{"tree": {"name": "root"}}')
    placement.write_bytes(display.read_bytes())
    assert placement_tree_agreement(display, placement)['tree']['name'] == 'root'
    placement.write_text('{"tree": {"name": "stale"}}')
    with pytest.raises(ValueError, match='Placement tree differs'):
        placement_tree_agreement(display, placement)


def test_divergence_validation_rejects_per_site_values():
    from mers.validate import interactive_divergence_consistency
    tip = {'name': 'tip', 'node_attrs': {'div': 1}, 'branch_attrs': {'mutations': {'nuc': ['A1C']}}}
    data = {'tree': {'name': 'root', 'node_attrs': {'div': 0}, 'children': [tip]}}
    interactive_divergence_consistency(data)
    tip['node_attrs']['div'] = .01
    with pytest.raises(ValueError, match='mutation-count divergence'):
        interactive_divergence_consistency(data)
