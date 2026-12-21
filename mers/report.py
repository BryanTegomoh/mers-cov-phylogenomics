"""Generate source-linked findings from measured locus outputs, without phenotype inference."""
from __future__ import annotations

import itertools
import re
from collections import Counter
from pathlib import Path
from typing import Any, cast

from Bio.Phylo._io import read as read_tree
from Bio.Phylo.BaseTree import Tree
from Bio.Seq import Seq

from mers.common import LOCI, ROOT, Row, genbank_records, read_fasta, read_json, read_tsv, write_json, write_tsv
from mers.phylogeny import is_strong, prune_with_support, root_tree, support, tree_plot

# Record sets that current outbreak reporting names explicitly. Membership is read
# from deposited country, host and collection-date qualifiers, never from a title.
RECENT_YEAR = "2024"


def focus_sets(metadata: dict[str, Row]) -> dict[str, set[str]]:
    focal = {a: r for a, r in metadata.items() if r["group"] == "MERS-CoV"}
    return {
        "kazakhstan_camel_2025": {a for a, r in focal.items()
                                  if r["country"] == "Kazakhstan" and r["date"][:4] == "2025"},
        "iran_camel_2025": {a for a, r in focal.items()
                            if r["country"] == "Iran" and r["date"][:4] == "2025"},
        "collected_2024_or_later": {a for a, r in focal.items() if r["date"][:4] >= RECENT_YEAR},
        "human_host": {a for a, r in focal.items() if re.search(r"human|Homo sapiens", r["host"], re.I)},
        "camel_host": {a for a, r in focal.items() if re.search(r"camel|Camelus", r["host"], re.I)},
    }


def group_placement(tree: Tree, metadata: dict[str, Row], members: set[str]) -> dict[str, Any]:
    """Measure where a named record set sits in one inferred tree.

    Reports the shared ancestor's own support and every other tip descending from
    it. Monophyly of a sampled set is not a transmission chain, a source country or
    an introduction date.
    """
    present = sorted(members & {str(t.name) for t in tree.get_terminals()})
    if len(present) < 2:
        return {"tips_in_tree": len(present), "accessions": present, "status": "fewer_than_two_tips"}
    ancestor = tree.common_ancestor(present)
    descendants = {str(t.name) for t in ancestor.get_terminals()}
    sh, uf = support(ancestor)
    return {"tips_in_tree": len(present), "accessions": present, "mrca_sh_alrt": sh, "mrca_ufboot": uf,
            "mrca_strong": is_strong(ancestor), "exclusive": descendants == set(present),
            "other_mrca_members": sorted(descendants - set(present)),
            "other_mrca_member_countries": sorted({metadata[a]["country"] or "unknown" for a in descendants - set(present)}),
            "other_mrca_member_hosts": sorted({metadata[a]["host"] or "unknown" for a in descendants - set(present)})}


def nearest_neighbours(locus: str, members: set[str], limit: int = 3) -> list[Row]:
    """Rank the closest callable-site neighbours of each focus record.

    Distances come from the committed pairwise table, which states its own scope.
    A nearest public neighbour is not an origin, a donor or an exposure location.
    """
    path = ROOT / "results" / locus / "distances.tsv"
    if not path.exists():
        return []
    rows: dict[str, list[tuple[float, int, str]]] = {a: [] for a in members}
    for row in read_tsv(path):
        for query, other in ((row["accession_a"], row["accession_b"]), (row["accession_b"], row["accession_a"])):
            if query in rows and row["p_distance"]:
                rows[query].append((float(row["p_distance"]), int(row["callable_sites"]), other))
    output: list[Row] = []
    for query in sorted(rows):
        for rank, (fraction, sites, other) in enumerate(sorted(rows[query])[:limit], 1):
            output.append({"locus": locus, "query": query, "rank": str(rank), "neighbour": other,
                           "p_distance": f"{fraction:.8f}", "callable_sites": str(sites),
                           "identity_percent": f"{100 * (1 - fraction):.4f}"})
    return output


def window_placement(locus: str, members: set[str]) -> list[dict[str, Any]]:
    """Place records that are too short for the backbone in their own aligned window.

    Short deposited fragments cannot enter a near-complete coding alignment. Each
    supplementary window states its alignment coordinates and the records it holds.
    """
    prepared_path = ROOT / "results" / locus / "prepared.json"
    if not prepared_path.exists():
        return []
    prepared = read_json(prepared_path)
    results: list[dict[str, Any]] = []
    for window in prepared["partial_windows"]:
        contained = sorted(members & set(window["partial_accessions"]))
        if not contained:
            continue
        tree_path = ROOT / "results" / locus / f"{window['name']}.treefile"
        entry: dict[str, Any] = {"window": window["name"], "accessions": contained,
                                 "alignment_start_1based": window["alignment_start_1based"],
                                 "alignment_end_1based": window["alignment_end_1based"],
                                 "retained_nt": window["retained_nt"], "window_tips": window["tips"]}
        if tree_path.exists():
            metadata = {r["accession"]: r for r in read_tsv(ROOT / "results" / locus / "metadata.tsv")}
            window_tree = read_tree(tree_path, "newick")
            labels = {str(t.name): metadata.get(str(t.name), {"country": "", "host": "", "group": "", "date": "", "isolate": ""})
                      for t in window_tree.get_terminals()}
            entry["placement"] = group_placement(window_tree, labels, set(contained))
        results.append(entry)
    return results


def concordance() -> dict[str, Any]:
    """Screen for supported topological conflict between the three coding loci.

    MERS-CoV is unsegmented, so conflict between loci is a recombination candidate
    rather than reassortment. A candidate is not evidence of a donor, a breakpoint,
    a date or any phenotypic effect, and unmatched source identities are excluded.
    """
    selected: dict[str, dict[str, str]] = {}
    trees: dict[str, Tree] = {}
    strict_trees: dict[str, Tree] = {}
    for locus in LOCI:
        work = ROOT / "results" / locus
        rows = read_tsv(work / "metadata.tsv")
        lengths = {a: len(s.replace("-", "")) for a, s in read_fasta(work / "backbone.fasta").items()}
        identities: dict[str, str] = {}
        for row in sorted(rows, key=lambda r: (-lengths[r["accession"]], r["accession"])):
            if not row["isolate"]:
                continue
            # Conflicting geography or collection dates remain different units.
            key = "|".join(row[k] for k in ("group", "isolate", "country", "date"))
            identities.setdefault(key, row["accession"])
        selected[locus] = identities
        trees[locus] = read_tree(work / "primary.treefile", "newick")
        strict_trees[locus] = read_tree(work / "strict.treefile", "newick")
    all_units = set.intersection(*(set(value) for value in selected.values()))
    units = {unit for unit in all_units if unit.startswith("MERS-CoV|")}

    def unit_splits(tree: Tree, locus: str, strong: bool) -> set[frozenset[str]]:
        mapping = {selected[locus][key]: key for key in units}
        output: set[frozenset[str]] = set()
        for node in tree.get_nonterminals():
            if strong and not is_strong(node):
                continue
            side = {mapping[str(t.name)] for t in node.get_terminals() if str(t.name) in mapping}
            other = units - side
            if min(len(side), len(other)) >= 2:
                chosen = side if (len(side), sorted(side)) <= (len(other), sorted(other)) else other
                output.add(frozenset(chosen))
        return output

    supported = {s: unit_splits(trees[s], s, True) & unit_splits(strict_trees[s], s, True) for s in LOCI}
    comparisons: list[dict[str, Any]] = []
    for a, b in itertools.combinations(LOCI, 2):
        conflicts = []
        for sa, sb in itertools.product(supported[a], supported[b]):
            # Four nonempty intersections define incompatible unrooted splits.
            if all((sa & sb, sa & (units - sb), (units - sa) & sb, (units - sa) & (units - sb))):
                conflicts.append({"split_a": sorted(sa), "split_b": sorted(sb)})
        comparisons.append({"locus_a": a, "locus_b": b, "stable_supported_splits_a": len(supported[a]),
                            "stable_supported_splits_b": len(supported[b]), "incompatible_splits": conflicts})
    return {"matched_units": sorted(units), "units": len(units), "all_matched_units_including_context": len(all_units),
            "accession_mapping": {s: {key: selected[s][key] for key in sorted(units)} for s in LOCI},
            "comparisons": comparisons,
            "interpretation": "This screen is restricted to explicitly matched MERS-CoV source-identity units present in all three backbones. Both the primary and the complete-case tree must support each conflicting split. A candidate is supported discordance between coding loci of one unsegmented genome, which is consistent with recombination already described for this virus, but it does not establish a donor, a breakpoint position, a date, a direction or a phenotypic effect."}


def variants(locus: str, members: set[str]) -> list[Row]:
    """List deposited codon differences from the reference for named records only.

    Restricting this table to recently collected records keeps it readable. These are
    observed sequence differences with no virulence, transmissibility or escape score.
    """
    work = ROOT / "results" / locus
    aligned = read_fasta(work / "export.aligned.fasta")
    reference = next(iter(read_fasta(work / "reference.fasta").values()))
    metadata = {r["accession"]: r for r in read_tsv(work / "metadata.tsv")}
    rows: list[Row] = []
    for accession, sequence in aligned.items():
        if accession not in members or metadata[accession]["group"] != "MERS-CoV":
            continue
        for start in range(0, len(reference) - 2, 3):
            ref, query = reference[start:start + 3], sequence[start:start + 3]
            if ref == query or set(ref + query) - set("ACGT"):
                continue
            before, after = str(Seq(ref).translate()), str(Seq(query).translate())
            rows.append({"locus": locus, "accession": accession, "cds_codon_1based": str(start // 3 + 1),
                         "reference_codon": ref, "query_codon": query, "reference_aa": before, "query_aa": after,
                         "effect_category": "synonymous" if before == after else "nonsynonymous",
                         "phenotype": "not inferred"})
    return rows


def deposition_conclusion(metadata: list[Row], manifest: dict[str, Any]) -> str:
    """State what the public archive held for the records named in outbreak reporting."""
    checks = manifest["case_sequence_checks"]
    kazakhstan = [r for r in metadata if r["country"] == "Kazakhstan" and r["group"] == "MERS-CoV"]
    china = [r for r in metadata if r["country"] in {"China", "Viet Nam"} and r["group"] == "MERS-CoV"
             and r["date"][:4] >= "2026"]
    lines = []
    if kazakhstan:
        spans = "; ".join(f"{r['accession']} ({r['length']} nt, collected {r['date_raw'] or 'date unknown'}, "
                          f"host {r['host'] or 'unknown'}, complete loci: {r['loci'] or 'none'}, "
                          f"partial-boundary loci: {r['loci_partial'] or 'none'})" for r in sorted(kazakhstan, key=lambda r: r["accession"]))
        lines.append(f"Kazakhstan records in this snapshot: {spans}.")
    else:
        lines.append("No Kazakhstan MERS-CoV nucleotide record was present in this snapshot.")
    lines.append("Records with a 2026 or later collection date from China in this snapshot: "
                 + (", ".join(r["accession"] for r in china) if china else "none."))
    lines.append("Recorded NCBI deposition checks: "
                 + "; ".join(f"{label}: {len(check['uids'])} results (checked {check['checked_at']})"
                             for label, check in sorted(checks.items())) + ".")
    lines.append("A zero or short-fragment result describes the public archive at retrieval time. It does not establish "
                 "that no sequence exists: deposited records can be withheld, embargoed, shared bilaterally or released later, "
                 "and detection of viral RNA does not require recovery of a complete genome.")
    return " ".join(lines)


def main() -> None:
    output = ROOT / "reports"
    output.mkdir(exist_ok=True)
    metadata = read_tsv(ROOT / "data/public/metadata.tsv")
    manifest = read_json(ROOT / "data/public/manifest.json")
    focal = [r for r in metadata if r["group"] == "MERS-CoV"]
    included = [r for r in focal if r["inclusion"] == "include"]
    summaries: list[dict[str, Any]] = []
    placements: dict[str, Any] = {}
    neighbours: list[Row] = []
    variation: list[Row] = []
    for locus in LOCI:
        work = ROOT / "results" / locus
        measured = read_json(work / "analysis.json")
        rows = {r["accession"]: r for r in read_tsv(work / "metadata.tsv")}
        tree = root_tree(read_tree(work / "primary.treefile", "newick"), rows)
        sets = focus_sets(rows)
        all_sets = focus_sets({r["accession"]: r for r in metadata})
        measured["focus"] = {name: group_placement(tree, rows, members) for name, members in sets.items()}
        measured["focus_records_outside_backbone"] = {
            name: sorted(members - set(rows)) for name, members in all_sets.items() if members - set(rows)}
        measured["supplementary_windows_with_focus_records"] = {
            name: window_placement(locus, members) for name, members in all_sets.items()
            if window_placement(locus, members)}
        summaries.append(measured)
        placements[locus] = {"focus": measured["focus"],
                             "outside_backbone": measured["focus_records_outside_backbone"],
                             "windows": measured["supplementary_windows_with_focus_records"]}
        recent = sets["collected_2024_or_later"] | sets["kazakhstan_camel_2025"] | sets["iran_camel_2025"]
        neighbours.extend(nearest_neighbours(locus, recent & set(rows)))
        variation.extend(variants(locus, recent & set(rows)))
        # The focal figure keeps the inferred topology and prunes related-virus context.
        focused, provenance = prune_with_support(tree, {a for a, row in rows.items() if row["group"] == "MERS-CoV"})
        write_tsv(work / "focused_support_provenance.tsv", provenance)
        tree_plot(focused, rows, locus, ROOT / "figures" / f"tree_{locus}_MERS")
    concord = concordance()
    write_json(output / "locus_concordance.json", concord)
    write_json(output / "case_placement.json", placements)
    write_tsv(output / "nearest_neighbours.tsv", neighbours,
              ["locus", "query", "rank", "neighbour", "p_distance", "identity_percent", "callable_sites"])
    write_tsv(output / "observed_coding_variants.tsv", variation,
              ["locus", "accession", "cds_codon_1based", "reference_codon", "query_codon", "reference_aa", "query_aa", "effect_category", "phenotype"])
    summary = {"retrieved_at": manifest["retrieved_at"], "focal_records": len(focal), "canonical_focal_records": len(included),
               "human_host_records": sum(bool(re.search(r"human|Homo sapiens", r["host"], re.I)) for r in included),
               "camel_host_records": sum(bool(re.search(r"camel|Camelus", r["host"], re.I)) for r in included),
               "focal_missing_host": sum(not r["host"] for r in focal), "loci": summaries,
               "read_catalog_runs": len(read_tsv(ROOT / "data/public/read_catalog.tsv")),
               "country_record_counts": dict(Counter(r["country"] or "unknown" for r in included)),
               "year_record_counts": dict(Counter(r["date"][:4] or "unknown" for r in included))}
    write_json(output / "summary.json", summary)
    acknowledgments: list[Row] = []
    for record in genbank_records(ROOT / "data/public/records.gb.gz"):
        # Biopython exposes heterogeneous annotation values; references are Reference objects.
        citations = cast(list[Any], record.annotations.get("references", []))
        for citation in citations:
            acknowledgments.append({"accession": str(record.id), "authors": str(citation.authors), "title": str(citation.title),
                                    "journal": str(citation.journal), "pubmed_id": str(citation.pubmed_id)})
    write_tsv(output / "sequence_acknowledgments.tsv", acknowledgments)
    write_findings(output, summary, concord, manifest, metadata, summaries)


def support_text(entry: dict[str, Any]) -> str:
    if "mrca_sh_alrt" not in entry:
        return f"{entry['tips_in_tree']} tip(s) in the backbone; no shared-ancestor support is estimated"
    exclusive = "exclusive to that set" if entry["exclusive"] else f"also holding {len(entry['other_mrca_members'])} other tip(s)"
    return (f"{entry['tips_in_tree']} tips; shared ancestor SH-aLRT {entry['mrca_sh_alrt']:g} / UFBoot "
            f"{entry['mrca_ufboot']:g}, {exclusive}")


def write_findings(output: Path, summary: dict[str, Any], concord: dict[str, Any], manifest: dict[str, Any],
                   metadata: list[Row], summaries: list[dict[str, Any]]) -> None:
    counts = manifest["counts"]
    lines = ["# MERS-CoV phylogenomics: baseline findings", "",
             f"Public snapshot retrieved {manifest['retrieved_at']}. Research analysis, not a clinical diagnostic, "
             "an outbreak attribution or a transmission inference.", "",
             "## Data coverage", "",
             f"The inventory reconciles {counts['records']} retrieved nucleotide records into {counts['included']} canonical "
             f"records carrying at least one completely annotated analysis locus, plus merbecovirus context and a "
             f"Rousettus bat coronavirus HKU9 outgroup. Records with a completely annotated locus: "
             + ", ".join(f"{name} {value}" for name, value in sorted(counts["records_by_complete_locus"].items()))
             + f". Deposited hosts among canonical focal records: {summary['human_host_records']} human, "
             f"{summary['camel_host_records']} camel, {summary['focal_missing_host']} records without a host qualifier. "
             f"These are accession counts, not independent infections or independent genomes. The linked raw-read catalog "
             f"contains {summary['read_catalog_runs']} runs; reads were not downloaded or assembled.", "",
             "Every inclusion, exclusion, duplicate decision, original annotation and source query is auditable in "
             "[the manifest](../data/public/manifest.json), [metadata](../data/public/metadata.tsv) and "
             "[sequence acknowledgments](sequence_acknowledgments.tsv). Unknown metadata remain unknown.", "",
             "## Are the sequences named in current reporting publicly available?", "",
             deposition_conclusion(metadata, manifest), "",
             "## Where do the most recent public camel sequences sit?", "",
             "Record sets are defined from deposited country, host and collection-date qualifiers. A shared ancestor that "
             "contains only one set is a sampled grouping, not a transmission chain, a source country or an exposure route.", "",
             "| Locus | Backbone tips | Coding sites | Kazakhstan 2025 | Iran 2025 | Collected 2024 or later | Model |",
             "|---|---:|---:|---|---|---|---|"]
    for item in summaries:
        focus = item["focus"]
        lines.append(f"| {item['locus']} | {item['focal_backbone_tips']} / {item['backbone_tips']} | "
                     f"{item['primary_alignment_nt']} | {support_text(focus['kazakhstan_camel_2025'])} | "
                     f"{support_text(focus['iran_camel_2025'])} | {support_text(focus['collected_2024_or_later'])} | "
                     f"{item['best_fit_model']} |")
    lines += ["", "Records too short for a near-complete coding alignment cannot enter the backbone. They are placed in "
              "supplementary windows with explicit alignment coordinates:", ""]
    windowed = False
    for item in summaries:
        for name, windows in sorted(item.get("supplementary_windows_with_focus_records", {}).items()):
            for window in windows:
                windowed = True
                placement = window.get("placement", {})
                lines.append(f"- {item['locus']} {window['window']} covers alignment positions "
                             f"{window['alignment_start_1based']}–{window['alignment_end_1based']} "
                             f"({window['retained_nt']} retained nt, {window['window_tips']} tips) and contains "
                             f"{name.replace('_', ' ')}: {', '.join(window['accessions'])}. "
                             + (support_text(placement) if placement else "No window tree was built."))
        for name, accessions in sorted(item.get("focus_records_outside_backbone", {}).items()):
            lines.append(f"- {item['locus']}: {len(accessions)} {name.replace('_', ' ')} record(s) are outside the backbone "
                         f"and outside every supplementary window for this locus: {', '.join(accessions)}.")
    if not windowed:
        lines.append("- No supplementary window contains a named record set for any locus.")
    lines += ["", "[Nearest callable-site neighbours](nearest_neighbours.tsv) list the closest public relatives of each "
              "recently collected record, with the number of sites actually compared. A nearest public neighbour is not an "
              "origin, a donor or an exposure location, and short fragments compare few sites.", "",
              "## Do human and camel sequences separate?", "",
              "| Locus | Human-host records | Camel-host records |", "|---|---|---|"]
    for item in summaries:
        lines.append(f"| {item['locus']} | {support_text(item['focus']['human_host'])} | "
                     f"{support_text(item['focus']['camel_host'])} |")
    lines += ["", "Interleaving of hosts within supported groups is consistent with repeated zoonotic introductions already "
              "described for this virus, and with human-to-human transmission in healthcare settings. Neither pattern is "
              "established by these trees alone, and host labels are missing for part of the inventory.", ""]
    for item in summaries:
        locus, sensitive = item["locus"], item["sensitivity"]
        lines += [f"### {locus} locus", "", f"![{locus} MERS-CoV tree](../figures/tree_{locus}_MERS.png)", "",
                  f"[Full context tree](../figures/tree_{locus}.pdf), [interactive dataset](../auspice/mers_{locus}.json), "
                  f"[support table](../results/{locus}/clades.tsv), [callable-site distances](../results/{locus}/distances.tsv), "
                  f"[coding QC](../results/{locus}/coding_qc.tsv).", "",
                  f"Primary supported unrooted splits retained in the complete-case alignment: "
                  f"{sensitive['primary_strong_splits_present_strict']} of {sensitive['primary_strong_splits']}. This "
                  f"comparison measures topology sensitivity, not accuracy. Rooting: {sensitive['rooting_primary']}; "
                  f"alternative root: {sensitive['alternative_root']}; rooting changes unrooted splits: "
                  f"{str(sensitive['rooting_changes_unrooted_splits']).lower()}.", "",
                  f"Primary sites: {item['primary_alignment_nt']}; complete-case sites: {item['strict_alignment_nt']}. "
                  f"Supplementary partial windows: {len(item['partial_windows'])}; their coordinates, included records and "
                  f"alignments are recorded in prepared.json.", ""]
    conflicts = sum(len(item["incompatible_splits"]) for item in concord["comparisons"])
    lines += ["## Locus concordance and recombination candidates", "",
              f"The concordance screen matches {concord['units']} explicit MERS-CoV source-identity units across all three "
              f"backbones and detects {conflicts} supported incompatible split pairs that survive complete-case masking. "
              "MERS-CoV is unsegmented, so supported conflict between coding loci is a recombination candidate rather than "
              "reassortment. This conservative screen does not establish absence of recombination, and it identifies no "
              "donor, breakpoint, date, direction or phenotypic change. "
              "[The complete comparison](locus_concordance.json) retains exact accession mappings.", "",
              "Root-to-tip collection-date diagnostics include seeded date permutations and an alternative midpoint root. "
              "These diagnostics are phylogenetically non-independent and sensitive to repeated isolates, missing dates and "
              "uneven sampling. No calibrated evolutionary rate, dated origin or migration route is reported. See each "
              "locus's analysis.json.", "",
              "## Observed coding differences", "",
              "[Observed coding differences](observed_coding_variants.tsv) list deposited codon differences from the "
              "reference for recently collected records only. They are descriptive and carry no virulence, "
              "transmissibility, receptor-binding or countermeasure-escape score.", "",
              "## Methods and reproducibility", "",
              "Each locus is analyzed independently from its deposited coding sequence: ORF1ab (including the "
              "ribosomal-slippage polyprotein), S and N. No concatenated tree is used and no clade or lineage name is "
              "assigned. Protein-guided MAFFT alignments were backtranslated to nucleotides. The near-complete threshold is "
              "90% of the upper-half median focal CDS length; up to 5% ambiguous nucleotides are allowed. Unannotated focal "
              "records shorter than three reference CDS lengths use explicitly flagged reference-guided ORF recovery with "
              "at least 70% aligned amino-acid identity and at least 50 matched residues. Invalid translations are excluded "
              "with recorded reasons. The primary mask retains codons with at most 50% missing sequence; the complete-case "
              "sensitivity excludes every incomplete codon. IQ-TREE ModelFinder selects the model with 1,000 ultrafast "
              "bootstrap and 1,000 SH-aLRT replicates under the seed in config/analysis.json. Main trees use the "
              "Rousettus bat coronavirus HKU9 outgroup; midpoint rooting is a sensitivity comparison. Neither root "
              "establishes a geographic origin or a direction of spillover.", "",
              "Run `make ingest`, `make build`, `make report` and `make validate`. View locally with `make view`. New cases "
              "use `make place SEQUENCES=case.fasta METADATA=case.tsv`; see [placement](../docs/placement.md). Private "
              "inputs and reports remain ignored by Git.", ""]
    (output / "findings.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
