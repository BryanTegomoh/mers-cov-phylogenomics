"""Coding-aware locus phylogenies, uncertainty checks, and local Auspice export."""
from __future__ import annotations

import argparse
import copy
import itertools
import re
import statistics
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.Phylo._io import read as read_tree, write as write_tree
from Bio.Phylo._utils import draw as draw_tree
from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import linregress

from mers.common import LOCI, LOCUS_PATTERNS, REFERENCE, ROOT, Row, genbank_records, read_fasta, read_json, read_tsv, run, sha256, write_fasta, write_json, write_tsv


@dataclass(frozen=True)
class CodingSequence:
    accession: str
    nucleotide: str
    protein: str
    location: str
    product: str
    strand: int
    codon_start: int


def extract_cds(record: SeqRecord, locus: str) -> CodingSequence:
    """Extract the annotated CDS for one locus, respecting strand and partial codon start.

    Selection reads deposited product and gene qualifiers for that locus only. A
    genome annotating ORF1a and the ribosomal-slippage ORF1ab polyprotein under one
    gene name yields the longest matching CDS, which is the complete ORF1ab locus.
    """
    product, gene = LOCUS_PATTERNS[locus]
    candidates = [f for f in record.features if f.type == "CDS" and f.location is not None
                  and (re.search(product, " ".join(f.qualifiers.get("product", [])), re.I)
                       or any(re.fullmatch(gene, value, re.I) for value in f.qualifiers.get("gene", [])))]
    if not candidates:
        raise ValueError("No annotated primary CDS")
    feature = max(candidates, key=lambda f: len(f))
    if feature.location is None:
        raise ValueError("Primary CDS has no location")
    offset = int(feature.qualifiers.get("codon_start", ["1"])[0]) - 1
    if offset not in (0, 1, 2):
        raise ValueError("Invalid annotated codon_start")
    nucleotide = str(feature.extract(record.seq)).upper()[offset:]
    nucleotide = nucleotide[:len(nucleotide) // 3 * 3]
    if len(nucleotide) < 3:
        raise ValueError("Empty CDS")
    if set(nucleotide) - set("ACGTRYSWKMBDHVN"):
        raise ValueError("Invalid nucleotide alphabet")
    protein = str(Seq(nucleotide).translate())
    if protein.endswith("*"):
        nucleotide, protein = nucleotide[:-3], protein[:-1]
    if "*" in protein:
        raise ValueError("Internal stop codon in primary CDS")
    return CodingSequence(str(record.id), nucleotide, protein, str(feature.location),
                          " ".join(feature.qualifiers.get("product", [])),
                          int(feature.location.strand or 1), offset + 1)


def backtranslate(proteins: dict[str, str], coding: dict[str, CodingSequence]) -> dict[str, str]:
    aligned: dict[str, str] = {}
    lengths = {len(v) for v in proteins.values()}
    if len(lengths) != 1:
        raise ValueError("Protein alignment has inconsistent lengths")
    for accession, amino in proteins.items():
        cds = coding[accession]
        if amino.replace("-", "") != cds.protein:
            raise ValueError(f"Protein alignment changed sequence: {accession}")
        offset, codons = 0, []
        for residue in amino:
            if residue == "-":
                codons.append("---")
            else:
                codons.append(cds.nucleotide[offset:offset + 3])
                offset += 3
        if offset != len(cds.nucleotide):
            raise ValueError(f"Backtranslation failed: {accession}")
        aligned[accession] = "".join(codons)
    return aligned


def infer_unannotated_cds(record: SeqRecord, template: CodingSequence) -> CodingSequence:
    """Recover a homologous ORF analytically, without treating it as a deposited annotation.

    Only focal MERS-CoV records use this fallback. Both strands and all reading frames
    compete against an annotated MERS-CoV protein; a low-identity match is rejected.
    Coordinates are zero-based half-open on the oriented sequence, stated explicitly.
    """
    aligner = PairwiseAligner(mode="local", match_score=2, mismatch_score=-2,
                              open_gap_score=-8, extend_gap_score=-.5)
    best: tuple[float, str, int, int, int, int] | None = None
    sequence = str(record.seq).upper()
    for strand, oriented in [(1, sequence), (-1, str(Seq(sequence).reverse_complement()))]:
        for frame in range(3):
            nucleotides = oriented[frame:]
            peptide = str(Seq(nucleotides[:len(nucleotides) // 3 * 3]).translate())
            aa_offset = 0
            for orf in peptide.split("*"):
                if len(orf) >= 30:
                    if aligner.score(template.protein, orf) <= 0:
                        aa_offset += len(orf) + 1
                        continue
                    alignment = aligner.align(template.protein, orf)[0]
                    starts, ends = alignment.aligned[1][0], alignment.aligned[1][-1]
                    start, end = int(starts[0]), int(ends[1])
                    pairs = [(int(a), int(b)) for a, b in zip(alignment.indices[0], alignment.indices[1], strict=True) if a >= 0 and b >= 0]
                    identity = sum(template.protein[a] == orf[b] for a, b in pairs) / len(pairs) if pairs else 0
                    if identity >= .70 and (best is None or float(alignment.score) > best[0]):
                        nt_start, nt_end = frame + (aa_offset + start) * 3, frame + (aa_offset + end) * 3
                        best = (float(alignment.score), oriented[nt_start:nt_end], strand, nt_start, nt_end, len(pairs))
                aa_offset += len(orf) + 1
    if best is None:
        raise ValueError("No credible MERS-CoV primary-CDS homolog in six reading frames")
    _, nucleotide, strand, start, end, matched = best
    if matched < 50:
        raise ValueError("Too little protein homology to recover unannotated CDS")
    protein = str(Seq(nucleotide).translate())
    return CodingSequence(str(record.id), nucleotide, protein,
        f"inferred_from={template.accession};oriented_0based_halfopen=[{start}:{end}];strand={strand}",
        "reference-guided primary-CDS homolog (not a submitted annotation)", strand, 1)


def mask_codons(aligned: dict[str, str], maximum_missing: float) -> tuple[dict[str, str], list[int]]:
    if not aligned or len({len(s) for s in aligned.values()}) != 1:
        raise ValueError("Invalid coding alignment")
    length = len(next(iter(aligned.values())))
    if length % 3:
        raise ValueError("Alignment is not codon aligned")
    columns: list[int] = []
    for start in range(0, length, 3):
        missing = sum(any(n not in "ACGT" for n in s[start:start + 3]) for s in aligned.values())
        if missing / len(aligned) <= maximum_missing:
            columns.extend(range(start, start + 3))
    if len(columns) < 150:
        raise ValueError("Insufficient comparable coding sites after masking")
    return {key: "".join(s[i] for i in columns) for key, s in aligned.items()}, columns


def distance(a: str, b: str) -> tuple[int, int, float | None]:
    if len(a) != len(b):
        raise ValueError("Distance requires aligned sequences of equal length")
    pairs = [(x, y) for x, y in zip(a, b, strict=True) if x in "ACGT" and y in "ACGT"]
    differences = sum(x != y for x, y in pairs)
    return differences, len(pairs), differences / len(pairs) if pairs else None


def support(clade: Clade) -> tuple[float, float]:
    """IQ-TREE labels are SH-aLRT/UFBoot when both tests are enabled."""
    label = str(clade.name or "")
    if "/" not in label:
        return 0.0, 0.0
    try:
        sh, uf = label.split("/")[:2]
        return float(sh), float(uf)
    except ValueError:
        return 0.0, 0.0


def is_strong(clade: Clade) -> bool:
    sh, uf = support(clade)
    return sh >= 80 and uf >= 95


def split_set(tree: Tree, universe: set[str] | None = None, strong_only: bool = False) -> set[frozenset[str]]:
    tips = {str(t.name) for t in tree.get_terminals()}
    universe = universe or tips
    result: set[frozenset[str]] = set()
    for clade in tree.get_nonterminals():
        if strong_only and not is_strong(clade):
            continue
        part = {str(t.name) for t in clade.get_terminals()} & universe
        other = universe - part
        if min(len(part), len(other)) < 2:
            continue
        # Canonicalize an unrooted split, including equally sized partitions.
        side = min((part, other), key=lambda s: (len(s), sorted(s)))
        result.add(frozenset(side))
    return result


def canonical_split(members: set[str], tips: set[str]) -> frozenset[str]:
    other = tips - members
    chosen = members if (len(members), sorted(members)) <= (len(other), sorted(other)) else other
    return frozenset(chosen)


def edge_supports(tree: Tree) -> dict[frozenset[str], tuple[float, float]]:
    """Capture unrooted edge support, coalescing the two root-edge representations.

    A missing duplicate label contributes no competing estimate. Conflicting
    nonempty labels for one edge are rejected rather than selected arbitrarily.
    """
    tips = {str(t.name) for t in tree.get_terminals()}
    result: dict[frozenset[str], tuple[float, float]] = {}
    for node in tree.get_nonterminals():
        key = canonical_split({str(t.name) for t in node.get_terminals()}, tips)
        if min(len(key), len(tips - key)) < 2:
            continue
        value = support(node)
        previous = result.get(key, (0.0, 0.0))
        if previous != (0.0, 0.0) and value != (0.0, 0.0) and value != previous:
            raise ValueError("Conflicting support labels on duplicate root edge")
        result[key] = value if value != (0.0, 0.0) else previous
    return result


def root_tree(tree: Tree, metadata: dict[str, Row], *, midpoint: bool = False) -> Tree:
    values = edge_supports(tree)
    result = copy.deepcopy(tree)
    tips = {str(t.name) for t in result.get_terminals()}
    # Rousettus bat coronavirus HKU9 sits outside Merbecovirus and is the designated
    # outgroup. Rooting fixes no geographic origin and no direction of spillover.
    outgroups = [tip for tip in result.get_terminals()
                 if "hku9" in metadata[str(tip.name)]["group"].lower()]
    if outgroups and not midpoint:
        result.root_with_outgroup(outgroups[0])
    else:
        result.root_at_midpoint()
    for node in result.get_nonterminals():
        key = canonical_split({str(t.name) for t in node.get_terminals()}, tips)
        node.name = None
        node.confidence = None
        if key in values and node is not result.root:
            sh, uf = values[key]
            node.name = f"{sh:g}/{uf:g}"
            node.comment = "support=original_unrooted_split;duplicate_root_edges_share_one_estimate"
    return result


def prune_with_support(tree: Tree, retained: set[str]) -> tuple[Tree, list[Row]]:
    """Use componentwise minimum support across all edges of a collapsed path.

    These conservative annotations are not newly estimated focal-tree support.
    Every contributing full-tree split is retained in a separate provenance TSV.
    Missing support is zero, so a collapsed unsupported edge cannot gain a dot.
    """
    tips = {str(t.name) for t in tree.get_terminals()}
    if not retained <= tips or len(retained) < 4:
        raise ValueError("Focal pruning requires at least four existing tips")
    sources: dict[frozenset[str], list[tuple[frozenset[str], tuple[float, float]]]] = {}
    for full_split, value in edge_supports(tree).items():
        key = canonical_split(set(full_split) & retained, retained)
        if min(len(key), len(retained - key)) >= 2:
            sources.setdefault(key, []).append((full_split, value))
    result = copy.deepcopy(tree)
    for tip in list(result.get_terminals()):
        if str(tip.name) not in retained:
            result.prune(tip)
    provenance: list[Row] = []
    for number, node in enumerate(result.get_nonterminals()):
        key = canonical_split({str(t.name) for t in node.get_terminals()}, retained)
        node.name = None
        node.confidence = None
        if node is result.root or key not in sources:
            continue
        contributors = sources[key]
        sh = min(v[0] for _, v in contributors)
        uf = min(v[1] for _, v in contributors)
        node.name = f"{sh:g}/{uf:g}"
        for full_split, value in contributors:
            provenance.append({"display_node": f"node_{number}", "focal_split": ";".join(sorted(key)),
                "full_split": ";".join(sorted(full_split)), "source_sh_alrt": f"{value[0]:g}",
                "source_ufboot": f"{value[1]:g}", "display_sh_alrt": f"{sh:g}", "display_ufboot": f"{uf:g}",
                "policy": "componentwise minimum across restricted full-tree edges; not reestimated support"})
    result.root.branch_length = 0.0
    return result, provenance


def mutation_count_divergence(dataset: dict[str, Any]) -> None:
    """Interactive divergence is cumulative inferred nucleotide state changes.

    Count each listed Augur nuc substitution between distinct A/C/G/T states
    once, including reversions, in reference-CDS coordinates. Ambiguous-state
    transitions remain in replay but do not count as identified substitutions. The reconstructed root is zero;
    root-to-reference differences are replayed but are not a tree branch.
    These are inferred events, not ML expected substitutions or observed distances.
    """
    def visit(node: dict[str, Any], inherited: int, root: bool = False) -> None:
        count = 0 if root else sum(m[0] in "ACGT" and m[-1] in "ACGT" and m[0] != m[-1]
                                   for m in node.get("branch_attrs", {}).get("mutations", {}).get("nuc", []))
        divergence = inherited + count
        node.setdefault("node_attrs", {})["div"] = divergence
        for child in node.get("children", []):
            visit(child, divergence)
    visit(dataset["tree"], 0, True)
    dataset["meta"]["description"] = (dataset["meta"].get("description", "") +
        " Interactive divergence counts inferred nucleotide state changes in reference-CDS coordinates, "
        "between distinct A/C/G/T states, including reversions, from a zero reconstructed root. Ambiguous-state transitions remain in replay but are excluded from divergence. "
        "Root-to-reference differences are excluded from divergence. ML substitutions/site remain in Newick and static figures.")


def build_tree(alignment: Path, prefix: Path, settings: dict[str, Any]) -> Path:
    output = Path(str(prefix) + ".treefile")
    signature = {"alignment_sha256": sha256(alignment), "settings": settings}
    signature_path = Path(str(prefix) + ".signature.json")
    if output.exists() and signature_path.exists() and read_json(signature_path) == signature:
        return output
    run(["iqtree", "-s", str(alignment), "-m", "MFP", "-B", str(settings["bootstrap"]),
         "--alrt", str(settings["shalrt"]), "--seed", str(settings["seed"]),
         "-T", str(settings["threads"]), "--prefix", str(prefix), "--keep-ident", "--redo"],
        log=Path(str(prefix) + ".console.log"))
    if not output.exists():
        raise RuntimeError(f"IQ-TREE did not produce {output}")
    write_json(signature_path, signature)
    return output


def prepare(locus: str) -> None:
    settings = read_json(ROOT / "config/analysis.json")
    work = ROOT / "results" / locus
    work.mkdir(parents=True, exist_ok=True)
    all_metadata = read_tsv(ROOT / "data/public/metadata.tsv")
    # Records whose only annotation for this locus is a partial-boundary CDS stay in
    # scope: the near-complete threshold below decides backbone membership, and the
    # remainder are analyzed in supplementary windows with explicit coordinates.
    metadata = {r["accession"]: r for r in all_metadata
                if r["inclusion"] == "include"
                and locus in r["loci"].split(";") + r["loci_partial"].split(";")}
    records = {str(r.id): r for r in genbank_records(ROOT / "data/public/records.gb.gz")}
    template = extract_cds(records[REFERENCE], locus)
    coding: dict[str, CodingSequence] = {}
    qc: list[Row] = []
    for accession, row in metadata.items():
        try:
            try:
                cds = extract_cds(records[accession], locus)
            except ValueError as exc:
                if str(exc) != "No annotated primary CDS" or row["group"] != "MERS-CoV":
                    raise
                if len(str(records[accession].seq or "")) > 3 * len(template.nucleotide):
                    raise ValueError("Unannotated record too long for reference-guided ORF recovery")
                cds = infer_unannotated_cds(records[accession], template)
            ambiguity = sum(x not in "ACGT" for x in cds.nucleotide) / len(cds.nucleotide)
            if ambiguity > float(settings["maximum_ambiguity_fraction"]):
                raise ValueError("Excess ambiguous nucleotides in primary CDS")
            coding[accession] = cds
            qc.append({"accession": accession, "status": "eligible", "reason": "", "length": str(len(cds.nucleotide)),
                       "location": cds.location, "strand": str(cds.strand), "codon_start": str(cds.codon_start), "product": cds.product})
        except ValueError as exc:
            qc.append({"accession": accession, "status": "excluded", "reason": str(exc), "length": "", "location": "",
                       "strand": "", "codon_start": "", "product": ""})
    focal_lengths = [len(c.nucleotide) for a, c in coding.items() if metadata[a]["group"] == "MERS-CoV"]
    if not focal_lengths:
        raise RuntimeError(f"No eligible focal CDS for {locus}")
    # Robust upper-half median avoids setting a complete-CDS threshold from short amplicons.
    median_length = statistics.median(sorted(focal_lengths)[len(focal_lengths) // 2:])
    minimum = median_length * float(settings["minimum_cds_fraction"])
    backbone = {a for a, cds in coding.items() if len(cds.nucleotide) >= minimum}
    for row in qc:
        if row["accession"] in coding:
            row["status"] = "backbone" if row["accession"] in backbone else "partial"
    if len(backbone) < 4:
        raise RuntimeError(f"Fewer than four backbone sequences for {locus}")
    write_tsv(work / "coding_qc.tsv", qc)
    write_fasta(work / "cds.fasta", ((a, c.nucleotide) for a, c in sorted(coding.items())))
    write_fasta(work / "proteins.fasta", ((a, c.protein) for a, c in sorted(coding.items())))
    run(["mafft", "--auto", "--thread", str(settings["threads"]), str(work / "proteins.fasta")],
        stdout=work / "proteins.aligned.fasta", log=work / "mafft.log")
    aligned = backtranslate(read_fasta(work / "proteins.aligned.fasta"), coding)
    write_fasta(work / "all.coding.aligned.fasta", sorted(aligned.items()))
    backbone_aligned = {a: aligned[a] for a in sorted(backbone)}
    primary, primary_columns = mask_codons(backbone_aligned, float(settings["primary_maximum_codon_missing_fraction"]))
    strict, strict_columns = mask_codons(backbone_aligned, float(settings["sensitivity_maximum_codon_missing_fraction"]))
    write_fasta(work / "backbone.fasta", sorted(primary.items()))
    write_fasta(work / "strict.fasta", sorted(strict.items()))
    write_tsv(work / "metadata.tsv", [metadata[a] for a in sorted(backbone)])
    # Group partial CDS by its actual aligned span. Do not fabricate a common region
    # across nonoverlapping amplicons. Each window explicitly reports its coordinates.
    windows: dict[tuple[int, int], list[str]] = {}
    for accession in sorted(set(coding) - backbone):
        covered = [i for i, base in enumerate(aligned[accession]) if base in "ACGT"]
        if len(covered) < int(settings["minimum_partial_overlap_nt"]):
            continue
        start, end = covered[0] // 3 * 3, (covered[-1] // 3 + 1) * 3
        windows.setdefault((start, end), []).append(accession)
    # Hundreds of deposited fragments produce many near-identical spans. Spans that
    # overlap reciprocally by at least the configured fraction are merged into their
    # union, and the retained windows are chosen by an explicit, recorded rule:
    # every window holding a recently collected fragment is kept first, then the
    # windows holding the most fragments, up to the configured maximum. Dropped
    # windows and their records stay in the written selection record.
    merged: dict[tuple[int, int], list[str]] = {}
    for (start, end), members in sorted(windows.items()):
        for (other_start, other_end), existing in list(merged.items()):
            overlap = max(0, min(end, other_end) - max(start, other_start))
            # Reciprocal overlap is measured against the longer span, so a short
            # fragment set never merges into a wider window that would exclude it.
            if overlap >= float(settings["partial_window_overlap_fraction"]) * max(end - start, other_end - other_start):
                del merged[(other_start, other_end)]
                merged[(min(start, other_start), max(end, other_end))] = existing + members
                break
        else:
            merged[(start, end)] = list(members)
    recent_year = str(settings["partial_window_recent_year"])
    ranked = sorted(merged.items(), key=lambda item: (
        not any(metadata[a]["date"][:4] >= recent_year for a in item[1]), -len(item[1]), item[0]))
    limit = int(settings["maximum_partial_windows"])
    windows = dict(ranked[:limit])
    selection = {"rule": "merge spans overlapping reciprocally by the configured fraction, keep windows holding a record collected in or after the configured year first, then the windows holding the most fragments",
                 "overlap_fraction": float(settings["partial_window_overlap_fraction"]),
                 "recent_year": recent_year, "maximum_windows": limit,
                 "merged_window_count": len(merged), "retained_window_count": len(windows),
                 "dropped_windows": [{"alignment_start_1based": s + 1, "alignment_end_1based": e,
                                      "partial_accessions": sorted(members)} for (s, e), members in ranked[limit:]]}
    partial_outputs: list[dict[str, Any]] = []
    for number, ((start, end), focal_partial) in enumerate(sorted(windows.items()), 1):
        covering = {a: sequence[start:end] for a, sequence in aligned.items()
                    if sum(c in "ACGT" for c in sequence[start:end]) >= .9 * (end - start)}
        # A short window does not need every near-complete genome as context. Context
        # tips are a deterministic even stride over records ordered by country, date
        # and accession, so the subsample is reproducible and spread across sampling.
        fragments = {a: s for a, s in covering.items() if a not in backbone}
        context_pool = sorted((a for a in covering if a in backbone),
                              key=lambda a: (metadata[a]["country"], metadata[a]["date"], a))
        context_limit = int(settings["partial_window_context_tips"])
        stride = max(1, len(context_pool) // context_limit) if context_limit else 1
        context = context_pool[::stride][:context_limit] if context_limit else context_pool
        subset = {a: covering[a] for a in sorted(set(fragments) | set(context))}
        if len(subset) < 4:
            continue
        window, columns = mask_codons(subset, .5)
        name = f"partial_{number}"
        write_fasta(work / f"{name}.fasta", sorted(window.items()))
        partial_outputs.append({"name": name, "alignment_start_1based": start + 1, "alignment_end_1based": end,
                                "retained_nt": len(columns), "partial_accessions": focal_partial, "tips": len(subset),
                                "fragment_tips": sorted(fragments), "context_tips": len(context),
                                "context_pool": len(context_pool)})
    write_json(work / "prepared.json", {"locus": locus, "backbone_accessions": sorted(backbone),
               "primary_columns": primary_columns, "strict_columns": strict_columns,
               "minimum_cds_nt": minimum, "partial_windows": partial_outputs,
               "partial_window_selection": selection,
               "input_sha256": {"genbank": sha256(ROOT / "data/public/records.gb.gz"), "metadata": sha256(ROOT / "data/public/metadata.tsv")}})


def infer(locus: str) -> None:
    work = ROOT / "results" / locus
    settings = read_json(ROOT / "config/analysis.json")
    prepared = read_json(work / "prepared.json")
    build_tree(work / "backbone.fasta", work / "primary", settings)
    build_tree(work / "strict.fasta", work / "strict", settings)
    for window in prepared["partial_windows"]:
        build_tree(work / f"{window['name']}.fasta", work / window["name"], settings)
    write_json(work / "inferred.json", {"locus": locus, "settings": settings, "prepared_sha256": sha256(work / "prepared.json")})


def temporal_test(tree: Tree, metadata: dict[str, Row], settings: dict[str, Any]) -> dict[str, Any]:
    """Descriptive root-to-tip randomization, with repeat isolate labels collapsed."""
    rows: list[tuple[str, float, float]] = []
    seen: set[str] = set()
    for tip in tree.get_terminals():
        row = metadata[str(tip.name)]
        if row["group"] != "MERS-CoV" or not row["date"]:
            continue
        isolate = row["isolate"]
        if not isolate or isolate in seen:
            continue
        date = decimal_date(row["date"])
        if date is None:
            continue
        seen.add(isolate)
        rows.append((str(tip.name), date, float(tree.distance(tip))))
    if len(rows) < 5 or len({row[1] for row in rows}) < 3:
        return {"status": "insufficient_metadata", "dated_unique_isolates": len(rows), "rate_estimate": None,
                "reason": "Need at least five distinct labelled isolates and three collection times for this diagnostic; no dated tree or evolutionary rate inferred."}
    x = np.array([r[1] for r in rows])
    y = np.array([r[2] for r in rows])
    fit = linregress(x, y)
    generator = np.random.default_rng(int(settings["seed"]))
    observed = float(fit.rvalue) ** 2
    randomized = [float(linregress(generator.permutation(x), y).rvalue) ** 2
                  for _ in range(int(settings["temporal_permutations"]))]
    p = (1 + sum(value >= observed for value in randomized)) / (len(randomized) + 1)
    return {"status": "diagnostic_only", "dated_unique_isolates": len(rows), "r_squared": observed,
            "permutation_p": p, "positive_slope": float(fit.slope) > 0, "permutations": len(randomized),
            "rate_estimate": None, "reason": "Root-to-tip correlation is descriptive, phylogenetically non-independent, and sensitive to sampling/root. A rate or dated origin requires a separate calibrated clock analysis; neither is reported."}


def decimal_date(value: str) -> float | None:
    from datetime import date
    try:
        chunks = value.split("-")
        year = int(chunks[0])
        if len(chunks) == 1:
            return year + .5
        month = int(chunks[1])
        day = int(chunks[2]) if len(chunks) > 2 else 15
        actual = date(year, month, day)
        return year + (actual - date(year, 1, 1)).days / (date(year + 1, 1, 1) - date(year, 1, 1)).days
    except (ValueError, OverflowError):
        return None


def clade_rows(tree: Tree, metadata: dict[str, Row]) -> list[Row]:
    result: list[Row] = []
    for i, clade in enumerate(tree.get_nonterminals()):
        members = [str(t.name) for t in clade.get_terminals()]
        focal = [name for name in members if metadata[name]["group"] == "MERS-CoV"]
        if len(focal) < 2:
            continue
        sh, uf = support(clade)
        result.append({"node": f"node_{i}", "sh_alrt": f"{sh:g}", "ufboot": f"{uf:g}",
                       "strong": str(is_strong(clade)).lower(), "focal_tips": str(len(focal)), "total_tips": str(len(members)),
                       "countries": ";".join(sorted({metadata[n]["country"] or "unknown" for n in focal})),
                       "hosts": ";".join(sorted({metadata[n]["host"] or "unknown" for n in focal})),
                       "accessions": ";".join(members), "support_provenance": str(clade.comment or "unestimated/root")})
    return result


def tree_plot(tree: Tree, metadata: dict[str, Row], locus: str, output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colours = {"human": "#a33a32", "camel": "#376b8a", "bat": "#73578e", "hedgehog": "#497d58"}
    tips = tree.get_terminals()
    # Hundreds of coronavirus genomes cannot carry readable tip text. Large trees are
    # drawn unlabelled; the accession-level detail stays in the committed tables.
    labelled = len(tips) <= 120
    fig, ax = plt.subplots(figsize=(13, max(7, len(tips) * (.19 if labelled else .035))))
    tree.ladderize()
    focal_only = all(metadata[str(t.name)]["group"] == "MERS-CoV" for t in tips)

    def host_class(row: Row) -> str:
        host = row["host"].lower()
        for key in colours:
            if key in host or (key == "camel" and "camelus" in host):
                return key
        return ""

    def tip_label(clade: Clade) -> str | None:
        if not clade.is_terminal() or not labelled:
            return None
        row = metadata[str(clade.name)]
        group = "" if focal_only else f" | {row['group']}"
        host = host_class(row) or (row["host"] or "host unknown")
        return f"{clade.name}{group} | {row['country'] or 'country unknown'} | {host} | {row['date'] or 'date unknown'}"
    draw_tree(tree, axes=ax, do_show=False,
               label_func=tip_label,
               branch_labels=lambda c: "•" if is_strong(c) else None,
               label_colors=lambda name: colours.get(host_class(metadata.get(str(name).split(" | ")[0], {"host": "", "country": ""})), "#333333"))
    ax.set_title(f"MERS-CoV {locus}: coding-sequence maximum-likelihood tree\n"
                 "Dots: SH-aLRT ≥80 and UFBoot ≥95; branch length: substitutions/site; "
                 "label colour by deposited host (human red, camel blue, bat purple, hedgehog green)",
                 loc="left", fontsize=11)
    ax.set_ylabel("")
    ax.set_yticks([])
    maximum_depth = max(float(tree.distance(t)) for t in tree.get_terminals())
    ax.set_xlim(-maximum_depth * .02, maximum_depth * (1.65 if labelled else 1.05))
    ax.set_xlabel("Substitutions per nucleotide site")
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output.with_suffix(".png"), dpi=180)
    fig.savefig(output.with_suffix(".pdf"))
    plt.close(fig)


def export(locus: str) -> None:
    work = ROOT / "results" / locus
    prepared = read_json(work / "prepared.json")
    metadata = {r["accession"]: r for r in read_tsv(work / "metadata.tsv")}
    tree = read_tree(work / "primary.treefile", "newick")
    strict = read_tree(work / "strict.treefile", "newick")
    rooted = root_tree(tree, metadata)
    midpoint = root_tree(tree, metadata, midpoint=True)
    primary_splits, strict_splits = split_set(tree), split_set(strict)
    strong = split_set(tree, strong_only=True)
    sensitivity = {"primary_splits": len(primary_splits), "strict_splits": len(strict_splits),
                   "shared_splits": len(primary_splits & strict_splits),
                   "primary_strong_splits": len(strong), "primary_strong_splits_present_strict": len(strong & strict_splits),
                   "rooting_primary": "Rousettus bat coronavirus HKU9 outgroup" if any("hku9" in r["group"].lower() for r in metadata.values()) else "midpoint",
                   "alternative_root": "midpoint", "rooting_changes_unrooted_splits": split_set(rooted) != split_set(midpoint)}
    # Stable names preserve a separate support table while allowing Augur ancestral inference.
    rows = clade_rows(rooted, metadata)
    write_tsv(work / "clades.tsv", rows, ["node", "sh_alrt", "ufboot", "strong", "focal_tips", "total_tips", "countries", "hosts", "accessions", "support_provenance"])
    for i, node in enumerate(rooted.get_nonterminals()):
        node.name = f"NODE_{i:05d}"
        node.confidence = None
        node.comment = None
    write_tree(rooted, work / "tree.nwk", "newick")
    aligned = read_fasta(work / "backbone.fasta")
    # A full pairwise table over hundreds of genomes is quadratic in both runtime and
    # file size. Above the threshold the table is restricted to pairs that include a
    # recently collected record, which is what placement questions need, and the
    # restriction is stated in the written outputs.
    names = sorted(aligned)
    recent = {a for a in names if metadata[a]["date"][:4] >= "2024"}
    exhaustive = len(names) <= 250 or not recent
    selected = list(itertools.combinations(names, 2)) if exhaustive else [
        (a, b) for a, b in itertools.combinations(names, 2) if a in recent or b in recent]
    pairs: list[Row] = []
    for a, b in selected:
        mismatches, callable_sites, fraction = distance(aligned[a], aligned[b])
        pairs.append({"accession_a": a, "accession_b": b, "mismatches": str(mismatches),
                      "callable_sites": str(callable_sites), "p_distance": f"{fraction:.8f}" if fraction is not None else "",
                      "pair_scope": "all pairs" if exhaustive else "pairs including a 2024 or later record"})
    write_tsv(work / "distances.tsv", pairs)
    # Export in ungapped reference-CDS coordinates, preserving the full alignment
    # separately for inference and distances. These coordinate systems are explicit.
    focal = [a for a in sorted(metadata) if metadata[a]["group"] == "MERS-CoV"]
    ref = REFERENCE if REFERENCE in aligned else max(focal, key=lambda a: sum(c in "ACGT" for c in aligned[a]))
    # Use the original full CDS alignment, not the inference mask, for Nextclade.
    full = read_fasta(work / "all.coding.aligned.fasta")
    export_columns = [i for i, base in enumerate(full[ref]) if base != "-"]
    export_aligned = {a: "".join(full[a][i] for i in export_columns) for a in aligned}
    reference = export_aligned[ref]
    if set(reference) - set("ACGT"):
        raise ValueError("Nextclade reference must be unambiguous")
    write_fasta(work / "export.aligned.fasta", sorted(export_aligned.items()))
    write_fasta(work / "reference.fasta", [(ref, reference)])
    run(["augur", "ancestral", "--tree", str(work / "tree.nwk"), "--alignment", str(work / "export.aligned.fasta"),
         "--root-sequence", str(work / "reference.fasta"), "--keep-ambiguous", "--keep-overhangs",
         "--seed", str(read_json(ROOT / "config/analysis.json")["seed"]),
         "--output-node-data", str(work / "ancestral.json"), "--output-sequences", str(work / "ancestral.fasta")], log=work / "ancestral.log")
    dataset = ROOT / "nextclade" / locus
    dataset.mkdir(parents=True, exist_ok=True)
    config = {"title": f"MERS-CoV {locus} coding-sequence phylogeny", "maintainers": [{"name": "Bryan Tegomoh"}],
              "colorings": [{"key": key, "title": title, "type": "categorical"} for key, title in
                            [("group", "Virus"), ("country", "Country"), ("host", "Host"), ("date", "Collection date")]],
              "filters": ["group", "country", "host"], "panels": ["tree"],
              "display_defaults": {"distance_measure": "div", "color_by": "group"}}
    write_json(work / "auspice_config.json", config)
    output = ROOT / "auspice" / f"mers_{locus}.json"
    run(["augur", "export", "v2", "--tree", str(work / "tree.nwk"), "--metadata", str(work / "metadata.tsv"),
         "--metadata-id-columns", "accession", "--node-data", str(work / "ancestral.json"),
         "--auspice-config", str(work / "auspice_config.json"), "--include-root-sequence-inline", "--output", str(output)], log=work / "export.log")
    data = read_json(output)
    # Augur export preserves public metadata only. Embed annotation for the primary CDS.
    gene = {"ORF1ab": "ORF1ab", "S": "S", "N": "N"}[locus]
    data["meta"]["genome_annotations"] = {"nuc": {"start": 1, "end": len(reference), "strand": "+"},
        gene: {"start": 1, "end": len(reference), "strand": "+", "type": "CDS"}}
    data["meta"]["description"] = (f"Independent {locus} coding-sequence analysis. Branches show genetic divergence, not time. "
        "Clade and lineage names are not assigned here. Public sampling is uneven across countries, years and hosts, and camel sampling "
        "greatly exceeds human sampling in some years. Genetic clustering does not establish transmission, direction of spillover, "
        "virulence or source attribution. Full methods, sequence acknowledgments and support tables are in the "
        "[public repository](https://github.com/BryanTegomoh/mers-cov-phylogenomics).")
    mutation_count_divergence(data)
    write_json(output, data)
    write_fasta(dataset / "reference.fasta", [(ref, reference)])
    write_json(dataset / "tree.json", data)
    (dataset / "genome_annotation.gff3").write_text(f"##gff-version 3\n{ref}\tGenBank\tCDS\t1\t{len(reference)}\t.\t+\t0\tID={gene};Name={gene}\n")
    write_json(dataset / "pathogen.json", {"schemaVersion": "3.0.0", "attributes": {"name": f"MERS-CoV {locus} primary CDS"},
        "files": {"reference": "reference.fasta", "pathogenJson": "pathogen.json", "genomeAnnotation": "genome_annotation.gff3", "treeJson": "tree.json"}})
    (dataset / "README.md").write_text(f"# MERS-CoV {locus} local dataset\n\nReference: {ref}, primary CDS {gene}.\n\nCoordinates are primary-CDS coordinates, not whole-locus coordinates.\nUse through `make place`; lineage labels are not assigned.\n")
    temporal = temporal_test(root_tree(tree, metadata), metadata, read_json(ROOT / "config/analysis.json"))
    temporal["midpoint_sensitivity"] = temporal_test(midpoint, metadata, read_json(ROOT / "config/analysis.json"))
    model = "unknown"
    for line in (work / "primary.iqtree").read_text().splitlines():
        if "Best-fit model according to BIC:" in line:
            model = line.split(":", 1)[1].strip()
    tree_plot(root_tree(tree, metadata), metadata, locus, ROOT / "figures" / f"tree_{locus}")
    write_json(work / "analysis.json", {"locus": locus, "backbone_tips": len(metadata),
               "focal_backbone_tips": len(focal), "primary_alignment_nt": len(next(iter(aligned.values()))),
               "strict_alignment_nt": len(next(iter(read_fasta(work / "strict.fasta").values()))),
               "best_fit_model": model, "reference": ref, "reference_cds_length": len(reference),
               "partial_windows": prepared["partial_windows"], "sensitivity": sensitivity, "temporal": temporal,
               "sha256": {"alignment": sha256(work / "backbone.fasta"), "tree": sha256(work / "primary.treefile"), "auspice": sha256(output)}})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "infer", "export"])
    parser.add_argument("--locus", required=True, choices=LOCI)
    args = parser.parse_args()
    {"prepare": prepare, "infer": infer, "export": export}[args.stage](args.locus)


if __name__ == "__main__":
    main()
