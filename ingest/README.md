# Public-data ingestion

`make ingest` verifies the pinned snapshot in `data/public/` against the checksums
in its manifest. `make ingest REFRESH=1` retrieves a new snapshot and replaces the
baseline. Preserve the previous snapshot in Git before refreshing.

## Sources reconciled

Four inventories are retrieved separately and compared in the manifest, so a record
present in one source and absent from another stays visible:

| Inventory | Query |
|---|---|
| `taxon` | `txid1335626[Organism:exp]`, excluding protein-structure and patent-division records |
| `keyword` | `"Middle East respiratory syndrome"[Title] OR "MERS-CoV"[Title]`, same exclusions |
| `publication` | the accessions named in `config/ingest.json` |
| `legacy_refseq` | RefSeq genomes deposited under a legacy organism name |
| `datasets` | NCBI Datasets `summary virus genome taxon 1335626`, kept in `datasets-summary.jsonl` |

An unrestricted text search for "MERS" returns tens of thousands of patent and
vector records that are not virus isolates, so the keyword inventory is restricted
to record titles. Protein-structure (`srcdb_pdb`) and patent-division (`gbdiv_pat`)
records are excluded by query and counted separately in
`manifest.json` under `excluded_source_classes`, so the exclusion stays auditable.
Patent-division records that still arrive through NCBI Datasets are retained in the
metadata and marked excluded with that reason.

## Locus assignment

MERS-CoV is unsegmented, so one record can carry every analysis locus. The `loci`
column lists loci with a completely annotated coding sequence and `loci_partial`
lists loci whose only coding annotation carries a partial GenBank boundary marker.
Both are read from deposited CDS `product` and `gene` qualifiers. Nothing here
assigns a locus from a record title, an accession prefix or a sequence length.

A record with only a partial-boundary coding sequence is retained, not excluded: it
cannot enter a near-complete coding alignment, but it is eligible for the
supplementary window analyses, which state their own alignment coordinates. This is
what keeps short deposited fragments, including the Kazakhstan camel sequences of
December 2025, inside the analysis rather than silently dropped.

## Deposition checks

`case_sequence_checks` in the manifest records dated NCBI searches for the
sequences named in current outbreak reporting. A zero result describes the public
archive at retrieval time. It does not establish that no sequence exists: records
can be withheld, embargoed, shared bilaterally or released later, and detection of
viral RNA does not require recovery of a complete genome.

## Hosts, dates and duplicates

Host is the verbatim source host qualifier. Laboratory host and passage history are
kept in separate columns and never establish patient or animal origin. Collection
dates keep their recognized precision; an unparsed value leaves `date` blank and
retains the raw string. Exact duplicate sequences collapse only when deposited
annotation establishes the same isolate, the same loci and the same virus group,
with RefSeq accessions preferred as canonical.

## Reads

`read_catalog.tsv` lists linked SRA and shared INSDC experiments and runs. Reads
were not downloaded or assembled. Identifier fan-out covers the taxon search and
the configured publication records; issuing one query per focal BioSample would
mean well over a thousand Entrez requests for this taxon without widening the
catalog. The catalog is not an independent reconciliation of ENA-specific metadata.

## Cache and replay

Source responses are cached under `.cache/ingest` by request URL.
`python -m mers.ingest --rebuild` rebuilds the outputs from cached responses and
fetches only missing requests; `--cache-dir` points the cache elsewhere. A rebuild
fails loudly if a source inventory changed since the pinned manifest, so a changed
archive cannot be mistaken for a reproducible replay.
