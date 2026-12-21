# Local query placement

Run `make place SEQUENCES=/absolute/path/case.fasta METADATA=/absolute/path/case.tsv`.
The TSV requires `sample` and `locus` (ORF1ab, S, N). Optional columns are
`sequence_id`, `date`, `host`, and `country`. For several loci from one sample, use
FASTA IDs `sample|locus`, or give explicit unique `sequence_id` values. A single
locus may use its sample name. Metadata and FASTA must match exactly.

A whole MERS-CoV genome is not submitted as one record here. Submit each locus you
want compared, because each locus has its own reference, alignment and tree. A
genome-length FASTA record is accepted for a locus only through six-frame homolog
recovery against that locus's reference CDS.

Output defaults to a fresh ignored `case-results/` directory. Do not upload or
commit case data. `python -m mers.place` also accepts `--output` and `--rebuild`.
Existing output directories are rejected to prevent accidental overwrites. Within
the repository, explicit output paths must be gitignored. External local paths are
accepted. The CLI has no public-output override. The validation driver uses an
internal exception restricted to exact known public CDS fixtures.

The reference datasets use primary CDS coordinates for ORF1ab, S and N taken from
the MERS-CoV HCoV-EMC/2012 RefSeq genome, not whole-genome coordinates. ORF1ab
coordinates follow the deposited ribosomal-slippage polyprotein CDS, so a position
in that alignment is not a genome position. Whole deposited genomes, coding
sequences and reverse complements are accepted through six-frame homolog recovery.
Recovery requires at least 70% protein identity and 50 matched residues. Routine
placement additionally requires 90% of reference CDS length and at most 5%
ambiguous bases. Short amplicons remain unresolved, with a nonzero batch exit. No
missing locus is inferred, and no clade or lineage label is assigned.

Interactive divergence in both production and held-out training trees is the
cumulative count of inferred substitutions between distinct A/C/G/T states from
Augur's branch mutation lists in reference-CDS coordinates. Each such event counts
once, including reversions. Transitions involving ambiguity remain in mutation
replay but do not contribute to divergence, because an ambiguity resolution is not
an identified nucleotide substitution. The reconstructed root has divergence zero;
its differences from the reference remain in mutation replay but do not contribute
to root-to-tip divergence. These counts are inferred ancestral-state events, not ML
expected substitutions or pairwise observed differences. ML branch lengths in
Newick and static figures retain substitutions per site. `make validate` checks the
actual placement tree against its display copy, replays mutations and verifies
cumulative counts.

Nextclade aligns each eligible CDS and places it on its locus-specific tree. The
JSON report includes per-record QC, exact mismatches and callable nucleotide
denominators for every public comparison, all tied nearest accessions, public
context, dataset hashes, missing loci and uncertainties. Ambiguous bases and gaps
do not enter callable-site denominators. A comparison needs at least 90% callable
reference-CDS overlap. Ties, distances above 5%, or failing Nextclade QC trigger a
protein MAFFT alignment, codon backtranslation and IQ-TREE rebuild with model
selection, 1,000 ultrafast bootstraps and 1,000 SH-aLRT replicates under the seed
in `config/analysis.json`. The 5% trigger is an operational conservative threshold,
not a validated species, clade or lineage boundary. Rebuild completion does not
resolve a biological tie.

Two limits matter for this virus specifically. Public MERS-CoV sampling is heavily
weighted toward dromedary camels on the Arabian Peninsula and toward large
healthcare-associated human clusters, so a nearest public neighbour reflects where
sequencing happened as much as where a virus circulates. Recombination between
coding loci is described for MERS-CoV, so a query can sit in different positions in
the ORF1ab, S and N trees without any error in the analysis; disagreement between
loci is reported rather than resolved.

The local dataset currently leaves Nextclade QC submodules unconfigured. Its
aggregate QC status is not an independent validation; the explicit CDS, ambiguity
and callable-overlap gates above determine routine eligibility.

These are genetic comparisons with local tree artifacts, not definitive clade,
transmission, virulence, origin or clinical predictions. Errors are collected per
record; a partly failed batch returns nonzero and retains its report and logs.
