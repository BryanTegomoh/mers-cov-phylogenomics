# MERS-CoV genomic epidemiology

## Relationship to the historical Nextstrain tree

James Richard Otieno’s [Nextstrain Community tree](https://nextstrain.org/community/jrotieno/mers_cov) includes 765 tips (428 camel and 337 human). The [published tree](https://github.com/jrotieno/mers_cov/blob/b74fe844368d237df616ee45b8ad11873e9b8294/auspice/mers_cov.json) was updated on 14 August 2025. The latest recorded sample date is 9 January 2024, and 18 tips lack a recorded date.

[Otieno’s dataset](https://github.com/jrotieno/mers_cov/blob/b74fe844368d237df616ee45b8ad11873e9b8294/README.md) supports placement and assignment to clades A, B and C. It does not assign lineages or include the workflow used to infer the tree. This repository documents a separate, locus-specific analysis from a pinned public snapshot. Neither resource independently confirms WHO’s lineage assignment for Urumqi case 3.

## Urumqi cases and sequence availability

[Urumqi CDC](https://www.wlmq.gov.cn/wlmqs/c119054/202612/1f17bf8f205e42b7b5b2755fafce4a09.shtml) reported three confirmed cases on 18 December 2026. [WHO’s outbreak report of 20 December 2026](https://www.who.int/emergencies/disease-outbreak-news/item/2026-DON638) described the sequencing findings below.

| Case or sample | WHO finding | Deposition reported? | Public release reported? |
|---|---|---|---|
| Urumqi case 1 | Metagenomic sequencing detected MERS-CoV on 30 November 2026. | Unconfirmed | Unconfirmed |
| Urumqi case 2 | Metagenomic sequencing detected MERS-CoV on 6 December 2026. | Unconfirmed | Unconfirmed |
| Urumqi case 3 | Metagenomic sequencing detected MERS-CoV on 2 December 2026. Further analysis identified clade B, lineage 5. | Unconfirmed | Unconfirmed |
| Kazakhstan camels | The comparison with case 3 included sequences from dromedary and Bactrian camels sampled in December 2025. | Unconfirmed | Unconfirmed |

“Unconfirmed” means neither report explicitly confirms the step. Sequences may have been deposited or released. Diagnostic detection alone does not establish recovery of a complete genome.

WHO reported 99.87% genetic similarity between the case 3 virus and the Kazakhstan camel sequences, as well as clustering with contemporary camel sequences from Saudi Arabia.

Genetic similarity alone cannot identify where exposure occurred or establish a transmission route. Investigators had found no direct epidemiological link among the three patients at the time of the report.

## Evidence status

A reproducible workflow and a pinned public sequence snapshot are now in this
repository. The snapshot reconciles 1,824 retrieved NCBI nucleotide records into
1,084 canonical records carrying at least one annotated analysis locus, of which 577
annotate ORF1ab, S and N completely. Phylogenies are being rebuilt from it; this
section is replaced by measured findings when that rebuild and its validation
complete.

The Kazakhstan camel sequences of December 2025 are public as PZ019078 to PZ019081, but each is a 438 to
737 nucleotide ORF1ab fragment rather than a genome, so any comparison with them is
limited to that short region. No record with a 2026 collection date from China was
present in the snapshot. That absence cannot establish whether the Urumqi case
sequences were deposited elsewhere or under different metadata.
