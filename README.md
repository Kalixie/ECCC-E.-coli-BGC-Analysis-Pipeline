# BGC Diversity Analysis for *E. coli*

## Abstract

Escherichia coli occupies human, animal, food and environmental niches and is a key organism involved in One Health surveillance. Its biosynthetic gene clusters (BGCs) encode specialised metabolites and determining if BGC content reflects the environment an isolate is recovered from or the lineage it belongs to has not been assessed at scale. We analysed 5,425 E. coli genomes collected across Canada from human (n = 676), food (n = 2,666), animal (n = 1,660) and environmental (n = 423) sources, and related predicted BGCs to sequence type and plasmid location. 

BGC content differed between isolation sources, most notably for type I PKS clusters, carried by 65% of human isolates compared with 18-23% elsewhere. Variation in profiles was 38.5% explained by sequencing type, while 1.2% was explained by source after accounting for sequencing type. Additionally, gene cluster family analysis identified twelve clusters with no known product that may warrant further investigation. Differences in biosynthetic capacity between One Health isolation sources therefore appear to reflect the E. coli lineages circulating in each isolation source rather than source-specific selection.

## Methods

### Pipeline Tools

| Tool | Version | Purpose |
|------|---------|---------|
| Bakta | v1.12.0 | Genome annotation |
| antiSMASH | v8.0.4 | Rule-based BGC prediction |
| GECCO | v0.10.3 | ML-based BGC prediction |
| BiG-SCAPE | v2.0.3 | BGC family clustering with MIBiG integration |
| MOB-suite | v3.1.9 | Plasmid/chromosome location |
| MLST | v2.33.1 | Sequence typing |
| RGI/CARD | v6.0.8 | AMR gene detection |
| clinker | v0.0.32 | BGC synteny comparison |
| RStudio + tidyverse & vegan | v4.5.3 | Statistical analysis and visualization |

The pipeline was conducted on the Narval cluster (Compute Canada / Digital Research Alliance of Canada).
Citations for all tools are included in [Tool_citations.txt](./Tool_citations.txt)



