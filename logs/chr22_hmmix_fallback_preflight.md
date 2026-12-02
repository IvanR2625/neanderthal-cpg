# Chromosome 22 fallback preflight

Igor's first option is to obtain the exact phased chromosome 22 input used for Skov's tract release. The contact published by the University of Copenhagen is laurits.skov@sund.ku.dk. The request is drafted in email.md.

If the source input is unavailable, Igor suggested calling tracts directly with the project chromosome 22 genotype file. Restrict this fallback to chromosome 22. The existing indexed study panel is phase2_homo/data/HGDP_genotypes/genomewide/hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf. Both files in the published segment/SNP release are already verified on Nibi.

Skov's hmmix documentation links to prebuilt GRCh38 helper files (Zenodo 11212339) and sequenced archaic comparison variants (Zenodo 13368126). The standard phased workflow creates observations from the selected genotype panel and outgroup, then trains and decodes with haplotype-aware settings and uses archaic variants to annotate candidate segments. The project virtual environment does not have hmmix installed. The project inventory did not locate the ready-made hmmix helper files. These checks do not rule out other lab storage locations.

Before fallback execution, record the exact tool release, GRCh38 helpers, outgroup compatibility with our filtered panel, and the archaic annotation source. Keep the new chromosome 22 calls separate from Skov's published calls. Any changes to the frozen analysis require a documented disposition. No tract-calling or Phase 8 job was submitted during this preflight.
