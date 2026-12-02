# Supervisor clarification: DV-006 candidate source

Date: 22 November 2026

The retention table named in DV-006 contains 53,416 data rows, not the full 285,178 ancestral pairs; therefore its literal fallback selects Option B. However, we located Igor's separate original chr22 ancestral-pair catalogue:

`/project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG/chr22_unique_ancestral_CG.tsv.gz`

It has exactly 285,178 adjacent unique pairs, no duplicate keys, and contains all 53,416 rows from the retention table. The producer script is `phase2_homo/scripts/build_genomewide_unique_ancestral_CG.py`; it builds pairs from the oriented ancestral reconstruction. The catalogue includes 241,561 reference-retained, 18,957 reference-disrupted, and 24,660 missing-alignment-base records. SHA-256: `bfeebd0dba05c8b3294ae3d02dd26b03c11c77fb0a10042443660401a080bf35`.

DV-006 requires that the candidates not depend on a modern genome, but its Option B is defined as reference CpGs plus archaic-alt-created CpGs, which still begins with the current reference. The newly found ancestral catalogue appears to meet the purpose and expected size of preferred Option A directly, but is not the retention file specified in Option A; using it instead of the explicitly required fallback would change the disposition.

**Request:** May we use this independently generated ancestral catalogue as the Option A candidate source, subject to provenance, build and key verification, or should we use the specified Option B? Please specify how missing reference alignment bases are handled and whether a new written student approval is required. No revised attribution gate has been scored.

The DV-006 missing-record sample was also completed independently using the actual FilterBed masks: among 100 randomly sampled source-record-absent positions per genome, 0/100 were inside the mask for each of Altai, Denisova, Vindija and Chagyrskaya. This sample does not prove that no absent position is callable, but the disposition's trigger to ask Igor if most are inside was not met. See `results/tables/DV006_missing_record_sample.tsv` and Slurm log `logs/dv006_missing_28536106.out`.
