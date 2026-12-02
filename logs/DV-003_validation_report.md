# DV-003 validation report · chromosome 22 · 21 November 2026

**Outcome — HOLD.** The historical conversion inputs have not been identified by checksum. The next executable test is the interval transfer once their identities are established. This report documents the preflight for plan v1. The earlier G0 reproduction used a different procedure.

## Source freeze and interpretation

The Nibi project keeps the original MPI-EVA chromosome 22 files under `/project/6033734/homo_pilot/data_raw/DV003_chr22/`, mirroring release-relative paths under `https://ftp.eva.mpg.de/neandertal/`. The archived Vindija-release VCFs cover Altai, Denisova and Vindija33.19. The Chagyrskaya release supplies its own chromosome 22 VCF. The transfer script checked the published VCF MD5 for the three Vindija-release downloads. Local SHA-256 digests identify the archived files. A computed digest records file identity and does not itself certify publisher provenance.

The VCF READMEs describe hg19/GRCh37 genotype calls made with snpAD. FilterBed intervals identify bases passing each sample's filters. Read as BED with a zero-based start and excluded end. The documented criteria include minimum depth 10, GC-stratified coverage, unique 35-mer mapping, mapping quality 25 and repeat and indel exclusions. Chagyrskaya also excludes 36 high-mismatch regions across its genome. Eligibility requires mask coverage at both bases. An explicit 0/0 genotype supports a reference call only with adequate sample-specific evidence. A dot genotype leaves the genotype unresolved. An absent record supplies no genotype. A passing mask alone cannot supply an allele or its genotype quality. All four original VCF headers define GQ as the difference between the lowest and second-lowest PP values (the two best genotype scores). GQ is a sample field, distinct from the site-level QUAL column. A numeric GQ on a sampled record establishes that the field can be retrieved there. Any future counted pair needs evidence for both of its own bases in the original sample file.

## Transfer preconditions

The historical combined-file header gives CrossMap 0.6.3 and the following upstream paths.

- Chain — `/global/scratch2/pl1data/moorjani/DATASETS/resources/liftover.chainfiles/hg19ToHg38.over.chain`
- Target FASTA — `/global/scratch2/pl1data/moorjani/DATASETS/resources/hg38/fasta/hg38.fa`

These paths were unavailable on Nibi. The source FASTA's exact identity was also unresolved. The alignment documentation describes hg19 with added decoy sequences but does not establish the reference files used for this transfer. The accessible candidate chain is `/project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz`. The local hg38 chr22 FASTA previously used to reproduce G0 has SHA-256 `05f9d97d6fbfd08a44ca45b50837ca2ae9c471f35ba79dffec04d2cb5eaaf695`. Neither has been linked to the historical input by checksum or an equivalent release record.

All 52,380 benchmark pairs are pending the same provenance check. No transfer, REF agreement, opportunity-loss count or differential-loss estimate was computed. No new G0 or G1 run occurred. No source was adopted. Student approval for adoption remains pending.

## Modern-panel scope

All 22 inspected local phased-file headers record a MAC ≥ 2 step. The earlier spot check found zero full-panel singleton SNVs among 27,371 biallelic SNVs in one region. This leaves the exact singleton-inclusive source in Igor's description unresolved. Q7 in email.md asks for its identity and the matching per-person gVCFs. Unless a singleton-inclusive input is obtained, T1 is a lower bound, DEFICIT is uninterpretable, and EXCESS and T3 remain informative under the disposition.

## Audit evidence

The raw-input manifest is `checksums.tsv`. Nibi job 28324135 recorded 22 SHA-256 entries there. Job 28324136 wrote the coordinate-only worklist in `DV-003_benchmark_queue.tsv.gz`; it contains one pending row per benchmark pair. Job 28324133 verified sorted, nonoverlapping mask intervals in all four files. Its indexed regional read then failed because the original Chagyrskaya VCF lacks BGZF compression. The retry uses sequential reads on the frozen originals and inspects the same preselected hg19 interval, chromosome 22 bases 20,000,001 through 20,100,000.

Job 28324264 completed the sequential check. All four files contained 71,193 records in the preselected 100,000-base interval. Every record inspected had a called genotype and numeric GQ. The ranges include zero in two files. Numeric availability is distinct from passing a future quality cutoff. Mask coverage below is for the entire chromosome in the source assembly, before transfer or any intersection with benchmark pairs.

| Original sample | Bases in chr22 pass intervals | GQ range in test interval |
|---|---:|---:|
| Altai | 19,797,946 | 17–829 |
| Denisova | 19,512,261 | 0–409 |
| Vindija 33.19 | 19,636,250 | 0–1,094 |
| Chagyrskaya | 19,434,656 | 1–564 |

The successful run's paths, SHA-256 digests, mask interval counts, sample IDs and GQ observations are in `dv003_freeze_28324264.out`.
