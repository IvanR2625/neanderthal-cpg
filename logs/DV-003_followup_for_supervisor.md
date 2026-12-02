# DV-003 follow-up for supervisor review

**Decision requested.** Authorize a documented validation plan for Igor’s proposed hg38 workflow. The current disposition permits a read-only audit on existing files. Source adoption, downloads and cross-build validation need separate authorization.

Igor confirmed the combined archaic file is lifted and lacks the evidence required for absolute rates. His proposal combines the original per-sample MPI-EVA FilterBed masks with original genotype information where needed. A filter mask identifies eligible intervals. A genotype still requires separate per-sample quality evidence at both bases. The selected 52,380 chromosome 22 pairs serve only as a reproduction benchmark.

**Proposed sequence**

1. Freeze each original release, sample identity, mask, VCF, chain and both FASTAs by path and checksum. Establish the original filter semantics, genotype quality field and the distinction between absent records and callable reference genotypes.
2. Specify an interval-only procedure for transferring two-base context and mask coverage. Report split, ambiguous, reversed, unmapped and nonadjacent cases. Verify both bases and alleles against the original and target assemblies. Seek a D2 amendment covering use of the previously lifted combined genotypes. Set acceptance thresholds and exclusions in writing before evaluating this procedure.
3. Document how original per-sample evidence supports D4 and its quality threshold. If that evidence cannot be recovered, request a separate D4 disposition. Report lost opportunities by genome and cause.
4. Use the named modern SHAPEIT5 source with per-person gVCF reference blocks and validated allele, sample and phase matching. Establish whether a full-panel singleton-inclusive file is needed. All 22 inspected local files record MAC≥2 upstream; a chr22 1-Mb spot check found zero full-panel singletons among 27,371 biallelic SNVs. A singleton within an HGDP subset can still be present. Obtain the exact unfiltered input or an explicit revised scope before interpreting missing rare genotypes.
5. Rerun G0 on any final adopted source, log the effect on eligible sites and obtain the written student approval required for adoption. Phase 2 remains on hold.

This request has been prepared locally for review. No new source has been adopted.
