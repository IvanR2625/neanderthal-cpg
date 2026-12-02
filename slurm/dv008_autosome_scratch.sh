#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-21%2
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --output=logs/dv008_scratch_%A_%a.out
# Draft wrapper: DO NOT submit until the chromosome worker and validator exist
# and scratch quota has been checked in this session.
set -euo pipefail
cd /project/6033734/homo_pilot
: "${SCRATCH:?Nibi must provide a scratch path}"
chrom=${SLURM_ARRAY_TASK_ID:?array index required}
[[ "$chrom" =~ ^([1-9]|1[0-9]|2[01])$ ]]
worker=scripts/dv008_autosome_worker.py
validator=scripts/dv008_validate_chromosome.py
# Mandatory fail-closed preflight: no transfer if computation is unavailable.
[[ -r "$worker" && -r "$validator" ]] || { echo 'STOP: worker/validator not ready'; exit 1; }
workdir="$SCRATCH/homo_pilot_DV008/chr${chrom}_job${SLURM_JOB_ID}"
[[ ! -e "$workdir" ]] || { echo 'STOP: work directory already exists'; exit 1; }
mkdir -p "$workdir/input" "$workdir/output"
touch "$workdir/.dv008_owned_workspace"
manifest="$workdir/source_manifest.tsv"
printf 'local_name\turl\tsha256\tbytes\tUTC_download_time\n' > "$manifest"
fetch() {
 local url=$1 dest=$2 sha bytes
 mkdir -p "$(dirname "$dest")"
 [[ ! -e "$dest" && ! -e "$dest.part" ]] || { echo 'STOP: existing source'; return 1; }
 curl --fail --silent --show-error --location --retry 3 --connect-timeout 20 --output "$dest.part" "$url"
 gzip -t "$dest.part"
 sha=$(sha256sum "$dest.part" | cut -d ' ' -f 1)
 bytes=$(wc -c < "$dest.part" | tr -d ' ')
 mv "$dest.part" "$dest"
 printf '%s\t%s\t%s\t%s\t%s\n' "${dest#"$workdir/input/"}" "$url" "$sha" "$bytes" "$(date -u +%FT%TZ)" >> "$manifest"
}
base=https://ftp.eva.mpg.de/neandertal
for genome in Altai Denisova Vindija33.19; do
 fetch "$base/Vindija/VCF/$genome/chr${chrom}_mq25_mapab100.vcf.gz" "$workdir/input/$genome.vcf.gz"
 fetch "$base/Vindija/FilterBed/$genome/chr${chrom}_mask.bed.gz" "$workdir/input/$genome.mask.bed.gz"
done
fetch "$base/Chagyrskaya/VCF/chr${chrom}.noRB.vcf.gz" "$workdir/input/Chagyrskaya.vcf.gz"
fetch "$base/Chagyrskaya/FilterBed/chr${chrom}_mask.bed.gz" "$workdir/input/Chagyrskaya.mask.bed.gz"
for build in hg19 hg38; do
 fetch "https://hgdownload.soe.ucsc.edu/goldenPath/$build/chromosomes/chr${chrom}.fa.gz" "$workdir/input/$build.fa.gz"
done
# Worker must produce HCA, source/target audit, gVCF callability, non-CpG
# controls, and complete provenance for the chromosome before publication.
/project/6033734/homo_pilot/.venv/bin/python "$worker" --chrom "$chrom" --input "$workdir/input" --output "$workdir/output" --source-manifest "$manifest"
/project/6033734/homo_pilot/.venv/bin/python "$validator" --chrom "$chrom" --output "$workdir/output" --source-manifest "$manifest"
# No cleanup or publication implementation until output validation, atomic
# publication and checksum verification have been designed and tested.
echo 'STOP: publication/cleanup intentionally not implemented; scratch retained'
exit 1
