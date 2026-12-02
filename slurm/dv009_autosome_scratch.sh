#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-21%2
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=36G
#SBATCH --output=logs/dv009_scratch_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
: "${SCRATCH:?Nibi must provide a scratch path}"
chrom=${SLURM_ARRAY_TASK_ID:?array index required}
[[ "$chrom" =~ ^([1-9]|1[0-9]|2[01])$ ]]
worker=scripts/dv009_chromosome_worker.py
validator=scripts/dv009_validate_staged.py
publisher=scripts/dv009_publish_checked.py
for path in "$worker" "$validator" "$publisher"; do test -r "$path"; done
project_output="$PWD/data_work/DV009_autosomes"
mkdir -p "$project_output"
test ! -e "$project_output/chr${chrom}"
workdir="$SCRATCH/homo_pilot_DV009/chr${chrom}_job${SLURM_JOB_ID}"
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
python="$PWD/.venv/bin/python"
"$python" "$worker" --include-overlap-sensitivity --chrom "$chrom" --input "$workdir/input" --output "$workdir/output" --source-manifest "$manifest"
cp "$manifest" "$workdir/output/source_manifest.tsv"
"$python" "$validator" --chrom "$chrom" --output "$workdir/output" --source-manifest "$manifest"
"$python" "$publisher" "$workdir/output" "$project_output/chr${chrom}"
printf 'Verified chromosome %s outputs and provenance. Scratch retained at %s\n' "$chrom" "$workdir"
# The published bundle has passed its checksum verification. Remove only the
# explicitly listed, job-owned temporary downloads, keeping derived scratch files.
cmp "$manifest" "$project_output/chr${chrom}/source_manifest.tsv"
for name in Altai.vcf.gz Denisova.vcf.gz Vindija33.19.vcf.gz Chagyrskaya.vcf.gz \
  Altai.mask.bed.gz Denisova.mask.bed.gz Vindija33.19.mask.bed.gz Chagyrskaya.mask.bed.gz \
  hg19.fa.gz hg38.fa.gz; do
  file="$workdir/input/$name"
  [[ -f "$file" && ! -L "$file" ]]
done
for name in Altai.vcf.gz Denisova.vcf.gz Vindija33.19.vcf.gz Chagyrskaya.vcf.gz \
  Altai.mask.bed.gz Denisova.mask.bed.gz Vindija33.19.mask.bed.gz Chagyrskaya.mask.bed.gz \
  hg19.fa.gz hg38.fa.gz; do
  rm -- "$workdir/input/$name"
done
