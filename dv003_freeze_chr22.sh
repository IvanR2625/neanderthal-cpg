#!/usr/bin/env bash
# Run on the Nibi login node. Stage each transfer before publishing its source file.
set -euo pipefail
cd /project/6033734/homo_pilot
base=https://ftp.eva.mpg.de/neandertal
out=data_raw/DV003_chr22
mkdir -p "$out"
fetch() {
    local rel=$1 dest="$out/$1"
    mkdir -p "$(dirname "$dest")"
    if [[ ! -f "$dest" ]]; then
        curl --fail --silent --show-error --location --retry 3 --connect-timeout 20 --output "$dest.part" "$base/$rel"
        mv "$dest.part" "$dest"
    fi
}
for rel in Vindija/FilterBed/README Chagyrskaya/FilterBed/README Vindija/VCF/README Chagyrskaya/VCF/README; do fetch "$rel"; done
for sample in Altai Denisova Vindija33.19 Chagyrskaya; do
    group=Vindija
    v=Vindija/VCF/$sample
    m=Vindija/FilterBed/$sample
    name=chr22_mq25_mapab100.vcf.gz
    if [[ "$sample" == Chagyrskaya ]]; then
        v=Chagyrskaya/VCF; m=Chagyrskaya/FilterBed; name=chr22.noRB.vcf.gz
    fi
    fetch "$m/chr22_mask.bed.gz"
    fetch "$v/$name.tbi"
    fetch "$v/$name"
    if [[ "$sample" != Chagyrskaya ]]; then
        fetch "$v/md5sums.txt"
        (cd "$out/$v" && grep -F "$name" md5sums.txt | md5sum -c -)
    fi
done
