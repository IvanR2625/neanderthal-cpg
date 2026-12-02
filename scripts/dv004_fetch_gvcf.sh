#!/bin/bash
set -euo pipefail
cd /project/6033734/homo_pilot
mkdir -p data_raw/DV004_gvcf
fetch_sample() {
    set -euo pipefail
    sample=$1
    base=https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/gVCFs
    for suffix in vcf.gz.tbi vcf.gz; do
        file="${sample}.hgdp_wgs.20190516.${suffix}"
        if [[ ! -f "data_raw/DV004_gvcf/$file" ]]; then
            curl --fail --silent --show-error --location --retry 3 --continue-at - --output "data_raw/DV004_gvcf/$file.part" "$base/$file"
            mv "data_raw/DV004_gvcf/$file.part" "data_raw/DV004_gvcf/$file"
        fi
    done
    printf '%s downloaded\n' "$sample"
}
export -f fetch_sample
awk -F, 'NR>1 {gsub(/\r/,"",$3); if ($3 != "Yoruba") print $1}' results/tables/T2_pilot_individuals.csv | xargs -n 1 -P 4 bash -c 'fetch_sample "$1"' _
sha256sum data_raw/DV004_gvcf/*.tbi > logs/DV004_gvcf_index_checksums.tsv
