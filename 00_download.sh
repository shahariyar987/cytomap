#!/usr/bin/env bash
# Downloads the DE files into ./data. No AWS account needed (--no-sign-request).
# The main DE file is ~8 GB (33,983 x 10,282 x 6 float32 layers). The by_donors / by_guide
# files hold several copies of that matrix and may be much larger: check s3_listing.txt first.
# Run with ONLY_MAIN=1 to fetch just the main file.
set -euo pipefail
mkdir -p data && cd data
B=s3://genome-scale-tcell-perturb-seq/marson2025_data
aws s3 ls --no-sign-request "$B/" --recursive --human-readable | tee s3_listing.txt
# Copy the three DE files (adjust paths to match s3_listing.txt if they sit in a subfolder):
FILES="GWCD4i.DE_stats.h5ad"
[ "${ONLY_MAIN:-0}" = "1" ] || FILES="$FILES GWCD4i.DE_stats.by_donors.h5mu GWCD4i.DE_stats.by_guide.h5mu"
for f in $FILES; do
  P=$(grep -m1 "$f" s3_listing.txt | awk '{print $NF}')
  aws s3 cp --no-sign-request "s3://genome-scale-tcell-perturb-seq/$P" "$f"
done
# Do NOT download the 12 cell-level .h5ad files (~1.58 TiB) or the merged pseudobulk (~45 GB).
echo
echo "Now download DEGs.csv (3.2 GB) from the Parse page into ./data:"
echo "https://www.parsebiosciences.com/datasets/10-million-human-pbmcs-in-a-single-experiment/"
