set -eu

mkdir -p outputs/results/figure_6/response/candidates
while IFS= read -r pathway; do
  cp "outputs/results/figure_6/response/$pathway" "outputs/results/figure_6/response/candidates/"
done < data/raw/figure_6/candidate_pathways.csv
