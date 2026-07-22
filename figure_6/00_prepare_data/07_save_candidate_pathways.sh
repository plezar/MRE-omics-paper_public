set -eu

mkdir -p data/intermediate/figure_6/response/candidates
while IFS= read -r pathway; do
  cp "data/intermediate/figure_6/response/$pathway" "data/intermediate/figure_6/response/candidates/"
done < data/intermediate/figure_6/candidate_pathways.csv
