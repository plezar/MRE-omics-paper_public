#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

rsync -avP data/ mzarodn2@bastion.crc.nd.edu:/groups/mdatta/mzarodn2/MRE-omics-paper_public/data/
