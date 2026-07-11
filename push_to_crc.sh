#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

host="$(hostname -f 2>/dev/null || hostname)"
if [[ "$host" == *.crc.nd.edu ]]; then
  echo "Refusing to run push_to_crc.sh on CRC host: $host" >&2
  exit 1
fi

rsync -avP data/ mzarodn2@bastion.crc.nd.edu:/groups/mdatta/mzarodn2/MRE-omics-paper_public/data/
