#! /usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

curl -L -o 9606.protein.links.v12.0.txt.gz "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz"
gunzip -f 9606.protein.links.v12.0.txt.gz
