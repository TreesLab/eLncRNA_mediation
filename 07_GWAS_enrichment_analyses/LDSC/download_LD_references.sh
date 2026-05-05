#! /usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

curl -L -o 1000G_Phase3_plinkfiles.tgz "https://zenodo.org/records/10515792/files/1000G_Phase3_plinkfiles.tgz?download=1"
tar zxf 1000G_Phase3_plinkfiles.tgz

curl -L -o 1000G_Phase3_frq.tgz "https://zenodo.org/records/10515792/files/1000G_Phase3_frq.tgz?download=1"
tar zxf 1000G_Phase3_frq.tgz

curl -L -o 1000G_Phase3_weights_hm3_no_MHC.tgz "https://zenodo.org/records/10515792/files/1000G_Phase3_weights_hm3_no_MHC.tgz?download=1"
tar zxf 1000G_Phase3_weights_hm3_no_MHC.tgz

curl -L -o w_hm3.snplist.gz "https://zenodo.org/records/7773502/files/w_hm3.snplist.gz?download=1"
gunzip w_hm3.snplist.gz

curl -L -o 1000G_Phase3_baseline_v1.2_ldscores.tgz "https://zenodo.org/records/10515792/files/1000G_Phase3_baseline_v1.2_ldscores.tgz?download=1"
tar zxf 1000G_Phase3_baseline_v1.2_ldscores.tgz
