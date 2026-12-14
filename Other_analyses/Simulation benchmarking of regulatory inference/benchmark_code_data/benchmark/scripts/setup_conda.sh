#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
echo 'Run this after activating environment.yml; QTLtools 1.3.1 must be on PATH.'
R CMD INSTALL vendor/bnlearn_4.9.tar.gz
R CMD INSTALL vendor/MRPC
python -m bench.cli preflight --out validation
