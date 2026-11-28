#!/usr/bin/env bash
# Final experiments: ENS, ILS (Linkern), standalone LKH and MRNS on every instance in instances/.
# Resumable: run it again to continue. Usage (repo root): bash src/benchmark/run_final.sh
set -eu
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
make
mkdir -p outputs
exec python3 src/benchmark/run_experiments.py run --name final_ens_ils_lkh_mrns --methods ens,ils,lkh,mrns "$@"
