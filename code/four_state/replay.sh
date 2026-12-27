#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONINTMAXSTRDIGITS=0
cd first_cycle
python3 -B verify_finite_cycle.py --self-test
python3 -B verify_finite_cycle.py exact_spell_large_independent.json --summary
python3 -B rebuild_main_certificate.py
python3 -B exact_spell_jacobian.py exact_spell_large_independent.json
python3 -B exact_stationary_uniqueness.py exact_spell_large_independent.json
cd ../partition_check
python3 -B independent_large_cycle_audit.py
python3 -B stationary_partition_descartes.py
cd ../stationary_check
python3 -B stationary_unique_large.py
cd ../sign_check
python3 -B spell_sign_audit.py
cd ..
python3 -B second.py
