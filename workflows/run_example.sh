#!/usr/bin/env bash
# run_example.sh - Omics16S workflow runner.
#
#   workflows/run_example.sh tests                      unit tests (no external tools needed)
#   workflows/run_example.sh example                    generate synthetic data and run all modules on it
#   workflows/run_example.sh checkpoints                resume/--overwrite/--force and checkpoint-invalidation test
#   workflows/run_example.sh full --config=FILE [--pilot] [--no-tmm] [--overwrite | --force]
#                                                       run modules 01-06 with your configuration
#
# Each module is also runnable on its own: Rscript scripts/<module>.R --config=FILE [--overwrite | --force]
# --overwrite replaces existing module results and resumes from valid checkpoints;
# --force also discards checkpoints and caches and recomputes every step.
# The runner stops at the first module that fails and returns that module's exit code
# (0 success, 1 error, 2 usage, 3 input, 4 validation, 5 dependency).
# Environment: RSCRIPT (default Rscript); OMICS16S_CUTADAPT overrides cutadapt.executable.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RSCRIPT="${RSCRIPT:-Rscript}"
mode="${1:-}"; shift || true

run_chain() {
  local config="$1" pilot="$2" tmm="$3" overwrite="$4"
  local modules=(01_inventory_qc 02_quality_assessment)
  [[ "$pilot" == 1 ]] && modules+=(03_parameter_pilot)
  modules+=(04_dada2_asv 05_taxonomy_genus)
  [[ "$tmm" == 1 ]] && modules+=(06_tmm_cpm)
  for m in "${modules[@]}"; do
    echo "== $m"
    set +e
    "$RSCRIPT" "$ROOT/scripts/$m.R" --config="$config" $overwrite
    local rc=$?
    set -e
    if [[ $rc -ne 0 ]]; then echo "== $m failed with exit code $rc; see its summary.json and log.jsonl" >&2; exit $rc; fi
  done
  echo "== all modules completed"
}

case "$mode" in
  tests)
    exec "$RSCRIPT" "$ROOT/tests/run_tests.R" ;;
  checkpoints)
    exec "$RSCRIPT" "$ROOT/tests/test_checkpoints.R" ;;
  example)
    "$RSCRIPT" "$ROOT/examples/synthetic/make_synthetic_data.R"
    run_chain "$ROOT/examples/synthetic/config_example.json" 1 1 "--overwrite" ;;
  full)
    config=""; pilot=0; tmm=1; overwrite=""
    for a in "$@"; do
      case "$a" in
        --config=*) config="${a#--config=}" ;;
        --pilot) pilot=1 ;;
        --no-tmm) tmm=0 ;;
        --overwrite) overwrite="--overwrite" ;;
        --force) overwrite="--force" ;;
        *) echo "Unknown argument: $a" >&2; exit 2 ;;
      esac
    done
    [[ -n "$config" ]] || { echo "full mode needs --config=FILE" >&2; exit 2; }
    run_chain "$config" "$pilot" "$tmm" "$overwrite" ;;
  *)
    sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'; exit 2 ;;
esac
