#!/usr/bin/env bash
set -euo pipefail

# Batch-run x3dna-dssr on all PDB files in a folder, producing JSON only.
# Usage:
#   bash stat/run_dssr.sh [IN_DIR] [OUT_DIR]
# Env:
#   JOBS:         parallel jobs (default: 1)
#   QUIET:        suppress DSSR output and most logs (default: 1)
#                 set QUIET=0 for verbose output
#   LOG_DIR:      directory to store per-file stderr logs when QUIET=1 (optional)
#   DSSR_ARGS:    extra args passed to x3dna-dssr (default: "")
#   SKIP_EXISTING skip if output JSON already exists and is non-empty (default: 1)
#   FAIL_LIST:    file to append failing PDB paths (optional, e.g. dssr_failed.txt)

IN_DIR="${1:-pdb_frames}"
OUT_DIR="${2:-json_frames}"
JOBS="${JOBS:-1}"
QUIET="${QUIET:-1}"
LOG_DIR="${LOG_DIR:-}"
DSSR_ARGS=${DSSR_ARGS:-}
SKIP_EXISTING="${SKIP_EXISTING:-1}"
FAIL_LIST="${FAIL_LIST:-}"

if ! command -v x3dna-dssr >/dev/null 2>&1; then
  echo "Error: x3dna-dssr not found in PATH" >&2
  exit 1
fi

# Ensure output dir exists and normalize to absolute path
mkdir -p "$OUT_DIR"
OUT_DIR="$(cd -P "$OUT_DIR" && pwd)"

if [[ "$QUIET" != "1" ]]; then
  echo "Input dir:  $IN_DIR"
  echo "Output dir: $OUT_DIR"
  echo "Parallel:   $JOBS job(s)"
  [[ -n "$DSSR_ARGS" ]] && echo "DSSR args:  $DSSR_ARGS"
fi

export OUT_DIR QUIET LOG_DIR DSSR_ARGS SKIP_EXISTING FAIL_LIST

run_one() {
  local f="$1"
  local base
  base=$(basename "${f}")
  base="${base%.pdb}"
  local out="$OUT_DIR/${base}.json"
  # Resolve input PDB to absolute path
  local abs_in
  if abs_in=$(readlink -f "$f" 2>/dev/null); then
    :
  else
    abs_in="$(cd -P "$(dirname "$f")" && pwd)/$(basename "$f")"
  fi
  if [[ "$SKIP_EXISTING" == "1" && -s "$out" ]]; then
    return 0
  fi
  local rc=0
  if [[ "$QUIET" == "1" ]]; then
    if [[ -n "$LOG_DIR" ]]; then
      mkdir -p "$LOG_DIR"
      x3dna-dssr ${DSSR_ARGS} -i="$abs_in" --more --json -o="$out" 1>/dev/null 2>"$LOG_DIR/${base}.err" || rc=$?
    else
      x3dna-dssr ${DSSR_ARGS} -i="$abs_in" --more --json -o="$out" >/dev/null 2>&1 || rc=$?
    fi
  else
    x3dna-dssr ${DSSR_ARGS} -i="$abs_in" --more --json -o="$out" || rc=$?
  fi
  if (( rc != 0 )); then
    if [[ "$QUIET" == "1" ]]; then
      if [[ -n "$LOG_DIR" ]]; then
        echo "DSSR failed: $f (rc=$rc), see $LOG_DIR/${base}.err" >&2
      else
        echo "DSSR failed: $f (rc=$rc)" >&2
      fi
    fi
    if [[ -n "$FAIL_LIST" ]]; then
      printf '%s\n' "$f" >> "$FAIL_LIST" || true
    fi
    return "$rc"
  fi
}
export -f run_one

find "$IN_DIR" -maxdepth 1 -type f -name '*.pdb' -print0 \
  | xargs -0 -I{} -n1 -P "$JOBS" bash -c 'run_one "$0"' {}

if [[ "$QUIET" != "1" ]]; then
  echo "Done. JSON files written to $OUT_DIR"
fi
