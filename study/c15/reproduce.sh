#!/usr/bin/env bash
set -euo pipefail
repo="$(cd "$(dirname "$0")/../.." && pwd)"
export PYTHONPATH="$repo:$repo/benchmark:$repo/study:$repo/study/c15"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root="$1"; native="$2"; mode="${3:-rebuild}"
case "$mode" in
rebuild)
  mkdir -p "$root"
  python "$repo/study/c15/prepare.py" "$native" "$root" --download
  python "$repo/study/c15/prepare_bcpm.py" "$native" "$root" --download
  python "$repo/study/c15/source_log.py" "$native" "$root" --download
  python "$repo/study/c15/extend.py" "$root" --phase fits --workers 4
  python "$repo/study/c15/extend.py" "$root" --phase windows --workers 4
  python "$repo/study/c15/extend.py" "$root/log_screen" --phase fits --workers 4 --domains nist nist_alt nist_bcpm
  ;;
replay)
  scratch="$(mktemp -d)"
  trap 'rm -rf "$scratch"' EXIT
  python "$repo/study/c15/prepare.py" "$native" "$scratch"
  python "$repo/study/c15/prepare_bcpm.py" "$native" "$scratch"
  python "$repo/study/c15/source_log.py" "$native" "$scratch"
  for f in nist.csv nist_alt.csv nist_bcpm.csv whut.csv intake.json bcpm_intake.json calibration_table39_excerpt.csv calibration_table310.csv source_log.json nist_source_log_diagnostic.csv log_screen/nist.csv log_screen/nist_alt.csv log_screen/nist_bcpm.csv; do cmp "$root/$f" "$scratch/$f"; done
  python "$repo/study/c15/extend.py" "$root" --phase replay --workers 4
  for d in nist nist_alt nist_bcpm; do for f in 0 1 4; do for m in affine quadratic hinge_spline rbf tsk; do test -s "$root/log_screen/audits/${d}_${f}_${m}.json"; done; done; done
  python "$repo/study/c15/extend.py" "$root/log_screen" --phase fits --workers 4 --domains nist nist_alt nist_bcpm
  ;;
*) echo "Usage: $0 RESULTS NATIVE [rebuild|replay]" >&2; exit 2;;
esac
python "$repo/study/c15/check_external.py" "$root"
python "$repo/study/c15/summarize.py" "$root" > "$root/c15_summary.json"
python "$repo/study/c15/finalize_summary.py" "$root"
