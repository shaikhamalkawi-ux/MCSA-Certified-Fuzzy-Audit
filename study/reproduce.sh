#!/usr/bin/env bash
# From repository root. Use a fresh destination for generation or a scratch copy for replay.
set -euo pipefail
export PYTHONPATH="$PWD:$PWD/study:$PWD/benchmark"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
out="${1:?pass results directory}"
mode="${2:-replay}"
raw="${3:-native}"
if [ "$mode" = rebuild ];then
  if [ -e "$out" ];then echo "Rebuild needs a fresh destination" >&2;exit 1;fi
  python benchmark/download.py "$raw"
  python benchmark/prepare.py "$raw" "$out"
  python study/solar_quality.py "$raw" "$out"
  python study/pv_independent_check.py "$raw" "$out"
  python benchmark/run.py "$out" "$out/audits" --fold-list 0 1 4
  python benchmark/compare.py "$out/audits" "$out/compare"
  python study/inputs.py "$out/audits" "$out/inputs"
  python study/channels.py "$out"
  python study/pv_attrition.py "$raw" "$out"
  python study/pv_sensitivity.py "$raw" "$out" --workers 2
  python study/map_windows.py "$out" 4
  python study/cascade.py "$out"
  python study/scale.py "$out/audits" "$out/scaling.csv"
  python study/sampling.py "$out"
  python study/sampling.py "$out" --exact
  python study/direct.py "$out"
  python study/direct.py "$out" --losses-only
elif [ "$mode" != replay ];then echo "Use replay or rebuild";exit 1;fi
python benchmark/run.py "$out" "$out/audits" --verify
python study/channels.py "$out" --verify
python study/pv_sensitivity.py "$raw" "$out" --verify --workers 2
python study/independent.py "$out" --windows
python study/check_erosion.py "$out" > "$out/erosion.json"
python study/check_pv_variants.py "$out" "$PWD" > "$out/pv_variants_replay.json"
if [ "$mode" = rebuild ];then
  python study/check_faces.py "$out" > "$out/faces.json"
fi
python study/check_faces.py "$out" "$out/faces.json"
python study/check_tiny.py "$out" > "$out/tiny.json"
python study/summarize_refinements.py "$out" > "$out/refined.json"
python study/descriptive.py "$out"
if [ "$mode" = rebuild ];then
  python study/stream_stress.py "$out"
fi
cp "$out/pv_sensitivity/summary.json" "$out/pv_pad2.json"
python study/cascade.py "$out" --verify
python study/sampling.py "$out" --verify
python study/sampling.py "$out" --exact --verify
python benchmark/summarize.py "$out" "$out/engineering_summary.json"
python study/tabulate.py "$out" "$out/windows.json"
python study/pv_public.py "$out" "$out"
python study/figures.py "$out" "$out/figures"
