#!/usr/bin/env bash
# Run step 04_03 (future ecosystem respiration) in parallel: one task per temperature variable (TS, TA) x site,
# each running the script's site loop for one site (TAS_SITE), as a Slurm array; then combine: run the script once
# per temperature variable with the tasks' results in place of the site loop (TAS_0403_PARTS), which writes
# data/<temp_var>_acclimation_data_future_ssp245.csv as the serial run does.
# Needs the inputs of 04_03 in data/ (from 03_01, 04_01 and 04_02 of the same temperature variable).
#
# From the repository root:
#   TAS_DIR_RAWDATA=<raw data> bash workflows/04_03_parallel.sh submit [sbatch options]
#   bash workflows/04_03_parallel.sh combine       # once every task has finished
# Without Slurm:
#   TAS_DIR_RAWDATA=<...> bash workflows/04_03_parallel.sh tasks   # write the task list
#   TAS_DIR_RAWDATA=<...> bash workflows/04_03_parallel.sh run 3   # run task (line) 3
#
# Settings (environment variables):
#   TAS_DIR_RAWDATA     raw-data directory (with RespirationData/) the script reads (required except for combine)
#   TAS_OUT_DIR         results of the tasks (<temp_var>/<site>.rds), their logs and the task list
#                       (default _04_03_parallel)
#   TAS_SITES           space-separated site IDs (default: every site in data/site_info.csv)
#   TAS_TEMP_VARS       "TS TA" (default)
#   TAS_PIXI_MANIFEST   pixi.toml of the R environment to activate (as for 02_01_tas_parallel.sh); default: the
#                       Rscript on PATH
#   TAS_PARTITION (day), TAS_TIME (06:00:00), TAS_MEM (8G), TAS_CPUS (4: the 4 chains of each brms fit),
#   TAS_MAX_CONCURRENT (200): the Slurm array's resources
#   TAS_ALLOW_FAILED    1: combine even if some tasks have no result (by default combine stops and lists them)
set -euo pipefail

script="workflows/04_03_thermal_response_effect_on_future_ecosystem_respiration.R"
# The checkout this file is in; under `sbatch <this file>` Slurm runs a copy from its spool directory, so fall back
# to the directory the job was submitted from. (Not SLURM_SUBMIT_DIR first: `bash <checkout>/workflows/...` inside
# a job submitted from another checkout must use this one.)
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[[ -f "$repo_root/$script" ]] || repo_root="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$repo_root"
out_dir="${TAS_OUT_DIR:-_04_03_parallel}"
mkdir -p "$out_dir"
out_dir="$(cd "$out_dir" && pwd)"
tasks_file="$out_dir/tasks.tsv"

activate_env() {
  if [[ -n "${TAS_PIXI_MANIFEST:-}" ]]; then
    set +u
    eval "$("${PIXI:-$(command -v pixi || echo "$HOME/.pixi/bin/pixi")}" shell-hook --as-is --manifest-path "$TAS_PIXI_MANIFEST")"
    set -u
  fi
}

require_rawdata() {
  if [[ -z "${TAS_DIR_RAWDATA:-}" || ! -d "$TAS_DIR_RAWDATA/RespirationData" ]]; then
    echo "TAS_DIR_RAWDATA must name a directory with RespirationData/ (got '${TAS_DIR_RAWDATA:-}')" >&2
    exit 1
  fi
}

write_tasks() {
  local sites
  if [[ -n "${TAS_SITES:-}" ]]; then
    sites="$TAS_SITES"
  else
    sites="$(tail -n +2 data/site_info.csv | cut -d, -f1 | tr -d '"\r')"
  fi
  : >| "$tasks_file"
  for temp_var in ${TAS_TEMP_VARS:-TS TA}; do
    for site in $sites; do
      printf '%s\t%s\n' "$temp_var" "$site" >> "$tasks_file"
    done
  done
  echo "$(wc -l < "$tasks_file" | tr -d ' ') tasks in $tasks_file"
}

run_task() {
  local n="${1:-${SLURM_ARRAY_TASK_ID:-}}"
  [[ -n "$n" ]] || { echo "run: give a task number (a line of $tasks_file)" >&2; exit 1; }
  local temp_var site
  IFS=$'\t' read -r temp_var site < <(sed -n "${n}p" "$tasks_file")
  [[ -n "${site:-}" ]] || { echo "no task $n in $tasks_file" >&2; exit 1; }
  local task_dir="$out_dir/$temp_var"
  mkdir -p "$task_dir/plots"
  rm -f "$task_dir/$site.rds" "$task_dir/$site.log"  # no result of a failed earlier attempt
  activate_env
  echo "task $n: 04_03, $temp_var, $site -> $task_dir ($(hostname), $(date))"
  TAS_SITE="$site" TAS_TEMP_VAR="$temp_var" TAS_OUT_DIR="$task_dir" \
    Rscript -e "pdf(file.path('$task_dir', 'plots', '$site.pdf')); source('$script')" 2>&1 | tee "$task_dir/$site.log"
  [[ -f "$task_dir/$site.rds" ]] || { echo "task $n: no result" >&2; exit 1; }
  echo "task $n done ($(date))"
}

combine() {
  [[ -f "$tasks_file" ]] || { echo "no task list $tasks_file" >&2; exit 1; }
  local missing
  missing="$(while IFS=$'\t' read -r temp_var site; do
    [[ -f "$out_dir/$temp_var/$site.rds" ]] || printf '%s %s\n' "$temp_var" "$site"
  done < "$tasks_file")"
  if [[ -n "$missing" ]]; then
    echo "tasks without a result (see $out_dir/<temp_var>/<site>.log):" >&2
    echo "$missing" >&2
    [[ "${TAS_ALLOW_FAILED:-0}" == 1 ]] || exit 1
  fi
  activate_env
  for temp_var in $(cut -f1 "$tasks_file" | sort -u); do
    echo "combine $temp_var ($(date))"
    TAS_TEMP_VAR="$temp_var" TAS_0403_PARTS="$out_dir/$temp_var" \
      Rscript -e "pdf(file.path('$out_dir', 'combine-$temp_var.pdf')); source('$script')"
  done
}

case "${1:-}" in
  tasks)
    require_rawdata
    write_tasks
    ;;
  submit)  # submit [sbatch options], e.g. --dependency=afterok:<job>
    shift
    require_rawdata
    command -v sbatch > /dev/null || { echo "sbatch not found: submit on the cluster" >&2; exit 1; }
    write_tasks
    n_tasks="$(wc -l < "$tasks_file" | tr -d ' ')"
    mkdir -p "$out_dir/logs"
    sbatch --job-name=tas-04_03 \
      --array="1-${n_tasks}%${TAS_MAX_CONCURRENT:-200}" \
      --partition="${TAS_PARTITION:-day}" --time="${TAS_TIME:-06:00:00}" \
      --cpus-per-task="${TAS_CPUS:-4}" --mem="${TAS_MEM:-8G}" \
      --output="$out_dir/logs/%A_%a.log" \
      --export="ALL,TAS_OUT_DIR=$out_dir,TAS_DIR_RAWDATA=$TAS_DIR_RAWDATA,OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1" \
      "$@" "$repo_root/workflows/04_03_parallel.sh" run
    ;;
  run)
    require_rawdata
    run_task "${2:-}"
    ;;
  combine)
    require_rawdata
    combine
    ;;
  *)
    sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
    exit 1
    ;;
esac
