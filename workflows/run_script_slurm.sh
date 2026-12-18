#!/usr/bin/env bash
# Run one workflow script as it is (e.g. a step-01 preprocessing script, or 02_02 to 04_03) as a
# Slurm job, from the repository root, in the pixi environment that 02_01_tas_parallel.sh uses.
#
# From the repository root:
#   TAS_DIR_RAWDATA=<raw data> bash workflows/run_script_slurm.sh submit workflows/<script>.R [sbatch options]
#     prints the job ID; e.g. --dependency=afterok:<id> to run after another job
#   TAS_DIR_RAWDATA=<raw data> bash workflows/run_script_slurm.sh run workflows/<script>.R    # without Slurm
#
# Settings (environment variables):
#   TAS_DIR_RAWDATA     raw-data directory the scripts read (required)
#   TAS_PIXI_MANIFEST   pixi.toml of the R environment (as for 02_01_tas_parallel.sh); default: the
#                       Rscript on PATH
#   TAS_LOG_DIR         where the logs and each script's plots go (default _logs)
#   TAS_SITES           passed on (01_02a-c: process only these sites)
#   TAS_PARTITION (day), TAS_TIME (23:30:00), TAS_MEM (32G), TAS_CPUS (4)
set -euo pipefail

repo_root="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$repo_root"
log_dir="${TAS_LOG_DIR:-_logs}"
mkdir -p "$log_dir"
log_dir="$(cd "$log_dir" && pwd)"

activate_env() {
  if [[ -n "${TAS_PIXI_MANIFEST:-}" ]]; then
    set +u
    eval "$("${PIXI:-$(command -v pixi || echo "$HOME/.pixi/bin/pixi")}" shell-hook --as-is --manifest-path "$TAS_PIXI_MANIFEST")"
    set -u
  fi
}

check_args() {
  [[ -n "${TAS_DIR_RAWDATA:-}" && -d "$TAS_DIR_RAWDATA" ]] || {
    echo "TAS_DIR_RAWDATA must name the raw-data directory (got '${TAS_DIR_RAWDATA:-}')" >&2; exit 1; }
  [[ -f "${1:-}" ]] || { echo "no script '${1:-}'" >&2; exit 1; }
}

case "${1:-}" in
  submit)
    check_args "${2:-}"
    script="$2"; shift 2
    name="$(basename "$script" .R)"
    sbatch --parsable --job-name="${name:0:5}" \
      --partition="${TAS_PARTITION:-day}" --time="${TAS_TIME:-23:30:00}" \
      --cpus-per-task="${TAS_CPUS:-4}" --mem="${TAS_MEM:-32G}" \
      --output="$log_dir/${name}-%j.log" \
      --export="ALL,TAS_DIR_RAWDATA=$TAS_DIR_RAWDATA,TAS_LOG_DIR=$log_dir" \
      "$@" "$repo_root/workflows/run_script_slurm.sh" run "$script"
    ;;
  run)
    check_args "${2:-}"
    script="$2"
    activate_env
    echo "$script ($(hostname), $(date)); TAS_DIR_RAWDATA=$TAS_DIR_RAWDATA TAS_SITES=${TAS_SITES:-}"
    # the script's plots go to their own file instead of Rplots.pdf in the repository
    Rscript -e "pdf(file.path('$log_dir', '$(basename "$script" .R).pdf')); source('$script', echo = FALSE)"
    echo "$script done ($(date))"
    ;;
  *)
    sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
    exit 1
    ;;
esac
