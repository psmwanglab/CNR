#!/usr/bin/env bash
#SBATCH --job-name=cnr_summary
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_summary_%j.out
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_summary_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
# =============================================================================
# STEP 3 — merge per-sample QC tables and draw QC figures
# =============================================================================
# Combines:
#   04_qc/prep/*.prep_qc.tsv          -> 04_qc/summary_prep.tsv
#   04_qc/peaks/*.peak_qc.tsv         -> 04_qc/summary_peaks.tsv
#   04_qc/peaks/*.caller_overlap.tsv  -> 04_qc/summary_caller_overlap.tsv
# then runs plot_peak_qc.py (fragment length, peak counts, FRiP; Arial font).
#
# Usage:  sbatch 03_summarize_qc.sh config.sh     (or bash ... interactively)
# =============================================================================
set -euo pipefail
# Match threaded libraries to the CPUs SLURM gave us (silences the cluster's
# OMP_NUM_THREADS warning and avoids oversubscribing the node).
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
CONFIG="${1:?Usage: $0 config.sh}"
# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"
activate_env
setup_dirs

# merge_tables PATTERN OUT — keep the header of the first file, data of all.
merge_tables() {
    local pattern="$1" out="$2"
    local files=( ${pattern} )     # glob expansion (unquoted on purpose)
    [[ -e "${files[0]}" ]] || { warn "No files match ${pattern}"; return 0; }
    awk 'FNR==1 && NR!=1 {next} {print}' "${files[@]}" > "${out}"
    log "Merged ${#files[@]} files -> ${out} ($(( $(count_lines "${out}") - 1 )) data rows)"
}

checkpoint "3a merge QC tables"
merge_tables "${QC_DIR}/prep/*.prep_qc.tsv"         "${QC_DIR}/summary_prep.tsv"
merge_tables "${QC_DIR}/peaks/*.peak_qc.tsv"        "${QC_DIR}/summary_peaks.tsv"
merge_tables "${QC_DIR}/peaks/*.caller_overlap.tsv" "${QC_DIR}/summary_caller_overlap.tsv"

# Completeness check: every sample sheet row should have a prep QC row, and
# every target row a peak QC table. Missing ones mean a failed array task.
N_ALL=$(sheet_rows | wc -l)
N_TARGETS=$(target_rows | wc -l)
N_PREP=$(( $(count_lines "${QC_DIR}/summary_prep.tsv") - 1 ))
N_PEAKQC=$(ls "${QC_DIR}"/peaks/*.peak_qc.tsv 2>/dev/null | wc -l)
log "Samples in sheet: ${N_ALL} (targets: ${N_TARGETS}); prep QC rows: ${N_PREP}; peak QC tables: ${N_PEAKQC}"
(( N_PREP == N_ALL ))        || warn "Prep QC missing for $(( N_ALL - N_PREP )) sample(s); check ${LOG_DIR}/cnr_prep_*.err"
(( N_PEAKQC == N_TARGETS ))  || warn "Peak QC missing for $(( N_TARGETS - N_PEAKQC )) target(s); check ${LOG_DIR}/cnr_peaks_*.err"

if [[ -s "${QC_DIR}/summary_peaks.tsv" ]]; then
    log "Peak summary:"; column -t "${QC_DIR}/summary_peaks.tsv" >&2 2>/dev/null || cat "${QC_DIR}/summary_peaks.tsv" >&2
fi

checkpoint "3b QC figures"
# Use the interpreter from config.sh (PYTHON); fall back to 'python' on PATH.
PY="${PYTHON:-python}"
if [[ -x "${PY}" ]] || command -v "${PY}" >/dev/null 2>&1; then
    log "Python for figures: ${PY}"
    "${PY}" "${PIPELINE_DIR}/plot_peak_qc.py" --qc-dir "${QC_DIR}" --genome "${GENOME_NAME}" \
        || warn "plot_peak_qc.py failed; tables are still in ${QC_DIR}"
else
    warn "Python interpreter '${PY}' not found; skipping figures (set PYTHON in config.sh)"
fi
log "Step 3 finished. Results: ${OUTDIR}"
