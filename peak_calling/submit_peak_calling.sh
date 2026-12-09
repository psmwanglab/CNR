#!/usr/bin/env bash
# =============================================================================
# submit_peak_calling.sh — validate inputs, then submit steps 1 -> 2 -> 3
# =============================================================================
# Run on the LOGIN node (it only checks files and calls sbatch):
#     bash submit_peak_calling.sh config.ascaris.sh
#     bash submit_peak_calling.sh config.ascaris.sh --dry-run   # checks only
#
# Job chain:
#   step 1  array over ALL sample sheet rows   (targets + IgG)
#   step 2  array over TARGET rows, starts only if every step-1 task succeeded
#   step 3  single job, runs after step 2 finishes (even if some tasks failed,
#           so you still get a summary that shows which ones are missing)
# =============================================================================
set -euo pipefail
CONFIG="$(readlink -f "${1:?Usage: $0 config.sh [--dry-run]}")"
DRY_RUN="${2:-}"
# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"

# ---------------------------------------------------------------------------
# Checkpoint: configuration values
# ---------------------------------------------------------------------------
checkpoint "config"
require_file "${SAMPLE_SHEET}" "sample sheet"
require_file "${CHROM_SIZES}"  "chrom.sizes"
for f in lib_common.sh 01_prep_fragments.sh 02_call_peaks.sh 03_summarize_qc.sh plot_peak_qc.py; do
    require_file "${PIPELINE_DIR}/${f}" "pipeline script"
done
[[ "${NORMALIZATION}" == "spikein" || "${NORMALIZATION}" == "none" ]] || die "NORMALIZATION must be 'spikein' or 'none' (got '${NORMALIZATION}')"
[[ "${KEEP_DUPLICATES}" == "yes" || "${KEEP_DUPLICATES}" == "no" ]]   || die "KEEP_DUPLICATES must be yes/no"
[[ "${MACS_BROAD}" == "yes" || "${MACS_BROAD}" == "no" ]]             || die "MACS_BROAD must be yes/no"
for v in MIN_MAPQ MIN_FRAG_LEN MAX_FRAG_LEN SPIKEIN_CONSTANT SEACR_TOP_FRACTION MACS_QVALUE THREADS; do
    is_number "${!v}" || die "${v}='${!v}' is not a number"
done
(( MAX_FRAG_LEN > MIN_FRAG_LEN )) || die "MAX_FRAG_LEN must be > MIN_FRAG_LEN"
[[ "${GENOME_SIZE}" == "auto" ]] || is_number "${GENOME_SIZE}" || die "GENOME_SIZE must be 'auto' or a number"
awk -F'\t' 'NF<2 || $2 !~ /^[0-9]+$/ {bad=1} END {exit bad}' "${CHROM_SIZES}" \
    || die "chrom.sizes must be 2 tab-separated columns: chrom<TAB>length"
log "Genome ${GENOME_NAME}: $(count_lines "${CHROM_SIZES}") contigs, $(awk '{s+=$2} END {print s}' "${CHROM_SIZES}") bp"
log "Normalization: ${NORMALIZATION}; MAPQ >= ${MIN_MAPQ}; fragments ${MIN_FRAG_LEN}-${MAX_FRAG_LEN} bp"

# ---------------------------------------------------------------------------
# Checkpoint: sample sheet
# ---------------------------------------------------------------------------
checkpoint "sample sheet"
HEADER=$(head -1 "${SAMPLE_SHEET}" | tr -d '\r')
EXPECTED=$'sample_id\ttarget\treplicate\tbam\tcontrol_id\tspikein'
[[ "${HEADER}" == "${EXPECTED}" ]] || die "Sample sheet header must be exactly (tab-separated): ${EXPECTED//$'\t'/ | }"

N_ALL=$(sheet_rows | wc -l)
N_TARGETS=$(target_rows | wc -l)
(( N_ALL > 0 ))     || die "Sample sheet has no data rows"
(( N_TARGETS > 0 )) || die "Sample sheet has no target (non-${IGG_LABEL}) rows"

# Every row must have exactly 6 tab-separated columns.
BAD_COLS=$(sheet_rows | awk -F'\t' 'NF!=6' | wc -l)
(( BAD_COLS == 0 )) || die "${BAD_COLS} sample sheet rows do not have 6 tab-separated columns (spaces instead of tabs?)"
# sample_id must be unique and contain no spaces or slashes (used in file names).
DUPS=$(sheet_rows | cut -f1 | sort | uniq -d)
[[ -z "${DUPS}" ]] || die "Duplicate sample_id(s): ${DUPS}"
sheet_rows | cut -f1 | grep -qE '[ /]' && die "sample_id values must not contain spaces or '/'"

# Per-row checks: BAM exists + indexable, control exists and is an IgG row,
# spike-in value present when needed.
ERRORS=0
while IFS= read -r row; do
    parse_row "${row}"
    if [[ ! -s "${BAM}" ]]; then echo "  [${SAMPLE_ID}] BAM missing: ${BAM}" >&2; ERRORS=$((ERRORS+1)); fi
    if ! is_control_target "${TARGET}" && ! is_na "${CONTROL_ID}"; then
        CROW="$(sheet_row_by_id "${CONTROL_ID}")"
        if [[ -z "${CROW}" ]]; then
            echo "  [${SAMPLE_ID}] control_id '${CONTROL_ID}' not found" >&2; ERRORS=$((ERRORS+1))
        elif ! is_control_target "$(cut -f2 <<< "${CROW}")"; then
            echo "  [${SAMPLE_ID}] control_id '${CONTROL_ID}' is not a ${IGG_LABEL} row" >&2; ERRORS=$((ERRORS+1))
        fi
    fi
    if [[ "${NORMALIZATION}" == "spikein" ]]; then
        if is_na "${SPIKEIN}"; then echo "  [${SAMPLE_ID}] spikein value required (NORMALIZATION=spikein)" >&2; ERRORS=$((ERRORS+1))
        elif ! is_number "${SPIKEIN}" && [[ ! -s "${SPIKEIN}" ]]; then echo "  [${SAMPLE_ID}] spike-in BAM missing: ${SPIKEIN}" >&2; ERRORS=$((ERRORS+1)); fi
    fi
    printf "  %-20s %-12s %-6s control=%-15s spikein=%s\n" "${SAMPLE_ID}" "${TARGET}" "${REPLICATE}" "${CONTROL_ID}" "${SPIKEIN}" >&2
done < <(sheet_rows)
(( ERRORS == 0 )) || die "${ERRORS} problem(s) in the sample sheet (see above)"
log "Sample sheet OK: ${N_ALL} samples, ${N_TARGETS} targets, $(( N_ALL - N_TARGETS )) controls"

if [[ "${DRY_RUN}" == "--dry-run" ]]; then
    log "Dry run: all checks passed, nothing submitted."
    exit 0
fi

# ---------------------------------------------------------------------------
# Submit the job chain
# ---------------------------------------------------------------------------
setup_dirs
LOG="${OUTDIR}/logs"
SB=( sbatch --parsable )
[[ -n "${SLURM_ACCOUNT}" ]]   && SB+=( --account "${SLURM_ACCOUNT}" )
[[ -n "${SLURM_PARTITION}" ]] && SB+=( --partition "${SLURM_PARTITION}" )
[[ -n "${SLURM_QOS}" ]]       && SB+=( --qos "${SLURM_QOS}" )

# %A = array job ID, %a = task index, %j = job ID
J1=$("${SB[@]}" --array="1-${N_ALL}" --cpus-per-task="${THREADS}" \
     --output="${LOG}/cnr_prep_%A_%a.out" --error="${LOG}/cnr_prep_%A_%a.err" \
     "${PIPELINE_DIR}/01_prep_fragments.sh" "${CONFIG}")
log "Submitted step 1 (prep, ${N_ALL} tasks): job ${J1}"

J2=$("${SB[@]}" --array="1-${N_TARGETS}" --dependency="afterok:${J1}" \
     --output="${LOG}/cnr_peaks_%A_%a.out" --error="${LOG}/cnr_peaks_%A_%a.err" \
     "${PIPELINE_DIR}/02_call_peaks.sh" "${CONFIG}")
log "Submitted step 2 (peaks, ${N_TARGETS} tasks): job ${J2} (after ${J1} succeeds)"

J3=$("${SB[@]}" --dependency="afterany:${J2}" \
     --output="${LOG}/cnr_summary_%j.out" --error="${LOG}/cnr_summary_%j.err" \
     "${PIPELINE_DIR}/03_summarize_qc.sh" "${CONFIG}")
log "Submitted step 3 (summary): job ${J3} (after ${J2} ends)"

# Save the configuration used alongside the results for reproducibility.
cp "${CONFIG}" "${OUTDIR}/config_used_$(date +%Y%m%d_%H%M%S).sh"
cp "${SAMPLE_SHEET}" "${OUTDIR}/samplesheet_used_$(date +%Y%m%d_%H%M%S).tsv"
log "Monitor with: squeue -u \$USER   |   logs in ${LOG}"
