#!/usr/bin/env bash
# =============================================================================
# submit_peak_calling.sh — validate inputs, then submit steps 1 -> 2 -> 3
# =============================================================================
# Run on the LOGIN node (it only checks files and calls sbatch).
#
# MODE A — sample sheet (many samples, SAMPLE_SHEET in config.sh):
#     bash submit_peak_calling.sh config.sh
#
# MODE B — single sample, no sample sheet needed:
#     bash submit_peak_calling.sh config.sh --bam S1.dedup.bam --control IgG.dedup.bam --name S1
#   Options:
#     --bam PATH              target BAM (turns on single-sample mode)
#     --control PATH          IgG BAM (optional; without it SEACR keeps the
#                             top SEACR_TOP_FRACTION of regions, MACS3 runs
#                             without control)
#     --name ID               sample name for output files (default: BAM file
#                             name without .bam)
#     --target LABEL          antibody target, for reports (default: target)
#     --spikein VALUE         E. coli fragment count or E. coli BAM for the
#                             target (only needed if NORMALIZATION=spikein)
#     --control-spikein VALUE same for the IgG
#   The script writes the one/two-row sheet itself into OUTDIR (you never edit
#   it); it is kept there as a record of exactly what was run.
#
# Options for both modes:
#     --dry-run   run every check, submit nothing
#     --local     run the steps one after another in THIS shell instead of
#                 submitting jobs (use inside an interactive 'srun --pty bash'
#                 session, never on the login node)
#
# Job chain (sbatch):
#   step 1  array over ALL sample rows   (targets + IgG)
#   step 2  array over TARGET rows, starts only if every step-1 task succeeded
#   step 3  single job, runs after step 2 finishes (even if some tasks failed,
#           so you still get a summary that shows which ones are missing)
# =============================================================================
set -euo pipefail

# usage: print the comment header above (without the leading "# ").
usage() { sed -n '2,36p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

# ---------------------------------------------------------------------------
# Parse command line
# ---------------------------------------------------------------------------
[[ $# -ge 1 && "$1" != -* ]] || usage
CONFIG="$(readlink -f "$1")"; shift
DRY_RUN="no"; LOCAL="no"
S_BAM=""; S_CONTROL=""; S_NAME=""; S_TARGET="target"; S_SPIKE="NA"; S_CSPIKE="NA"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)          DRY_RUN="yes"; shift ;;
        --local)            LOCAL="yes"; shift ;;
        --bam)              S_BAM="${2:?--bam needs a path}"; shift 2 ;;
        --control)          S_CONTROL="${2:?--control needs a path}"; shift 2 ;;
        --name)             S_NAME="${2:?--name needs a value}"; shift 2 ;;
        --target)           S_TARGET="${2:?--target needs a value}"; shift 2 ;;
        --spikein)          S_SPIKE="${2:?--spikein needs a value}"; shift 2 ;;
        --control-spikein)  S_CSPIKE="${2:?--control-spikein needs a value}"; shift 2 ;;
        -h|--help)          usage ;;
        *) echo "Unknown option: $1" >&2; usage ;;
    esac
done
# Options that only make sense with --bam
if [[ -z "${S_BAM}" && ( -n "${S_CONTROL}" || -n "${S_NAME}" ) ]]; then
    echo "--control / --name need --bam (single-sample mode)" >&2; exit 1
fi

# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"

# ---------------------------------------------------------------------------
# Single-sample mode: build the sample sheet automatically
# ---------------------------------------------------------------------------
if [[ -n "${S_BAM}" ]]; then
    checkpoint "single-sample mode"
    S_BAM="$(readlink -f "${S_BAM}")"
    require_file "${S_BAM}" "target BAM (--bam)"
    # Default name = BAM file name minus extension(s) like .dedup.bam / .bam
    [[ -n "${S_NAME}" ]] || S_NAME="$(basename "${S_BAM}" .bam)"
    [[ "${S_NAME}" =~ ^[A-Za-z0-9._-]+$ ]] || die "--name '${S_NAME}' may only contain letters, digits, '.', '_' and '-'"
    is_control_target "${S_TARGET}" && die "--target cannot be '${IGG_LABEL}' (that label marks controls)"

    mkdir -p "${OUTDIR}"
    AUTO_SHEET="${OUTDIR}/samplesheet_single_${S_NAME}.tsv"
    printf 'sample_id\ttarget\treplicate\tbam\tcontrol_id\tspikein\n' > "${AUTO_SHEET}"
    if [[ -n "${S_CONTROL}" ]]; then
        S_CONTROL="$(readlink -f "${S_CONTROL}")"
        require_file "${S_CONTROL}" "IgG BAM (--control)"
        [[ "${S_CONTROL}" != "${S_BAM}" ]] || die "--bam and --control point to the same file"
        C_NAME="${S_NAME}_IgG"
        printf '%s\t%s\trep1\t%s\tNA\t%s\n' "${C_NAME}" "${IGG_LABEL}" "${S_CONTROL}" "${S_CSPIKE}" >> "${AUTO_SHEET}"
        printf '%s\t%s\trep1\t%s\t%s\t%s\n' "${S_NAME}" "${S_TARGET}" "${S_BAM}" "${C_NAME}" "${S_SPIKE}" >> "${AUTO_SHEET}"
    else
        warn "No --control given: SEACR will use the top ${SEACR_TOP_FRACTION} of regions; MACS3 runs without control."
        printf '%s\t%s\trep1\t%s\tNA\t%s\n' "${S_NAME}" "${S_TARGET}" "${S_BAM}" "${S_SPIKE}" >> "${AUTO_SHEET}"
    fi
    # Hand the generated sheet to every step via an environment variable;
    # lib_common.sh gives CNR_SAMPLE_SHEET priority over config.sh.
    export CNR_SAMPLE_SHEET="${AUTO_SHEET}"
    SAMPLE_SHEET="${AUTO_SHEET}"
    log "Generated sample sheet: ${AUTO_SHEET}"
    cat "${AUTO_SHEET}" >&2
fi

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

if [[ "${DRY_RUN}" == "yes" ]]; then
    log "Dry run: all checks passed, nothing submitted."
    exit 0
fi

# Save the configuration + sheet used alongside the results for reproducibility.
setup_dirs
STAMP="$(date +%Y%m%d_%H%M%S)"
cp "${CONFIG}" "${OUTDIR}/config_used_${STAMP}.sh"
cp "${SAMPLE_SHEET}" "${OUTDIR}/samplesheet_used_${STAMP}.tsv"
export CNR_SAMPLE_SHEET="${SAMPLE_SHEET}"

# ---------------------------------------------------------------------------
# --local: run every step right here, one after another
# ---------------------------------------------------------------------------
if [[ "${LOCAL}" == "yes" ]]; then
    [[ -n "${SLURM_JOB_ID:-}" ]] || warn "Not inside a SLURM job. Do not run --local on a login node."
    for i in $(seq 1 "${N_ALL}"); do
        log "Local step 1, sample ${i}/${N_ALL}"
        bash "${PIPELINE_DIR}/01_prep_fragments.sh" "${CONFIG}" "${i}" 2>&1 | tee "${OUTDIR}/logs/local_prep_${i}.log"
    done
    for i in $(seq 1 "${N_TARGETS}"); do
        log "Local step 2, target ${i}/${N_TARGETS}"
        bash "${PIPELINE_DIR}/02_call_peaks.sh" "${CONFIG}" "${i}" 2>&1 | tee "${OUTDIR}/logs/local_peaks_${i}.log"
    done
    bash "${PIPELINE_DIR}/03_summarize_qc.sh" "${CONFIG}" 2>&1 | tee "${OUTDIR}/logs/local_summary.log"
    log "Local run finished. Results: ${OUTDIR}"
    exit 0
fi

# ---------------------------------------------------------------------------
# Submit the job chain
# ---------------------------------------------------------------------------
LOG="${OUTDIR}/logs"
# --export=ALL passes CNR_SAMPLE_SHEET (and the rest of this environment) to the jobs.
SB=( sbatch --parsable --export=ALL )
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
log "Monitor with: squeue -u \$USER   |   logs in ${LOG}"
