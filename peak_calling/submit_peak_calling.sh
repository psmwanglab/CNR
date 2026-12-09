#!/usr/bin/env bash
# =============================================================================
# submit_peak_calling.sh — validate inputs, then submit steps 1 -> 2 -> 3
# =============================================================================
# Run on the LOGIN node (it only checks files and calls sbatch).
#
# DEFAULT: ONE STEP AT A TIME. Submit a step, wait for it to finish
# (squeue -u $USER shows nothing), check its log, then submit the next.
# Each step refuses to start if the previous step's output files are missing.
#     bash submit_peak_calling.sh config.sh --step 1    # BAM -> fragments + bedgraphs
#     bash submit_peak_calling.sh config.sh --step 2    # SEACR + MACS3 peaks
#     bash submit_peak_calling.sh config.sh --step 3    # QC tables + figures
#     bash submit_peak_calling.sh config.sh --step 4    # optional: (re)make peak bigBeds
#                                                       # (step 2 already makes them)
# (No --step given = --step 1.)  Use --all to submit 1 -> 2 -> 3 chained with
# SLURM dependencies instead (if step 1 fails, the later jobs sit forever as
# "DependencyNeverSatisfied" and must be cancelled with scancel).
#
# MODE A — sample sheet (many samples, SAMPLE_SHEET in config.sh):
#     bash submit_peak_calling.sh config.sh --step 1
#
# MODE B — single sample, no sample sheet needed. Give the SAME options at
# every step so each step finds the same sample:
#     bash submit_peak_calling.sh config.sh --step 1 --bam S1.dedup.bam --control IgG.dedup.bam --name S1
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
#     --step 1|2|3|4  submit only this step (default 1)
#     --all         submit all three steps chained with dependencies
#     --dry-run     run every check, submit nothing
#     --local       run the chosen step(s) in THIS shell instead of sbatch
#                   (inside an interactive 'srun --pty bash' session, never on
#                   the login node)
#
# What each step runs:
#   step 1  array over ALL sample rows (targets + IgG)
#   step 2  array over TARGET rows
#   step 3  single job: merge QC tables, draw figures
#   step 4  single job: convert every peak BED in OUTDIR to bigBed
# =============================================================================
set -euo pipefail

# usage: print the comment header above (without the leading "# ").
usage() { sed -n '2,48p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

# ---------------------------------------------------------------------------
# Parse command line
# ---------------------------------------------------------------------------
[[ $# -ge 1 && "$1" != -* ]] || usage
CONFIG="$(readlink -f "$1")"; shift
DRY_RUN="no"; LOCAL="no"; STEP=""; RUN_ALL="no"
S_BAM=""; S_CONTROL=""; S_NAME=""; S_TARGET="target"; S_SPIKE="NA"; S_CSPIKE="NA"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)          DRY_RUN="yes"; shift ;;
        --local)            LOCAL="yes"; shift ;;
        --step)             STEP="${2:?--step needs 1, 2 or 3}"; shift 2 ;;
        --all)              RUN_ALL="yes"; shift ;;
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
# --step and --all are mutually exclusive; default is step 1 alone.
if [[ "${RUN_ALL}" == "yes" && -n "${STEP}" ]]; then echo "Use either --step or --all, not both" >&2; exit 1; fi
if [[ "${RUN_ALL}" == "no" ]]; then
    STEP="${STEP:-1}"
    [[ "${STEP}" =~ ^[1234]$ ]] || { echo "--step must be 1, 2, 3 or 4 (got '${STEP}')" >&2; exit 1; }
fi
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
checkpoint "software (${CONDA_ENV:-PATH})"
# Activate the same env the jobs will use and confirm every tool is there,
# so a missing tool is reported now instead of after the job has queued.
# Modules are loaded only in this launcher process (it exits right after),
# so your login shell is untouched.
activate_env
load_modules
check_pipeline_tools

checkpoint "config"
require_file "${SAMPLE_SHEET}" "sample sheet"
require_file "${CHROM_SIZES}"  "chrom.sizes"
for f in lib_common.sh 01_prep_fragments.sh 02_call_peaks.sh 03_summarize_qc.sh 04_peaks_to_bigbed.sh plot_peak_qc.py; do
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

# ---------------------------------------------------------------------------
# Checkpoint: outputs of the previous step must exist before a step starts
# ---------------------------------------------------------------------------
# Output folders (same layout as setup_dirs in lib_common.sh).
FRAG_DIR="${OUTDIR}/01_fragments"; BG_DIR="${OUTDIR}/02_bedgraph"; QC_DIR="${OUTDIR}/04_qc"
BG_KIND=$([[ "${NORMALIZATION}" == "spikein" ]] && echo spikein || echo raw)

# check_step1_outputs — every sample (targets + controls) needs its fragment
# BED and the bedgraph flavour that step 2 will use.
check_step1_outputs() {
    local n_missing=0 id
    while IFS= read -r id; do
        for f in "${FRAG_DIR}/${id}.fragments.bed" "${BG_DIR}/${id}.${BG_KIND}.bedgraph" "${QC_DIR}/prep/${id}.prep_qc.tsv"; do
            if [[ ! -s "$f" ]]; then echo "  missing: $f" >&2; n_missing=$((n_missing+1)); fi
        done
    done < <(sheet_rows | cut -f1)
    (( n_missing == 0 )) || die "Step 1 output is incomplete (${n_missing} files). Check ${LOG_DIR}/cnr_prep_*.err, fix, and rerun --step 1."
    log "Step 1 outputs present for all ${N_ALL} samples"
}
# check_step2_outputs — every target needs its peak QC table.
check_step2_outputs() {
    local n_missing=0 id
    while IFS= read -r id; do
        f="${QC_DIR}/peaks/${id}.peak_qc.tsv"
        if [[ ! -s "$f" ]]; then echo "  missing: $f" >&2; n_missing=$((n_missing+1)); fi
    done < <(target_rows | cut -f1)
    (( n_missing == 0 )) || die "Step 2 output is incomplete (${n_missing} targets). Check ${LOG_DIR}/cnr_peaks_*.err, fix, and rerun --step 2."
    log "Step 2 outputs present for all ${N_TARGETS} targets"
}

if [[ "${RUN_ALL}" == "no" ]]; then
    checkpoint "inputs for step ${STEP}"
    case "${STEP}" in
        1) log "Step 1 needs only the BAMs (checked above)" ;;
        2) check_step1_outputs ;;
        3|4) check_step2_outputs ;;
    esac
fi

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
LOG="${LOG_DIR}"
mkdir -p "${LOG}" || die "Cannot create log folder ${LOG}"
[[ -w "${LOG}" ]] || die "Log folder ${LOG} is not writable"
log "SLURM logs go to: ${LOG}"

# The exact command for the next step (same options, new --step), printed at the end.
ORIG_ARGS=()
[[ -n "${S_BAM}" ]]     && ORIG_ARGS+=( --bam "${S_BAM}" )
[[ -n "${S_CONTROL}" ]] && ORIG_ARGS+=( --control "${S_CONTROL}" )
[[ -n "${S_BAM}" ]]     && ORIG_ARGS+=( --name "${S_NAME}" --target "${S_TARGET}" )
[[ "${S_SPIKE}" != "NA" ]]  && ORIG_ARGS+=( --spikein "${S_SPIKE}" )
[[ "${S_CSPIKE}" != "NA" ]] && ORIG_ARGS+=( --control-spikein "${S_CSPIKE}" )
next_cmd() { echo "bash $(readlink -f "$0") ${CONFIG} --step $1 ${ORIG_ARGS[*]}"; }

# ---------------------------------------------------------------------------
# --local: run the chosen step(s) right here
# ---------------------------------------------------------------------------
run_local_step() {
    case "$1" in
        1) for i in $(seq 1 "${N_ALL}"); do
               log "Local step 1, sample ${i}/${N_ALL}"
               bash "${PIPELINE_DIR}/01_prep_fragments.sh" "${CONFIG}" "${i}" 2>&1 | tee "${LOG}/local_prep_${i}.log"
           done ;;
        2) for i in $(seq 1 "${N_TARGETS}"); do
               log "Local step 2, target ${i}/${N_TARGETS}"
               bash "${PIPELINE_DIR}/02_call_peaks.sh" "${CONFIG}" "${i}" 2>&1 | tee "${LOG}/local_peaks_${i}.log"
           done ;;
        3) bash "${PIPELINE_DIR}/03_summarize_qc.sh" "${CONFIG}" 2>&1 | tee "${LOG}/local_summary.log" ;;
        4) bash "${PIPELINE_DIR}/04_peaks_to_bigbed.sh" "${CONFIG}" 2>&1 | tee "${LOG}/local_bigbed.log" ;;
    esac
}
if [[ "${LOCAL}" == "yes" ]]; then
    [[ -n "${SLURM_JOB_ID:-}" ]] || warn "Not inside a SLURM job. Do not run --local on a login node."
    if [[ "${RUN_ALL}" == "yes" ]]; then
        run_local_step 1; check_step1_outputs; run_local_step 2; check_step2_outputs; run_local_step 3
    else
        run_local_step "${STEP}"
        (( STEP < 3 )) && log "Next: $(next_cmd $((STEP+1)))"
    fi
    log "Local run finished. Results: ${OUTDIR}"
    exit 0
fi

# ---------------------------------------------------------------------------
# Submit with sbatch
# ---------------------------------------------------------------------------
# --export=ALL passes CNR_SAMPLE_SHEET (and the rest of this environment) to the jobs.
SB=( sbatch --parsable --export=ALL )
[[ -n "${SLURM_ACCOUNT}" ]]   && SB+=( --account "${SLURM_ACCOUNT}" )
[[ -n "${SLURM_PARTITION}" ]] && SB+=( --partition "${SLURM_PARTITION}" )
[[ -n "${SLURM_QOS}" ]]       && SB+=( --qos "${SLURM_QOS}" )

# submit_step N [extra sbatch args...] — submit one step, print its job ID.
# %A = array job ID, %a = task index, %j = job ID
submit_step() {
    local step="$1"; shift
    case "${step}" in
        1) "${SB[@]}" "$@" --array="1-${N_ALL}" --cpus-per-task="${THREADS}" \
               --output="${LOG}/cnr_prep_%A_%a.out" --error="${LOG}/cnr_prep_%A_%a.err" \
               "${PIPELINE_DIR}/01_prep_fragments.sh" "${CONFIG}" ;;
        2) "${SB[@]}" "$@" --array="1-${N_TARGETS}" \
               --output="${LOG}/cnr_peaks_%A_%a.out" --error="${LOG}/cnr_peaks_%A_%a.err" \
               "${PIPELINE_DIR}/02_call_peaks.sh" "${CONFIG}" ;;
        3) "${SB[@]}" "$@" \
               --output="${LOG}/cnr_summary_%j.out" --error="${LOG}/cnr_summary_%j.err" \
               "${PIPELINE_DIR}/03_summarize_qc.sh" "${CONFIG}" ;;
        4) "${SB[@]}" "$@" \
               --output="${LOG}/cnr_bigbed_%j.out" --error="${LOG}/cnr_bigbed_%j.err" \
               "${PIPELINE_DIR}/04_peaks_to_bigbed.sh" "${CONFIG}" ;;
    esac
}
LOG_PATTERN=( "" "cnr_prep_<jobid>_<task>.err" "cnr_peaks_<jobid>_<task>.err" "cnr_summary_<jobid>.err" "cnr_bigbed_<jobid>.err" )

if [[ "${RUN_ALL}" == "yes" ]]; then
    J1=$(submit_step 1);                                   log "Submitted step 1 (${N_ALL} tasks): job ${J1}"
    J2=$(submit_step 2 --dependency="afterok:${J1}");      log "Submitted step 2 (${N_TARGETS} tasks): job ${J2} (after ${J1} succeeds)"
    J3=$(submit_step 3 --dependency="afterany:${J2}");     log "Submitted step 3: job ${J3} (after ${J2} ends)"
    warn "If step 1 fails, jobs ${J2} and ${J3} will wait forever (DependencyNeverSatisfied): scancel ${J2} ${J3}"
else
    J=$(submit_step "${STEP}")
    log "Submitted step ${STEP}: job ${J}"
    log "Log files: ${LOG}/${LOG_PATTERN[$STEP]//<jobid>/${J}}"
    log "When 'squeue -u \$USER' no longer lists job ${J}, check the log for 'Step ${STEP} finished'."
    (( STEP < 3 )) && log "Then run: $(next_cmd $((STEP+1)))"
fi
log "Monitor with: squeue -u \$USER"
