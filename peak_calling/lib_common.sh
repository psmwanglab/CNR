#!/usr/bin/env bash
# =============================================================================
# lib_common.sh — shared helper functions for the CUT&RUN peak calling pipeline
# =============================================================================
# This file is *sourced* (not executed) by every step script. It holds:
#   * logging helpers (timestamped messages, warnings, fatal errors)
#   * validation helpers (file checks, numeric checks, tool checks)
#   * sample sheet helpers (read one row, list target/control rows)
# Keeping these in one place means every step validates things the same way.
# =============================================================================

# Use byte-order sorting everywhere so 'sort' and 'bedtools -sorted' agree on
# chromosome order regardless of the cluster's locale settings.
export LC_ALL=C

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
# All messages go to stderr so they land in the SLURM .err log and never
# contaminate files we build with stdout redirection.
log()   { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO]  $*" >&2; }
warn()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARN]  $*" >&2; }
die()   { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2; exit 1; }
# A visually distinct banner for each validation checkpoint, so you can find
# them quickly with:  grep -A5 CHECKPOINT ${LOG_DIR}/*.err
checkpoint() { echo -e "\n[$(date '+%H:%M:%S')] ===== CHECKPOINT: $* =====" >&2; }

# ---------------------------------------------------------------------------
# Validation helpers
# ---------------------------------------------------------------------------
# require_file PATH DESCRIPTION — the file must exist and be non-empty.
require_file() {
    local f="$1" desc="${2:-file}"
    [[ -e "$f" ]] || die "Missing ${desc}: ${f}"
    [[ -s "$f" ]] || die "Empty ${desc}: ${f}"
}

# require_tool NAME — the program must be on $PATH (e.g. after conda activate).
require_tool() {
    command -v "$1" >/dev/null 2>&1 || die "Required tool '$1' not found on PATH. Is the conda env activated?"
}

# is_number VALUE — true if VALUE is a non-negative integer or decimal.
is_number() { [[ "$1" =~ ^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$ ]]; }

# is_na VALUE — true if the sample sheet cell means "not available".
is_na() { [[ -z "$1" || "$1" == "NA" || "$1" == "na" || "$1" == "-" || "$1" == "." ]]; }

# count_lines FILE — line count that prints 0 (not an error) for empty files.
count_lines() { if [[ -s "$1" ]]; then wc -l < "$1" | tr -d ' '; else echo 0; fi; }

# ---------------------------------------------------------------------------
# Environment setup
# ---------------------------------------------------------------------------
# activate_env — load conda and activate the pipeline environment named in the
# config. If CONDA_ENV is empty we assume tools are already on PATH (modules).
activate_env() {
    if [[ -n "${CONDA_ENV:-}" ]]; then
        # 'conda activate' only works after conda's shell hook is loaded.
        # shellcheck disable=SC1091
        if [[ -n "${CONDA_SH:-}" && -f "${CONDA_SH}" ]]; then
            source "${CONDA_SH}"
        elif command -v conda >/dev/null 2>&1; then
            eval "$(conda shell.bash hook)"
        else
            die "CONDA_ENV='${CONDA_ENV}' is set but conda was not found. Set CONDA_SH in config.sh."
        fi
        # conda's activate scripts reference unset variables, so relax -u briefly.
        set +u
        conda activate "${CONDA_ENV}" || die "Could not activate conda env '${CONDA_ENV}'"
        set -u
        log "Activated conda env: ${CONDA_ENV}"
    fi
}

# ---------------------------------------------------------------------------
# Sample sheet helpers
# ---------------------------------------------------------------------------
# Expected columns (tab-separated, header line required, '#' lines ignored):
#   1 sample_id   unique name, used for all output files (no spaces)
#   2 target      antibody target, e.g. H3K9me3; control rows use IGG_LABEL
#   3 replicate   replicate label (rep1, rep2, ...), used only for reporting
#   4 bam         path to aligned, deduplicated, coordinate-sorted BAM
#   5 control_id  sample_id of the matching IgG row, or NA for none
#   6 spikein     E. coli spike-in: a fragment count, a BAM path, or NA
#
# Single-sample mode: submit_peak_calling.sh writes a sheet itself and passes
# its path in CNR_SAMPLE_SHEET, which then wins over SAMPLE_SHEET in config.sh.
# (lib_common.sh is always sourced AFTER config.sh, so this override sticks.)
if [[ -n "${CNR_SAMPLE_SHEET:-}" ]]; then SAMPLE_SHEET="${CNR_SAMPLE_SHEET}"; fi

# Log folder: LOG_DIR from config.sh, or OUTDIR/logs for older configs without it.
LOG_DIR="${LOG_DIR:-${OUTDIR}/logs}"

# sheet_rows — print data rows only (no header, no comments, no blank lines).
sheet_rows() {
    require_file "${SAMPLE_SHEET}" "sample sheet (set SAMPLE_SHEET in config.sh, or use --bam mode)"
    awk -F'\t' 'NR==1 {next} /^#/ {next} NF==0 {next} {print}' "${SAMPLE_SHEET}"
}

# is_control_target TARGET — true when the target column marks an IgG/control.
is_control_target() {
    local t="${1,,}" lab="${IGG_LABEL,,}"   # ${x,,} = lowercase
    [[ "$t" == "$lab" ]]
}

# sheet_row_by_index N — the Nth data row (1-based), any sample type.
sheet_row_by_index() { sheet_rows | sed -n "${1}p"; }

# target_rows — only non-control rows (these are the ones we call peaks on).
target_rows() {
    sheet_rows | awk -F'\t' -v lab="${IGG_LABEL}" 'tolower($2)!=tolower(lab)'
}

# sheet_row_by_id SAMPLE_ID — look up a row by its sample_id.
sheet_row_by_id() {
    sheet_rows | awk -F'\t' -v id="$1" '$1==id'
}

# parse_row "ROW" — split a tab-separated row into named global variables.
parse_row() {
    IFS=$'\t' read -r SAMPLE_ID TARGET REPLICATE BAM CONTROL_ID SPIKEIN <<< "$1"
    # Strip Windows carriage returns in case the sheet was edited in Excel.
    SAMPLE_ID="${SAMPLE_ID%$'\r'}"; TARGET="${TARGET%$'\r'}"; REPLICATE="${REPLICATE%$'\r'}"
    BAM="${BAM%$'\r'}"; CONTROL_ID="${CONTROL_ID%$'\r'}"; SPIKEIN="${SPIKEIN%$'\r'}"
    [[ -n "${SAMPLE_ID}" ]] || die "Could not parse sample sheet row: '$1'"
}

# ---------------------------------------------------------------------------
# Output layout (one place to change directory names)
# ---------------------------------------------------------------------------
setup_dirs() {
    FRAG_DIR="${OUTDIR}/01_fragments"
    BG_DIR="${OUTDIR}/02_bedgraph"
    SEACR_DIR="${OUTDIR}/03_peaks/seacr"
    MACS_DIR="${OUTDIR}/03_peaks/macs3"
    QC_DIR="${OUTDIR}/04_qc"
    mkdir -p "${FRAG_DIR}" "${BG_DIR}" "${SEACR_DIR}" "${MACS_DIR}" "${QC_DIR}/prep" "${QC_DIR}/peaks" "${LOG_DIR}"
}
