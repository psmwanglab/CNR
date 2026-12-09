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
    [[ -n "${CONDA_ENV:-}" ]] || return 0
    # 'conda activate' only works after conda's shell hook is loaded. Try, in
    # order: CONDA_SH from config, 'conda' already on PATH, and finally (for a
    # path-style env only) just putting the env's bin/ first on PATH.
    local hooked="no"
    # shellcheck disable=SC1090,SC1091
    if [[ -n "${CONDA_SH:-}" && -f "${CONDA_SH}" ]]; then
        source "${CONDA_SH}"; hooked="yes"
    elif command -v conda >/dev/null 2>&1; then
        eval "$(conda shell.bash hook)"; hooked="yes"
    fi
    if [[ "${hooked}" == "yes" ]]; then
        # conda's activate scripts reference unset variables, so relax -u briefly.
        set +u
        conda activate "${CONDA_ENV}" || die "Could not activate conda env '${CONDA_ENV}'"
        set -u
        log "Activated conda env: ${CONDA_ENV}"
    elif [[ -d "${CONDA_ENV}/bin" ]]; then
        export PATH="${CONDA_ENV}/bin:${PATH}"
        warn "conda not found; using tools from ${CONDA_ENV}/bin via PATH (set CONDA_SH for a full activation)"
    else
        die "CONDA_ENV='${CONDA_ENV}' is set but conda was not found. Set CONDA_SH in config.sh."
    fi
}

# peaks_to_bigbed IN.bed OUT.bb SCORE_COL NAME_PREFIX
#   Convert a cleaned peak BED (from step 2) to bigBed (BED5) for IGV / UCSC.
#   bigBed is strict, so we build a minimal, valid BED5:
#     chrom, start, end  — clipped to CHROM_SIZES, zero-width rows dropped
#     name               — NAME_PREFIX_1, _2, ... (no spaces allowed)
#     score              — the caller's signal in column SCORE_COL, scaled to
#                          the 0-1000 integer range bigBed requires
#                          (1000 = strongest peak in this file)
#   SCORE_COL: 4 for SEACR (total signal), 5 for MACS3 narrow/broadPeak score.
#   Rows are sorted with LC_ALL=C (byte order), which bedToBigBed expects.
peaks_to_bigbed() {
    local in="$1" out="$2" scol="$3" prefix="$4"
    local tmp="${out%.bb}.bed5.tmp"
    if [[ ! -s "${in}" ]]; then
        warn "  bigBed skipped: ${in} is empty (0 peaks)"; rm -f "${out}"; return 0
    fi
    # Pass 1 finds the maximum score; pass 2 writes the scaled BED5.
    awk -F'\t' -v OFS='\t' -v c="${scol}" -v p="${prefix}" '
        FNR==1 { f++ }                                     # f = which input file we are in
        f==1 { len[$1]=$2; next }                          # file 1: chrom.sizes
        f==2 { if ($c+0 > max) max=$c+0; next }            # file 2 (peaks, pass 1): max score
        ($1 in len) {                                      # file 3 (peaks, pass 2): write BED5
            s=$2; e=$3; if (s<0) s=0; if (e>len[$1]) e=len[$1]
            if (e<=s) next
            n++
            sc = (max>0) ? int(1000*($c+0)/max + 0.5) : 0
            if (sc<0) sc=0; if (sc>1000) sc=1000
            print $1, s, e, p"_"n, sc
        }' "${CHROM_SIZES}" "${in}" "${in}" | sort -k1,1 -k2,2n > "${tmp}"

    # Checkpoints before conversion: same row count, 5 columns, valid scores.
    local n_in n_out
    n_in=$(count_lines "${in}"); n_out=$(count_lines "${tmp}")
    (( n_out == n_in )) || warn "  bigBed: ${n_in} peaks in, ${n_out} written (rows outside chrom.sizes dropped)"
    awk -F'\t' 'NF!=5 || $5!~/^[0-9]+$/ || $5>1000 || $2>=$3 {bad++} END {exit bad>0}' "${tmp}" \
        || die "  bigBed input ${tmp} has malformed rows"

    bedToBigBed -type=bed5 "${tmp}" "${CHROM_SIZES}" "${out}" 2> "${tmp}.err" \
        || { cat "${tmp}.err" >&2; die "bedToBigBed failed for ${in}"; }
    rm -f "${tmp}" "${tmp}.err"
    [[ -s "${out}" ]] || die "bedToBigBed wrote an empty file: ${out}"
    # If bigBedInfo is installed, confirm the item count in the finished file.
    if command -v bigBedInfo >/dev/null 2>&1; then
        local n_bb; n_bb=$(bigBedInfo "${out}" | awk '/itemCount/ {gsub(",","",$2); print $2}')
        [[ "${n_bb}" == "${n_out}" ]] || die "bigBed ${out} holds ${n_bb} items, expected ${n_out}"
    fi
    log "  bigBed: ${out} (${n_out} peaks)"
}

# load_modules — 'module load' the cluster modules named in config.sh
# (currently only MACS3_MODULE). Called AFTER activate_env so the module's
# macs3 comes first on PATH. Batch shells do not always define 'module', so
# source the usual Lmod / environment-modules init files if needed.
load_modules() {
    [[ -n "${MACS3_MODULE:-}" ]] || return 0
    if ! type module >/dev/null 2>&1; then
        local init
        # shellcheck disable=SC1090
        for init in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh \
                    /usr/share/lmod/lmod/init/bash /usr/share/Modules/init/bash; do
            if [[ -f "${init}" ]]; then set +u; source "${init}"; set -u; break; fi
        done
    fi
    type module >/dev/null 2>&1 || die "MACS3_MODULE='${MACS3_MODULE}' is set but the 'module' command is not available. Set MACS3_MODULE=\"\" to use conda's macs3."
    set +u
    # No pipe here: a pipe would run 'module' in a subshell and lose the PATH change.
    module load "${MACS3_MODULE}" >&2
    set -u
    # 'module load' does not always return non-zero on failure, so check the result.
    command -v macs3 >/dev/null 2>&1 || die "After 'module load ${MACS3_MODULE}', macs3 is still not on PATH. Check the name with: module avail macs"
    log "Loaded module ${MACS3_MODULE}: macs3 = $(command -v macs3)"
}

# check_pipeline_tools — report EVERY missing tool at once (not just the
# first), with the command that installs them into CONDA_ENV.
check_pipeline_tools() {
    local missing=() t seacr_path
    for t in samtools bedtools macs3 Rscript bedToBigBed awk sort; do
        command -v "$t" >/dev/null 2>&1 || missing+=( "$t" )
    done
    if [[ -f "${SEACR_SCRIPT}" ]]; then seacr_path="${SEACR_SCRIPT}"
    else seacr_path="$(command -v "${SEACR_SCRIPT}" 2>/dev/null || true)"; fi
    [[ -n "${seacr_path}" ]] || missing+=( "${SEACR_SCRIPT}" )
    if (( ${#missing[@]} > 0 )); then
        warn "Missing tools: ${missing[*]}"
        [[ " ${missing[*]} " == *" macs3 "* && -n "${MACS3_MODULE:-}" ]] && warn "macs3 should come from module '${MACS3_MODULE}': check 'module avail macs'"
        warn "Install into the env with:  conda install -p ${CONDA_ENV:-<env>} -c conda-forge -c bioconda samtools bedtools macs3 seacr=1.3 r-base ucsc-bedtobigbed"
        die "Required tools missing (see above)"
    fi
    log "Tools found: samtools $(samtools --version | head -1 | cut -d' ' -f2), bedtools $(bedtools --version | cut -d' ' -f2), macs3 $(macs3 --version 2>&1 | awk '{print $2}'), SEACR ${seacr_path}"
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
    BIGBED_DIR="${OUTDIR}/03_peaks/bigbed"
    QC_DIR="${OUTDIR}/04_qc"
    mkdir -p "${FRAG_DIR}" "${BG_DIR}" "${SEACR_DIR}" "${MACS_DIR}" "${QC_DIR}/prep" "${QC_DIR}/peaks" "${LOG_DIR}" "${BIGBED_DIR}"
}
