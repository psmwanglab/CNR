#!/usr/bin/env bash
#SBATCH --job-name=cnr_peaks
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_peaks_%A_%a.out
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_peaks_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
# =============================================================================
# STEP 2 — call peaks for one TARGET sample (array over non-IgG rows)
# =============================================================================
# Callers:
#   * SEACR stringent  — primary call set (top of the total-signal curve)
#   * SEACR relaxed    — more sensitive, more false positives
#   * MACS3 narrow     — independent cross-check (fragment-aware BEDPE mode)
#   * MACS3 broad      — optional, for broad histone marks
#
# Control handling:
#   * Target with IgG:  SEACR uses the IgG bedgraph as an empirical threshold;
#                       MACS3 uses IgG fragments as the control (-c).
#   * Target w/o IgG:   SEACR keeps the top SEACR_TOP_FRACTION of regions;
#                       MACS3 runs without control (local lambda from target).
#
# QC per call set: peak number, width distribution, bp covered, FRiP
# (fraction of target fragments inside peaks), and SEACR vs MACS3 agreement.
#
# Usage:
#   sbatch --array=1-K 02_call_peaks.sh config.sh      # K = number of target rows
#   bash 02_call_peaks.sh config.sh 2                   # 2nd target row, interactive
# =============================================================================
set -euo pipefail
# Match threaded libraries to the CPUs SLURM gave us (silences the cluster's
# OMP_NUM_THREADS warning and avoids oversubscribing the node).
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

CONFIG="${1:?Usage: $0 config.sh [target_index]}"
# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"

TARGET_INDEX="${2:-${SLURM_ARRAY_TASK_ID:-}}"
[[ -n "${TARGET_INDEX}" ]] || die "No target index: submit as an array job or pass it as argument 2."

activate_env
load_modules     # MACS3 from the cluster module (MACS3_MODULE in config.sh)
for tool in bedtools macs3 Rscript bedToBigBed awk sort; do require_tool "$tool"; done
# Resolve SEACR: either a full path or a name on PATH.
if [[ -f "${SEACR_SCRIPT}" ]]; then SEACR="${SEACR_SCRIPT}"
else SEACR="$(command -v "${SEACR_SCRIPT}" || true)"; fi
[[ -n "${SEACR}" && -f "${SEACR}" ]] || die "SEACR script '${SEACR_SCRIPT}' not found (conda install -c bioconda seacr)"
setup_dirs

# ---------------------------------------------------------------------------
# 0. Which target sample, and which control?
# ---------------------------------------------------------------------------
ROW="$(target_rows | sed -n "${TARGET_INDEX}p")"
[[ -n "${ROW}" ]] || die "No target (non-${IGG_LABEL}) row number ${TARGET_INDEX} in the sample sheet"
parse_row "${ROW}"
T_ID="${SAMPLE_ID}"; T_TARGET="${TARGET}"; T_REP="${REPLICATE}"; T_CTRL="${CONTROL_ID}"
log "Target sample: ${T_ID} (target=${T_TARGET}, rep=${T_REP}); control: ${T_CTRL}"

TMP="${TMPDIR:-${OUTDIR}/tmp}/cnr_peaks_${T_ID}_$$"
mkdir -p "${TMP}"
trap 'rm -rf "${TMP}"' EXIT

# Pick bedgraph flavour + SEACR normalization mode from the config.
#  spikein -> spike-in scaled bedgraphs, SEACR "non" (already comparable)
#  none    -> raw bedgraphs, SEACR "norm" (SEACR scales IgG to target)
if [[ "${NORMALIZATION}" == "spikein" ]]; then BG_KIND="spikein"; SEACR_NORM="non"
else BG_KIND="raw"; SEACR_NORM="norm"; fi

T_FRAG="${FRAG_DIR}/${T_ID}.fragments.bed"
T_BG="${BG_DIR}/${T_ID}.${BG_KIND}.bedgraph"

checkpoint "2.0 inputs from step 1 (${T_ID})"
require_file "${T_FRAG}" "target fragment BED (did step 1 finish?)"
require_file "${T_BG}"   "target ${BG_KIND} bedgraph"
T_NFRAG=$(count_lines "${T_FRAG}")
log "Target fragments: ${T_NFRAG}"

HAS_CONTROL="no"
if ! is_na "${T_CTRL}"; then
    C_ROW="$(sheet_row_by_id "${T_CTRL}")"
    [[ -n "${C_ROW}" ]] || die "Control '${T_CTRL}' listed for ${T_ID} is not a sample_id in the sheet"
    C_FRAG="${FRAG_DIR}/${T_CTRL}.fragments.bed"
    C_BG="${BG_DIR}/${T_CTRL}.${BG_KIND}.bedgraph"
    require_file "${C_FRAG}" "control fragment BED"
    require_file "${C_BG}"   "control ${BG_KIND} bedgraph"
    C_NFRAG=$(count_lines "${C_FRAG}")
    log "Control fragments: ${C_NFRAG}  (target/control ratio = $(awk -v t="${T_NFRAG}" -v c="${C_NFRAG}" 'BEGIN {printf "%.2f", t/c}'))"
    # IgG in CUT&RUN is usually much shallower than the target; flag the
    # opposite, which often means a sample sheet mix-up.
    (( C_NFRAG <= 3 * T_NFRAG )) || warn "Control has >3x more fragments than target. Check the sample sheet pairing."
    HAS_CONTROL="yes"
else
    warn "No IgG control for ${T_ID}: SEACR will keep the top ${SEACR_TOP_FRACTION} of regions; MACS3 runs without control."
fi

# Effective genome size for MACS3.
if [[ "${GENOME_SIZE}" == "auto" ]]; then
    GSIZE=$(awk -F'\t' -v excl="${EXCLUDE_CHROM_REGEX}" 'excl=="" || $1 !~ excl {s+=$2} END {printf "%.0f", s}' "${CHROM_SIZES}")
    log "GENOME_SIZE=auto -> ${GSIZE} bp (sum of chrom.sizes)"
else
    GSIZE="${GENOME_SIZE}"
fi
is_number "${GSIZE}" || die "Genome size '${GSIZE}' is not a number"

# ---------------------------------------------------------------------------
# Helper: clean_peaks IN OUT — sort, clip to chromosome ends, drop blacklist.
# ---------------------------------------------------------------------------
clean_peaks() {
    local in="$1" out="$2"
    # Clip coordinates to [0, chrom length]; drop any zero-width result.
    awk -F'\t' -v OFS='\t' 'NR==FNR {len[$1]=$2; next}
        ($1 in len) { if ($2<0) $2=0; if ($3>len[$1]) $3=len[$1]; if ($3>$2) print }' \
        "${CHROM_SIZES}" "${in}" | sort -k1,1 -k2,2n > "${TMP}/clean.tmp"
    if [[ -n "${BLACKLIST_BED}" ]]; then
        require_file "${BLACKLIST_BED}" "blacklist BED"
        bedtools intersect -v -a "${TMP}/clean.tmp" -b "${BLACKLIST_BED}" > "${out}"
        log "  blacklist removed $(( $(count_lines "${TMP}/clean.tmp") - $(count_lines "${out}") )) peaks from $(basename "${out}")"
    else
        mv "${TMP}/clean.tmp" "${out}"
    fi
}

# ---------------------------------------------------------------------------
# Helper: peak_qc NAME BED — one QC line: caller, n, widths, bp, FRiP.
# ---------------------------------------------------------------------------
QC_OUT="${QC_DIR}/peaks/${T_ID}.peak_qc.tsv"
printf "sample_id\ttarget\treplicate\tcontrol_id\tcaller\tn_peaks\tmedian_width\tmin_width\tmax_width\ttotal_bp\tpct_genome\tfragments_in_peaks\tfrip\n" > "${QC_OUT}"
peak_qc() {
    local name="$1" bed="$2"
    local n; n=$(count_lines "${bed}")
    if (( n == 0 )); then
        warn "  ${name}: 0 peaks"
        printf "%s\t%s\t%s\t%s\t%s\t0\tNA\tNA\tNA\t0\t0\t0\t0\n" "${T_ID}" "${T_TARGET}" "${T_REP}" "${T_CTRL}" "${name}" >> "${QC_OUT}"
        return
    fi
    # Width statistics (sorted widths -> median by position).
    local stats; stats=$(awk -F'\t' '{print $3-$2}' "${bed}" | sort -n | awk '
        {w[NR]=$1} END {
          med = (NR%2) ? w[(NR+1)/2] : (w[NR/2]+w[NR/2+1])/2
          printf "%s\t%s\t%s", med, w[1], w[NR] }')
    # Merge overlaps before computing bp covered so nothing is double-counted.
    local merged_bp; merged_bp=$(bedtools merge -i "${bed}" | awk '{s+=$3-$2} END {printf "%.0f", s}')
    local pct; pct=$(awk -v b="${merged_bp}" -v g="${GSIZE}" 'BEGIN {printf "%.4f", 100*b/g}')
    # FRiP: target fragments overlapping >=1 bp of any peak / all target fragments.
    local in_peaks; in_peaks=$(bedtools intersect -u -sorted -a "${T_FRAG}" -b <(cut -f1-3 "${bed}") | wc -l)
    local frip; frip=$(awk -v a="${in_peaks}" -v b="${T_NFRAG}" 'BEGIN {printf "%.4f", a/b}')
    log "  ${name}: ${n} peaks | width median/min/max = $(echo "${stats}" | tr '\t' '/') bp | merged ${merged_bp} bp = ${pct}% of genome | FRiP = ${frip}"
    # Sanity assertions: FRiP is a fraction; peak bp cannot exceed the genome.
    awk -v f="${frip}" 'BEGIN {exit !(f>=0 && f<=1)}' || die "FRiP out of [0,1] for ${name}"
    awk -v p="${pct}" 'BEGIN {exit !(p<=100)}' || die "Peaks cover >100% of genome for ${name}"
    # Rule-of-thumb flags (not failures): very low FRiP = weak enrichment;
    # peaks covering a large share of the genome = threshold too permissive.
    awk -v f="${frip}" 'BEGIN {exit !(f<0.05)}' && warn "  ${name}: FRiP < 0.05 suggests weak enrichment or a poor antibody."
    awk -v p="${pct}" 'BEGIN {exit !(p>20)}'   && warn "  ${name}: peaks cover >20% of the genome; check the threshold / IgG."
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${T_ID}" "${T_TARGET}" "${T_REP}" "${T_CTRL}" "${name}" \
        "${n}" "${stats}" "${merged_bp}" "${pct}" "${in_peaks}" "${frip}" >> "${QC_OUT}"
    # Structural check: the row just written must have as many columns as the header.
    awk -F'\t' 'NR==1 {h=NF} END {exit !(NF==h)}' "${QC_OUT}" || die "QC row column count mismatch for ${name} (bug)"
}

# ---------------------------------------------------------------------------
# 2a. SEACR (stringent + relaxed)
# ---------------------------------------------------------------------------
checkpoint "2a SEACR (${T_ID})"
# SEACR writes temporary files into the working directory, so run it in TMP.
if [[ "${HAS_CONTROL}" == "yes" ]]; then SEACR_CTRL="${C_BG}"; MODE_NORM="${SEACR_NORM}"
else SEACR_CTRL="${SEACR_TOP_FRACTION}"; MODE_NORM="non"; fi

for mode in stringent relaxed; do
    log "SEACR ${mode}: bash $(basename "${SEACR}") ${T_BG} ${SEACR_CTRL} ${MODE_NORM} ${mode} ${T_ID}"
    ( cd "${TMP}" && bash "${SEACR}" "${T_BG}" "${SEACR_CTRL}" "${MODE_NORM}" "${mode}" "${TMP}/${T_ID}_seacr" ) \
        > "${TMP}/seacr_${mode}.log" 2>&1 || { cat "${TMP}/seacr_${mode}.log" >&2; die "SEACR ${mode} failed"; }
    RAW_OUT="${TMP}/${T_ID}_seacr.${mode}.bed"
    [[ -e "${RAW_OUT}" ]] || { cat "${TMP}/seacr_${mode}.log" >&2; die "SEACR produced no ${mode} output"; }
    # SEACR columns: chr start end total_signal max_signal max_signal_region
    clean_peaks "${RAW_OUT}" "${SEACR_DIR}/${T_ID}.seacr.${mode}.bed"
    peak_qc "seacr_${mode}" "${SEACR_DIR}/${T_ID}.seacr.${mode}.bed"
    peaks_to_bigbed "${SEACR_DIR}/${T_ID}.seacr.${mode}.bed" "${BIGBED_DIR}/${T_ID}.seacr.${mode}.bb" 4 "${T_ID}_seacr_${mode}"
done
# Relaxed should be a superset-ish of stringent: it must not have fewer peaks bp.
S_BP=$(awk '{s+=$3-$2} END {print s+0}' "${SEACR_DIR}/${T_ID}.seacr.stringent.bed")
R_BP=$(awk '{s+=$3-$2} END {print s+0}' "${SEACR_DIR}/${T_ID}.seacr.relaxed.bed")
(( R_BP >= S_BP )) || warn "SEACR relaxed covers fewer bp (${R_BP}) than stringent (${S_BP}); unusual, inspect the data."

# ---------------------------------------------------------------------------
# 2b. MACS3 (cross-check)
# ---------------------------------------------------------------------------
checkpoint "2b MACS3 (${T_ID})"
# -f BEDPE: MACS3 reads our 3-column fragment BED as paired-end fragments,
# so MACS3 sees exactly the same filtered fragments as SEACR.
# --keep-dup all: duplicates were already handled in step 1.
MACS_ARGS=( -t "${T_FRAG}" -f BEDPE -g "${GSIZE}" --keep-dup all --outdir "${MACS_DIR}" )
[[ "${HAS_CONTROL}" == "yes" ]] && MACS_ARGS+=( -c "${C_FRAG}" )

log "MACS3 narrow: q < ${MACS_QVALUE}"
macs3 callpeak "${MACS_ARGS[@]}" -n "${T_ID}" -q "${MACS_QVALUE}" 2> "${MACS_DIR}/${T_ID}.macs3_narrow.log" \
    || { tail -20 "${MACS_DIR}/${T_ID}.macs3_narrow.log" >&2; die "MACS3 narrow failed"; }
# MACS3 may write no file if nothing passes the cut-off; treat as 0 peaks.
[[ -e "${MACS_DIR}/${T_ID}_peaks.narrowPeak" ]] || touch "${MACS_DIR}/${T_ID}_peaks.narrowPeak"
clean_peaks "${MACS_DIR}/${T_ID}_peaks.narrowPeak" "${MACS_DIR}/${T_ID}.macs3.narrow.bed"
peak_qc "macs3_narrow" "${MACS_DIR}/${T_ID}.macs3.narrow.bed"
peaks_to_bigbed "${MACS_DIR}/${T_ID}.macs3.narrow.bed" "${BIGBED_DIR}/${T_ID}.macs3.narrow.bb" 5 "${T_ID}_macs3_narrow"

if [[ "${MACS_BROAD}" == "yes" ]]; then
    log "MACS3 broad: q < ${MACS_QVALUE}, broad cutoff ${MACS_BROAD_CUTOFF}"
    macs3 callpeak "${MACS_ARGS[@]}" -n "${T_ID}_broad" -q "${MACS_QVALUE}" --broad --broad-cutoff "${MACS_BROAD_CUTOFF}" \
        2> "${MACS_DIR}/${T_ID}.macs3_broad.log" \
        || { tail -20 "${MACS_DIR}/${T_ID}.macs3_broad.log" >&2; die "MACS3 broad failed"; }
    [[ -e "${MACS_DIR}/${T_ID}_broad_peaks.broadPeak" ]] || touch "${MACS_DIR}/${T_ID}_broad_peaks.broadPeak"
    clean_peaks "${MACS_DIR}/${T_ID}_broad_peaks.broadPeak" "${MACS_DIR}/${T_ID}.macs3.broad.bed"
    peak_qc "macs3_broad" "${MACS_DIR}/${T_ID}.macs3.broad.bed"
    peaks_to_bigbed "${MACS_DIR}/${T_ID}.macs3.broad.bed" "${BIGBED_DIR}/${T_ID}.macs3.broad.bb" 5 "${T_ID}_macs3_broad"
fi

# ---------------------------------------------------------------------------
# 2c. Caller agreement: how many SEACR stringent peaks overlap MACS3 peaks?
# ---------------------------------------------------------------------------
checkpoint "2c SEACR vs MACS3 agreement (${T_ID})"
AGREE_OUT="${QC_DIR}/peaks/${T_ID}.caller_overlap.tsv"
printf "sample_id\tset_a\tset_b\tn_a\tn_a_overlapping_b\tfrac_a_overlapping_b\n" > "${AGREE_OUT}"
compare_sets() {
    local a_name="$1" a="$2" b_name="$3" b="$4"
    local na; na=$(count_lines "$a")
    local nb_ov=0
    if (( na > 0 )) && [[ -s "$b" ]]; then
        nb_ov=$(bedtools intersect -u -a <(cut -f1-3 "$a") -b <(cut -f1-3 "$b") | wc -l)
    fi
    local frac; frac=$(awk -v o="${nb_ov}" -v n="${na}" 'BEGIN {if (n>0) printf "%.4f", o/n; else print "NA"}')
    log "  ${a_name} peaks overlapping ${b_name}: ${nb_ov}/${na} (${frac})"
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "${T_ID}" "${a_name}" "${b_name}" "${na}" "${nb_ov}" "${frac}" >> "${AGREE_OUT}"
}
compare_sets seacr_stringent "${SEACR_DIR}/${T_ID}.seacr.stringent.bed" macs3_narrow "${MACS_DIR}/${T_ID}.macs3.narrow.bed"
compare_sets macs3_narrow    "${MACS_DIR}/${T_ID}.macs3.narrow.bed"    seacr_stringent "${SEACR_DIR}/${T_ID}.seacr.stringent.bed"
if [[ "${MACS_BROAD}" == "yes" ]]; then
    compare_sets seacr_relaxed "${SEACR_DIR}/${T_ID}.seacr.relaxed.bed" macs3_broad "${MACS_DIR}/${T_ID}.macs3.broad.bed"
fi

checkpoint "2 done (${T_ID})"
column -t "${QC_OUT}" >&2 2>/dev/null || cat "${QC_OUT}" >&2
log "Step 2 finished for ${T_ID}"
