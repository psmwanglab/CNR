#!/usr/bin/env bash
#SBATCH --job-name=cnr_bigbed
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_bigbed_%j.out
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_bigbed_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
# =============================================================================
# STEP 4 (optional) — convert ALL existing peak files in OUTDIR to bigBed
# =============================================================================
# Step 2 already writes bigBeds for new runs. Use this to (re)make them for
# peaks called before bigBed support existed, or after changing CHROM_SIZES.
#
# Input : OUTDIR/03_peaks/seacr/*.seacr.{stringent,relaxed}.bed
#         OUTDIR/03_peaks/macs3/*.macs3.{narrow,broad}.bed
# Output: OUTDIR/03_peaks/bigbed/<same name>.bb   (BED5, score scaled 0-1000)
#
# Usage:  bash 04_peaks_to_bigbed.sh config.sh        (seconds; fine on login node)
#         sbatch 04_peaks_to_bigbed.sh config.sh
#         bash submit_peak_calling.sh config.sh --step 4
# =============================================================================
set -euo pipefail
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
CONFIG="${1:?Usage: $0 config.sh}"
# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"
activate_env
require_tool bedToBigBed
setup_dirs
require_file "${CHROM_SIZES}" "chrom.sizes"

checkpoint "4 find peak files in ${OUTDIR}/03_peaks"
shopt -s nullglob
SEACR_FILES=( "${SEACR_DIR}"/*.seacr.stringent.bed "${SEACR_DIR}"/*.seacr.relaxed.bed )
MACS_FILES=( "${MACS_DIR}"/*.macs3.narrow.bed "${MACS_DIR}"/*.macs3.broad.bed )
log "Found ${#SEACR_FILES[@]} SEACR and ${#MACS_FILES[@]} MACS3 peak files"
(( ${#SEACR_FILES[@]} + ${#MACS_FILES[@]} > 0 )) || die "No peak files found. Has step 2 run with this OUTDIR?"

checkpoint "4 convert to bigBed"
N_DONE=0
for f in "${SEACR_FILES[@]}"; do
    b="$(basename "$f" .bed)"                 # e.g. S1.seacr.stringent
    peaks_to_bigbed "$f" "${BIGBED_DIR}/${b}.bb" 4 "${b//./_}"; N_DONE=$((N_DONE+1))
done
for f in "${MACS_FILES[@]}"; do
    b="$(basename "$f" .bed)"                 # e.g. S1.macs3.narrow
    peaks_to_bigbed "$f" "${BIGBED_DIR}/${b}.bb" 5 "${b//./_}"; N_DONE=$((N_DONE+1))
done

checkpoint "4 summary"
N_BB=$(find "${BIGBED_DIR}" -maxdepth 1 -name '*.bb' | wc -l)
log "Processed ${N_DONE} peak files; ${N_BB} bigBed files in ${BIGBED_DIR}"
ls -lh "${BIGBED_DIR}"/*.bb >&2 || true
log "Step 4 finished"
