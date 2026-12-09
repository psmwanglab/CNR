#!/usr/bin/env bash
#SBATCH --job-name=cnr_prep
#SBATCH -A ACF-UTK0146
#SBATCH -p condo-jwang166
#SBATCH -q condo
#SBATCH -o /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_prep_%A_%a.out
#SBATCH -e /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error/cnr_prep_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
# -A/-p/-q above are used when you sbatch a step by hand; the launcher passes
# the values from config.sh instead (those win). Logs: the launcher sets --output/--error into LOG_DIR (config.sh).
# =============================================================================
# STEP 1 — BAM -> filtered fragment BED -> bedgraph  (one array task per sample)
# =============================================================================
# Runs for EVERY row in the sample sheet (targets AND IgG controls), because
# peak calling in step 2 needs the control bedgraphs too.
#
# What it does for one sample:
#   1a. Validate the BAM (exists, readable, paired-end) and record flagstat.
#   1b. Keep properly paired, primary, mapped reads; name-sort so mates are
#       adjacent; convert pairs to fragments with bedtools bamtobed -bedpe.
#   1c. Filter fragments: same chromosome, MAPQ >= MIN_MAPQ (both mates),
#       length within [MIN_FRAG_LEN, MAX_FRAG_LEN], chromosome not excluded.
#   1d. Count spike-in fragments (if NORMALIZATION=spikein) -> scale factor.
#   1e. Build bedgraphs: raw (always), spike-in scaled (if requested), and
#       CPM (for genome browser viewing only).
#   1f. Write a one-line QC table + fragment length histogram.
#
# Usage (normally via submit_peak_calling.sh):
#   sbatch --array=1-N 01_prep_fragments.sh /path/to/config.sh
#   bash 01_prep_fragments.sh /path/to/config.sh 3      # run row 3 interactively
# =============================================================================
set -euo pipefail
# Match threaded libraries to the CPUs SLURM gave us (silences the cluster's
# OMP_NUM_THREADS warning and avoids oversubscribing the node).
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

# ---------------------------------------------------------------------------
# 0. Load config + helpers and work out which sample this task handles
# ---------------------------------------------------------------------------
CONFIG="${1:?Usage: $0 config.sh [row_index]}"
# shellcheck disable=SC1090
source "${CONFIG}"
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/lib_common.sh"

# Row index: SLURM array task ID, or the 2nd argument when run by hand.
ROW_INDEX="${2:-${SLURM_ARRAY_TASK_ID:-}}"
[[ -n "${ROW_INDEX}" ]] || die "No row index: submit as an array job or pass it as argument 2."

activate_env
for tool in samtools bedtools awk sort; do require_tool "$tool"; done
setup_dirs

ROW="$(sheet_row_by_index "${ROW_INDEX}")"
[[ -n "${ROW}" ]] || die "Sample sheet has no data row number ${ROW_INDEX}"
parse_row "${ROW}"
log "Task ${ROW_INDEX}: sample=${SAMPLE_ID} target=${TARGET} rep=${REPLICATE}"
log "BAM: ${BAM}"

# Scratch space: node-local if SLURM provides it, else inside OUTDIR.
TMP="${TMPDIR:-${OUTDIR}/tmp}/cnr_${SAMPLE_ID}_$$"
mkdir -p "${TMP}"
trap 'rm -rf "${TMP}"' EXIT   # always clean up, even on failure

# Output file names for this sample
FRAG_BED="${FRAG_DIR}/${SAMPLE_ID}.fragments.bed"
FRAG_HIST="${QC_DIR}/prep/${SAMPLE_ID}.fragment_lengths.tsv"
BG_RAW="${BG_DIR}/${SAMPLE_ID}.raw.bedgraph"
BG_SPIKE="${BG_DIR}/${SAMPLE_ID}.spikein.bedgraph"
BG_CPM="${BG_DIR}/${SAMPLE_ID}.cpm.bedgraph"
QC_ROW="${QC_DIR}/prep/${SAMPLE_ID}.prep_qc.tsv"
FLAGSTAT="${QC_DIR}/prep/${SAMPLE_ID}.flagstat.txt"

# ---------------------------------------------------------------------------
# 1a. Validate the input BAM
# ---------------------------------------------------------------------------
checkpoint "1a input BAM (${SAMPLE_ID})"
require_file "${BAM}" "BAM"
require_file "${CHROM_SIZES}" "chrom.sizes"
# quickcheck catches truncated / corrupted BAMs (e.g. an interrupted copy).
samtools quickcheck "${BAM}" || die "samtools quickcheck failed: ${BAM} looks truncated or corrupt"

samtools flagstat -@ "${THREADS}" "${BAM}" > "${FLAGSTAT}"
cat "${FLAGSTAT}" >&2

# Pull headline numbers out of flagstat for sanity checks.
TOTAL_READS=$(awk 'NR==1 {print $1}' "${FLAGSTAT}")
PAIRED_READS=$(awk '/paired in sequencing/ {print $1}' "${FLAGSTAT}")
PROPER_READS=$(awk '/properly paired/ {print $1}' "${FLAGSTAT}")
DUP_READS=$(awk '/duplicates/ {print $1; exit}' "${FLAGSTAT}")
log "Total reads: ${TOTAL_READS} | paired: ${PAIRED_READS} | properly paired: ${PROPER_READS} | flagged duplicates: ${DUP_READS}"

# The whole pipeline relies on paired-end fragments; stop early if not.
(( TOTAL_READS > 0 ))  || die "BAM has zero reads"
(( PAIRED_READS > 0 )) || die "BAM has no paired reads. This pipeline expects paired-end CUT&RUN data."
(( PROPER_READS > 0 )) || die "BAM has no properly paired reads (check aligner settings)."

# Chromosome names in the BAM must match chrom.sizes, or genomecov will fail
# or silently drop data. Check that every BAM contig is in chrom.sizes.
samtools view -H "${BAM}" | awk -F'\t' '$1=="@SQ" {sub("SN:","",$2); print $2}' | sort -u > "${TMP}/bam_chroms.txt"
cut -f1 "${CHROM_SIZES}" | sort -u > "${TMP}/size_chroms.txt"
MISSING_CHROMS=$(comm -23 "${TMP}/bam_chroms.txt" "${TMP}/size_chroms.txt" | wc -l)
if (( MISSING_CHROMS > 0 )); then
    warn "${MISSING_CHROMS} BAM contigs are not in ${CHROM_SIZES}, e.g.: $(comm -23 "${TMP}/bam_chroms.txt" "${TMP}/size_chroms.txt" | head -3 | tr '\n' ' ')"
    warn "Fragments on those contigs will be dropped. Make sure this is the right chrom.sizes file."
fi
DUP_RATE=$(awk -v d="${DUP_READS}" -v t="${TOTAL_READS}" 'BEGIN {printf "%.4f", d/t}')
log "Flagged duplicate rate: ${DUP_RATE} (0 is expected if duplicates were already removed)"

# ---------------------------------------------------------------------------
# 1b. Proper pairs -> name-sorted BAM -> BEDPE
# ---------------------------------------------------------------------------
checkpoint "1b BAM -> BEDPE (${SAMPLE_ID})"
# SAM flags:
#   -f 0x2   keep properly paired reads only
#   -F 0x904 drop unmapped (0x4), secondary (0x100), supplementary (0x800)
#   +0x400   also drop PCR duplicates unless KEEP_DUPLICATES=yes
EXCLUDE_FLAGS=$(( 0x904 ))
[[ "${KEEP_DUPLICATES}" == "yes" ]] || EXCLUDE_FLAGS=$(( EXCLUDE_FLAGS | 0x400 ))
log "samtools view filter: -f 0x2 -F ${EXCLUDE_FLAGS}"

# MAPQ is NOT filtered here on purpose: filtering single reads can orphan
# their mate, which breaks bamtobed -bedpe. Instead we filter on the BEDPE
# score column (= the lower MAPQ of the two mates) in step 1c.
samtools view -u -f 0x2 -F "${EXCLUDE_FLAGS}" "${BAM}" \
  | samtools sort -n -@ "${THREADS}" -m 2G -T "${TMP}/nsort" -o "${TMP}/namesorted.bam" -
bedtools bamtobed -bedpe -i "${TMP}/namesorted.bam" > "${TMP}/pairs.bedpe" 2> "${TMP}/bamtobed.warn"
# bamtobed warns about any read whose mate is missing; report how many.
N_WARN=$(count_lines "${TMP}/bamtobed.warn")
(( N_WARN == 0 )) || warn "bedtools bamtobed reported ${N_WARN} warning lines (unpaired mates). First: $(head -1 "${TMP}/bamtobed.warn")"
N_PAIRS=$(count_lines "${TMP}/pairs.bedpe")
log "Read pairs converted to BEDPE: ${N_PAIRS}"
(( N_PAIRS > 0 )) || die "No read pairs survived flag filtering"
# Expect roughly PROPER_READS/2 pairs (fewer if duplicates were dropped).
log "Pairs / (properly paired reads / 2) = $(awk -v p="${N_PAIRS}" -v r="${PROPER_READS}" 'BEGIN {printf "%.3f", p/(r/2)}')  (expect <= 1)"

# ---------------------------------------------------------------------------
# 1c. BEDPE -> filtered fragment BED (chrom, start, end)
# ---------------------------------------------------------------------------
checkpoint "1c fragment filtering (${SAMPLE_ID})"
# BEDPE columns: 1 chr1 2 start1 3 end1 4 chr2 5 start2 6 end2 7 name 8 score(min MAPQ) ...
# A fragment spans from the leftmost mate start to the rightmost mate end.
# The awk script also tallies why fragments were removed, for the log.
awk -v OFS='\t' -v minq="${MIN_MAPQ}" -v minl="${MIN_FRAG_LEN}" -v maxl="${MAX_FRAG_LEN}" \
    -v excl="${EXCLUDE_CHROM_REGEX}" -v stats="${TMP}/filter_stats.txt" '
  {
    if ($1 != $4)                     { n_diffchr++; next }
    if ($8 < minq)                    { n_mapq++;    next }
    s = ($2 < $5) ? $2 : $5
    e = ($3 > $6) ? $3 : $6
    len = e - s
    if (len < minl || len > maxl)     { n_len++;     next }
    if (excl != "" && $1 ~ excl)      { n_chr++;     next }
    n_keep++
    print $1, s, e
  }
  END {
    printf "different_chrom\t%d\nlow_mapq\t%d\nlength_out_of_range\t%d\nexcluded_chrom\t%d\nkept\t%d\n", \
      n_diffchr, n_mapq, n_len, n_chr, n_keep > stats
  }' "${TMP}/pairs.bedpe" \
  | sort -k1,1 -k2,2n -k3,3n -S 4G -T "${TMP}" > "${FRAG_BED}"

log "Fragment filter summary:"; sed 's/^/    /' "${TMP}/filter_stats.txt" >&2
N_FRAGS=$(count_lines "${FRAG_BED}")
FRAC_KEPT=$(awk -v k="${N_FRAGS}" -v p="${N_PAIRS}" 'BEGIN {printf "%.4f", k/p}')
log "Fragments kept: ${N_FRAGS} (${FRAC_KEPT} of pairs)"
(( N_FRAGS > 0 )) || die "No fragments left after filtering. Check MIN_MAPQ / fragment length / EXCLUDE_CHROM_REGEX."
# Very low depth makes peak calls unreliable; warn but continue.
(( N_FRAGS >= 1000000 )) || warn "Only ${N_FRAGS} fragments (<1M). Peak calls may be sparse; many CUT&RUN guides suggest >=3-5M."

# Sanity: every fragment must lie inside its chromosome according to chrom.sizes.
OUT_OF_BOUNDS=$(awk -F'\t' 'NR==FNR {len[$1]=$2; next} !($1 in len) || $3 > len[$1] || $2 < 0' \
                "${CHROM_SIZES}" "${FRAG_BED}" | wc -l)
(( OUT_OF_BOUNDS == 0 )) || die "${OUT_OF_BOUNDS} fragments fall outside chrom.sizes. Wrong chrom.sizes for this BAM?"

# Fragment length histogram (length<TAB>count) for the QC plot. CUT&RUN often
# shows a ~150 bp mononucleosome peak and smaller sub-nucleosomal fragments.
awk -F'\t' '{c[$3-$2]++} END {for (l in c) print l"\t"c[l]}' "${FRAG_BED}" | sort -k1,1n > "${FRAG_HIST}"
MEDIAN_LEN=$(awk -F'\t' -v n="${N_FRAGS}" '{cum+=$2; if (cum >= n/2) {print $1; exit}}' "${FRAG_HIST}")
log "Median fragment length: ${MEDIAN_LEN} bp"

# ---------------------------------------------------------------------------
# 1d. Spike-in fragments and scale factor
# ---------------------------------------------------------------------------
checkpoint "1d normalization (${SAMPLE_ID})"
SPIKE_FRAGS="NA"
SCALE="NA"
if [[ "${NORMALIZATION}" == "spikein" ]]; then
    if is_na "${SPIKEIN}"; then
        die "NORMALIZATION=spikein but sample ${SAMPLE_ID} has no spike-in value in the sample sheet"
    elif is_number "${SPIKEIN}"; then
        # A pre-computed number of E. coli fragments (read pairs).
        SPIKE_FRAGS="${SPIKEIN%.*}"
        log "Spike-in fragments taken from sample sheet: ${SPIKE_FRAGS}"
    else
        # A BAM of reads aligned to E. coli: count properly paired, primary,
        # mapped first-in-pair reads (0x40) = one per fragment.
        require_file "${SPIKEIN}" "spike-in BAM"
        SPIKE_FRAGS=$(samtools view -c -f 0x42 -F "${EXCLUDE_FLAGS}" -q "${MIN_MAPQ}" "${SPIKEIN}")
        log "Spike-in fragments counted from ${SPIKEIN}: ${SPIKE_FRAGS}"
    fi
    (( SPIKE_FRAGS > 0 )) || die "Spike-in fragment count is 0 for ${SAMPLE_ID}; cannot scale."
    (( SPIKE_FRAGS >= 1000 )) || warn "Only ${SPIKE_FRAGS} spike-in fragments; the scale factor will be noisy."
    SCALE=$(awk -v c="${SPIKEIN_CONSTANT}" -v s="${SPIKE_FRAGS}" 'BEGIN {printf "%.6f", c/s}')
    log "Spike-in scale factor = ${SPIKEIN_CONSTANT} / ${SPIKE_FRAGS} = ${SCALE}"
    log "Spike-in fragments as % of target fragments: $(awk -v s="${SPIKE_FRAGS}" -v n="${N_FRAGS}" 'BEGIN {printf "%.3f", 100*s/n}')%"
else
    log "NORMALIZATION=${NORMALIZATION}: no spike-in scaling (SEACR will use 'norm')."
fi
CPM_SCALE=$(awk -v n="${N_FRAGS}" 'BEGIN {printf "%.8f", 1e6/n}')

# ---------------------------------------------------------------------------
# 1e. Bedgraphs
# ---------------------------------------------------------------------------
checkpoint "1e bedgraphs (${SAMPLE_ID})"
# genomecov -bg reports only non-zero intervals, which is what SEACR expects.
bedtools genomecov -bg -i "${FRAG_BED}" -g "${CHROM_SIZES}" > "${BG_RAW}"
if [[ "${NORMALIZATION}" == "spikein" ]]; then
    bedtools genomecov -bg -scale "${SCALE}" -i "${FRAG_BED}" -g "${CHROM_SIZES}" > "${BG_SPIKE}"
fi
# CPM track is for IGV/browser viewing only; peak calling never uses it.
bedtools genomecov -bg -scale "${CPM_SCALE}" -i "${FRAG_BED}" -g "${CHROM_SIZES}" > "${BG_CPM}"

N_BG=$(count_lines "${BG_RAW}")
# Sum of (interval width * depth) in the raw bedgraph must equal total fragment bp.
BG_BP=$(awk -F'\t' '{s+=($3-$2)*$4} END {printf "%.0f", s}' "${BG_RAW}")
FRAG_BP=$(awk -F'\t' '{s+=$3-$2} END {printf "%.0f", s}' "${FRAG_BED}")
log "Raw bedgraph intervals: ${N_BG}; covered bp*depth = ${BG_BP}; fragment bp = ${FRAG_BP}"
[[ "${BG_BP}" == "${FRAG_BP}" ]] || die "Bedgraph signal (${BG_BP}) != fragment bp (${FRAG_BP}): genomecov dropped data"
# No zero-signal lines should be present.
ZERO_LINES=$(awk -F'\t' '$4<=0' "${BG_RAW}" | wc -l)
(( ZERO_LINES == 0 )) || die "Raw bedgraph has ${ZERO_LINES} zero/negative lines"

# Optional bigWig for the browser if UCSC tool is installed.
if command -v bedGraphToBigWig >/dev/null 2>&1; then
    bedGraphToBigWig "${BG_CPM}" "${CHROM_SIZES}" "${BG_DIR}/${SAMPLE_ID}.cpm.bw"
    log "Wrote ${BG_DIR}/${SAMPLE_ID}.cpm.bw"
fi

# ---------------------------------------------------------------------------
# 1f. Per-sample QC row (collected by step 3)
# ---------------------------------------------------------------------------
checkpoint "1f QC summary (${SAMPLE_ID})"
{
  printf "sample_id\ttarget\treplicate\ttotal_reads\tproperly_paired_reads\tflagged_dup_rate\tpairs\tfragments_kept\tfrac_pairs_kept\tmedian_frag_len\tspikein_fragments\tscale_factor\n"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "${SAMPLE_ID}" "${TARGET}" "${REPLICATE}" "${TOTAL_READS}" "${PROPER_READS}" "${DUP_RATE}" \
    "${N_PAIRS}" "${N_FRAGS}" "${FRAC_KEPT}" "${MEDIAN_LEN}" "${SPIKE_FRAGS}" "${SCALE}"
} > "${QC_ROW}"
column -t "${QC_ROW}" >&2 2>/dev/null || cat "${QC_ROW}" >&2
log "Step 1 finished for ${SAMPLE_ID}"
