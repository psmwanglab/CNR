#!/usr/bin/env bash
# =============================================================================
# config.sh — EDIT THIS FILE for each organism / experiment
# =============================================================================
# Every step script sources this file, so all settings live in one place.
# Make one copy per organism, e.g.
#     cp config.sh config.ascaris.sh
#     cp config.sh config.otipulae.sh
# and pass it to the launcher:  bash submit_peak_calling.sh config.ascaris.sh
#
# ASSUMPTIONS (change the settings below if any of these are wrong)
#   1. Reads are PAIRED-END and already aligned (e.g. Bowtie2 --very-sensitive
#      --no-mixed --no-discordant), coordinate-sorted, and deduplicated or
#      duplicate-marked. The pipeline starts from those BAMs.
#   2. Each target sample has a matching IgG control from the same batch,
#      given in the sample sheet. Targets without IgG fall back to SEACR's
#      "top fraction" mode and MACS3 without control.
#   3. The BAMs contain ONLY the target genome (Ascaris or O. tipulae).
#      E. coli spike-in reads were aligned separately; their count (or BAM)
#      goes in the 'spikein' column. If you aligned to a combined reference,
#      list the E. coli contig names in EXCLUDE_CHROM_REGEX so they are
#      removed before peak calling.
#   4. For Ascaris somatic samples aligned to the germline genome, eliminated
#      regions simply have no coverage, so they will not produce peaks. That
#      is expected and is not filtered or corrected here.
# =============================================================================

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
# Folder holding these scripts (on the cluster: .../Projects/CNR/script/peak_calling)
PIPELINE_DIR="/nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/script/peak_calling"

# Tab-separated sample sheet (see samplesheet.example.tsv for the format).
SAMPLE_SHEET="/path/to/samplesheet.tsv"

# Two-column chrom.sizes file (chrom<TAB>length) for the genome the BAMs were
# aligned to. Make one with:  samtools faidx genome.fa && cut -f1,2 genome.fa.fai > genome.chrom.sizes
CHROM_SIZES="/nfs/home/pmaharj1/UTK0146/Prabal/genome/cew1/cew1genome.chrom.sizes"   # O. tipulae (CEW1)

# Where all results go. Created if missing.
OUTDIR="/nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/output"

# Where SLURM .out/.err logs go (created if missing). Every step's checkpoint
# messages and errors end up in the .err files here.
LOG_DIR="/nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error"

# Short genome label, only used in reports (e.g. "Ascaris_germline_v3", "Otipulae").
GENOME_NAME="Otipulae_cew1"

# ---------------------------------------------------------------------------
# Software environment
# ---------------------------------------------------------------------------
# Conda env with samtools, bedtools, macs3, seacr, R, python (see environment.yml).
# Leave CONDA_ENV empty if tools come from 'module load' instead.
# Can be an env NAME or a full env PATH (a path is what 'conda activate' takes
# for envs outside the default envs folder).
CONDA_ENV="/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project"
# Optional: path to conda.sh if 'conda' is not on PATH inside batch jobs,
# e.g. "$HOME/miniconda3/etc/profile.d/conda.sh"
# Default: the conda install that owns CONDA_ENV (two folders above the env).
CONDA_SH="/nfs/home/pmaharj1/software/conda_env/cutadaptenv/etc/profile.d/conda.sh"
# Python interpreter for plot_peak_qc.py (needs pandas + matplotlib).
PYTHON="/nfs/home/pmaharj1/software/conda_env/cutadaptenv/envs/project/bin/python"
# MACS3 from the cluster's module system instead of conda. Loaded only inside
# the jobs (and briefly by the launcher's tool check), never in your login
# shell, so it cannot break ssh/git there. Check the exact name with
# 'module avail macs' (e.g. "macs3" or "macs3/3.0.1"). Empty = use MACS3 from CONDA_ENV.
MACS3_MODULE="macs3/3.0.0a7"
# SEACR script name or full path (bioconda installs SEACR_1.3.sh into the env's bin/).
SEACR_SCRIPT="SEACR_1.3.sh"

# ---------------------------------------------------------------------------
# SLURM settings (passed by submit_peak_calling.sh as sbatch flags)
# ---------------------------------------------------------------------------
SLURM_ACCOUNT="ACF-UTK0146"     # allocation (check with: sacctmgr show assoc user=$USER)
SLURM_PARTITION="condo-jwang166" # lab condo partition; empty = cluster default
SLURM_QOS="condo"               # QOS that goes with the condo partition
THREADS=8             # CPUs per task for samtools sort

# ---------------------------------------------------------------------------
# Sample sheet conventions
# ---------------------------------------------------------------------------
# Value in the 'target' column that marks a control row (case-insensitive).
IGG_LABEL="IgG"

# ---------------------------------------------------------------------------
# Read / fragment filtering
# ---------------------------------------------------------------------------
# Minimum MAPQ of BOTH mates (bedtools bedpe reports the lower of the two).
# 10 removes most multi-mappers from Bowtie2; raise to 30 for stricter calls.
# NOTE: Ascaris has repeat-rich eliminated regions; a high MAPQ cut-off will
# make those regions look empty. Lower it (e.g. 0) if repeats are of interest.
MIN_MAPQ=10

# Fragment length window in bp. CUT&RUN fragments are typically 100-700 bp.
# For transcription factors / small footprints you may restrict to <=120 bp.
MIN_FRAG_LEN=0
MAX_FRAG_LEN=1000

# Keep reads flagged as PCR duplicates (0x400)?  "no" = drop them.
# If your BAMs were already deduplicated this changes nothing.
KEEP_DUPLICATES="no"

# Extended regex of chromosome names to drop before peak calling
# (mitochondrion, spike-in contigs, unplaced scaffolds...). Empty = keep all.
# Example: "^(chrM|MT|mito.*|NC_000913.*|U00096.*)$"
EXCLUDE_CHROM_REGEX=""

# Optional BED of blacklist / artefact regions to remove from final peaks. Empty = skip.
BLACKLIST_BED=""

# ---------------------------------------------------------------------------
# Normalization
# ---------------------------------------------------------------------------
# "spikein" : scale = SPIKEIN_CONSTANT / E. coli fragments (Henikoff lab
#             approach). Bedgraphs are then comparable between samples and
#             SEACR is run with "non" (no extra IgG normalization).
# "none"    : raw fragment counts; SEACR is run with "norm" so it scales
#             IgG to the target itself (the SEACR authors' recommendation
#             when no spike-in is available).
NORMALIZATION="none"
SPIKEIN_CONSTANT=10000

# ---------------------------------------------------------------------------
# Peak calling
# ---------------------------------------------------------------------------
# SEACR threshold used ONLY for targets with no IgG (control_id = NA):
# keep the top fraction of regions by total signal.
SEACR_TOP_FRACTION=0.01

# MACS3 effective genome size. "auto" = sum of chrom.sizes after removing
# EXCLUDE_CHROM_REGEX contigs (an overestimate of the mappable genome; set a
# number if you know the mappable size).
GENOME_SIZE="auto"
# MACS3 q-value cut-off.
MACS_QVALUE=0.01
# "yes" adds a MACS3 --broad run (better for broad histone marks such as
# H3K9me3/H3K27me3). Narrow peaks are always called.
MACS_BROAD="yes"
MACS_BROAD_CUTOFF=0.1
