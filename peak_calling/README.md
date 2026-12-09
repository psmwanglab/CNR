# CUT&RUN peak calling (SLURM)

Peak calling for paired-end CUT&RUN (Ascaris, O. tipulae) starting from aligned,
deduplicated BAMs. SEACR is the primary caller; MACS3 is a cross-check.
Optional E. coli spike-in scaling.

## Files

| File | What it does |
|---|---|
| `config.sh` | All settings. Copy once per organism (`config.ascaris.sh`, `config.otipulae.sh`). |
| `samplesheet.example.tsv` | Sample sheet format (6 tab-separated columns). |
| `submit_peak_calling.sh` | Run on the login node. Validates config + sample sheet, then submits steps 1→2→3 with dependencies. |
| `01_prep_fragments.sh` | Array over all samples: BAM → filtered fragments → raw / spike-in / CPM bedgraphs. |
| `02_call_peaks.sh` | Array over target samples: SEACR stringent + relaxed, MACS3 narrow (+ broad), FRiP, caller overlap. |
| `04_peaks_to_bigbed.sh` | Optional: converts every peak BED in OUTDIR to bigBed (step 2 already does this for new runs). |
| `03_summarize_qc.sh` | Merges QC tables, checks every task produced output, draws figures. |
| `plot_peak_qc.py` | Fragment length, peak count and FRiP figures (Arial, PDF + PNG). |
| `lib_common.sh` | Shared helpers (logging, checks, sample sheet parsing). |
| `environment.yml` | Conda env (`conda env create -f environment.yml`). |

## Quick start (on the cluster)

Run the steps **one at a time**: submit a step, wait until `squeue -u $USER` no
longer lists it, check its log, then submit the next. Each step refuses to
start if the previous step's output files are missing.

```bash
cd /nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/script/peak_calling
# uses the 'project' conda env (CONDA_ENV in config.sh); the launcher reports any missing tool
cp config.sh config.ascaris.sh                 # edit paths, genome, normalization

bash submit_peak_calling.sh config.ascaris.sh --step 1 --dry-run   # checks only
bash submit_peak_calling.sh config.ascaris.sh --step 1   # BAM -> fragments + bedgraphs
bash submit_peak_calling.sh config.ascaris.sh --step 2   # SEACR + MACS3 peaks
bash submit_peak_calling.sh config.ascaris.sh --step 3   # QC tables + figures
bash submit_peak_calling.sh config.ascaris.sh --step 4   # optional: (re)make peak bigBeds
```
After each submission the script prints the log file name and the exact
command for the next step. A step finished cleanly when its `.err` log ends
with `Step N finished`. `--all` submits the three steps chained with SLURM
dependencies instead; if step 1 fails, the later jobs then wait forever as
`DependencyNeverSatisfied` and must be removed with `scancel`.

## Single sample (no sample sheet)

Give the same `--bam/--control/--name` options at every step:
```bash
bash submit_peak_calling.sh config.ascaris.sh --step 1 \
    --bam /path/S1.dedup.bam --control /path/IgG.dedup.bam --name S1 --target H3K9me3
# ...then the same command with --step 2, then --step 3
```
* `--control` is optional (without it SEACR keeps the top 1% of regions and MACS3 runs without control).
* `--name` defaults to the BAM file name; `--target` is only a label for reports.
* With `NORMALIZATION="spikein"` also give `--spikein` and `--control-spikein` (E. coli fragment count or E. coli BAM).
* The launcher writes the one- or two-row sheet itself into `OUTDIR/samplesheet_single_<name>.tsv`; you never edit it. `SAMPLE_SHEET` in the config is ignored in this mode.
* `--dry-run` only runs the checks; `--local` runs the step in your current shell (inside `srun --pty bash`, not on the login node).

## Sample sheet

```
sample_id  target  replicate  bam  control_id  spikein
```
* Control rows: `target` = `IgG` (set by `IGG_LABEL`), `control_id` = `NA`.
* `control_id`: the `sample_id` of the matching IgG row, or `NA` (SEACR then keeps the top 1% of regions).
* `spikein`: E. coli fragment count, a path to an E. coli BAM, or `NA` (only allowed when `NORMALIZATION="none"`).

## Outputs (`OUTDIR/`)

```
01_fragments/   <id>.fragments.bed          filtered fragments (chr, start, end)
02_bedgraph/    <id>.raw|spikein|cpm.bedgraph (+ .cpm.bw if bedGraphToBigWig is installed)
03_peaks/seacr/ <id>.seacr.stringent.bed, <id>.seacr.relaxed.bed
03_peaks/macs3/ <id>.macs3.narrow.bed, <id>.macs3.broad.bed (+ raw MACS3 output)
03_peaks/bigbed/ <id>.seacr.stringent.bb ... <id>.macs3.broad.bb   (BED5 bigBed for IGV/UCSC;
                score = caller signal scaled 0-1000, 1000 = strongest peak in that file)
04_qc/          summary_prep.tsv, summary_peaks.tsv, summary_caller_overlap.tsv, figures/
```

SLURM logs (one `.out`/`.err` per task) go to `LOG_DIR` in the config,
by default `/nfs/home/pmaharj1/UTK0146/Prabal/Projects/CNR/error`.
`grep CHECKPOINT <LOG_DIR>/*.err` shows every validation step.

## Key design choices

* **Fragments, not reads.** Pairs are converted to fragments once (step 1) and both callers use the same fragment file, so differences between SEACR and MACS3 reflect the algorithms, not the filtering.
* **MAPQ on the pair.** MAPQ is filtered on the lower MAPQ of the two mates after pairing, so no mate is orphaned. Lower `MIN_MAPQ` if repeat-rich (e.g. eliminated) regions matter.
* **Normalization.** `spikein`: bedgraphs scaled by `SPIKEIN_CONSTANT / E. coli fragments`, SEACR run with `non`. `none`: raw bedgraphs, SEACR run with `norm` (SEACR scales IgG to target).
