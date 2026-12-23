# Haploid SNP analysis of *Cladocopium* C15 in *Porites lutea*

This repository documents a 12-sample resequencing workflow for a reciprocal coral transplant study. Reads are aligned competitively to a combined coral and symbiont reference. SNPs are called per sample on the symbiont contigs under a haploid model. The workflow merges those calls and conservatively reconstructs supported reference genotypes before recalculating cohort statistics.

[中文说明](README.zh-CN.md) · [Study workflow and versions](provenance/README.md) · [Source checksums](SHA256SUMS)

## Scope of the 16 December 2026 run

On the Oracle Cloud VPS the **v2 joint call** verified and skipped all 12 completed samples. It merged their SNP calls, ran stages A–C and stopped at `results/merged/merged.stageC_recounted.vcf.gz` (17,217,044 records). No downstream filter ran in that job.

| Code | Role |
|---|---|
| [joint_snp.sh](joint_snp.sh), [stream_helpers.py](stream_helpers.py), [samples.tsv](samples.tsv), [tests/](tests/) | Hardened batch v2 pipeline, embedded helper and matching standalone copy, input order and synthetic tests |
| [formal_filter_arm64/](formal_filter_arm64/) | Earlier A9 filter, retained for historical review and tests |
| [analysis/](analysis/) | Later local A/B filtering, PCA and Hudson FST, separate from the VPS run |

**Historical message.** The original shell script still calls A9 “正式过滤” and prints its command at the end of `call`. This text predates the decision to reassess filtering. The command is printed only. A9 is not the final filtering recommendation. The built-in `filter` mode is another, exploratory path.

## Verify the source without sequencing data

From the repository root on Linux, use Python 3.10 or later, Bash and GNU sort. Leave Python assertions enabled.

```bash
sha256sum -c SHA256SUMS
python3 tests/test_pipeline.py
```

The eight synthetic test groups cover shell syntax and embedded helper identity, prevention of legacy reference filling, contig ordering, evidence reconstruction, reference checks, haploid recounting, depth medians, filter verification and batch handling. They do not reproduce the biological estimates.

## How the cohort was assembled

1. Run the first six-sample pilot. JYPT12-5, JYPT12-4, JYPT12-3 and JYP-4 completed under batch v1. JYP-2 and JYP-1 completed under v2. The two versions share the same single-sample mpileup and call code.
2. Archive batch 1 to Google Drive and clear its local copies to make space. Run the v2 pilot for JHPT8-4, JHPT8-3, JHPT8-2, JHP-5, JHP-4 and JHP-2.
3. Restore batch 1 products and checkpoints before the v2 call. The log records **18:17:31–20:15:36 Beijing time (UTC+8)** on 16 December. The final call reused existing products without needing all 24 FASTQs on disk.

[Execution history and input hashes](provenance/README.md) · [Ubuntu and micromamba setup](provenance/environment.md) · [Pipeline guide](docs/original/00_优化说明与新机重跑指南.md) · [Batch processing and version differences](docs/original/01_分批处理与版本说明.md)

### Original launchers

The copies under [launchers/](launchers/) retain the VPS paths. The three run scripts source `~/c15_rerun/meta/env_tools.sh`, change to `~/c15_rerun/pipeline` and use sibling `raw`, `reference_input` and `results` directories. They do not transfer data to or from Drive.

| File | Purpose |
|---|---|
| [env_tools.sh](launchers/env_tools.sh) | Prepend `~/micromamba/envs/c15/bin` to PATH |
| [run_pilot_batch1_only.sh](launchers/run_pilot_batch1_only.sh) | First six-sample pilot |
| [run_pilot_batch2_only.sh](launchers/run_pilot_batch2_only.sh) | Second six-sample pilot |
| [run_call_12.sh](launchers/run_call_12.sh) | Final v2 call and exit status |

### Fresh v2 reconstruction

For a fresh run on a separate machine, use this repository as `~/c15_rerun/pipeline` and copy the four launcher files to `~/c15_rerun/meta/`. Check the sample sheet before running the wrappers because they set `GROUPS_CONFIRMED=YES`. Use a fresh results directory. Retain original reads separately. The script checks a 50 GiB free-space floor and cleans validated intermediate BAM and pileup files.

Prepare the two reference inputs listed in [provenance](provenance/README.md). Each pilot needs the pairs `raw/<sample>_R1.fq.gz` and `raw/<sample>_R2.fq.gz` for its unfinished samples. If storage permits, leave the first batch in place. These commands use v2 throughout and do not recreate the historical switch from v1.

```bash
cd ~/c15_rerun
bash meta/run_pilot_batch1_only.sh
# Verify batch 1 and stage the second set of six read pairs.
bash meta/run_pilot_batch2_only.sh
# Restore any offloaded batch 1 products and checkpoints before continuing.
bash meta/run_call_12.sh
```

All launchers set `BATCH_ALLOW_MISSING_RAW=YES`. It allows absent reads outside the current pilot and for completed samples with nonempty checkpoints. The script verifies each completed sample against `artifacts.sha256` before skipping it. A VCF by itself is insufficient. The `call` mode can process unfinished samples when reads are available. Confirm all 12 completed sets first to reproduce the merge-only run.

## Later local analysis

Use PowerShell 7 with .NET 9 or newer, Python 3.12, NumPy and pandas. With the Stage C VCF and median table in the results tree, run from a fresh PowerShell session. The destination must not exist.

```powershell
./analysis/run_from_stageC.ps1 -Results ./results -Destination ./output -Python python
```

This release adapter reads the standard results tree directly. It replaces the original transfer and split-file preparation steps. The [C# screen](analysis/GroupFilter.cs) deliberately checks the study-specific sample order, FORMAT layout and record counts. It is intended for this cohort. [VCF generation](analysis/vcf.py) checks genotypes again and exports BGZF files and tabix indices. [Analysis](analysis/analyse.py) produces PCA scores, pairwise Hudson FST estimates, sensitivity analyses and quality summaries. [Verification](analysis/verify.py) checks the VCFs, index offsets, PCA scores and FST calculations. See [analysis definitions](provenance/README.md).

This archive excludes reads, reference sequences, VCFs, genotype matrices, credentials and private storage links. Full biological replication requires the corresponding study inputs.
