# Haploid SNP analysis of *Cladocopium* C15 in *Porites lutea*

This repository documents a 12-sample resequencing workflow for a reciprocal coral transplant study. Reads are aligned competitively to a combined coral and symbiont reference. SNPs are called per sample on the symbiont contigs under a haploid model. The workflow merges those calls and conservatively reconstructs supported reference genotypes before recalculating cohort statistics.

[中文说明](README.zh-CN.md) · [Study workflow and versions](provenance/README.md) · [Source checksums](SHA256SUMS) · [Citation](CITATION.cff)

## Verify the source without sequencing data

From the repository root on Linux, use Python 3.10 or later, Bash and GNU sort. Leave Python assertions enabled.

```bash
sha256sum -c SHA256SUMS
python3 tests/test_pipeline.py
```

The eight synthetic test groups cover shell syntax and embedded helper identity, prevention of legacy reference filling, contig ordering, evidence reconstruction, reference checks, haploid recounting, depth medians, filter verification and batch handling. They do not reproduce the biological estimates.

## Reproduce the upstream analysis with the study inputs

The workflow expects GNU/Linux, Bash, fastp, BWA-MEM, SAMtools, BCFtools, Python 3, GNU coreutils, awk, gzip, find, flock and GNU time at `/usr/bin/time`. See [recorded versions](provenance/README.md). Use a fresh output directory with sufficient working space. The script checks a 50 GiB free-space floor and cleans intermediate BAM and pileup files after validation. Keep original inputs separately.

| Input | Required layout |
|---|---|
| [Sample sheet](samples.tsv) | 12 rows in the recorded order, UTF-8 and tab-separated |
| Paired reads | `raw/<sample>_R1.fq.gz` and `raw/<sample>_R2.fq.gz` |
| Host reference | `reference_input/GCF_958299795.1_jaPorLute2.1_genomic.fna` |
| Symbiont reference | `reference_input/SymbC15_plutea_v2.1.fna.tgz` containing a single regular .fna file, or set `SYMB_MEMBER` |

After checking sample identities and grouping, run from the repository root with all 24 FASTQ files available.

```bash
export GROUPS_CONFIRMED=YES
export RAW_DIR="$PWD/raw" REF_DIR="$PWD/reference_input"
export OUT="$PWD/results"
export BATCH_ALLOW_MISSING_RAW=YES
bash joint_snp.sh call
```

The study used two pilot batches before the final call. See the [batch commands](provenance/README.md). The call entry point also processes samples lacking completed checkpoints. The shell script embeds the same helper as [stream_helpers.py](stream_helpers.py).

Inspect the order audits, `stageA_rebuild.audit.tsv`, `stageB_refcheck.tsv` and `sample_dp_medians.tsv` in `results/stats/`. The input to downstream filtering is **`results/merged/merged.stageC_recounted.vcf.gz`**. Do not replace unknown genotypes with the reference allele.

## Choose the analysis branch

| Branch | Entry point | Selection rule |
|---|---|---|
| Group comparison A and B | [analysis/run_from_stageC.ps1](analysis/run_from_stageC.ps1) | A requires at least two called samples in each group of three. B requires all three. |
| Earlier A9 workflow | [formal_filter_arm64/run_formal_a1.sh](formal_filter_arm64/run_formal_a1.sh) | Nine normal-depth samples determine site eligibility. This branch is retained for audit and regression tests. |
| Exploratory uniform thresholds | `joint_snp.sh filter` | Separate exploratory mode. It does not produce the A/B sets. |

### Group comparison

Use PowerShell 7 with .NET 9 or newer, Python 3.12, NumPy and pandas. With the Stage C VCF and median table in the results tree, run from a fresh PowerShell session. The destination must not exist.

```powershell
./analysis/run_from_stageC.ps1 -Results ./results -Destination ./output -Python python
```

This release adapter reads the standard results tree directly. It replaces the original transfer and split-file preparation steps. The [C# screen](analysis/GroupFilter.cs) deliberately checks the study-specific sample order, FORMAT layout and record counts. It is intended for this cohort. [VCF generation](analysis/vcf.py) checks genotypes again and exports BGZF files and tabix indices. [Analysis](analysis/analyse.py) produces PCA scores, pairwise Hudson FST estimates, sensitivity analyses and quality summaries. [Verification](analysis/verify.py) checks the VCFs, index offsets, PCA scores and FST calculations. See [analysis definitions](provenance/README.md).

## Availability and citation

This public archive contains source, a sample-to-group key, synthetic tests and provenance. It excludes sequencing reads, reference sequences, individual and merged VCFs, genotype matrices, server configuration and private storage links. Full biological replication requires access to the study inputs. No data accession or DOI is claimed here.

Cite the [v2.0.0 release](https://github.com/xuxu4707-netizen/porites-c15-joint-snp/releases/tag/v2.0.0) together with the full Git commit. Identify the analysis branch in the manuscript so that readers can distinguish the A9 and group-based analyses.
