# Workflow provenance

## Scope and frozen source

The Oracle Cloud VPS used **hardened batch v2** for the final 12-sample joint call. The run snapshots in `results/meta` match the root shell script, embedded helper and sample table. The test suite belongs to the same archived pipeline package. Its tests are separate from biological processing. [SHA256SUMS](../SHA256SUMS) covers all tracked files except itself.

| v2 file | SHA-256 |
|---|---|
| `joint_snp.sh` | `5b6148da7cbaae996af9c321fd59ac6aa5f5c2fedafb6b708475cbcb9a9cef69` |
| `stream_helpers.py` | `4f34adb05edf807f1ca5aa6be1de33bfb333985d33f410ed2a961bce62c9145b` |
| `samples.tsv` | `f032906c45a90df520067676a4221f0065e5138e540444ef623530cb97f1bc11` |
| `tests/test_pipeline.py` | `e831bd4d634158a9fca098017f0db329e02d17ac07c2314779e1c1797904302c` |

The [historical package](../docs/original/) includes the two original guides, `BATCH_PATCH.diff` and `MANIFEST.sha256`. The guides contain planning notes, alternative environments and commands from earlier stages. The patch is already reflected in v2. The original manifest uses the old package layout. To check it from this repository root with GNU tools, map its three relocated document paths without rewriting the manifest.

```bash
sed -E 's@^(.{64}  )((00_|01_|BATCH_PATCH).*)@\1docs/original/\2@' docs/original/MANIFEST.sha256 | sha256sum -c -
```

**A9 wording.** The 12 December decision was to redesign filtering after reviewing the combined results. References to “正式过滤” in the preserved [joint_snp.sh](../joint_snp.sh#L1960) near lines 45, 1960, 1964–1965 and 1972 reflect an earlier plan. The call branch prints the A9 suggestion and exits. Neither the legacy [A9 implementation](../formal_filter_arm64/) nor the later local [A/B analysis](../analysis/) ran in that job.

## Batch history

| Stage | What happened | Evidence |
|---|---|---|
| First pilot, v1 | JYPT12-5, JYPT12-4, JYPT12-3 and JYP-4 completed in the run launched 8 December UTC. Individual completions span 9–10 December UTC. | `run_20261208T195010_20859.log` and [v1 snapshot](pipeline_20261208T195010_20859.sh) |
| First pilot, v2 | The resumed pilot verified and skipped those four samples. JYP-2 and JYP-1 completed under v2. | `run_20261210T195222_112167.log` and `pipeline_20261210T195222_112167.sh` |
| Storage handoff | Batch 1 products were archived to Google Drive and removed from the VPS to free space. | Project transfer history |
| Second pilot, v2 | JHPT8-4, JHPT8-3, JHPT8-2, JHP-5, JHP-4 and JHP-2 were processed separately. | [Batch 2 launcher](../launchers/run_pilot_batch2_only.sh) and archived sample products |
| Restore and call, v2 | Batch 1 was restored before the 12-sample call. All 12 products passed verification and were skipped. | [Call launcher](../launchers/run_call_12.sh), `call_12_v2.log` and `pipeline_20261216T101731_338962.sh` |

The archived v1 shell script has SHA-256 `ff0e46b1278d9afff793e571ee397ee024ee3ad20d1d97d5bf2c8a81506ed131`. The v1 and v2 shell files differ, but the full `process_sample()` block, including BCFtools mpileup and both variant and reference calling paths, is byte-identical. Verify both copies from the repository root.

```bash
for script in provenance/pipeline_20261208T195010_20859.sh joint_snp.sh
do
  sed -n '/^process_sample() {$/,/^cleanup_sample_work() {$/ { /^cleanup_sample_work() {$/!p; }' "$script" | sha256sum
done
```

Both hashes should be `73140dbe490d994ff51e455379e76ff00b1f3aa6333e2d7893821fee0a2dd124`. The archived v1 helper digest was `e1bb2e6c412f7541b6c6d77bc6c395dda286bdfed6487ac13cb2e48e2c388544`. See the [hardening notes](../docs/original/01_分批版二次加固修改说明与给Grok的同步说明.md) for preflight and batch validation changes. The v1 snapshot is evidence only. Use a new output directory for a v2 reconstruction.

### Checkpoint requirements

The [original launchers](../launchers/) use `~/c15_rerun/` with sibling directories `pipeline/`, `meta/`, `raw/`, `reference_input/` and `results/`. Consult [environment setup](environment.md) and the [launch sequence](../README.md#fresh-v2-reconstruction). The transfer of batch 1 was a storage operation outside these scripts.

- Keep `BATCH_ALLOW_MISSING_RAW=YES` consistent across the two pilots and call. An unselected sample may lack reads in pilot mode. An unfinished selected sample still needs both reads. Available reads are checked against recorded file metadata.
- Restore each complete `results/samples/<sample>/` directory including the original evidence, depth/QC tables and `artifacts.sha256`, plus the corresponding checkpoints. Preserve compatible reference, tool and manifest state. Do not fabricate completion markers or bypass a manifest failure.
- The script accepts nonempty `<sample>.complete` or `<sample>.ready_to_delete` under `results/checkpoints/` for the missing-read check. It verifies the artifact hashes before skipping. The second marker permits recovery from interrupted work-file cleanup. The merge requires a nonempty `.complete` for every sample.

## Recorded call on 16 December 2026

Times below are Beijing time (UTC+8), converted from the archived UTC log.

| Time | Event |
|---|---|
| 18:17:31 | Launcher started v2 in call mode. |
| 18:17:44–18:18:16 | Twelve verified sample skips. No new read alignment or single-sample calling. |
| 18:18:16 | M1 merged SNPs and sorted the header and records in FASTA-index order. |
| 18:32:23 | Stage A evaluated original allele evidence before remapping, accepting only supported pure reference calls. Unknowns remained missing. |
| 19:45:37 / 19:47:58 | Stage B checked SNP representation and FASTA bases, then ran BCFtools norm with `-c e -N`. |
| 19:52:04 | Stage C recalculated AC, AN, AF, NS, F_MISSING and MIX_SUSPECT. |
| 20:15:36 | Stage C, indexing, audits and summary statistics completed. Wrapper exit code 0. |

Both order audits passed. Stage B reported 17,217,044 SNP records, including 369,758 multiallelic records and zero errors. The final order audit reported no backward edges, contig reentries or adjacent duplicate coordinates.

## Reference sequences

The host input is the uncompressed [NCBI RefSeq *Porites lutea* assembly jaPorLute2.1, GCF_958299795.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_958299795.1/). The symbiont input is the *Cladocopium* C15 v2.1 archive from the Reef Future Genomics project ([ReefGenomics distribution described by Robbins et al.](https://www.nature.com/articles/s41564-019-0532-4)). The recorded archive member is `SymbC15_plutea_v2.1.fna`. Check the original .tgz bytes, not just the extracted FASTA.

The pipeline builds `combined.fa` from host then symbiont, prefixes sequence identifiers with `HOST_` and `SYMB_`, records the identifier mapping and runs `samtools faidx`. The archived build has 106 host and 34,589 symbiont contigs, totaling 1,159,929,575 bases.

| Path relative to the VPS project directory | SHA-256 |
|---|---|
| `reference_input/GCF_958299795.1_jaPorLute2.1_genomic.fna` | `9300dbb1a4f9f48e19a38fcdcd1806fb99e31fa6e7a2de053a0ea52e4202a7d6` |
| `reference_input/SymbC15_plutea_v2.1.fna.tgz` | `b47da486e41b9633a4056bad2314b4382b1e26e07bbd5c5f3d0e2f5cef111a2f` |
| `results/ref/combined.fa` | `c85123bfdae79ddbef93756058495a5a45467292dddd07188fe668166b2c08b4` |
| `results/ref/combined.fa.fai` | `56a17a2d28a4fe4d22dfae95bbdce417541f4e96572b239a37b40cd4e7f9466a` |

Input digests come from the run manifest. The combined FASTA digest matches the batch 1 chunk manifest, and the archived FAI was hashed directly.

## Merged outputs

The checksums below refer to the original files under `results/merged/`. For split transfers, concatenate the numbered parts in ascending order first. The output hashes were checked against `results/meta/merged.sha256`, both split-file manifests and both archived index files.

| File | Bytes | SHA-256 |
|---|---:|---|
| `merged.variant_only.vcf.gz` | 898,972,166 | `ac9b6a40f72fe3bb467146e5fe3004ab9ee11d96057fa2d1b29b4dcf7aac3df1` |
| `merged.variant_only.vcf.gz.csi` | 926,981 | `cf8b2f9bb6d9b5ddf140df5ec4ec8443cca37c3d531cd4749ac77f7085336b00` |
| `merged.stageC_recounted.vcf.gz` | 1,241,296,009 | `4ddbbfbfdbab08351a8d6ecac88bd8faa6c10062871dbcf1d15d6a7d92fd13ad` |
| `merged.stageC_recounted.vcf.gz.csi` | 940,475 | `3813a41f8b14a3f77819cfeba05d9f2e148491ff09d32ec4a179509e71d64c84` |

Both VCFs contain 17,217,044 records. Use the **Stage C** VCF for the subsequent cohort analysis. Paths, timestamps and compression can change a new run's byte hashes. Also compare counts, order audits and evidence summaries. The data files themselves are outside the source manifest.

## Later local cohort analysis

[GroupFilter.cs](../analysis/GroupFilter.cs) hard-codes the 12 sample names in sheet order, positive-depth medians of `8,7,10,1,1,7,10,1,9,9,9,7`, the FORMAT layout and the first three counts below. These are cohort-specific consistency checks. [verify.py](../analysis/verify.py) retains its original final whitespace. Neither file is an Oracle joint-call entry point.

The four numerical scripts in [analysis](../analysis/) match the archived A/B implementations. The PowerShell adapter was added for distribution. The analysis verification environment used PowerShell 7.6.9, .NET 10, Python 3.12.14, NumPy 2.3.5 and pandas 3.0.1. Neither the site masks nor the group definitions are generic defaults for other cohorts.

1. Retain biallelic A/C/G/T SNPs with QUAL ≥ 30. Mask a genotype if depth is out of range, MX is 1, AD is incomplete or inconsistent with DP, or the called allele contributes less than 90% of depth. Uncalled genotypes stay missing. Do not require GQ for reconstructed reference calls.
2. Use DP from 4 through twice the sample median at positive-depth reference positions. Three low-depth samples (JYP-4, JYP-2 and JHPT8-3) use DP ≥ 1 without a maximum. The DP2 sensitivity analysis raises their minimum to 2. These samples warrant caution, especially at sites supported by a single read.
3. Apply the per-group call threshold. Recalculate the minor allele count as min(AC, AN − AC) over all called haploid samples. A and B are nested sets with the same 12 samples.
4. For PCA, start at MAC ≥ 2. Standardize per site by subtracting the observed ALT frequency p and dividing by √[p(1 − p)]. Missing observations contribute zero to the standardized analysis matrix only. Greedy pruning skips a site if its squared normalized dot product with a retained site on the same contig within 50 kb exceeds 0.2. Fit axes using all 12 samples. The sign of an axis is arbitrary.
5. For pairwise Hudson FST, start at MAC ≥ 1 and use actual called counts without imputation. Within-group mismatch is H = 2p(1 − p)n/(n − 1). Between-group mismatch is D = p₁(1 − p₂) + p₂(1 − p₁). Take the sum of D − (H₁ + H₂)/2 divided by the sum of D across sites. Negative estimates are retained. For the exploratory heatmap only, set negative distances to zero and use average linkage on the pairwise distance matrix. See [Bhatia et al. (2013)](https://doi.org/10.1101/gr.154831.113).
6. In output tables, A and B are the primary rows. Suffixes identify depth, allele count, sample omission and site selection checks. The fixed-site comparisons require complete calls for the first three samples before omitting one. Estimates from three samples per group are descriptive. Processing batch and sample origin coincide in this dataset.

### Counts for the local A/B comparison

| Stage | Expected records |
|---|---:|
| Stage C input | 17,217,044 |
| Biallelic SNPs | 16,847,286 |
| Biallelic SNPs at QUAL ≥ 30 | 13,619,697 |

| Per-group criterion | MAC ≥ 1 | MAC ≥ 2 | PCA after pruning |
|---|---:|---:|---:|
| A, at least two called | 127,416 | 31,699 | 20,829 |
| B, all three called | 14,310 | 3,393 | 3,114 |

During the earlier local verification, the synthetic suite passed and the C# source compiled. Starting with the archived local genotype matrix, the analysis reproduced the six original result tables byte for byte. Separate verification checked four local VCFs, tabix bin offsets, PCA via singular value decomposition and Hudson estimates via direct pairwise mismatches. The release packaging step did not rerun FASTQ processing or the full Stage C scan.
