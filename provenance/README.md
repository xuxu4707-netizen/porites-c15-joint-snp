# Workflow provenance

## Joint calling

The upstream source was checked against the December 2026 archive. The run-time copies of the main shell script, Python helper and sample table matched the three files below byte for byte. See [SHA256SUMS](../SHA256SUMS) for the full distribution. The version number here identifies this source release.

| File | SHA-256 |
|---|---|
| joint_snp.sh | `5b6148da7cbaae996af9c321fd59ac6aa5f5c2fedafb6b708475cbcb9a9cef69` |
| stream_helpers.py | `4f34adb05edf807f1ca5aa6be1de33bfb333985d33f410ed2a961bce62c9145b` |
| samples.tsv | `f032906c45a90df520067676a4221f0065e5138e540444ef623530cb97f1bc11` |
| Archived Stage C BGZF input, distributed separately from the code | `4ddbbfbfdbab08351a8d6ecac88bd8faa6c10062871dbcf1d15d6a7d92fd13ad` |

The last checksum identifies the original 1,241,296,009-byte file. Paths, timestamps and compression can change the file digest on a new run. Also check the record counts and audit tables.

The recorded Linux arm64 environment used fastp 0.23.4, BWA 0.7.17-r1188, SAMtools 1.19.2, BCFtools 1.19, HTSlib 1.19.1 and Python 3.10.12. The original call combined two previously processed batches. With the variables from the [main README](../README.md) exported and inputs available, the batch sequence is equivalent to the following commands. Keep paths and batch settings fixed across runs.

```bash
bash joint_snp.sh pilot JYPT12-5,JYPT12-4,JYPT12-3,JYP-4,JYP-2,JYP-1
bash joint_snp.sh pilot JHPT8-4,JHPT8-3,JHPT8-2,JHP-5,JHP-4,JHP-2
bash joint_snp.sh call
```

The pipeline marks duplicates, excludes flagged reads from pileups and uses minimum mapping and base qualities of 30 and 20. BCFtools calls haploid variants with indels excluded. The merged VCF is sorted in FASTA-index order. Stage A evaluates original evidence before remapping allele depths. Stage B checks reference bases and representation. Stage C recalculates allele and missingness statistics. A missing call is never assumed to be a reference genotype.

## Cohort analysis

The four numerical scripts in [analysis](../analysis/) match the archived A/B implementations. The PowerShell adapter is new for distribution. The analysis verification environment used PowerShell 7.6.9, .NET 10, Python 3.12.14, NumPy 2.3.5 and pandas 3.0.1. Neither the site masks nor the group definitions are generic defaults for other cohorts.

1. Retain biallelic A/C/G/T SNPs with QUAL ≥ 30. Mask a genotype if depth is out of range, MX is 1, AD is incomplete or inconsistent with DP, or the called allele contributes less than 90% of depth. Uncalled genotypes stay missing. Do not require GQ for reconstructed reference calls.
2. Use DP from 4 through twice the sample median at positive-depth reference positions. Three low-depth samples (JYP-4, JYP-2 and JHPT8-3) use DP ≥ 1 without a maximum. The DP2 sensitivity analysis raises their minimum to 2. These samples warrant caution, especially at sites supported by a single read.
3. Apply the per-group call threshold. Recalculate the minor allele count as min(AC, AN − AC) over all called haploid samples. A and B are nested sets with the same 12 samples.
4. For PCA, start at MAC ≥ 2. Standardize per site by subtracting the observed ALT frequency p and dividing by √[p(1 − p)]. Missing observations contribute zero to the standardized analysis matrix only. Greedy pruning skips a site if its squared normalized dot product with a retained site on the same contig within 50 kb exceeds 0.2. Fit axes using all 12 samples. The sign of an axis is arbitrary.
5. For pairwise Hudson FST, start at MAC ≥ 1 and use actual called counts without imputation. Within-group mismatch is H = 2p(1 − p)n/(n − 1). Between-group mismatch is D = p₁(1 − p₂) + p₂(1 − p₁). Take the sum of D − (H₁ + H₂)/2 divided by the sum of D across sites. Negative estimates are retained. For the exploratory heatmap only, set negative distances to zero and use average linkage on the pairwise distance matrix. See [Bhatia et al. (2013)](https://doi.org/10.1101/gr.154831.113).
6. In output tables, A and B are the primary rows. Suffixes identify depth, allele count, sample omission and site selection checks. The fixed-site comparisons require complete calls for the first three samples before omitting one. Estimates from three samples per group are descriptive. Processing batch and sample origin coincide in this dataset.

### Checks against the archived run

| Stage | Expected records |
|---|---:|
| Stage C input | 17,217,044 |
| Biallelic SNPs | 16,847,286 |
| Biallelic SNPs at QUAL ≥ 30 | 13,619,697 |

| Per-group criterion | MAC ≥ 1 | MAC ≥ 2 | PCA after pruning |
|---|---:|---:|---:|
| A, at least two called | 127,416 | 31,699 | 20,829 |
| B, all three called | 14,310 | 3,393 | 3,114 |

For release verification, the synthetic suite passed and the C# source compiled. Starting with the archived local genotype matrix, the analysis reproduced the six original result tables byte for byte. Separate verification checked four local VCFs, tabix bin offsets, PCA via singular value decomposition and Hudson estimates via direct pairwise mismatches. The release packaging step did not rerun FASTQ processing or the full Stage C scan.
