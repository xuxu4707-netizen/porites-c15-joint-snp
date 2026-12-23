# 澄黄滨珊瑚共生藻 C15 联合 SNP 分析

本仓库保存 12 份样品的宿主与共生藻联合参考比对、共生藻单倍体 SNP 调用、分型证据重建和群体分析代码。联合调用阶段使用的是逐样本分型后合并的流程。样品与组别见 [samples.tsv](samples.tsv)。

| 编号前缀 | 组别 |
|---|---|
| JYPT12 | 岩池移入海区 12 个月 |
| JYP | 岩池原生 |
| JHPT8 | 海区移入岩池 8 个月 |
| JHP | 海区原生 |

## 实际运行经过

2026 年 12 月 16 日北京时间 18:17:31 至 20:15:36，甲骨文 VPS 使用根目录加固版 v2 完成 12 个样本的联合 call。日志显示 12 份单样本产物均通过校验后跳过。任务完成合并、排序、Stage A/B/C、索引及统计，退出码为 0。终点为 `merged.stageC_recounted.vcf.gz`，共 17,217,044 条记录。

1. 第一批 pilot 包含 JYPT12-5、JYPT12-4、JYPT12-3、JYP-4、JYP-2、JYP-1。前四份由 12 月 8 日启动的分批版 v1 任务完成（UTC），后两份由 v2 完成。两个版本的单样本处理函数相同，包含 mpileup 和 call。
2. 第一批产物归档至 Drive 后，从 VPS 清出空间。第二批用 v2 运行 JHPT8-4、JHPT8-3、JHPT8-2、JHP-5、JHP-4、JHP-2 的 pilot。
3. 从 Drive 恢复第一批完整产物与检查点，再调用 v2 合并。设置 `BATCH_ALLOW_MISSING_RAW=YES` 后，允许本次 pilot 范围外或有有效完成标记的样本缺少原始 FASTQ。脚本跳过已完成样本前还要验证产物清单。不能只用 12 个 VCF 或空标记代替完整产物。

## 目录与用途

- 根目录 [joint_snp.sh](joint_snp.sh)、[stream_helpers.py](stream_helpers.py)、[samples.tsv](samples.tsv) 和 [tests/](tests/) 保存 v2 代码、样本表和配套测试。[首批 v1 快照](provenance/pipeline_20261208T195010_20859.sh) 仅用于核对早期产物。
- [launchers/](launchers/) 原样保存 VPS 的环境和启动脚本。将其与 `~/c15_rerun/meta/` 对应，仓库根目录与 `~/c15_rerun/pipeline/` 对应。环境脚本将 `~/micromamba/envs/c15/bin` 放在 PATH 首位。两个 pilot 脚本分别处理六份样本，`run_call_12.sh` 负责全队列调用。归档和恢复在启动脚本之外进行。
- [formal_filter_arm64/](formal_filter_arm64/) 保留早期 A9 方案。12 月 12 日已决定汇总后重新设计过滤方案。主脚本中“正式过滤”的提示是旧文案，call 结束时只打印该提示，未执行 A9。内置 filter 另作探索用。
- [analysis/](analysis/) 是后续本地 A/B 分组过滤、PCA 和 Fst 分析。A 每组至少 2 份有效，B 每组 3 份均有效。样本顺序、深度中位数及位点计数是本批数据的核对条件。
- [联合分析复现指南](docs/original/00_优化说明与新机重跑指南.md)列出实验输入、参数、运行步骤及输出检查。[分批处理与版本说明](docs/original/01_分批处理与版本说明.md)记录两批样品使用的版本和检查点规则。目录内的补丁已包含在 v2 中，无需再次应用。

## 核验入口

从仓库根目录在 Linux 下运行以下命令，无需真实数据。

```bash
sha256sum -c SHA256SUMS
python3 tests/test_pipeline.py
```

详见[环境重建说明](provenance/environment.md)、[命令及所需输入](README.md)、[运行版本与参考和产物校验值](provenance/README.md)。本仓库不含原始测序文件、参考序列、VCF 或基因型矩阵。
