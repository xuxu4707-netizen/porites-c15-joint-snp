# 「6 样本分批版」二次加固修改说明 & 给 Grok 的同步说明

更新时间：2026-12-10（Asia/Shanghai, UTC+8）  
适用目录：Google Drive `联合分析代码6样本分批版`

---

## 一、已跑完 1–2 个样本的影响评估：需要重跑吗？

**结论：完全不需要重跑，科学影响为 0%。**

1. **科学结果逐字节等价**：本次二次加固修复的 4 个问题全部位于 **preflight 预检 / 命令行参数校验 / checkpoint 续跑边界**，**0 处改动**比对（`fastp`、`bwa mem`、`samtools`）、检出（`bcftools mpileup`/`call`）、参考证据提取（`evidence`）、单样本顺序审计（`order_audit.json`）、合并排序门禁（M1）或 Stage A/B/C 及正式过滤。
2. **已跑完样本产物完全有效**：只要那 1–2 个样本已经生成了 `results/checkpoints/<样本>.complete` 且通过了 `artifacts.sha256` 校验，其 `*.snps.vcf.gz`、`reference_evidence.tsv.gz`、`mixed_suspects.tsv.gz`、`depth_hist.tsv`、`order_audit.json` 等全部产出物与最新加固版跑出的结果在科学上完全一致。
3. **唯一需要注意的工程点（`analysis_manifest.txt` 校验）**：
   - `joint_snp.sh` 会在 `results/meta/analysis_manifest.txt` 中记录 `stream_helpers.py` 的 SHA-256。
   - 之前分批版 v1 的 `stream_helpers.py` 哈希是 `e1bb2e6c412f7541b6c6d77bc6c395dda286bdfed6487ac13cb2e48e2c388544`。
   - 本次加固版 v2 的 `stream_helpers.py` 哈希是 `4f34adb05edf807f1ca5aa6be1de33bfb333985d33f410ed2a961bce62c9145b`（仅修改了 `_batch_raw_absent_ok` 与 `preflight` 参数校验，未动任何计算逻辑）。
   - **因此，如果在正在跑的同一个 `OUT` 目录直接覆盖脚本续跑，会触发 `analysis_manifest.txt` 哈希不匹配拦截**。下面第三节给了 Grok 两种零算力浪费的处理方案（推荐方案 A：本轮直接跑完不动 `OUT`；备选方案 B：安全更新单行哈希原地热切）。

---

## 二、本次二次加固修改了什么（相对分批版 v1）

版本哈希对照：

| 版本 | `joint_snp.sh` SHA-256 | `stream_helpers.py` SHA-256 |
|---|---|---|
| Gemini 基准优化版 | `9dbb3ef8bcc5a61ca598de8e3502a679d69bb7861dcd77144b1ff0d1c52480e1` | `4c92748c752383a4dca2203a062756857dc3ea12a1bfe8a4baaa98e95be8f8c4` |
| 6 样本分批版 v1（原 Drive 版） | `ff0e46b1278d9afff793e571ee397ee024ee3ad20d1d97d5bf2c8a81506ed131` | `e1bb2e6c412f7541b6c6d77bc6c395dda286bdfed6487ac13cb2e48e2c388544` |
| **6 样本分批版 v2（本次加固版）** | `5b6148da7cbaae996af9c321fd59ac6aa5f5c2fedafb6b708475cbcb9a9cef69` | `4f34adb05edf807f1ca5aa6be1de33bfb333985d33f410ed2a961bce62c9145b` |

具体加固内容（4 项代码修复 + 3 项配套同步）：

1. **修复 `pilot` 列表空格绕过与畸形输入 Bug**（`joint_snp.sh` 新增 `validate_pilot_syntax` / `validate_pilot_list`；`stream_helpers.py` `preflight` 同步增加校验）：
   - 原 v1 使用 `[[ " ${SAMPLES[*]} " == *" $_ps "* ]]` 子串匹配，若误把逗号写成空格（如 `pilot "JYPT12-5 JYPT12-4"`），会绕过 `preflight` 和全部检查，直到建完 BWA 索引后才在 `fastp` 崩溃。
   - 现改为在 `preflight` 之前和 `preflight` 内部双重校验：拒绝空白字符、空项/多余逗号（`,`、`,,`、首尾逗号）、重复样本及未知样本，逐项精确相等比对。
2. **修复 `BATCH_ALLOW_MISSING_RAW` 未 `export` 且未校验合法值 Bug**（`joint_snp.sh` 顶部唯一配置区 + `preflight` 守卫）：
   - 将 `export BATCH_ALLOW_MISSING_RAW="${BATCH_ALLOW_MISSING_RAW:-NO}"` 移入顶部唯一配置区并显式 `export` 给 Python 子进程；同时在 bash 与 Python 两端强制校验取值只能是 `YES` 或 `NO`（避免误输 `yes`/`1` 静默退回 `NO`）。
3. **统一 Python 与 Bash 对 `.complete` 的非空校验**（`stream_helpers.py` `_nonempty_file`）：
   - 原 v1 Python 侧用 `.is_file()`，0 字节损坏 `.complete` 会通过 `preflight`；现统一为 `p.is_file() and p.stat().st_size > 0`，与 bash `[[ -s ... ]]` 完全一致。
4. **支持 `.ready_to_delete` 中断状态续跑**（`stream_helpers.py` `_batch_raw_absent_ok` + `joint_snp.sh` manifest 检查）：
   - 若某样本在已通过 `artifacts.sha256` 写下 `.ready_to_delete` 后、写 `.complete` 前中断且 raw 已被删，现与 `process_sample` 恢复逻辑保持一致可继续完成清理并补写 `.complete`（`call` 合并前仍严格要求 12 个样本全部为非空 `.complete`）。
5. **配套同步**：
   - `joint_snp.sh` 内嵌 heredoc 与独立 `stream_helpers.py` 逐字节同步（SHA-256 均为 `4f34adb0...`）。
   - `BATCH_PATCH.diff` 已重新生成，精确反映本加固版相对「联合分析代码Gemini优化版」的全部差异。
   - `tests/test_pipeline.py` 新增第 8 组回归测试 `test_batch_6sample_mode`（8/8 全部通过）。
   - `00_优化说明与新机重跑指南.md` 已补充 6+6 分批命令模板与注意事项，`MANIFEST.sha256` 已更新为全部文件的最新校验值。

---

## 三、你可以直接发给 Grok 的同步说明（复制发送即可）

> 以下内容可直接发给管理你 VPS 的 Grok：

```text
关于 C15 6 样本分批版代码，我让 Gemini 做了完整审计并做了二次加固，最新版已经覆盖更新到 Google Drive 根目录的「联合分析代码6样本分批版」（含新的 MANIFEST.sha256、BATCH_PATCH.diff、01_分批版二次加固修改说明与给Grok的同步说明.md 和更新后的 tests/test_pipeline.py）。

核心结论和 VPS 执行要求如下：

1. 已跑完的 1–2 个样本绝对不要重跑！
   - 审计确认原 6 样本分批版 v1（joint_snp.sh=ff0e46b1...，stream_helpers.py=e1bb2e6c...）没有破坏任何科学命令、M1 合并后 FAI 排序门禁、Stage A 保守重建、Stage B 独立 refcheck / norm -N 或 Stage C 重算。
   - 本次加固修复的 4 个问题全都是 preflight / pilot 列表空格校验 / BATCH_ALLOW_MISSING_RAW export 与合法值校验 / .complete 非空与 .ready_to_delete 续跑边界问题，对已产出样本的科学结果零影响。

2. 当前正在运行的这个 OUT 目录，优先按【方案 A】继续跑完（最稳妥、零手工改动）：
   - 不要覆盖当前正在跑的 OUT 所用的旧分批版脚本（因为新版 stream_helpers.py 的 SHA-256 从 e1bb2e6c... 变成了 4f34adb0...，直接替换脚本会触发 results/meta/analysis_manifest.txt 哈希不一致拦截）。
   - 继续用当前 VPS 上正在跑的 v1 脚本把剩余样本和最终 call 跑完即可，但必须严格遵守 3 条规则：
     (a) pilot 样本列表必须纯英文逗号分隔、不要带任何空格或多余逗号（例如 JYPT12-5,JYPT12-4,JYPT12-3,JYP-4,JYP-2,JYP-1）；
     (b) 同一个 OUT 目录从第一次运行到最后 call（以及 filter）每次命令都在命令行显式带 BATCH_ALLOW_MISSING_RAW=YES；
     (c) 只删除已确认存在且非空的 results/checkpoints/<样本>.complete 对应样本的 raw FASTQ；不要用不保留 mtime 的方式覆盖重传尚未完成且已记入 results/meta/raw_stat/<样本>.txt 的 FASTQ。

3. 【备选方案 B】如果确实希望中途切到 Drive 最新加固版（joint_snp.sh=5b6148da...，stream_helpers.py=4f34adb0...）继续同一个 OUT：
   - 先停在安全边界（不要中断正在跑的样本），把 Drive 最新加固版拉到新目录并用 sha256sum -c MANIFEST.sha256 和 python3 tests/test_pipeline.py 验完（8/8 PASS）。
   - 用 diff 核对新旧 stream_helpers.py，确认只改动了 _batch_raw_absent_ok 与 preflight 列表校验（0 处计算/合并/重建改动）。
   - 备份 results/meta/analysis_manifest.txt 为 results/meta/analysis_manifest.txt.v1.bak，仅把其中 stream_helpers.py 那一行的旧哈希 e1bb2e6c412f7541b6c6d77bc6c395dda286bdfed6487ac13cb2e48e2c388544 替换为新哈希 4f34adb05edf807f1ca5aa6be1de33bfb333985d33f410ed2a961bce62c9145b（其余行不动），然后用相同命令 GROUPS_CONFIRMED=YES BATCH_ALLOW_MISSING_RAW=YES bash joint_snp.sh ... 续跑；已完成的样本会自动通过 artifacts.sha256 跳过，不会重跑。
   - 除非我明确确认，否则禁止删掉已完成样本或新开 OUT 重跑。
```
