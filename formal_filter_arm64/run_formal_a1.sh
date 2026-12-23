#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# Standalone ARM64 / x86_64 formal filter runner for Oracle Cloud A1.
# Compiles formal_filter_standalone.cpp natively on the current architecture (ARM64 on A1),
# runs the exact frozen A9 formal filter on merged.stageC_recounted.vcf.gz, recomputes 12-sample
# cohort INFO tags, builds CSI indices, runs independent Python verification, and writes SHA-256.

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_OUT="${1:-}"
FORMAL_OUT="${2:-}"

if [[ -z "$PIPELINE_OUT" || -z "$FORMAL_OUT" ]]; then
  printf '用法: bash %s <joint_snp_results_dir> <formal_filter_out_dir>\n' "$0"
  printf '示例: bash %s ./results ./formal_filter_run1\n' "$0"
  exit 1
fi

INPUT="$PIPELINE_OUT/merged/merged.stageC_recounted.vcf.gz"
SAMPLES_ORDER="$PIPELINE_OUT/meta/samples.order.txt"
ORDER_AUDIT="$PIPELINE_OUT/stats/merged.stageC_recounted.order_audit.json"
HELPER="$PIPELINE_OUT/meta/stream_helpers.py"
CPP_SRC="$SCRIPT_DIR/formal_filter_standalone.cpp"
VERIFIER="$SCRIPT_DIR/verify_formal_standalone.py"
ARCH="$(uname -m)"
BIN="$SCRIPT_DIR/formal_filter.${ARCH}"

die() { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date -Is)" "$*"; }

for tool in g++ bcftools python3 sha256sum flock df stat cmp; do
  command -v "$tool" >/dev/null || die "缺少工具: $tool"
done
[[ -s "$INPUT" && -s "$INPUT.csi" ]] || die "缺少 Stage C 输入 VCF 或 CSI: $INPUT"
[[ -s "$SAMPLES_ORDER" ]] || die "缺少样本顺序表: $SAMPLES_ORDER"
[[ -s "$ORDER_AUDIT" ]] || die "缺少终态顺序审计文件: $ORDER_AUDIT"
[[ -s "$CPP_SRC" && -s "$VERIFIER" ]] || die "缺少源码或验收脚本。"

# 先检查 Stage C 顺序审计是否 PASS 且 backward_edges == 0
EXPECTED_RECORDS=$(python3 -c '
import json, sys
d = json.load(open(sys.argv[1], encoding="utf-8"))
assert d.get("status") == "PASS" and d.get("backward_edges") == 0 and d.get("contig_reentries") == 0, f"order audit not clean: {d}"
print(int(d["records"]))
' "$ORDER_AUDIT")
log "Stage C 顺序审计已确认 PASS，预期输入位点数=$EXPECTED_RECORDS"

# 按本机架构（Oracle A1 为 aarch64）原生编译，绝不复用 x86 二进制
if [[ ! -x "$BIN" || "$CPP_SRC" -nt "$BIN" ]]; then
  log "在架构 $ARCH 上原生编译 $CPP_SRC -> $BIN"
  g++ -O3 -std=c++17 "$CPP_SRC" -o "$BIN.tmp"
  mv -f "$BIN.tmp" "$BIN"
fi

mkdir -p "$FORMAL_OUT"
FORMAL_OUT="$(cd -- "$FORMAL_OUT" && pwd)"
exec 9>"$FORMAL_OUT/run.lock"
flock -n 9 || die "输出目录已有运行中的正式过滤: $FORMAL_OUT"
[[ ! -e "$FORMAL_OUT/started_at" ]] || die "输出目录已启动过，请使用全新的 FORMAL_OUT 目录: $FORMAL_OUT"

finish() {
  local rc=$?
  trap - EXIT
  printf '%s\n' "$rc" > "$FORMAL_OUT/exit_code"
  date -Is > "$FORMAL_OUT/finished_at"
  printf 'FORMAL_FINISHED exit=%s\n' "$rc"
  exit "$rc"
}
trap finish EXIT

date -Is > "$FORMAL_OUT/started_at"
stat -Lc '%n %s %Y' "$INPUT" > "$FORMAL_OUT/input_stat.before"
FREE_BYTES=$(df -PB1 "$FORMAL_OUT" | awk 'NR==2 {print $4}')
(( FREE_BYTES > 10737418240 )) || die "可用空间不足 10 GiB (bytes=$FREE_BYTES)"

mkdir -p "$FORMAL_OUT"/{output,acceptance,reports}
log "FORMAL_SCAN_START arch=$ARCH input=$INPUT"
bcftools view -Ov --no-version "$INPUT" \
  | "$BIN" "$SAMPLES_ORDER" "$FORMAL_OUT/work" "$EXPECTED_RECORDS"

cp "$FORMAL_OUT/work/"*.tsv "$FORMAL_OUT/reports/"

# 优先使用 bcftools +fill-tags；若环境未配置 BCFTOOLS_PLUGINS，回退至等价单倍体 cohort 重算脚本
USE_FILL_TAGS=0
if printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t1\t.\tA\tT\t50\tPASS\t.\tGT\t0\n' \
  | bcftools +fill-tags -Ov -- -t AC,AN,AF,NS,F_MISSING >/dev/null 2>&1; then
  USE_FILL_TAGS=1
fi
log "12样本 INFO 标签重算后端: $( [[ $USE_FILL_TAGS -eq 1 ]] && echo 'bcftools +fill-tags' || echo 'stream_helpers.py cohort' )"

for dataset in A9_mac1.all12 A9_mac2.all12 A9_complete9_mac1.all12 A9_complete9_mac2.all12; do
  log "COMPRESS_RECOUNT $dataset"
  if [[ $USE_FILL_TAGS -eq 1 ]]; then
    bcftools +fill-tags "$FORMAL_OUT/work/$dataset.vcf" -Oz \
      -o "$FORMAL_OUT/output/$dataset.partial.vcf.gz" -- -t AC,AN,AF,NS,F_MISSING
  else
    [[ -s "$HELPER" ]] || die "bcftools +fill-tags 不可用且缺少 $HELPER"
    python3 "$HELPER" cohort < "$FORMAL_OUT/work/$dataset.vcf" \
      | bcftools view --no-version -Oz -o "$FORMAL_OUT/output/$dataset.partial.vcf.gz"
  fi
  bcftools index -c -o "$FORMAL_OUT/output/$dataset.partial.vcf.gz.csi" \
    "$FORMAL_OUT/output/$dataset.partial.vcf.gz"
  mv -f "$FORMAL_OUT/output/$dataset.partial.vcf.gz" "$FORMAL_OUT/output/$dataset.vcf.gz"
  mv -f "$FORMAL_OUT/output/$dataset.partial.vcf.gz.csi" "$FORMAL_OUT/output/$dataset.vcf.gz.csi"
done

log "INDEPENDENT_ACCEPTANCE_START"
python3 "$VERIFIER" "$FORMAL_OUT" "$(command -v bcftools)" > "$FORMAL_OUT/acceptance/verify_stdout.json"

stat -Lc '%n %s %Y' "$INPUT" > "$FORMAL_OUT/input_stat.after"
cmp "$FORMAL_OUT/input_stat.before" "$FORMAL_OUT/input_stat.after" || die "输入 VCF 在运行期间发生变化"

(cd "$FORMAL_OUT/output" && sha256sum A9_*.vcf.gz A9_*.vcf.gz.csi > "$FORMAL_OUT/acceptance/outputs.sha256")
date -Is > "$FORMAL_OUT/FORMAL_FILTER_OK"
log "FORMAL_FILTER_OK: $FORMAL_OUT/output/"
