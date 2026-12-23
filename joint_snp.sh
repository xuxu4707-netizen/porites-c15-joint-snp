#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# ========================= 唯一配置区 =========================
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
RAW_DIR="${RAW_DIR:-$SCRIPT_DIR/raw}"
REF_DIR="${REF_DIR:-$SCRIPT_DIR/reference_input}"
OUT="${OUT:-$SCRIPT_DIR/results}"
SAMPLE_TABLE="${SAMPLE_TABLE:-$SCRIPT_DIR/samples.tsv}"
HOST_FASTA="${HOST_FASTA:-$REF_DIR/GCF_958299795.1_jaPorLute2.1_genomic.fna}"
SYMB_ARCHIVE="${SYMB_ARCHIVE:-$REF_DIR/SymbC15_plutea_v2.1.fna.tgz}"
# 留空=自动选择 tar 中唯一的 .fna 普通文件；有多个时填写 tar 内实际路径。
SYMB_MEMBER="${SYMB_MEMBER:-}"
GROUPS_CONFIRMED="${GROUPS_CONFIRMED:-NO}"
# 分批上传开关（默认 NO=要求全部 24 个 FASTQ 在场；设为 YES 允许已完成样本删 raw 且 pilot 仅上传本批样本）
# 注意：同一 OUT 目录从第一次运行起，到最终 call/filter 必须保持该开关一致。
export BATCH_ALLOW_MISSING_RAW="${BATCH_ALLOW_MISSING_RAW:-NO}"

# 资源配置（针对 Oracle Cloud Always Free A1: ARM64, 4 OCPU / 24 GiB RAM 调整；未改任何科学参数）
THREADS="${THREADS:-4}"                # A1 为 4 OCPU，范围 1..4
SORT_MEM="${SORT_MEM:-1G}"             # samtools sort 每线程内存；A1 放宽至 1M..4G（原旧机为 256M/<=1G）
VCF_SORT_MEM="${VCF_SORT_MEM:-4G}"     # 合并后按 FAI 外部排序内存缓冲（GNU sort -S）
BWA_K="${BWA_K:-10000000}"             # 保持 10000000 确保与原跑次一致的 BWA-MEM 确定性分批；仅 OOM 时调小
MIN_FREE_GIB="${MIN_FREE_GIB:-50}"     # 可用磁盘硬下限（GiB）
RAM_BUDGET_GIB="${RAM_BUDGET_GIB:-20}" # A1 24 GiB 机器默认预算 20 GiB（预留 4 GiB 给 OS；硬上限 <=24 GiB，原旧机 <=8 GiB）
REFERENCE_RAM_FACTOR=3                 # bytes/bp 规划系数；不是索引/比对的实测峰值或硬上限
OTHER_RAM_GIB="${OTHER_RAM_GIB:-4}"    # 为排序、解释器和 OS 预留（须 < RAM_BUDGET_GIB）
TIME_BIN="${TIME_BIN:-/usr/bin/time}"  # GNU time（apt 的 time 包），记录关键步骤 RSS/耗时

# 科学参数（冻结不变）
FASTP_Q=20
FASTP_UNQUALIFIED_PERCENT=40
FASTP_MIN_LENGTH=50
FASTP_WINDOW=4
FASTP_WINDOW_Q=20
FASTP_COMPRESSION=4
MAPQ=30
BASEQ=20
PILEUP_MAX_DEPTH=1000                  # 每 BAM 上限；被截断的位点必须结合报告检查
MIX_MIN_DP=10
MIX_MIN_MINOR_READS=3
MIX_MINOR_FRACTION=0.20                # 第二大 A/C/G/T AD / 四碱基 AD 总和

# 仅 filter 模式（简易探索过滤）使用；正式过滤请使用 formal_filter_arm64/run_formal_a1.sh（A9 Q30/DP4/2x中位帽口径）。
FILTER_REVIEWED="${FILTER_REVIEWED:-NO}"
MIN_DP=5
MAX_DP=200
MIN_QUAL=30
MAX_MISSING=0.25
# 不按 AF=1 过滤；混合标记保留，不作为自动剔除条件。
# =============================================================

MODE="${1:-help}"
PILOT_SAMPLE="${2:-JHP-2}"
case "$MODE" in pilot|call|filter) ;; *)
  printf '用法: bash %s pilot [JHP-2] | call | filter\n先编辑配置，核对 samples.tsv；正式过滤请运行 formal_filter_arm64/run_formal_a1.sh。\n' "$0"
  exit 0;; esac
die() { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date -Is)" "$*"; }
for tool in fastp bwa samtools bcftools python3 gzip sha256sum flock df awk stat find tee sort cmp du; do
  command -v "$tool" >/dev/null || die "缺少工具: $tool"
done
[[ -x "$TIME_BIN" ]] || die "缺少 GNU time: $TIME_BIN（Ubuntu/Debian 请安装 time 包）。"
printf '2\t1\n1\t2\n' | LC_ALL=C sort -t "$(printf '\t')" -k1,1n -k2,2n -s -S 64M --parallel=1 >/dev/null \
  || die '需要支持 -S 与 --parallel 的 GNU sort。'
[[ "$GROUPS_CONFIRMED" == YES ]] || die '核对样本表后设置 GROUPS_CONFIRMED=YES。'
[[ "$BATCH_ALLOW_MISSING_RAW" == YES || "$BATCH_ALLOW_MISSING_RAW" == NO ]] || die "BATCH_ALLOW_MISSING_RAW 只能为 YES 或 NO，当前值: $BATCH_ALLOW_MISSING_RAW"
[[ -s "$SAMPLE_TABLE" && -s "$HOST_FASTA" && -s "$SYMB_ARCHIVE" ]] || die '样本表或参考文件不存在/为空。'
[[ "$THREADS" =~ ^[1-4]$ ]] || die '本资源配置（Oracle A1 4 OCPU）要求 THREADS 为 1..4。'
[[ "$BWA_K" =~ ^[1-9][0-9]*$ ]] || die 'BWA_K 必须是正整数。'
[[ "$REFERENCE_RAM_FACTOR" =~ ^[1-9][0-9]*$ && "$OTHER_RAM_GIB" =~ ^[1-9][0-9]*$ && "$RAM_BUDGET_GIB" =~ ^[1-9][0-9]*$ ]] \
  || die '内存规划参数须为正整数。'
(( MAPQ >= 30 && BASEQ >= 20 && MIN_FREE_GIB >= 50 && RAM_BUDGET_GIB >= 1 && RAM_BUDGET_GIB <= 24 )) \
  || die '不得降低 MAPQ/BQ/磁盘硬下限，且 RAM_BUDGET_GIB 须在 1..24 GiB 之间。'
(( OTHER_RAM_GIB < RAM_BUDGET_GIB )) || die '其他内存预留必须小于总预算。'
mkdir -p "$OUT"
OUT="$(cd -- "$OUT" && pwd)"
RAW_DIR="$(cd -- "$RAW_DIR" && pwd)" || die 'RAW_DIR 不存在。'
exec 9>"$OUT/.lock"
flock -n 9 || die '同一 OUT 已有流程运行；禁止并发处理样本。'
mkdir -p "$OUT"/{logs,meta,ref,checkpoints,work,samples,merged,stats}
RUN_ID="$(date +%Y%m%dT%H%M%S)_$$"
exec > >(tee -a "$OUT/logs/run_${RUN_ID}.log") 2>&1
trap 'rc=$?; log "失败: line=$LINENO exit=$rc；保留中间文件，按相同命令续跑。"; exit "$rc"' ERR
trap 'log "收到终止信号；不删除 BAM。"; exit 130' INT TERM
CP="$OUT/checkpoints"
REF="$OUT/ref/combined.fa"
HELPER="$OUT/meta/stream_helpers.py"
ST_EXTRA=$((THREADS-1))
BWA_THREADS=$(( THREADS > 1 ? THREADS-1 : 1 ))
disk_check() {
  local free
  free=$(df -PB1 "$OUT" | awk 'NR==2 {print $4}')
  log "磁盘可用 bytes=$free；要求至少 ${MIN_FREE_GIB} GiB"
  (( free >= MIN_FREE_GIB*1024*1024*1024 )) || die '可用磁盘不足；中止，不清理尚未校验的 BAM。'
}
done_step() { date -Is > "$1.tmp"; mv -f -- "$1.tmp" "$1"; }
nonempty() { local f; for f in "$@"; do [[ -s "$f" ]] || return 1; done; }
vcf_ok() {
  nonempty "$1" "$1.csi" || return 1
  [[ ! "$1" -nt "$1.csi" ]] || return 1
  bcftools index -n "$1" >/dev/null || return 1
  bcftools view -Ou "$1" >/dev/null
}
bam_ok() { [[ -s "$1" ]] && samtools quickcheck -v "$1"; }
index_vcf() { bcftools index -f -c --threads "$ST_EXTRA" "$1"; vcf_ok "$1"; }
run_timed() {
  local report="$1"
  shift
  mkdir -p -- "$(dirname -- "$report")"
  # 性能信息只写独立文件；不污染 SAM/VCF 管道 stdout，原样返回工具退出码。
  "$TIME_BIN" -v -o "$report" "$@"
}
reference_memory_check() {
  local bases="$1" estimated budget
  estimated=$(( bases*REFERENCE_RAM_FACTOR + OTHER_RAM_GIB*1024*1024*1024 ))
  budget=$(( RAM_BUDGET_GIB*1024*1024*1024 ))
  printf 'combined_reference_bases\treference_bytes_per_base\tother_reserved_GiB\testimated_total_bytes\tbudget_bytes\n%s\t%s\t%s\t%s\t%s\n' \
    "$bases" "$REFERENCE_RAM_FACTOR" "$OTHER_RAM_GIB" "$estimated" "$budget" > "$OUT/meta/reference_memory_estimate.tsv.tmp"
  mv -f -- "$OUT/meta/reference_memory_estimate.tsv.tmp" "$OUT/meta/reference_memory_estimate.tsv"
  log "内存规划: 实际参考 bases=$bases，系数=$REFERENCE_RAM_FACTOR bytes/bp，其他预留=${OTHER_RAM_GIB}GiB，粗估 bytes=$estimated，预算 bytes=$budget（${RAM_BUDGET_GIB}GiB）；不是实测峰值。"
  (( estimated <= budget )) || die "参考规模粗估超出 ${RAM_BUDGET_GIB}GiB 预算；查看 meta/reference_memory_estimate.tsv。调小 -K 不能缩小索引本身。"
}

# 只有标准库。所有大表均流式处理；不把基因组/VCF/全位点表载入内存。
# 本内嵌副本与独立文件 stream_helpers.py 逐字节一致。
cat > "$HELPER.tmp" <<'PY'
import sys, os, re, csv, gzip, json, tarfile, hashlib, subprocess, math
from collections import Counter
from pathlib import Path

mode, *a = sys.argv[1:]

# Stage A conservative rebuild constants (aligned with rebuild_reference_candidates.py round 3)
GTSRC_NATIVE = 'native'
GTSRC_EVIDENCE_REF = 'evidence_ref'
GTSRC_WITHDRAWN = 'withdrawn'
GTSRC_NO_EVIDENCE = 'no_evidence'

WHY_NATIVE = 'native_passthrough'
WHY_TRUSTED_PURE_REF = 'trusted_pure_ref'
WHY_NONREF_COUNT = 'nonref_count_present'
WHY_REF_AD_NE_DP = 'ref_count_ne_effective_depth'
WHY_AD_INCOMPLETE = 'ad_incomplete'
WHY_AD_INVALID = 'ad_invalid'
WHY_AD_LENGTH = 'ad_length_mismatch'
WHY_DP_MISSING = 'dp_missing'
WHY_DP_ZERO = 'dp_zero_or_negative'
WHY_DP_INVALID = 'dp_invalid'
WHY_REF_MISMATCH = 'ref_mismatch'
WHY_ADF_ADR_CONFLICT = 'adf_adr_conflict'
WHY_MX_SAF_CONFLICT = 'mx_or_saf_conflict'
WHY_FIELDS_MISSING = 'fields_missing'
WHY_NO_EVIDENCE = 'no_evidence_record'

REBUILD_NEW_TAGS = ('GTSRC', 'GTWHY', 'EVID_ALT', 'EVID_AD', 'EVID_DP')
EVIDENCE_COLUMNS = ['chrom', 'start', 'end', 'ref', 'alt', 'DP', 'AD', 'ADF', 'ADR', 'GQ', 'MX', 'SAF']
REBUILD_HEADER_LINES = [
    '##FORMAT=<ID=GTSRC,Number=1,Type=String,Description="Source of output GT: native, evidence_ref, withdrawn, no_evidence">',
    '##FORMAT=<ID=GTWHY,Number=1,Type=String,Description="Reason code for the conservative rebuild decision">',
    '##FORMAT=<ID=EVID_ALT,Number=.,Type=String,Description="Original evidence ALT before remap; audit trail">',
    '##FORMAT=<ID=EVID_AD,Number=.,Type=String,Description="Original evidence AD before remap; audit trail">',
    '##FORMAT=<ID=EVID_DP,Number=1,Type=String,Description="Original evidence DP; audit trail">',
]
ALLOWED_ACGT = frozenset('ACGT')


def die_helper(prefix, msg, code=2):
    print(f'[{prefix}] ERROR: {msg}', file=sys.stderr)
    raise SystemExit(code)


def fields(line):
    return line.rstrip('\r\n').split('\t')


def records():
    for line in sys.stdin:
        if not line.startswith('#'):
            yield fields(line)


def fmt(r):
    return dict(zip(r[8].split(':'), r[9].split(':')))


def write_tsv(path, header, rows):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def intlist(s):
    return [int(x) if x != '.' else 0 for x in s.split(',')]


def mix_values(r, minimum, reads, fraction):
    d = fmt(r)
    alleles = [r[3]] + r[4].split(',')
    ad = intlist(d.get('AD', '0'))
    valid = [n for b, n in zip(alleles, ad) if len(b) == 1 and b in 'ACGT']
    total = sum(valid)
    minor = sorted(valid, reverse=True)[1] if len(valid) > 1 else 0
    f = minor / total if total else 0
    return int(total >= minimum and minor >= reads and f >= fraction), f


def mix_iter(path, ranks):
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        next(f)
        for line in f:
            r = fields(line)
            yield (ranks[r[1]], int(r[2])), r[-1]


def load_fai_table(path):
    """Return (ranks_dict, ordered_entries) where each entry is (name, length, offset, linebases, linewidth)."""
    ranks = {}
    entries = []
    with open(path, 'rt', encoding='utf-8') as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip('\r\n')
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                die_helper('fai', f'{path}:{lineno}: expected >=2 columns')
            name = parts[0].split()[0]
            if not name:
                die_helper('fai', f'{path}:{lineno}: empty contig name')
            if name in ranks:
                die_helper('fai', f'{path}:{lineno}: duplicate contig {name}')
            length = int(parts[1])
            offset = int(parts[2]) if len(parts) >= 3 else -1
            linebases = int(parts[3]) if len(parts) >= 4 else -1
            linewidth = int(parts[4]) if len(parts) >= 5 else -1
            ranks[name] = len(entries)
            entries.append((name, length, offset, linebases, linewidth))
    if not entries:
        die_helper('fai', f'{path}: no contig names found')
    return ranks, entries


def ranks_of(path):
    ranks, _ = load_fai_table(path)
    return ranks


def parse_contig_id(line):
    raw = line.rstrip('\r\n')
    if not raw.startswith('##contig='):
        return None
    body = raw[len('##contig='):]
    if body.startswith('<') and body.endswith('>'):
        body = body[1:-1]
    for part in body.split(','):
        part = part.strip()
        if part.startswith('ID='):
            name = part[3:]
            if name:
                return name
    return None


def open_text_maybe_gz(path_str):
    if path_str == '-':
        return sys.stdin
    if str(path_str).endswith('.gz'):
        return gzip.open(path_str, 'rt', encoding='utf-8', newline='\n')
    return open(path_str, 'rt', encoding='utf-8', newline='\n')


def parse_int_list(s):
    if s in ('.', '', None):
        return 'missing', None
    parts = s.split(',')
    if any(p == '' for p in parts):
        return 'invalid', None
    if any(p == '.' for p in parts):
        return 'partial', None
    try:
        vals = [int(p) for p in parts]
    except ValueError:
        return 'invalid', None
    if any(v < 0 for v in vals):
        return 'negative', None
    return 'ok', vals


def parse_dp(s):
    if s in ('.', '', None):
        return 'missing', None
    try:
        v = int(s)
    except ValueError:
        try:
            fv = float(s)
        except ValueError:
            return 'invalid', None
        if not math.isfinite(fv) or fv != int(fv):
            return 'invalid', None
        v = int(fv)
    if v < 0:
        return 'negative', v
    if v == 0:
        return 'zero', v
    return 'ok', v


def evidence_path_for(evidence_dir, sample):
    evdir = Path(evidence_dir)
    for p in (
        evdir / sample / 'reference_evidence.tsv.gz',
        evdir / sample / 'reference_evidence.tsv',
        evdir / f'{sample}.tsv.gz',
        evdir / f'{sample}.tsv',
    ):
        if p.is_file():
            return p
    return None


class EvidenceCursor:
    """Streaming, rank-ordered evidence cursor holding at most 1 interval per sample."""

    def __init__(self, path, sample, contig_index, rank_source):
        self.path = Path(path)
        self.sample = sample
        self.contig_index = contig_index
        self.rank_source = rank_source
        self.fh = None
        self.current = None
        self.exhausted = False
        self.lineno = 0
        self.last_rank = None
        self.last_chrom = None
        self.last_start = None
        self.last_end = None

    def open(self):
        if self.fh is not None:
            return
        try:
            self.fh = open_text_maybe_gz(str(self.path))
        except OSError as e:
            die_helper('rebuild', f'sample={self.sample} contig=. pos=. reason=cannot_open_evidence ({self.path}: {e})')
        header = self.fh.readline()
        self.lineno = 1
        if not header:
            die_helper('rebuild', f'sample={self.sample} contig=. pos=. reason=empty_evidence_file ({self.path})')
        cols = header.rstrip('\r\n').split('\t')
        if cols[:12] != EVIDENCE_COLUMNS:
            die_helper(
                'rebuild',
                f'sample={self.sample} contig=. pos=. reason=bad_evidence_header '
                f'({self.path}: expected {EVIDENCE_COLUMNS}, got {cols[:12]})',
            )

    def close(self):
        fh = self.fh
        self.fh = None
        self.current = None
        if fh is not None:
            try:
                fh.close()
            except OSError:
                pass

    def _error(self, chrom, pos, reason, extra=''):
        tail = f' {extra}' if extra else ''
        die_helper('rebuild', f'sample={self.sample} contig={chrom} pos={pos} reason={reason}{tail}')

    def _read_next(self):
        if self.exhausted:
            self.current = None
            return False
        if self.fh is None:
            self.open()
        while True:
            line = self.fh.readline()
            if line == '':
                self.exhausted = True
                self.current = None
                return False
            self.lineno += 1
            raw = line.rstrip('\r\n')
            if not raw:
                continue
            r = raw.split('\t')
            if len(r) < 12:
                self._error('.', self.lineno, 'evidence_column_count', f'({self.path}:{self.lineno}: got {len(r)})')
            chrom = r[0]
            try:
                start, end = int(r[1]), int(r[2])
            except ValueError:
                self._error(chrom, r[1], 'evidence_start_end_not_integer', f'({self.path}:{self.lineno})')
            if start < 1:
                self._error(chrom, start, 'evidence_invalid_interval', f'start<1 ({self.path}:{self.lineno})')
            if end < start:
                self._error(chrom, start, 'evidence_invalid_interval', f'end<start end={end} ({self.path}:{self.lineno})')
            if chrom not in self.contig_index:
                self._error(chrom, start, 'unknown_contig_in_evidence', f'(not in {self.rank_source}; {self.path}:{self.lineno})')
            rank = self.contig_index[chrom]
            if self.last_rank is not None:
                if rank < self.last_rank or (rank == self.last_rank and start < self.last_start):
                    self._error(
                        chrom, start, 'evidence_out_of_order',
                        f'previous={self.last_chrom}:{self.last_start}-{self.last_end} ({self.path}:{self.lineno})',
                    )
                if rank == self.last_rank and start <= self.last_end:
                    kind = 'evidence_duplicate_interval' if (start == self.last_start and end == self.last_end) else 'evidence_overlap'
                    self._error(
                        chrom, start, kind,
                        f'previous={self.last_chrom}:{self.last_start}-{self.last_end} ({self.path}:{self.lineno})',
                    )
            self.last_rank, self.last_chrom, self.last_start, self.last_end = rank, chrom, start, end
            self.current = {
                'chrom': chrom, 'start': start, 'end': end,
                'ref': r[3], 'alt': r[4],
                'DP': r[5], 'AD': r[6], 'ADF': r[7], 'ADR': r[8],
                'GQ': r[9], 'MX': r[10], 'SAF': r[11],
                'rank': rank,
            }
            return True

    def get(self, chrom, pos):
        if chrom not in self.contig_index:
            self._error(chrom, pos, 'unknown_contig_in_target', f'(not in {self.rank_source})')
        want_rank = self.contig_index[chrom]
        if self.fh is None and not self.exhausted:
            self.open()
        while True:
            if self.current is None:
                if not self._read_next():
                    return None
            cur = self.current
            cr = cur['rank']
            if cr < want_rank or (cr == want_rank and cur['end'] < pos):
                self.current = None
                continue
            if cr == want_rank and cur['start'] <= pos <= cur['end']:
                return cur
            return None

    def validate_rest(self):
        self.current = None
        while self._read_next():
            self.current = None


def original_alleles(target_ref, ev):
    ev_ref = target_ref if ev['ref'] == '=' else ev['ref']
    if ev['alt'] in ('.', ''):
        return [ev_ref], True
    return [ev_ref] + ev['alt'].split(','), False


def classify_evidence(target_ref, ev):
    """Conservative reference decision on ORIGINAL evidence before any ALT remap."""
    details = {'derived_zero_ok': False}
    if ev['ref'] not in ('=', target_ref):
        return 'withdraw', WHY_REF_MISMATCH, details
    if ev['AD'] is None or ev['DP'] is None:
        return 'withdraw', WHY_FIELDS_MISSING, details
    dp_kind, dpv = parse_dp(ev['DP'])
    if dp_kind == 'missing':
        return 'withdraw', WHY_DP_MISSING, details
    if dp_kind == 'invalid':
        return 'withdraw', WHY_DP_INVALID, details
    if dp_kind in ('zero', 'negative'):
        return 'withdraw', WHY_DP_ZERO, details
    alleles, _alt_dot = original_alleles(target_ref, ev)
    ad_kind, ad_vals = parse_int_list(ev['AD'])
    if ad_kind in ('missing', 'partial'):
        return 'withdraw', WHY_AD_INCOMPLETE, details
    if ad_kind in ('invalid', 'negative'):
        return 'withdraw', WHY_AD_INVALID, details
    if len(ad_vals) != len(alleles):
        return 'withdraw', WHY_AD_LENGTH, details
    if sum(ad_vals) != dpv:
        return 'withdraw', WHY_REF_AD_NE_DP, details
    if any(v > 0 for v in ad_vals[1:]):
        return 'withdraw', WHY_NONREF_COUNT, details
    if ad_vals[0] != dpv:
        return 'withdraw', WHY_REF_AD_NE_DP, details
    adf_kind, adf_vals = parse_int_list(ev['ADF'])
    adr_kind, adr_vals = parse_int_list(ev['ADR'])
    if adf_kind == 'ok' and adr_kind == 'ok':
        if len(adf_vals) != len(alleles) or len(adr_vals) != len(alleles):
            return 'withdraw', WHY_ADF_ADR_CONFLICT, details
        for a_val, f_val, r_val in zip(ad_vals, adf_vals, adr_vals):
            if f_val + r_val != a_val:
                return 'withdraw', WHY_ADF_ADR_CONFLICT, details
        if any(v > 0 for v in adf_vals[1:] + adr_vals[1:]):
            return 'withdraw', WHY_NONREF_COUNT, details
        if sum(adf_vals) + sum(adr_vals) != dpv:
            return 'withdraw', WHY_ADF_ADR_CONFLICT, details
    elif adf_kind in ('invalid', 'negative') or adr_kind in ('invalid', 'negative'):
        return 'withdraw', WHY_ADF_ADR_CONFLICT, details
    elif adf_kind == 'partial' or adr_kind == 'partial':
        return 'withdraw', WHY_AD_INCOMPLETE, details
    elif (adf_kind == 'ok') != (adr_kind == 'ok'):
        return 'withdraw', WHY_ADF_ADR_CONFLICT, details
    mx = ev['MX']
    saf = ev['SAF']
    if mx == '1':
        return 'withdraw', WHY_MX_SAF_CONFLICT, details
    if saf not in ('.', '', '0', '0.0'):
        try:
            if float(saf) > 0:
                return 'withdraw', WHY_MX_SAF_CONFLICT, details
        except ValueError:
            return 'withdraw', WHY_MX_SAF_CONFLICT, details
    details['derived_zero_ok'] = True
    return 'trusted', WHY_TRUSTED_PURE_REF, details


def remap_ad(orig_alleles, orig_kind, orig_vals, target_alleles, derived_zero_ok):
    if orig_kind != 'ok' or orig_vals is None or len(orig_vals) != len(orig_alleles):
        return ['.' for _ in target_alleles]
    by_name = {}
    for al, val in zip(orig_alleles, orig_vals):
        by_name[al] = by_name.get(al, 0) + val
    out = []
    for al in target_alleles:
        if al in by_name:
            out.append(str(by_name[al]))
        elif derived_zero_ok:
            out.append('0')
        else:
            out.append('.')
    return out


def classify_snp_alleles(ref, alt):
    if not ref or ref == '.':
        return 'non_snp', 'missing REF'
    ru = ref.upper()
    if len(ru) != 1 or ru not in ALLOWED_ACGT:
        return 'non_snp', f'REF is not a single ACGT base: {ref!r}'
    if alt in ('.', ''):
        return 'non_snp', 'missing ALT'
    alts = alt.split(',')
    seen_alt = set()
    for al in alts:
        au = al.upper()
        if len(au) != 1 or au not in ALLOWED_ACGT:
            return 'non_snp', f'ALT contains a non-SNP allele: {alt!r}'
        if au == ru:
            return 'non_snp', f'ALT allele equals REF: {alt!r}'
        if au in seen_alt:
            return 'non_snp', f'duplicate ALT allele: {alt!r}'
        seen_alt.add(au)
    return 'snp', [ru] + [al.upper() for al in alts]


def _nonempty_file(p):
    return p.is_file() and p.stat().st_size > 0


def _batch_raw_absent_ok(sample):
    """分批上传模式（BATCH_ALLOW_MISSING_RAW=YES）：
    - 该样本已完成（非空 OUT/checkpoints/<sample>.complete）或已通过产物校验待清理
      （非空 OUT/checkpoints/<sample>.ready_to_delete）→ 允许缺少原始 FASTQ；
    - pilot 模式下，该样本不在本次 pilot 列表（BATCH_PILOT_LIST，逗号分隔）→ 允许缺少；
    - 其余情况（含 call 模式中尚未完成的样本）→ 不允许。"""
    if os.environ.get('BATCH_ALLOW_MISSING_RAW', 'NO') != 'YES':
        return False
    cp = os.environ.get('BATCH_CHECKPOINT_DIR', '')
    if cp and (_nonempty_file(Path(cp) / f'{sample}.complete') or _nonempty_file(Path(cp) / f'{sample}.ready_to_delete')):
        return True
    if os.environ.get('BATCH_MODE', '') == 'pilot':
        pilot = [x for x in os.environ.get('BATCH_PILOT_LIST', '').split(',') if x]
        return sample not in pilot
    return False


if mode == 'preflight':
    table, raw, host, archive, member, sortmem, threads, mindp, maxdp, qual, missing, *extra = a
    vcf_sort_mem = extra[0] if extra else '4G'
    ram_budget_gib = int(extra[1]) if len(extra) >= 2 else 20
    expected = set('JHP-2 JHP-4 JHP-5 JHPT8-2 JHPT8-3 JHPT8-4 JYP-1 JYP-2 JYP-4 JYPT12-3 JYPT12-4 JYPT12-5'.split())
    with open(table, encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        assert reader.fieldnames == ['sample', 'group'], '样本表必须只有 sample、group 两列，tab 分隔'
        rows = list(reader)
    ids = [r['sample'] for r in rows]
    assert len(ids) == 12 and set(ids) == expected, '必须正好是指定的12个样本，不能重复、改名或增删'
    batch_flag = os.environ.get('BATCH_ALLOW_MISSING_RAW', 'NO')
    assert batch_flag in ('YES', 'NO'), f'BATCH_ALLOW_MISSING_RAW 只能为 YES 或 NO，当前值: {batch_flag!r}'
    if os.environ.get('BATCH_MODE', '') == 'pilot':
        raw_pilot = os.environ.get('BATCH_PILOT_LIST', '')
        assert raw_pilot and not any(c.isspace() for c in raw_pilot), f'试点样本列表无效（不得为空或含空白字符）: {raw_pilot!r}'
        pilot_parts = raw_pilot.split(',')
        assert all(p for p in pilot_parts), f'试点样本列表含空项或多余逗号: {raw_pilot!r}'
        assert len(pilot_parts) == len(set(pilot_parts)), f'试点样本列表含重复样本: {raw_pilot!r}'
        unknown_p = [p for p in pilot_parts if p not in expected]
        assert not unknown_p, f'试点样本不在样本表中: {unknown_p}'
    for r in rows:
        assert None not in r, '样本表存在多余列'
        assert r['group'] and not any(c in r['group'] for c in '\t\r\n'), '分组为空或含控制字符'
        for end in (1, 2):
            p = Path(raw) / f"{r['sample']}_R{end}.fq.gz"
            if not p.is_file() and _batch_raw_absent_ok(r['sample']):
                continue  # 分批模式：已完成/待清理样本或本次不处理的 pilot 样本，允许缺少原始 FASTQ
            assert p.is_file() and p.stat().st_size > 0, f'缺少输入: {p}'
            with gzip.open(p, 'rt') as f:
                x = [f.readline().rstrip('\n\r') for _ in range(4)]
                assert x[0].startswith('@') and x[2].startswith('+') and len(x[1]) == len(x[3]) > 0, f'FASTQ开头无效: {p}'
    m = re.fullmatch(r'(\d+)([MG])', sortmem)
    assert m, 'SORT_MEM 只支持整数 M/G'
    sort_mib = int(m[1]) * (1024 if m[2] == 'G' else 1)
    assert 1 <= sort_mib <= 4096, 'SORT_MEM 每线程内存必须为 1M..4G'
    assert sort_mib * int(threads) <= ram_budget_gib * 1024, 'SORT_MEM * THREADS 不得超过 RAM_BUDGET_GIB'
    mv = re.fullmatch(r'(\d+)([MG])', vcf_sort_mem)
    assert mv, 'VCF_SORT_MEM 只支持整数 M/G'
    vcf_sort_mib = int(mv[1]) * (1024 if mv[2] == 'G' else 1)
    assert 64 <= vcf_sort_mib <= ram_budget_gib * 1024, 'VCF_SORT_MEM 必须为 64M 且不超过 RAM_BUDGET_GIB'
    assert 0 < int(mindp) <= int(maxdp) and float(qual) >= 0 and 0 <= float(missing) <= 1
    with open(host) as f:
        assert f.readline().startswith('>'), '宿主参考不是 FASTA'
    with tarfile.open(archive, 'r:gz') as t:
        candidates = [m.name for m in t if m.isfile() and m.name.lower().endswith('.fna')]
    assert candidates, '压缩包中没有 .fna 普通文件'
    if member:
        assert member in candidates, f'SYMB_MEMBER 不在实际成员列表中: {candidates}'
    else:
        assert len(candidates) == 1, f'压缩包内有多个 .fna，请配置 SYMB_MEMBER: {candidates}'
    print(member or candidates[0])

elif mode == 'reference':
    host, archive, member, out, mapping = a
    seen = set()
    with open(out, 'w', encoding='utf-8', newline='\n') as dst, open(mapping, 'w', encoding='utf-8', newline='\n') as mp:
        mp.write('component\toriginal_contig\tcombined_contig\n')
        def copy(src, prefix):
            count = 0
            bases = 0
            for line in src:
                if isinstance(line, bytes):
                    line = line.decode('ascii')
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if count:
                        assert bases > 0, '空 contig'
                    name = line[1:].split()[0]
                    new = prefix + name
                    assert new not in seen and not re.search(r'[:,\s]', new), f'重复或不兼容 contig ID: {new}'
                    seen.add(new)
                    dst.write('>' + new + '\n')
                    mp.write(f'{prefix[:-1]}\t{name}\t{new}\n')
                    count += 1
                    bases = 0
                else:
                    assert count and re.fullmatch('[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+', line), 'FASTA序列字符错误'
                    dst.write(line.upper() + '\n')
                    bases += len(line)
            assert count and bases, '空 FASTA'
        with open(host, 'rt', encoding='utf-8') as src:
            copy(src, 'HOST_')
        with tarfile.open(archive, 'r:gz') as t:
            with t.extractfile(member) as src:
                copy(src, 'SYMB_')

elif mode == 'fastp':
    sample, path, out = a
    d = json.load(open(path, encoding='utf-8'))['summary']
    rows = []
    for stage in ('before_filtering', 'after_filtering'):
        x = d[stage]
        rows.append([sample, stage, x['total_reads'], x['total_bases'], x['q30_bases'], x['q30_rate']])
    write_tsv(out, ['sample', 'stage', 'reads_both_ends', 'bases', 'q30_bases', 'q30_fraction'], rows)

elif mode == 'mapping':
    sample, threshold, out = a
    q = int(threshold)
    c = Counter()
    for line in sys.stdin:
        r = fields(line)
        flag = int(r[1])
        if flag & (256 | 2048):
            continue
        c['primary_total'] += 1
        if flag & 4:
            c['unmapped'] += 1
            continue
        name = r[2]
        kind = 'host' if name.startswith('HOST_') else 'symb' if name.startswith('SYMB_') else 'other'
        c[kind + '_mapped'] += 1
        if flag & 1024:
            c['duplicate_mapped'] += 1
        if int(r[4]) < q:
            c['low_mapq_mapped'] += 1
            c[kind + '_low_mapq'] += 1
        else:
            c[kind + '_high_mapq'] += 1
            if flag & 2 and not flag & (512 | 1024):
                c[kind + '_eligible_primary_reads'] += 1
        if r[6] not in ('=', '*') and (
            (name.startswith('HOST_') and r[6].startswith('SYMB_'))
            or (name.startswith('SYMB_') and r[6].startswith('HOST_'))
        ):
            c['cross_component_mate'] += 1
    assert c['primary_total'] > 0, '无primary reads'
    names = [
        'primary_total', 'host_mapped', 'symb_mapped', 'unmapped', 'low_mapq_mapped',
        'host_low_mapq', 'symb_low_mapq', 'host_high_mapq', 'symb_high_mapq',
        'duplicate_mapped', 'cross_component_mate', 'host_eligible_primary_reads',
        'symb_eligible_primary_reads', 'other_mapped',
    ]
    assert not c['other_mapped'], '出现联合参考前缀外的比对'
    write_tsv(
        out,
        ['sample', 'metric', 'read_count', 'fraction_of_all_primary'],
        [[sample, k, c[k], f'{c[k] / c["primary_total"]:.8f}'] for k in names],
    )

elif mode == 'scan':
    sample, mixpath, histpath, summary, total, min_dp, min_reads, fraction, cap = a
    hist = Counter()
    count = 0
    flagged = 0
    with gzip.open(mixpath, 'wt', encoding='utf-8', newline='\n') as out:
        out.write('sample\tchrom\tpos\tref\talt\tDP\tAD\tADF\tADR\tsecond_allele_fraction\n')
        for r in records():
            d = fmt(r)
            dp = int(d.get('DP', '0'))
            hist[dp] += 1
            count += 1
            flag, f = mix_values(r, int(min_dp), int(min_reads), float(fraction))
            if flag:
                flagged += 1
                out.write('\t'.join([sample, r[0], r[1], r[3], r[4], str(dp), d.get('AD', '.'), d.get('ADF', '.'), d.get('ADR', '.'), f'{f:.8g}']) + '\n')
    assert count <= int(total), '重复 pileup 位置；应使用 mpileup -I'
    hist[0] += int(total) - count
    write_tsv(histpath, ['sample', 'DP', 'sites'], [[sample, k, hist[k]] for k in sorted(hist)])
    write_tsv(
        summary,
        ['sample', 'symb_reference_bases', 'pileup_positions', 'zero_DP_sites', 'positive_DP_sites', 'mean_DP_all_bases', 'DP_ge_cap_sites', 'mixed_suspect_sites'],
        [[
            sample, total, count, hist[0], int(total) - hist[0],
            sum(k * v for k, v in hist.items()) / int(total),
            sum(v for k, v in hist.items() if k >= int(cap)),
            flagged,
        ]],
    )

elif mode in ('flag', 'evidence'):
    mixpath, fai, *rest = a
    ranks = ranks_of(fai)
    it = iter(mix_iter(mixpath, ranks))
    current = next(it, None)
    out = gzip.open(rest[0], 'wt', encoding='utf-8', newline='\n') if mode == 'evidence' else sys.stdout
    if mode == 'evidence':
        out.write('chrom\tstart\tend\tref\talt\tDP\tAD\tADF\tADR\tGQ\tMX\tSAF\n')
    block = None
    prev_key = None
    for line in sys.stdin:
        if line.startswith('#'):
            if mode == 'flag':
                if line.startswith('#CHROM'):
                    out.write('##FORMAT=<ID=MX,Number=1,Type=Integer,Description="1: mixed-lineage or cross-mapping suspect; not automatically excluded">\n')
                    out.write('##FORMAT=<ID=SAF,Number=1,Type=Float,Description="Second-largest ACGT AD divided by ACGT AD sum at flagged sites; zero otherwise">\n')
                out.write(line)
            continue
        r = fields(line)
        if r[0] not in ranks:
            die_helper(mode, f'unknown contig {r[0]} not in {fai}')
        key = (ranks[r[0]], int(r[1]))
        if prev_key is not None:
            if mode == 'evidence' and key <= prev_key:
                die_helper(mode, f'non-increasing coordinate {r[0]}:{r[1]} (key={key} <= prev={prev_key})')
            if mode == 'flag' and key < prev_key:
                die_helper(mode, f'out-of-order coordinate {r[0]}:{r[1]} (key={key} < prev={prev_key})')
        prev_key = key
        while current and current[0] < key:
            current = next(it, None)
        mx, saf = ('1', current[1]) if current and current[0] == key else ('0', '0')
        d = fmt(r)
        if mode == 'flag':
            r[8] += ':MX:SAF'
            r[9] += ':' + mx + ':' + saf
            out.write('\t'.join(r) + '\n')
        elif d.get('GT') == '0':
            # Exact per-site evidence. Run-length encode ONLY identical invariant fields.
            ref = '=' if r[4] == '.' else r[3]
            payload = [ref, r[4]] + [d.get(k, '.') for k in ('DP', 'AD', 'ADF', 'ADR', 'GQ')] + [mx, saf]
            if block and ref == '=' and block[0] == r[0] and block[2] + 1 == int(r[1]) and block[3:] == payload:
                block[2] = int(r[1])
            else:
                if block:
                    out.write('\t'.join(map(str, block)) + '\n')
                block = [r[0], int(r[1]), int(r[1])] + payload
    if mode == 'evidence':
        if block:
            out.write('\t'.join(map(str, block)) + '\n')
        out.close()

elif mode == 'decorate_fai':
    # Stream VCF on stdin: canonicalize ##contig header lines to FAI order, write header atomically,
    # and emit "<fai_rank>\t<pos>\t<original_line>" for external stable numeric sort.
    fai_path, header_out, stats_out = a
    ranks, fai_entries = load_fai_table(fai_path)
    header_path = Path(header_out)
    header_tmp = header_path.with_name(header_path.name + '.tmp')
    stats_path = Path(stats_out)
    stats_tmp = stats_path.with_name(stats_path.name + '.tmp')

    pre_contig_lines = []
    post_contig_lines = []
    contig_lines_by_id = {}
    saw_contig = False
    chrom_line = None
    samples = None
    header_backward = 0
    prev_hdr_rank = None

    n_records = 0
    pre_sort_backward = 0
    pre_sort_reentries = 0
    first_backward_record = None
    prev_key = None
    seen_contigs = set()
    cur_contig = None
    unique_contigs = set()
    header_written = False

    def flush_header():
        if chrom_line is None:
            die_helper('decorate_fai', 'VCF header missing #CHROM line')
        # Ensure all FAI contigs appear in exact FAI order; preserve original ##contig lines verbatim when present.
        ordered_contigs = []
        for cname, clen, _, _, _ in fai_entries:
            if cname in contig_lines_by_id:
                ordered_contigs.append(contig_lines_by_id[cname])
            else:
                ordered_contigs.append(f'##contig=<ID={cname},length={clen}>\n')
        header_path.parent.mkdir(parents=True, exist_ok=True)
        with open(header_tmp, 'w', encoding='utf-8', newline='\n') as hf:
            for hl in pre_contig_lines:
                hf.write(hl)
            for cl in ordered_contigs:
                hf.write(cl)
            for hl in post_contig_lines:
                hf.write(hl)
            hf.write(chrom_line)
        os.replace(header_tmp, header_path)

    out_w = sys.stdout.write
    for raw_line in sys.stdin:
        line = raw_line.rstrip('\r\n') + '\n'
        if not header_written and line.startswith('#'):
            if line.startswith('#CHROM\t'):
                chrom_line = line
                samples = line.rstrip('\r\n').split('\t')[9:]
                if not samples:
                    die_helper('decorate_fai', '#CHROM header has no samples')
                flush_header()
                header_written = True
                continue
            cid = parse_contig_id(line)
            if cid is not None:
                if cid not in ranks:
                    die_helper('decorate_fai', f'header ##contig={cid} not found in {fai_path}')
                if cid in contig_lines_by_id:
                    die_helper('decorate_fai', f'duplicate ##contig={cid} in header')
                rk = ranks[cid]
                if prev_hdr_rank is not None and rk < prev_hdr_rank:
                    header_backward += 1
                prev_hdr_rank = rk
                contig_lines_by_id[cid] = line
                saw_contig = True
            else:
                if saw_contig:
                    post_contig_lines.append(line)
                else:
                    pre_contig_lines.append(line)
            continue
        if not header_written:
            die_helper('decorate_fai', 'VCF body started before #CHROM header')
        if line.startswith('#'):
            die_helper('decorate_fai', f'unexpected header line inside VCF body at record {n_records + 1}')
        tab1 = line.find('\t')
        tab2 = line.find('\t', tab1 + 1)
        if tab1 < 0 or tab2 < 0:
            die_helper('decorate_fai', f'malformed VCF data line at record {n_records + 1}')
        chrom = line[:tab1]
        pos_s = line[tab1 + 1:tab2]
        rank = ranks.get(chrom)
        if rank is None:
            die_helper('decorate_fai', f'unknown contig in record {n_records + 1}: {chrom}')
        try:
            pos = int(pos_s)
        except ValueError:
            die_helper('decorate_fai', f'non-integer POS in record {n_records + 1}: {pos_s}')
        if pos < 1:
            die_helper('decorate_fai', f'invalid POS<1 in record {n_records + 1}: {pos}')
        n_records += 1
        unique_contigs.add(chrom)
        key = (rank, pos)
        if cur_contig is not None and chrom != cur_contig and chrom in seen_contigs:
            pre_sort_reentries += 1
        if chrom != cur_contig:
            seen_contigs.add(chrom)
            cur_contig = chrom
        if prev_key is not None and key < prev_key:
            pre_sort_backward += 1
            if first_backward_record is None:
                first_backward_record = n_records
        prev_key = key
        out_w(f'{rank}\t{pos}\t{line}')

    if not header_written:
        die_helper('decorate_fai', 'empty VCF input (no #CHROM header)')
    sys.stdout.flush()
    stats = {
        'fai': str(fai_path),
        'records': n_records,
        'unique_contigs': len(unique_contigs),
        'samples': samples,
        'pre_sort_backward_edges': pre_sort_backward,
        'pre_sort_contig_reentries': pre_sort_reentries,
        'pre_sort_first_backward_record': first_backward_record,
        'pre_sort_header_contig_backward_edges': header_backward,
        'header_contigs_written': len(fai_entries),
    }
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    with open(stats_tmp, 'w', encoding='utf-8', newline='\n') as sf:
        json.dump(stats, sf, indent=2, ensure_ascii=False)
        sf.write('\n')
    os.replace(stats_tmp, stats_path)

elif mode == 'undecorate_vcf':
    # Wait for first byte/EOF from upstream external sort BEFORE opening header_path,
    # guaranteeing decorate_fai has already atomically committed header_path (even for 0 records).
    (header_path_str,) = a
    stdin_buf = sys.stdin.buffer
    stdout_buf = sys.stdout.buffer
    first_line = stdin_buf.readline()
    header_path = Path(header_path_str)
    if not header_path.is_file():
        die_helper('undecorate_vcf', f'header file not found (upstream decorate_fai likely failed): {header_path}')
    with header_path.open('rb') as hf:
        while True:
            chunk = hf.read(1024 * 1024)
            if not chunk:
                break
            stdout_buf.write(chunk)
    def emit_stripped(raw_line):
        tab1 = raw_line.find(b'\t')
        tab2 = raw_line.find(b'\t', tab1 + 1)
        if tab1 < 0 or tab2 < 0:
            die_helper('undecorate_vcf', 'malformed decorated line')
        stdout_buf.write(raw_line[tab2 + 1:])
    if first_line:
        emit_stripped(first_line)
        for raw_line in stdin_buf:
            emit_stripped(raw_line)
    stdout_buf.flush()

elif mode == 'check_order':
    # Full FAI order & header-contig order audit gate.
    # Usage: check_order <vcf_or_dash> <fai> <report_json> [sample_table_or_empty] [expected_records_json_or_int]
    vcf_src, fai_path, report_out, *opt = a
    sample_table = opt[0] if len(opt) >= 1 and opt[0] not in ('', '-') else None
    expected_spec = opt[1] if len(opt) >= 2 and opt[1] not in ('', '-') else None

    ranks, _ = load_fai_table(fai_path)
    expected_samples = None
    if sample_table is not None:
        with open(sample_table, encoding='utf-8-sig', newline='') as f:
            expected_samples = [r['sample'] for r in csv.DictReader(f, delimiter='\t')]
    expected_records = None
    if expected_spec is not None:
        ep = Path(expected_spec)
        if ep.is_file():
            expected_records = int(json.loads(ep.read_text(encoding='utf-8'))['records'])
        else:
            expected_records = int(expected_spec)

    prev_hdr_rank = None
    header_backward = 0
    header_unknown = 0
    header_contigs = 0
    samples = None

    prev_key = None
    prev_label = None
    n = 0
    backward_n = 0
    backward_examples = []
    reentries = 0
    unknown = 0
    same_adj = 0
    seen = set()
    current = None
    unique = set()
    first_backward = None

    fh = open_text_maybe_gz(vcf_src)
    try:
        for line in fh:
            if line.startswith('#'):
                cid = parse_contig_id(line)
                if cid is not None:
                    header_contigs += 1
                    rk = ranks.get(cid)
                    if rk is None:
                        header_unknown += 1
                    else:
                        if prev_hdr_rank is not None and rk < prev_hdr_rank:
                            header_backward += 1
                        prev_hdr_rank = rk
                elif line.startswith('#CHROM\t'):
                    samples = line.rstrip('\r\n').split('\t')[9:]
                continue
            if samples is None:
                die_helper('check_order', 'VCF body started before #CHROM header')
            n += 1
            tab1 = line.find('\t')
            tab2 = line.find('\t', tab1 + 1)
            if tab1 < 0 or tab2 < 0:
                die_helper('check_order', f'malformed VCF data line at record {n}')
            chrom = line[:tab1]
            try:
                pos = int(line[tab1 + 1:tab2])
            except ValueError:
                die_helper('check_order', f'non-integer POS at record {n}')
            rank = ranks.get(chrom)
            if rank is None:
                unknown += 1
                continue
            unique.add(chrom)
            key = (rank, pos)
            label = f'{chrom}:{pos}'
            if current is not None and chrom != current and chrom in seen:
                reentries += 1
            if chrom != current:
                seen.add(chrom)
                current = chrom
            if prev_key is not None:
                if key < prev_key:
                    backward_n += 1
                    if first_backward is None:
                        first_backward = n
                    if len(backward_examples) < 20:
                        backward_examples.append({
                            'record': n, 'previous_record': n - 1,
                            'previous': prev_label, 'current': label,
                            'previous_key': [prev_key[0], prev_key[1]],
                            'current_key': [key[0], key[1]],
                        })
                elif key == prev_key:
                    same_adj += 1
            prev_key = key
            prev_label = label
    finally:
        if fh is not sys.stdin:
            fh.close()

    failures = []
    if samples is None:
        failures.append('missing_chrom_header')
    if backward_n != 0:
        failures.append(f'backward_edges={backward_n}')
    if reentries != 0:
        failures.append(f'contig_reentries={reentries}')
    if unknown != 0:
        failures.append(f'unknown_contigs={unknown}')
    if header_backward != 0:
        failures.append(f'header_contig_backward_edges={header_backward}')
    if header_unknown != 0:
        failures.append(f'header_unknown_contigs={header_unknown}')
    if expected_samples is not None and samples != expected_samples:
        failures.append(f'sample_order_mismatch: got={samples} expected={expected_samples}')
    if expected_records is not None and n != expected_records:
        failures.append(f'record_count_mismatch: got={n} expected={expected_records}')

    report = {
        'status': 'PASS' if not failures else 'FAIL',
        'source': str(vcf_src),
        'fai': str(fai_path),
        'records': n,
        'expected_records': expected_records,
        'unique_contigs': len(unique),
        'header_contigs': header_contigs,
        'header_contig_backward_edges': header_backward,
        'header_unknown_contigs': header_unknown,
        'backward_edges': backward_n,
        'contig_reentries': reentries,
        'unknown_contigs': unknown,
        'same_coordinate_adjacent': same_adj,
        'first_backward_record': first_backward,
        'backward_edge_examples': backward_examples,
        'samples': samples,
        'failures': failures,
    }
    rp = Path(report_out)
    rp.parent.mkdir(parents=True, exist_ok=True)
    rp_tmp = rp.with_name(rp.name + '.tmp')
    with rp_tmp.open('w', encoding='utf-8', newline='\n') as rf:
        json.dump(report, rf, indent=2, ensure_ascii=False)
        rf.write('\n')
    os.replace(rp_tmp, rp)
    if failures:
        die_helper('check_order', f'FAIL ({", ".join(failures)}); see {report_out}')
    print(f'[check_order] PASS records={n} unique_contigs={len(unique)} backward_edges=0 reentries=0', file=sys.stderr)

elif mode == 'backfill':
    die_helper(
        'backfill',
        'Legacy backfill mode (filling missing GT with 0 without checking ALT read support) '
        'is permanently disabled. Use Stage A conservative reconstruction mode "rebuild" instead.',
    )

elif mode == 'rebuild':
    # Stage A: conservative reference-genotype reconstruction from original per-sample evidence.
    # Usage: rebuild <fai> <evidence_dir> <audit_tsv>
    fai_path, evidence_dir, audit_out = a
    evdir = Path(evidence_dir)
    if not evdir.is_dir():
        die_helper('rebuild', f'evidence dir not found: {evdir}')
    if not Path(fai_path).is_file():
        die_helper('rebuild', f'sample=- contig=. pos=. reason=fai_not_found ({fai_path})')
    contig_index, _ordered = load_fai_table(fai_path)
    rank_source = f'fai:{fai_path}'

    samples = None
    cursors = []
    counters = {'native': 0, 'trusted_ref': 0, 'withdrawn': 0, 'no_evidence': 0}
    why_counts = {}
    header_injected = False
    vcf_contigs = []
    prev_rank = None
    prev_chrom = None
    prev_pos = None
    n_sites = 0

    try:
        for lineno, line in enumerate(sys.stdin, 1):
            if line.startswith('#'):
                if line.startswith('##FORMAT=<ID=GTSRC,'):
                    die_helper('rebuild', 'input VCF already contains FORMAT/GTSRC (Stage A already applied?)')
                cid = parse_contig_id(line)
                if cid is not None:
                    vcf_contigs.append(cid)
                if line.startswith('#CHROM\t'):
                    hdr = line.rstrip('\r\n').split('\t')
                    if len(hdr) < 10:
                        die_helper('rebuild', f'VCF header has no samples: line {lineno}')
                    samples = hdr[9:]
                    if len(samples) != len(set(samples)):
                        die_helper('rebuild', 'duplicate sample names in VCF header')
                    missing_c = [c for c in vcf_contigs if c not in contig_index]
                    if missing_c:
                        die_helper('rebuild', f'sample=- contig={missing_c[0]} pos=. reason=unknown_contig_in_target (not in {fai_path})')
                    for s in samples:
                        ep = evidence_path_for(evdir, s)
                        if ep is None:
                            die_helper('rebuild', f'no evidence file for sample {s} under {evdir}')
                        cur = EvidenceCursor(ep, s, contig_index, rank_source)
                        cursors.append(cur)
                        cur.open()
                    if not header_injected:
                        for h in REBUILD_HEADER_LINES:
                            sys.stdout.write(h + '\n')
                        header_injected = True
                sys.stdout.write(line)
                continue
            if samples is None:
                die_helper('rebuild', 'VCF body started before #CHROM header')
            r = line.rstrip('\r\n').split('\t')
            if len(r) != 9 + len(samples):
                die_helper('rebuild', f'line {lineno}: expected {9 + len(samples)} columns, got {len(r)}')
            chrom = r[0]
            try:
                pos = int(r[1])
            except ValueError:
                die_helper('rebuild', f'sample=- contig={chrom} pos={r[1]} reason=target_pos_not_integer')
            if chrom not in contig_index:
                die_helper('rebuild', f'sample=- contig={chrom} pos={pos} reason=unknown_contig_in_target (not in {rank_source})')
            rank = contig_index[chrom]
            if prev_rank is not None:
                if rank < prev_rank or (rank == prev_rank and pos < prev_pos):
                    die_helper(
                        'rebuild',
                        f'sample=- contig={chrom} pos={pos} reason=target_vcf_out_of_order '
                        f'previous={prev_chrom}:{prev_pos} (rank source {rank_source})',
                    )
            prev_rank, prev_chrom, prev_pos = rank, chrom, pos
            n_sites += 1

            ref, alt = r[3], r[4]
            target_alleles = [ref] + ([] if alt in ('.', '') else alt.split(','))
            oldkeys = r[8].split(':')
            keys = list(oldkeys)
            for tag in ('GT', 'DP', 'AD', 'ADF', 'ADR', 'GQ', 'MX', 'SAF') + REBUILD_NEW_TAGS:
                if tag not in keys:
                    keys.append(tag)
            for i, sample in enumerate(samples):
                vals = r[9 + i].split(':')
                d = dict(zip(oldkeys, vals))
                for k in oldkeys:
                    d.setdefault(k, '.')
                gt = d.get('GT', '.')
                if gt != '.':
                    d['GTSRC'] = GTSRC_NATIVE
                    d['GTWHY'] = WHY_NATIVE
                    d['EVID_ALT'] = '.'
                    d['EVID_AD'] = '.'
                    d['EVID_DP'] = '.'
                    counters['native'] += 1
                    why_counts[(sample, WHY_NATIVE)] = why_counts.get((sample, WHY_NATIVE), 0) + 1
                else:
                    ev = cursors[i].get(chrom, pos)
                    if ev is None:
                        d['GTSRC'] = GTSRC_NO_EVIDENCE
                        d['GTWHY'] = WHY_NO_EVIDENCE
                        d['EVID_ALT'] = '.'
                        d['EVID_AD'] = '.'
                        d['EVID_DP'] = '.'
                        counters['no_evidence'] += 1
                        why_counts[(sample, WHY_NO_EVIDENCE)] = why_counts.get((sample, WHY_NO_EVIDENCE), 0) + 1
                    else:
                        branch, why, details = classify_evidence(ref, ev)
                        d['EVID_ALT'] = ev['alt'] if ev['alt'] != '' else '.'
                        d['EVID_AD'] = ev['AD']
                        d['EVID_DP'] = ev['DP']
                        if ev['DP'] not in ('.', ''):
                            d['DP'] = ev['DP']
                        if ev['MX'] is not None:
                            d['MX'] = ev['MX']
                        if ev['SAF'] is not None:
                            d['SAF'] = ev['SAF']
                        ad_kind, ad_vals = parse_int_list(ev['AD'])
                        orig_al, _ = original_alleles(ref, ev)
                        derived_zero_ok = details.get('derived_zero_ok', False)
                        d['AD'] = ','.join(remap_ad(orig_al, ad_kind, ad_vals, target_alleles, derived_zero_ok))
                        for tag in ('ADF', 'ADR'):
                            knd, vls = parse_int_list(ev[tag])
                            d[tag] = ','.join(remap_ad(orig_al, knd, vls, target_alleles, derived_zero_ok))
                        d['GQ'] = '.'  # never invent GQ
                        if branch == 'trusted':
                            d['GT'] = '0'
                            d['GTSRC'] = GTSRC_EVIDENCE_REF
                            d['GTWHY'] = why
                            counters['trusted_ref'] += 1
                        else:
                            d['GT'] = '.'
                            d['GTSRC'] = GTSRC_WITHDRAWN
                            d['GTWHY'] = why
                            counters['withdrawn'] += 1
                        why_counts[(sample, why)] = why_counts.get((sample, why), 0) + 1
                r[9 + i] = ':'.join(d.get(k, '.') for k in keys)
            r[8] = ':'.join(keys)
            if r[7] not in ('.', ''):
                kept = [x for x in r[7].split(';') if x.split('=')[0] not in ('AC', 'AN', 'AF', 'NS', 'F_MISSING', 'DP')]
                r[7] = ';'.join(kept) if kept else '.'
            sys.stdout.write('\t'.join(r) + '\n')

        if samples is None:
            die_helper('rebuild', 'no #CHROM header found')
        for cur in cursors:
            cur.validate_rest()

        ap = Path(audit_out)
        ap.parent.mkdir(parents=True, exist_ok=True)
        ap_tmp = ap.with_name(ap.name + '.tmp')
        with ap_tmp.open('w', encoding='utf-8', newline='\n') as log:
            log.write('# rebuild_reference_candidates audit\n')
            log.write('# policy=conservative_reconstruction_not_genotype_reestimation\n')
            log.write('# unrecorded target alleles are not defaulted to zero\n')
            log.write('# GQ is never invented\n')
            log.write(f'# contig_rank_source={rank_source}\n')
            log.write('# cursor_advance=rank,position (not lexicographic; no numeric name guess)\n')
            log.write('# evidence_cache_limit=1 interval per sample (streaming; not a full-file list)\n')
            log.write(f'# sites_processed={n_sites}\n')
            log.write('metric\tsample\treason\tcount\n')
            log.write(f"total\tALL\tnative\t{counters['native']}\n")
            log.write(f"total\tALL\ttrusted_ref\t{counters['trusted_ref']}\n")
            log.write(f"total\tALL\twithdrawn\t{counters['withdrawn']}\n")
            log.write(f"total\tALL\tno_evidence\t{counters['no_evidence']}\n")
            for s in samples:
                for reason in sorted({k[1] for k in why_counts if k[0] == s}):
                    log.write(f'reason\t{s}\t{reason}\t{why_counts.get((s, reason), 0)}\n')
        os.replace(ap_tmp, ap)
        print(
            f"[rebuild] PASS sites={n_sites} native={counters['native']} "
            f"trusted_ref={counters['trusted_ref']} withdrawn={counters['withdrawn']} "
            f"no_evidence={counters['no_evidence']}",
            file=sys.stderr,
        )
    finally:
        for cur in cursors:
            cur.close()

elif mode == 'refcheck':
    # Stage B Step 1: independent SNP-only representation + FASTA reference-base check.
    # Required before `bcftools norm -f REF -c e -N` because bcftools 1.19 skips REF check under `-N`.
    # Usage: refcheck <vcf_or_dash> <fasta> <fai> <report_tsv>
    vcf_src, fasta_path, fai_path, report_out = a
    _, fai_entries = load_fai_table(fai_path)
    fai_map = {}
    for name, length, offset, linebases, linewidth in fai_entries:
        if offset < 0 or linebases <= 0 or linewidth < linebases:
            die_helper('refcheck', f'invalid 5-column .fai entry for {name}: {(length, offset, linebases, linewidth)}')
        fai_map[name] = (length, offset, linebases, linewidth)

    n_records = 0
    n_snp = 0
    n_multiallelic = 0
    errors = []
    cached_chrom = None
    cached_seq = None

    with open(fasta_path, 'rb') as fafh:
        def load_contig_seq(chrom):
            length, offset, linebases, linewidth = fai_map[chrom]
            if length == 0:
                return b''
            full_lines, rem = divmod(length, linebases)
            raw_len = full_lines * linewidth + rem if rem > 0 else (full_lines - 1) * linewidth + linebases
            fafh.seek(offset)
            raw_bytes = fafh.read(raw_len)
            if len(raw_bytes) != raw_len:
                raise RuntimeError(
                    f'FASTA truncated on contig {chrom}: expected {raw_len} bytes from {fai_path}, read {len(raw_bytes)}'
                )
            lines = raw_bytes.splitlines(keepends=True)
            expected_lines = full_lines + (1 if rem > 0 else 0)
            if len(lines) != expected_lines:
                raise RuntimeError(
                    f'FASTA wrapping mismatch on contig {chrom}: expected {expected_lines} lines, got {len(lines)}'
                )
            for idx_l, ln in enumerate(lines[:-1]):
                if len(ln) != linewidth or len(ln.rstrip(b'\r\n')) != linebases:
                    raise RuntimeError(
                        f'irregular FASTA wrapping on contig {chrom} line {idx_l + 1}: '
                        f'expected linebases={linebases} linewidth={linewidth}'
                    )
            expected_last = rem if rem > 0 else linebases
            if len(lines[-1].rstrip(b'\r\n')) != expected_last:
                raise RuntimeError(
                    f'FASTA final line length mismatch on contig {chrom}: expected {expected_last}'
                )
            seq = raw_bytes.replace(b'\r', b'').replace(b'\n', b'').upper()
            if len(seq) != length:
                raise RuntimeError(
                    f'FASTA/FAI mismatch on contig {chrom}: expected {length} bases from {fai_path}, read {len(seq)}'
                )
            return seq

        vfh = open_text_maybe_gz(vcf_src)
        try:
            saw_header = False
            for line in vfh:
                if line.startswith('#'):
                    if line.startswith('#CHROM\t'):
                        saw_header = True
                    continue
                if not saw_header:
                    errors.append('VCF body started before #CHROM header')
                    break
                n_records += 1
                r = line.rstrip('\r\n').split('\t')
                if len(r) < 5:
                    errors.append(f'malformed record {n_records}: <5 columns')
                    break
                chrom, pos_s, ref, alt = r[0], r[1], r[3], r[4]
                sk = f'{chrom}:{pos_s} {ref}/{alt}'
                kind, detail = classify_snp_alleles(ref, alt)
                if kind != 'snp':
                    errors.append(f'representation rejected at {sk}: {detail}')
                    break
                n_snp += 1
                if ',' in alt:
                    n_multiallelic += 1
                try:
                    pos = int(pos_s)
                except ValueError:
                    errors.append(f'non-integer POS at {sk}')
                    break
                if chrom not in fai_map:
                    errors.append(f'contig {chrom!r} not present in FASTA/FAI at {sk}')
                    break
                if pos < 1 or pos > fai_map[chrom][0]:
                    errors.append(f'POS out of range (1..{fai_map[chrom][0]}) at {sk}')
                    break
                if chrom != cached_chrom:
                    try:
                        cached_seq = load_contig_seq(chrom)
                    except RuntimeError as e:
                        errors.append(str(e))
                        break
                    cached_chrom = chrom
                base = chr(cached_seq[pos - 1])
                if base != ref.upper():
                    errors.append(f'REF mismatch at {sk}: FASTA={base!r} VCF_REF={ref!r}')
                    break
            if not saw_header and not errors:
                errors.append('no #CHROM header found')
        finally:
            if vfh is not sys.stdin:
                vfh.close()

    rp = Path(report_out)
    rp.parent.mkdir(parents=True, exist_ok=True)
    rp_tmp = rp.with_name(rp.name + '.tmp')
    with rp_tmp.open('w', encoding='utf-8', newline='\n') as rf:
        rf.write('check\tref_and_representation\n')
        rf.write(f'vcf\t{vcf_src}\n')
        rf.write(f'fasta\t{fasta_path}\n')
        rf.write(f'fai\t{fai_path}\n')
        rf.write(f'n_records_read\t{n_records}\n')
        rf.write(f'n_snp_accepted_so_far\t{n_snp}\n')
        rf.write(f'n_multiallelic_snp\t{n_multiallelic}\n')
        rf.write(f'n_errors\t{len(errors)}\n')
        for e in errors:
            rf.write(f'error\t{e}\n')
    os.replace(rp_tmp, rp)
    if errors:
        die_helper('refcheck', f'FAIL: {errors[0]} (see {report_out})')
    print(f'[refcheck] PASS records={n_records} snp={n_snp} multiallelic_snp={n_multiallelic}', file=sys.stderr)

elif mode == 'cohort':
    # Stage C: recalculate haploid AC/AN/AF/NS/F_MISSING and MIX_SUSPECT (aligned with recount_cohort.py).
    for line in sys.stdin:
        if line.startswith('##INFO=') and any('ID=' + x + ',' in line for x in ('AC', 'AN', 'AF', 'NS', 'F_MISSING', 'MIX_SUSPECT')):
            continue
        if line.startswith('#CHROM'):
            for x, n_num, t_type, desc in [
                ('AC', 'A', 'Integer', 'Haploid ALT allele counts'),
                ('AN', '1', 'Integer', 'Called haploid alleles'),
                ('AF', 'A', 'Float', 'Haploid allele frequency; not within-sample VAF'),
                ('NS', '1', 'Integer', 'Samples with called GT'),
                ('F_MISSING', '1', 'Float', 'Fraction missing GT'),
                ('MIX_SUSPECT', '0', 'Flag', 'At least one sample has FORMAT/MX=1 (original pre-mask mark; MX is retained when GT is set missing)'),
            ]:
                print(f'##INFO=<ID={x},Number={n_num},Type={t_type},Description="{desc}">')
        if line.startswith('#'):
            print(line, end='')
            continue
        r = fields(line)
        k = r[8].split(':')
        ac = [0] * len(r[4].split(',')) if r[4] not in ('.', '') else []
        an = 0
        mixed = False
        for cell in r[9:]:
            d = dict(zip(k, cell.split(':')))
            gt = d.get('GT', '.')
            mixed |= d.get('MX') == '1'
            if gt != '.':
                if not gt.isdigit():
                    die_helper('cohort', f'非单倍体GT: {gt} at {r[0]}:{r[1]}')
                gti = int(gt)
                an += 1
                if gti > 0:
                    if gti - 1 >= len(ac):
                        die_helper('cohort', f'GT等位越界: {gt} at {r[0]}:{r[1]} ALT={r[4]}')
                    ac[gti - 1] += 1
        info = [
            x for x in r[7].split(';')
            if x not in ('', '.', 'MIX_SUSPECT') and x.split('=')[0] not in ('AC', 'AN', 'AF', 'NS', 'F_MISSING', 'DP')
        ]
        info += [
            'AC=' + (','.join(map(str, ac)) if ac else '.'),
            f'AN={an}',
            'AF=' + (','.join(f'{v / an:.8g}' if an else '.' for v in ac) if ac else '.'),
            f'NS={an}',
            f'F_MISSING={1 - an / (len(r) - 9):.8g}',
        ]
        if mixed:
            info += ['MIX_SUSPECT']
        r[7] = ';'.join(info)
        print('\t'.join(r))

elif mode == 'depth_medians':
    # Compute per-sample weighted median DP over reference positions with DP > 0 (basis for A9 2x max-DP cap).
    hist_path, out_path = a
    per_sample = {}
    sample_order = []
    with open(hist_path, encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            s = r['sample']
            dp = int(r['DP'])
            sites = int(r['sites'])
            if s not in per_sample:
                per_sample[s] = []
                sample_order.append(s)
            if dp > 0 and sites > 0:
                per_sample[s].append((dp, sites))
    rows = []
    for s in sample_order:
        pairs = sorted(per_sample[s])
        total_pos = sum(cnt for _, cnt in pairs)
        if total_pos == 0:
            rows.append([s, 0, 'NA', 'NA'])
            continue
        # Lower/upper median positions (1-based)
        lo_idx = (total_pos + 1) // 2
        hi_idx = (total_pos + 2) // 2
        cum = 0
        lo_val = hi_val = None
        for dp, cnt in pairs:
            cum += cnt
            if lo_val is None and cum >= lo_idx:
                lo_val = dp
            if hi_val is None and cum >= hi_idx:
                hi_val = dp
                break
        med = (lo_val + hi_val) / 2 if lo_val != hi_val else lo_val
        cap2 = med * 2
        med_str = str(int(med)) if isinstance(med, int) or med.is_integer() else f'{med:.4g}'
        cap_str = str(int(cap2)) if isinstance(cap2, int) or cap2.is_integer() else f'{cap2:.4g}'
        rows.append([s, total_pos, med_str, cap_str])
    write_tsv(out_path, ['sample', 'positive_DP_sites', 'median_DP_gt_0', 'two_times_median_cap'], rows)

elif mode == 'filter':
    lo, hi, quality, missing = map(float, a)
    for line in sys.stdin:
        if line.startswith('#'):
            print(line, end='')
            continue
        r = fields(line)
        if r[5] == '.' or float(r[5]) < quality:
            continue
        keys = r[8].split(':')
        ns = 0
        alt = False
        for i, cell in enumerate(r[9:], 9):
            d = dict(zip(keys, cell.split(':')))
            dp = d.get('DP', '.')
            if dp == '.' or not lo <= float(dp) <= hi:
                d['GT'] = '.'
            gt = d.get('GT', '.')
            if gt != '.':
                ns += 1
                alt |= int(gt) > 0
            r[i] = ':'.join(d.get(k, '.') for k in keys)
        if alt and 1 - ns / (len(r) - 9) <= missing + 1e-12:
            print('\t'.join(r))

elif mode == 'stats':
    table, prefix = a
    groups = {r['sample']: r['group'] for r in csv.DictReader(open(table, encoding='utf-8-sig'), delimiter='\t')}
    counts = Counter()
    group_union = Counter()
    hist = Counter()
    missing = Counter()
    qualities = Counter()
    records_n = 0
    samples = None
    for line in sys.stdin:
        if line.startswith('#CHROM'):
            samples = fields(line)[9:]
            continue
        if line.startswith('#'):
            continue
        r = fields(line)
        keys = r[8].split(':')
        hit = set()
        records_n += 1
        qualities['missing' if r[5] == '.' else str(math.floor(float(r[5]) / 10) * 10)] += 1
        nmiss = 0
        for s, cell in zip(samples, r[9:]):
            d = dict(zip(keys, cell.split(':')))
            gt = d.get('GT', '.')
            dp = d.get('DP', '.')
            hist[(s, dp)] += 1
            if gt == '.':
                nmiss += 1
            elif int(gt) > 0:
                counts[s] += 1
                hit.add(groups[s])
        for g in hit:
            group_union[g] += 1
        missing[nmiss] += 1
    assert samples is not None, 'VCF 缺少 #CHROM 头'
    write_tsv(prefix + '.sample_snps.tsv', ['sample', 'group', 'nonref_SNP_positions'], [[s, groups[s], counts[s]] for s in samples])
    write_tsv(
        prefix + '.group_snps.tsv',
        ['group', 'samples', 'union_nonref_SNP_positions', 'sum_sample_nonref_SNP_positions'],
        [
            [g, sum(groups[s] == g for s in samples), group_union[g], sum(counts[s] for s in samples if groups[s] == g)]
            for g in dict.fromkeys(groups[s] for s in samples)
        ],
    )
    write_tsv(
        prefix + '.DP_hist.tsv',
        ['sample', 'DP', 'SNP_positions'],
        [[s, dp, n] for (s, dp), n in sorted(hist.items(), key=lambda x: (x[0][0], -1 if x[0][1] == '.' else int(x[0][1])))],
    )
    write_tsv(
        prefix + '.missing_hist.tsv',
        ['missing_samples', 'fraction', 'SNP_positions'],
        [[n, n / len(samples), missing[n]] for n in sorted(missing)],
    )
    write_tsv(prefix + '.QUAL_hist.tsv', ['QUAL_bin_start_width10', 'SNP_positions'], sorted(qualities.items()))
    write_tsv(prefix + '.summary.tsv', ['samples', 'SNP_positions'], [[len(samples), records_n]])

else:
    raise SystemExit('Unknown helper mode: ' + mode)
PY
mv -f -- "$HELPER.tmp" "$HELPER"
py() { python3 "$HELPER" "$@"; }

log '检查全部12个样本、参考归档、参数和工具。'
validate_pilot_syntax() {
  local raw="$1"
  [[ -n "$raw" ]] || die '试点样本列表为空。'
  [[ "$raw" != *[[:space:]]* ]] || die "试点样本列表不得包含空格或空白字符（请仅用英文逗号分隔）: $raw"
  [[ "$raw" != ,* && "$raw" != *, && "$raw" != *,,* ]] || die "试点样本列表存在空项或多余逗号: $raw"
}
validate_pilot_list() {
  local raw="$1" ps s found seen=" "
  validate_pilot_syntax "$raw"
  IFS=',' read -r -a PILOT_LIST <<< "$raw"
  (( ${#PILOT_LIST[@]} > 0 )) || die '试点样本列表为空。'
  for ps in "${PILOT_LIST[@]}"; do
    found=0
    for s in "${SAMPLES[@]}"; do
      if [[ "$s" == "$ps" ]]; then found=1; break; fi
    done
    (( found == 1 )) || die "试点样本不在样本表中: $ps"
    [[ "$seen" != *" $ps "* ]] || die "试点样本列表存在重复样本: $ps"
    seen+="$ps "
  done
}
if [[ "$MODE" == pilot ]]; then
  validate_pilot_syntax "$PILOT_SAMPLE"
fi
# 分批上传模式：把模式、checkpoint 路径、本次 pilot 列表和开关显式 export 给 preflight（默认关闭，行为与原版一致）
export BATCH_CHECKPOINT_DIR="$CP" BATCH_MODE="$MODE" BATCH_PILOT_LIST="$PILOT_SAMPLE" BATCH_ALLOW_MISSING_RAW
SYMB_ACTUAL=$(py preflight "$SAMPLE_TABLE" "$RAW_DIR" "$HOST_FASTA" "$SYMB_ARCHIVE" "$SYMB_MEMBER" "$SORT_MEM" "$THREADS" "$MIN_DP" "$MAX_DP" "$MIN_QUAL" "$MAX_MISSING" "$VCF_SORT_MEM" "$RAM_BUDGET_GIB")
python3 - <<'PY'
import re,subprocess,sys
assert sys.version_info >= (3,10)
for tool,args,minimum in [('fastp',['--version'],(0,23)),('samtools',['--version'],(1,19)),('bcftools',['--version'],(1,19))]:
    p=subprocess.run([tool]+args,capture_output=True,text=True, errors='replace')
    m=re.search(r'(\d+)\.(\d+)',p.stdout+p.stderr)
    assert p.returncode==0 and m and tuple(map(int,m.groups()))>=minimum, tool+'版本过旧或不可用'
p=subprocess.run(['bwa'],capture_output=True,text=True, errors='replace')
assert re.search(r'Version: 0\.7\.',p.stderr+p.stdout), '需要 BWA 0.7.x，不是 BWA-MEM2'
PY
{ uname -a; fastp --version 2>&1; bwa 2>&1 || true; samtools --version; bcftools --version; python3 --version; } > "$OUT/meta/tool_versions.current.txt"
mapfile -t SAMPLES < <(python3 -c 'import csv,sys; print("\n".join(r["sample"] for r in csv.DictReader(open(sys.argv[1],encoding="utf-8-sig"),delimiter="\t")))' "$SAMPLE_TABLE")
validate_pilot_list "$PILOT_SAMPLE"
printf '%s\n' "${SAMPLES[@]}" > "$OUT/meta/samples.order.txt"
# 固定计算参数与输入身份；过滤阈值/分组更改不强迫重新比对。
# PIPELINE_SCHEMA=2：合并后 FAI 外部排序 + 顺序门禁 + Stage A 保守重建 + Stage B 独立 REF 检查/norm -N + Stage C 重算。
{
  printf '%s\n' "PIPELINE_SCHEMA=2" "RAW=$RAW_DIR" "MEMBER=$SYMB_ACTUAL" "MAPQ=$MAPQ BASEQ=$BASEQ CAP=$PILEUP_MAX_DEPTH" "FASTP=$FASTP_Q,$FASTP_UNQUALIFIED_PERCENT,$FASTP_MIN_LENGTH,$FASTP_WINDOW,$FASTP_WINDOW_Q" "MIX=$MIX_MIN_DP,$MIX_MIN_MINOR_READS,$MIX_MINOR_FRACTION"
  sha256sum "$HELPER" "$HOST_FASTA" "$SYMB_ARCHIVE"
  cat "$OUT/meta/tool_versions.current.txt"
  if [[ "$BATCH_ALLOW_MISSING_RAW" == YES ]]; then
    # 分批模式：原始 FASTQ 分批上传/删除，全局 manifest 不再记录 raw 的 stat；
    # 改为每个样本首次处理时记录 meta/raw_stat/<样本>.txt，之后若 raw 仍在则必须一致。
    mkdir -p "$OUT/meta/raw_stat"
    for s in "${SAMPLES[@]}"; do
      rs="$OUT/meta/raw_stat/$s.txt"
      if [[ -f "$RAW_DIR/${s}_R1.fq.gz" && -f "$RAW_DIR/${s}_R2.fq.gz" ]]; then
        stat -Lc '%n %s %Y' "$RAW_DIR/${s}_R1.fq.gz" "$RAW_DIR/${s}_R2.fq.gz" > "$rs.current"
        if [[ -s "$rs" ]]; then
          cmp -s "$rs" "$rs.current" || die "$s 原始 FASTQ 与首次记录不一致；拒绝继续。"
        else
          mv -f "$rs.current" "$rs"
        fi
        rm -f "$rs.current"
      elif [[ -s "$CP/$s.complete" || -s "$CP/$s.ready_to_delete" ]]; then
        : # 已完成或已完成产物校验待清理的样本，允许 raw 已删除
      elif [[ "$MODE" == pilot && ",$PILOT_SAMPLE," != *",$s,"* ]]; then
        : # 本次 pilot 不处理该样本，允许尚未上传
      else
        die "缺少原始 FASTQ: $RAW_DIR/${s}_R1/R2.fq.gz"
      fi
    done
  else
    for s in "${SAMPLES[@]}"; do stat -Lc '%n %s %Y' "$RAW_DIR/${s}_R1.fq.gz" "$RAW_DIR/${s}_R2.fq.gz"; done
  fi
} > "$OUT/meta/analysis_manifest.current.txt"
if [[ -s "$OUT/meta/analysis_manifest.txt" ]]; then
  cmp -s "$OUT/meta/analysis_manifest.txt" "$OUT/meta/analysis_manifest.current.txt" || die '输入/工具/分析参数改变；使用新的 OUT，避免复用不匹配的 checkpoint。'
else
  cp "$OUT/meta/analysis_manifest.current.txt" "$OUT/meta/analysis_manifest.txt"
  cp "$OUT/meta/tool_versions.current.txt" "$OUT/meta/tool_versions.txt"
fi
cp "$SAMPLE_TABLE" "$OUT/meta/samples.used.tsv"
cp "${BASH_SOURCE[0]}" "$OUT/meta/pipeline_${RUN_ID}.sh"
disk_check

if [[ "$MODE" != filter ]]; then
  if ! { [[ -s "$CP/reference.done" ]] && nonempty "$REF" "$REF.fai" "$OUT/ref/host.contigs.txt" "$OUT/ref/symb.contigs.txt" "$OUT/ref/lengths.tsv"; }; then
    log "构建 HOST_ + SYMB_ 联合参考；读取真实归档成员: $SYMB_ACTUAL"
    py reference "$HOST_FASTA" "$SYMB_ARCHIVE" "$SYMB_ACTUAL" "$REF.tmp" "$OUT/ref/contig_name_map.tsv.tmp"
    mv -f "$REF.tmp" "$REF"
    mv -f "$OUT/ref/contig_name_map.tsv.tmp" "$OUT/ref/contig_name_map.tsv"
    samtools faidx "$REF"
    awk '$1 ~ /^HOST_/ {print $1}' "$REF.fai" > "$OUT/ref/host.contigs.txt"
    awk '$1 ~ /^SYMB_/ {print $1}' "$REF.fai" > "$OUT/ref/symb.contigs.txt"
    awk 'BEGIN{OFS="\t";print "component","contigs","total_bases"} /^HOST_/{h++;hl+=$2} /^SYMB_/{s++;sl+=$2} END{print "HOST",h,hl; print "SYMB",s,sl; print "TOTAL",h+s,hl+sl}' "$REF.fai" > "$OUT/ref/lengths.tsv"
    nonempty "$OUT/ref/host.contigs.txt" "$OUT/ref/symb.contigs.txt" || die '联合参考缺少任一组分。'
    done_step "$CP/reference.done"
  fi
  BASES=$(awk '{s+=$2} END{printf "%.0f",s}' "$REF.fai")
  reference_memory_check "$BASES"
  if ! { [[ -s "$CP/bwa_index.done" ]] && nonempty "$REF.amb" "$REF.ann" "$REF.bwt" "$REF.pac" "$REF.sa"; }; then
    log 'BWA index 只针对 combined.fa 建一次索引。'
    run_timed "$OUT/logs/${RUN_ID}.bwa_index.time.txt" bwa index -a bwtsw "$REF"
    done_step "$CP/bwa_index.done"
  fi
fi
SYMB_BASES=$(awk '$1=="SYMB"{print $3}' "$OUT/ref/lengths.tsv")

process_sample() {
  local s="$1" d="$OUT/samples/$1" w="$OUT/work/$1" f donefile sample_started sample_finished
  mkdir -p "$d" "$w" "$d/performance"
  disk_check
  donefile="$CP/$s.complete"
  if [[ -s "$donefile" || -s "$CP/$s.ready_to_delete" ]]; then
    (cd "$d" && sha256sum -c artifacts.sha256) || die "$s 最终产物校验失败；不删除/覆盖。"
    if [[ ! -s "$donefile" ]]; then
      log "$s 已有删除前校验记录；完成中断的清理。"
      cleanup_sample_work "$w"
      done_step "$donefile"
    fi
    log "$s 完整产物已验证，跳过。"; return
  fi
  # 已完成样本先跳过，才能恢复后面那个持有 BAM 的未完成样本。
  while IFS= read -r f; do [[ "$f" == "$w/"* ]] || die "另一样本的 BAM 尚未清理: $f；请先恢复该样本。"; done < <(find "$OUT/work" -type f -name '*.bam')
  log "开始样本 $s"
  sample_started=$(date +%s)
  if ! { [[ -s "$CP/$s.markdup" ]] && bam_ok "$w/marked.bam" && nonempty "$w/marked.bam.bai"; }; then
    if ! { [[ -s "$CP/$s.coord" ]] && bam_ok "$w/coord.bam"; }; then
      if ! { [[ -s "$CP/$s.fixmate" ]] && bam_ok "$w/fix.bam"; }; then
        if ! { [[ -s "$CP/$s.align" ]] && bam_ok "$w/name.bam"; }; then
          if ! { [[ -s "$CP/$s.fastp" ]] && nonempty "$w/R1.fq.gz" "$w/R2.fq.gz" "$d/fastp.html" "$d/fastp.json"; }; then
            fastp -i "$RAW_DIR/${s}_R1.fq.gz" -I "$RAW_DIR/${s}_R2.fq.gz" \
              -o "$w/R1.tmp.fq.gz" -O "$w/R2.tmp.fq.gz" --detect_adapter_for_pe \
              --cut_front --cut_tail --cut_window_size "$FASTP_WINDOW" --cut_mean_quality "$FASTP_WINDOW_Q" \
              -q "$FASTP_Q" -u "$FASTP_UNQUALIFIED_PERCENT" -l "$FASTP_MIN_LENGTH" \
              -w "$THREADS" --compression "$FASTP_COMPRESSION" --dont_eval_duplication \
              -h "$d/fastp.html.tmp" -j "$d/fastp.json.tmp"
            gzip -t "$w/R1.tmp.fq.gz" "$w/R2.tmp.fq.gz"
            mv -f "$w/R1.tmp.fq.gz" "$w/R1.fq.gz"; mv -f "$w/R2.tmp.fq.gz" "$w/R2.fq.gz"
            mv -f "$d/fastp.html.tmp" "$d/fastp.html"; mv -f "$d/fastp.json.tmp" "$d/fastp.json"
            py fastp "$s" "$d/fastp.json" "$d/fastp_counts_q30.tsv"
            done_step "$CP/$s.fastp"
          fi
          disk_check
          # 并发为 BWA 3 + sort 1；sort -@0，避免两个工具各占4线程。
          run_timed "$d/performance/${RUN_ID}.bwa_mem.time.txt" bwa mem -t "$BWA_THREADS" -K "$BWA_K" -R "@RG\tID:$s\tSM:$s\tLB:$s\tPL:ILLUMINA" "$REF" "$w/R1.fq.gz" "$w/R2.fq.gz" \
            | run_timed "$d/performance/${RUN_ID}.name_sort.time.txt" samtools sort -n -@ 0 -m "$SORT_MEM" -T "$w/sort_name" -o "$w/name.tmp.bam" -
          bam_ok "$w/name.tmp.bam"
          mv -f "$w/name.tmp.bam" "$w/name.bam"; done_step "$CP/$s.align"
          rm -f -- "$w/R1.fq.gz" "$w/R2.fq.gz"
        fi
        disk_check
        samtools fixmate -m -@ "$ST_EXTRA" "$w/name.bam" "$w/fix.tmp.bam"
        bam_ok "$w/fix.tmp.bam"; mv -f "$w/fix.tmp.bam" "$w/fix.bam"; done_step "$CP/$s.fixmate"
        rm -f -- "$w/name.bam"
      fi
      disk_check
      samtools sort -@ "$ST_EXTRA" -m "$SORT_MEM" -T "$w/sort_coord" -o "$w/coord.tmp.bam" "$w/fix.bam"
      bam_ok "$w/coord.tmp.bam"; mv -f "$w/coord.tmp.bam" "$w/coord.bam"; done_step "$CP/$s.coord"
      rm -f -- "$w/fix.bam"
    fi
    disk_check
    # 保留 duplicate 标记用于 QC；mpileup 明确排除 DUP，calling 等效去重。
    samtools markdup -@ "$ST_EXTRA" -s -f "$d/markdup.txt" "$w/coord.bam" "$w/marked.tmp.bam"
    bam_ok "$w/marked.tmp.bam"; mv -f "$w/marked.tmp.bam" "$w/marked.bam"
    samtools index -@ "$ST_EXTRA" "$w/marked.bam"
    done_step "$CP/$s.markdup"; rm -f -- "$w/coord.bam"
  fi
  if ! { [[ -s "$CP/$s.mapping_qc" ]] && nonempty "$d/flagstat.txt" "$d/mapping.tsv"; }; then
    samtools flagstat -@ "$ST_EXTRA" "$w/marked.bam" > "$d/flagstat.txt.tmp"
    samtools view "$w/marked.bam" | py mapping "$s" "$MAPQ" "$d/mapping.tsv.tmp"
    mv -f "$d/flagstat.txt.tmp" "$d/flagstat.txt"; mv -f "$d/mapping.tsv.tmp" "$d/mapping.tsv"
    done_step "$CP/$s.mapping_qc"
  fi
  if ! { [[ -s "$CP/$s.pileup" ]] && vcf_ok "$w/pileup.bcf"; }; then
    disk_check
    bcftools mpileup --threads "$ST_EXTRA" -I -f "$REF" -R "$OUT/ref/symb.contigs.txt" \
      -q "$MAPQ" -Q "$BASEQ" -d "$PILEUP_MAX_DEPTH" --rf 2 \
      --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY \
      -a FORMAT/AD,FORMAT/DP,FORMAT/ADF,FORMAT/ADR -Ob -o "$w/pileup.tmp.bcf" "$w/marked.bam"
    mv -f "$w/pileup.tmp.bcf" "$w/pileup.bcf"; index_vcf "$w/pileup.bcf"; done_step "$CP/$s.pileup"
  fi
  if ! { [[ -s "$CP/$s.depth_mix" ]] && nonempty "$d/mixed_suspects.tsv.gz" "$d/depth_hist.tsv" "$d/depth_summary.tsv"; }; then
    bcftools view -Ov "$w/pileup.bcf" | py scan "$s" "$d/mixed_suspects.tsv.gz.tmp" "$d/depth_hist.tsv.tmp" "$d/depth_summary.tsv.tmp" "$SYMB_BASES" "$MIX_MIN_DP" "$MIX_MIN_MINOR_READS" "$MIX_MINOR_FRACTION" "$PILEUP_MAX_DEPTH"
    gzip -t "$d/mixed_suspects.tsv.gz.tmp"
    for f in mixed_suspects.tsv.gz depth_hist.tsv depth_summary.tsv; do mv -f "$d/$f.tmp" "$d/$f"; done
    done_step "$CP/$s.depth_mix"
  fi
  if ! { [[ -s "$CP/$s.call" ]] && vcf_ok "$d/$s.snps.vcf.gz" && nonempty "$d/order_audit.json"; }; then
    bcftools call -m -v -A --ploidy 1 -V indels -f GQ -Ov "$w/pileup.bcf" \
      | py flag "$d/mixed_suspects.tsv.gz" "$REF.fai" \
      | bcftools view -v snps --threads "$ST_EXTRA" -Oz -o "$d/$s.snps.tmp.vcf.gz"
    mv -f "$d/$s.snps.tmp.vcf.gz" "$d/$s.snps.vcf.gz"; index_vcf "$d/$s.snps.vcf.gz"
    [[ "$(bcftools query -l "$d/$s.snps.vcf.gz")" == "$s" ]] || die 'VCF样本名错误。'
    # 单样本顺序对照审计：回退数必须为 0
    bcftools view --no-version -Ov "$d/$s.snps.vcf.gz" | py check_order - "$REF.fai" "$d/order_audit.json"
    done_step "$CP/$s.call"
  fi
  if ! { [[ -s "$CP/$s.ref_evidence" ]] && nonempty "$d/reference_evidence.tsv.gz"; }; then
    disk_check
    # 同一 pileup 的辅助参考型证据；不再次比对，不作为第二份 SNP 结果。
    log "$s 开始全位点参考证据提取；性能记录写入 $d/performance/。"
    run_timed "$d/performance/${RUN_ID}.reference_call.time.txt" bcftools call -m -A --ploidy 1 -V indels -f GQ -Ov "$w/pileup.bcf" \
      | run_timed "$d/performance/${RUN_ID}.reference_evidence.time.txt" python3 "$HELPER" evidence "$d/mixed_suspects.tsv.gz" "$REF.fai" "$d/reference_evidence.tsv.gz.tmp"
    gzip -t "$d/reference_evidence.tsv.gz.tmp"
    mv -f "$d/reference_evidence.tsv.gz.tmp" "$d/reference_evidence.tsv.gz"; done_step "$CP/$s.ref_evidence"
    log "$s 参考证据压缩文件 bytes=$(stat -Lc '%s' "$d/reference_evidence.tsv.gz")"
  fi
  log "$s 删除 BAM 前执行 quickcheck、完整解码、索引读取、VCF完整解码及持久产物SHA256。"
  samtools quickcheck -v "$w/marked.bam"
  samtools view -c "$w/marked.bam" > "$d/bam_validated_record_count.txt"
  samtools idxstats "$w/marked.bam" > "$d/idxstats.tsv"
  vcf_ok "$d/$s.snps.vcf.gz"
  gzip -t "$d/reference_evidence.tsv.gz" "$d/mixed_suspects.tsv.gz"
  sha256sum "$w/marked.bam" "$w/marked.bam.bai" > "$d/deleted_bam.sha256"
  (cd "$d" && sha256sum "$s.snps.vcf.gz" "$s.snps.vcf.gz.csi" order_audit.json reference_evidence.tsv.gz mixed_suspects.tsv.gz depth_hist.tsv depth_summary.tsv fastp.html fastp.json fastp_counts_q30.tsv flagstat.txt mapping.tsv markdup.txt idxstats.tsv bam_validated_record_count.txt deleted_bam.sha256 > artifacts.sha256.tmp && mv -f artifacts.sha256.tmp artifacts.sha256 && sha256sum -c artifacts.sha256)
  done_step "$CP/$s.ready_to_delete"
  log "$s 完整性校验通过；删除该样本 BAM 和临时 pileup，保留校验记录。"
  cleanup_sample_work "$w"
  done_step "$donefile"
  du -sh "$OUT" "$d" | tee "$d/disk_after_sample.txt"
  sample_finished=$(date +%s)
  printf 'sample\trun_id\tstart_epoch\tend_epoch\telapsed_seconds_this_successful_attempt\treference_evidence_bytes\n%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$s" "$RUN_ID" "$sample_started" "$sample_finished" "$((sample_finished-sample_started))" "$(stat -Lc '%s' "$d/reference_evidence.tsv.gz")" > "$d/performance/${RUN_ID}.sample_attempt.tsv"
  log "$s 本次成功执行耗时 $((sample_finished-sample_started)) 秒；续跑时不包含以前尝试耗时。"
}

cleanup_sample_work() {
  local target="$1" f
  [[ "$target" == "$OUT/work/"* && -d "$target" && ! -L "$target" ]] || die '拒绝清理不在 OUT/work 内的目录。'
  # 仅校验通过后清理本样本的工作文件；包含失败排序遗留的临时 BAM。
  while IFS= read -r -d '' f; do log "DELETE $f"; rm -f -- "$f"; done < <(find "$target" -maxdepth 1 -type f -print0)
}

if [[ "$MODE" == pilot ]]; then
  for ps in "${PILOT_LIST[@]}"; do
    process_sample "$ps"
  done
  log '试点完成。先检查 mapping、fastp、depth、mixed、order_audit 表及磁盘，再执行 call。'
  exit 0
fi

if [[ "$MODE" == call ]]; then
  for s in "${SAMPLES[@]}"; do process_sample "$s"; done
  for s in "${SAMPLES[@]}"; do
    [[ -s "$CP/$s.complete" ]] || die "$s 尚未完成单样本处理；不做合并。"
  done
  # 聚合表格，仅第一份保留表头。
  for f in mapping.tsv fastp_counts_q30.tsv depth_summary.tsv depth_hist.tsv; do
    files=(); for s in "${SAMPLES[@]}"; do files+=("$OUT/samples/$s/$f"); done
    awk 'FNR==1 && NR!=1{next} {print}' "${files[@]}" > "$OUT/stats/all_$f"
  done
  py depth_medians "$OUT/stats/all_depth_hist.tsv" "$OUT/stats/sample_dp_medians.tsv"

  MERGE_WORK="$OUT/work/merge"
  VARIANT_ONLY="$OUT/merged/merged.variant_only.vcf.gz"
  STAGEA_VCF="$MERGE_WORK/stageA_rebuilt.vcf.gz"
  STAGEB_VCF="$MERGE_WORK/stageB_norm.vcf.gz"
  MERGED="$OUT/merged/merged.stageC_recounted.vcf.gz"

  if ! { [[ -s "$CP/merge.done" ]] && vcf_ok "$VARIANT_ONLY" && vcf_ok "$MERGED"; }; then
    # M1: 合并 + 流水线内按 FAI 顺序规范化 header 并外部稳定排序 + 顺序审计门禁
    if ! { [[ -s "$CP/merge_variant_only.done" ]] && vcf_ok "$VARIANT_ONLY" && nonempty "$OUT/stats/merged.variant_only.order_audit.json"; }; then
      disk_check
      mkdir -p "$MERGE_WORK/sort_tmp"
      rm -f -- "$MERGE_WORK/header.vcf" "$MERGE_WORK/header.vcf.tmp" \
        "$MERGE_WORK/presort_stats.json" "$MERGE_WORK/presort_stats.json.tmp" \
        "$OUT/merged/merged.variant_only.tmp.vcf.gz"
      : > "$OUT/meta/vcf.list"
      for s in "${SAMPLES[@]}"; do printf '%s\n' "$OUT/samples/$s/$s.snps.vcf.gz" >> "$OUT/meta/vcf.list"; done
      # 不使用 --missing-to-ref；bcftools merge 后立即按 combined.fa.fai 重排 contig 头与位点记录顺序，消除末尾回退。
      log 'M1：合并12个单样本 VCF 并按 combined.fa.fai 做外部稳定排序。'
      run_timed "$OUT/logs/${RUN_ID}.merge_fai_sort.time.txt" bash -euo pipefail -c '
        bcftools merge -m snps -l "$1" --threads "$2" -Ov \
          | python3 "$3" decorate_fai "$4" "$5" "$6" \
          | LC_ALL=C sort -t "$(printf "\t")" -k1,1n -k2,2n -s -T "$7" -S "$8" --parallel="$9" \
          | python3 "$3" undecorate_vcf "$5" \
          | bcftools view --no-version --threads "$2" -Oz -o "${10}"
      ' _ "$OUT/meta/vcf.list" "$ST_EXTRA" "$HELPER" "$REF.fai" \
          "$MERGE_WORK/header.vcf" "$MERGE_WORK/presort_stats.json" \
          "$MERGE_WORK/sort_tmp" "$VCF_SORT_MEM" "$THREADS" \
          "$OUT/merged/merged.variant_only.tmp.vcf.gz"
      mv -f "$OUT/merged/merged.variant_only.tmp.vcf.gz" "$VARIANT_ONLY"
      index_vcf "$VARIANT_ONLY"
      # 强制顺序门禁：回退数必须为 0，否则中止，绝不进入 Stage A。
      bcftools view --no-version -Ov "$VARIANT_ONLY" \
        | py check_order - "$REF.fai" "$OUT/stats/merged.variant_only.order_audit.json" "$SAMPLE_TABLE" "$MERGE_WORK/presort_stats.json"
      cp -f "$MERGE_WORK/presort_stats.json" "$OUT/stats/merged.variant_only.presort_stats.json"
      rm -rf -- "$MERGE_WORK/sort_tmp" "$MERGE_WORK/header.vcf"
      done_step "$CP/merge_variant_only.done"
    fi

    # M2 (Stage A): 基于原始 reference_evidence 的保守参考基因型重建（彻底替代旧 backfill）
    if ! { [[ -s "$CP/stageA_rebuild.done" ]] && vcf_ok "$STAGEA_VCF" && nonempty "$OUT/stats/stageA_rebuild.audit.tsv"; }; then
      disk_check
      mkdir -p "$MERGE_WORK"
      rm -f -- "$STAGEA_VCF.tmp.vcf.gz"
      log 'M2 (Stage A)：保守参考基因型重建（只接受零非参考支持且 DP==sum(AD) 的可信参考，其余保留缺失）。'
      run_timed "$OUT/logs/${RUN_ID}.stageA_rebuild.time.txt" bash -euo pipefail -c '
        bcftools view --no-version -Ov "$1" \
          | python3 "$2" rebuild "$3" "$4" "$5" \
          | bcftools view --no-version --threads "$6" -Oz -o "$7"
      ' _ "$VARIANT_ONLY" "$HELPER" "$REF.fai" "$OUT/samples" \
          "$OUT/stats/stageA_rebuild.audit.tsv" "$ST_EXTRA" "$STAGEA_VCF.tmp.vcf.gz"
      mv -f "$STAGEA_VCF.tmp.vcf.gz" "$STAGEA_VCF"
      index_vcf "$STAGEA_VCF"
      done_step "$CP/stageA_rebuild.done"
    fi

    # M3 (Stage B): 先独立检查 REF 与 SNP 表示（因 bcftools 1.19 norm -N 跳过 -c e 检查），再 bcftools norm -f REF -c e -N
    if ! { [[ -s "$CP/stageB_norm.done" ]] && vcf_ok "$STAGEB_VCF" && nonempty "$OUT/stats/stageB_refcheck.tsv"; }; then
      disk_check
      rm -f -- "$STAGEB_VCF.tmp.vcf.gz"
      log 'M3 (Stage B Step 1)：独立核对 SNP-only 表示与 FASTA REF 碱基一致。'
      bcftools view --no-version -Ov "$STAGEA_VCF" \
        | py refcheck - "$REF" "$REF.fai" "$OUT/stats/stageB_refcheck.tsv"
      log 'M3 (Stage B Step 2)：执行 bcftools norm -f combined.fa -c e -N。'
      run_timed "$OUT/logs/${RUN_ID}.stageB_norm.time.txt" \
        bcftools norm -f "$REF" -c e -N --threads "$ST_EXTRA" -Oz -o "$STAGEB_VCF.tmp.vcf.gz" "$STAGEA_VCF" \
        2> "$OUT/stats/stageB_norm.log"
      mv -f "$STAGEB_VCF.tmp.vcf.gz" "$STAGEB_VCF"
      index_vcf "$STAGEB_VCF"
      done_step "$CP/stageB_norm.done"
    fi

    # M4 (Stage C): 单倍体队列标签重算 + 终态顺序/位点数门禁 + SHA-256
    if ! { [[ -s "$CP/stageC_recount.done" ]] && vcf_ok "$MERGED" && nonempty "$OUT/stats/merged.stageC_recounted.order_audit.json"; }; then
      disk_check
      rm -f -- "$OUT/merged/merged.stageC_recounted.tmp.vcf.gz"
      log 'M4 (Stage C)：重算单倍体 AC/AN/AF/NS/F_MISSING 与 MIX_SUSPECT。'
      run_timed "$OUT/logs/${RUN_ID}.stageC_recount.time.txt" bash -euo pipefail -c '
        bcftools view --no-version -Ov "$1" \
          | python3 "$2" cohort \
          | bcftools view --no-version --threads "$3" -Oz -o "$4"
      ' _ "$STAGEB_VCF" "$HELPER" "$ST_EXTRA" "$OUT/merged/merged.stageC_recounted.tmp.vcf.gz"
      mv -f "$OUT/merged/merged.stageC_recounted.tmp.vcf.gz" "$MERGED"
      index_vcf "$MERGED"
      bcftools view --no-version -Ov "$MERGED" \
        | py check_order - "$REF.fai" "$OUT/stats/merged.stageC_recounted.order_audit.json" "$SAMPLE_TABLE" "$OUT/stats/merged.variant_only.order_audit.json"
      done_step "$CP/stageC_recount.done"
    fi

    sha256sum "$VARIANT_ONLY" "$VARIANT_ONLY.csi" "$MERGED" "$MERGED.csi" > "$OUT/meta/merged.sha256.tmp"
    mv -f "$OUT/meta/merged.sha256.tmp" "$OUT/meta/merged.sha256"
    rm -rf -- "$MERGE_WORK"
    done_step "$CP/merge.done"
  fi

  bcftools view --no-version -Ov "$MERGED" | py stats "$SAMPLE_TABLE" "$OUT/stats/stageC_unfiltered"
  log "完成联合比对与保守重建（Stage C）：$MERGED"
  log '请核对 stats/merged.variant_only.order_audit.json（backward_edges=0）、stats/stageA_rebuild.audit.tsv、stats/sample_dp_medians.tsv 后，运行 formal_filter_arm64/run_formal_a1.sh 执行正式过滤。'
  exit 0
fi

# 第二阶段（可选简易探索过滤，非批准的 A9 正式过滤口径；正式过滤请使用 formal_filter_arm64/run_formal_a1.sh）
[[ "$FILTER_REVIEWED" == YES ]] || die '先检查 stats/stageC_unfiltered.* 和 all_depth*，设置 FILTER_REVIEWED=YES 后再执行简易 filter；正式过滤请直接运行 formal_filter_arm64/run_formal_a1.sh。'
MERGED="$OUT/merged/merged.stageC_recounted.vcf.gz"
[[ -s "$CP/merge.done" ]] && vcf_ok "$MERGED" || die '请先完成 call 阶段。'
FILTER_KEY=$(printf '%s\n' "$MIN_DP,$MAX_DP,$MIN_QUAL,$MAX_MISSING" | sha256sum | awk '{print $1}')
FINAL="$OUT/merged/exploratory_filtered.vcf.gz"
if ! { [[ -s "$CP/filter.$FILTER_KEY.done" ]] && [[ "$(cat "$OUT/meta/active_filter_key.txt" 2>/dev/null || true)" == "$FILTER_KEY" ]] && vcf_ok "$FINAL"; }; then
  disk_check
  log '[WARN] 当前运行的是简易统一阈值探索过滤，并非 A9 正式过滤口径；正式过滤请使用 formal_filter_arm64/run_formal_a1.sh。'
  bcftools view --no-version -Ov "$MERGED" \
    | py filter "$MIN_DP" "$MAX_DP" "$MIN_QUAL" "$MAX_MISSING" \
    | py cohort \
    | bcftools view --no-version --threads "$ST_EXTRA" -Oz -o "$OUT/merged/exploratory_filtered.tmp.vcf.gz"
  mv -f "$OUT/merged/exploratory_filtered.tmp.vcf.gz" "$FINAL"; index_vcf "$FINAL"
  printf '%s\n' "$FILTER_KEY" > "$OUT/meta/active_filter_key.txt"
  printf 'MIN_DP\tMAX_DP\tMIN_QUAL\tMAX_MISSING\n%s\t%s\t%s\t%s\n' "$MIN_DP" "$MAX_DP" "$MIN_QUAL" "$MAX_MISSING" > "$OUT/meta/filter.used.tsv"
  done_step "$CP/filter.$FILTER_KEY.done"
fi
bcftools view --no-version -Ov "$FINAL" | py stats "$SAMPLE_TABLE" "$OUT/stats/exploratory_final"
bcftools stats "$FINAL" > "$OUT/stats/exploratory_final.bcftools_stats.txt"
sha256sum "$MERGED" "$MERGED.csi" "$FINAL" "$FINAL.csi" > "$OUT/meta/cohort.sha256"
log "完成简易探索过滤: $FINAL"
