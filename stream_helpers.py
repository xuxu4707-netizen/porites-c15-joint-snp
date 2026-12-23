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
