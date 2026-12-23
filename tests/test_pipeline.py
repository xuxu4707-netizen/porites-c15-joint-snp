#!/usr/bin/env python3
"""Comprehensive automated test suite for the optimized C15 joint SNP pipeline."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

OPT_DIR = Path(__file__).resolve().parent.parent
JOINT_SH = OPT_DIR / "joint_snp.sh"
HELPER_PY = OPT_DIR / "stream_helpers.py"
SAMPLES_TSV = OPT_DIR / "samples.tsv"
FORMAL_DIR = OPT_DIR / "formal_filter_arm64"
FORMAL_CPP = FORMAL_DIR / "formal_filter_standalone.cpp"
FORMAL_SH = FORMAL_DIR / "run_formal_a1.sh"
FORMAL_VERIFY = FORMAL_DIR / "verify_formal_standalone.py"

SAMPLES_12 = [
    "JYPT12-5", "JYPT12-4", "JYPT12-3",
    "JYP-4", "JYP-2", "JYP-1",
    "JHPT8-4", "JHPT8-3", "JHPT8-2",
    "JHP-5", "JHP-4", "JHP-2",
]


def find_exe(candidates: list[str]) -> str | None:
    for c in candidates:
        p = shutil.which(c)
        if p:
            return p
        if Path(c).is_file():
            return c
    return None


BASH_EXE = find_exe(["C:/Program Files/Git/bin/bash.exe", "bash"])
GNU_SORT_EXE = find_exe(["C:/Program Files/Git/usr/bin/sort.exe", "/usr/bin/sort", "sort"])


def run_helper(args: list[str], stdin_text: str | bytes = "", binary: bool = False):
    cmd = [sys.executable, str(HELPER_PY), *args]
    if binary:
        inp = stdin_text.encode("utf-8") if isinstance(stdin_text, str) else stdin_text
        return subprocess.run(cmd, input=inp, capture_output=True)
    return subprocess.run(cmd, input=stdin_text, capture_output=True, text=True, encoding="utf-8")


def test_lf_and_sync_and_syntax():
    # 1. Strict Unix LF line endings on all deliverables
    for p in [JOINT_SH, HELPER_PY, SAMPLES_TSV, FORMAL_CPP, FORMAL_SH, FORMAL_VERIFY]:
        raw = p.read_bytes()
        assert b"\r\n" not in raw, f"CRLF found in {p}"
        assert not raw.startswith(b"\xef\xbb\xbf"), f"UTF-8 BOM found in {p}"

    # 2. Byte-for-byte sync between standalone stream_helpers.py and joint_snp.sh heredoc
    sh_text = JOINT_SH.read_text(encoding="utf-8")
    m = re.search(r'cat > "\$HELPER\.tmp" <<\'PY\'\n(.*?)\nPY\nmv -f -- "\$HELPER\.tmp" "\$HELPER"', sh_text, re.S)
    assert m, "Could not locate embedded stream_helpers.py heredoc in joint_snp.sh"
    embedded = m.group(1) + "\n"
    standalone = HELPER_PY.read_text(encoding="utf-8")
    h_emb = hashlib.sha256(embedded.encode("utf-8")).hexdigest()
    h_std = hashlib.sha256(standalone.encode("utf-8")).hexdigest()
    assert h_emb == h_std, f"Embedded helper SHA256 {h_emb} != standalone {h_std}"

    # 3. Scientific parameter freeze checks
    for needle in [
        "FASTP_Q=20",
        "FASTP_UNQUALIFIED_PERCENT=40",
        "FASTP_MIN_LENGTH=50",
        "FASTP_WINDOW=4",
        "FASTP_WINDOW_Q=20",
        "FASTP_COMPRESSION=4",
        "MAPQ=30",
        "BASEQ=20",
        "PILEUP_MAX_DEPTH=1000",
        "MIX_MIN_DP=10",
        "MIX_MIN_MINOR_READS=3",
        "MIX_MINOR_FRACTION=0.20",
        'BWA_K="${BWA_K:-10000000}"',
        "PIPELINE_SCHEMA=2",
        "bcftools merge -m snps",
        "--ploidy 1 -V indels",
        "bcftools norm -f \"$REF\" -c e -N",
    ]:
        assert needle in sh_text, f"Missing frozen scientific constraint: {needle}"
    assert "--missing-to-ref" not in sh_text.split("# 不使用 --missing-to-ref")[0]
    assert "| py backfill" not in sh_text

    # 4. bash -n syntax check
    assert BASH_EXE is not None, "bash not found for syntax check"
    for sh in [JOINT_SH, FORMAL_SH]:
        r = subprocess.run([BASH_EXE, "-n", str(sh)], capture_output=True, text=True)
        assert r.returncode == 0, f"bash -n failed for {sh}: {r.stderr}"
    print("[PASS] test_lf_and_sync_and_syntax")


def test_legacy_backfill_disabled():
    r = run_helper(["backfill", "dummy.fai", "dummy_dir"], "")
    assert r.returncode != 0, "legacy backfill must fail"
    assert "permanently disabled" in r.stderr
    print("[PASS] test_legacy_backfill_disabled")


def make_fai(tmp: Path, contigs: list[tuple[str, str]]) -> tuple[Path, Path]:
    """Write a multi-line wrapped FASTA (width=10) and exact 5-column .fai."""
    fa = tmp / "combined.fa"
    fai = tmp / "combined.fa.fai"
    offset = 0
    fai_lines = []
    with fa.open("wb") as f:
        for name, seq in contigs:
            hdr = f">{name}\n".encode("ascii")
            f.write(hdr)
            offset += len(hdr)
            start_off = offset
            linebases = min(10, len(seq))
            linewidth = linebases + 1
            for i in range(0, len(seq), 10):
                chunk = (seq[i:i + 10] + "\n").encode("ascii")
                f.write(chunk)
                offset += len(chunk)
            fai_lines.append(f"{name}\t{len(seq)}\t{start_off}\t{linebases}\t{linewidth}\n")
    fai.write_text("".join(fai_lines), encoding="utf-8", newline="\n")
    return fa, fai


def test_fai_sort_and_order_audit():
    assert GNU_SORT_EXE is not None, "GNU sort not found"
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        # 25 contigs: HOST_1..2 + SYMB_c00..SYMB_c22
        contigs = [("HOST_1", "ACGTACGTACGT"), ("HOST_2", "TTTTCCCCAAAA")]
        for i in range(23):
            contigs.append((f"SYMB_c{i:02d}", "ACGTACGTACGTACGTACGT"))
        _, fai = make_fai(tmp, contigs)

        # Build a merged VCF mimicking exact 11-backward-edge bug (sample 1 missing 11 contigs appended at tail)
        # Plus deliberately out-of-order ##contig header lines!
        sample1_contigs = [f"SYMB_c{i:02d}" for i in range(12, 23)]  # ranks 14..24
        tail_contigs = [f"SYMB_c{i:02d}" for i in range(11, 0, -1)]  # 11 decreasing contigs -> 11 backward edges!

        hdr_lines = ["##fileformat=VCFv4.2\n", '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n']
        for c in sample1_contigs + tail_contigs:
            hdr_lines.append(f"##contig=<ID={c},length=20>\n")
        hdr_lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES_12) + "\n")

        body_lines = []
        for idx, c in enumerate(sample1_contigs):
            body_lines.append(f"{c}\t5\t.\tA\tG\t50\t.\t.\tGT\t" + "\t".join(["1"] + ["."] * 11) + "\n")
            body_lines.append(f"{c}\t10\t.\tC\tT\t60\t.\t.\tGT\t" + "\t".join(["1"] + ["."] * 11) + "\n")
        for idx, c in enumerate(tail_contigs):
            body_lines.append(f"{c}\t3\t.\tG\tA\t45\t.\t.\tGT\t" + "\t".join(["."] * (idx + 1) + ["1"] + ["."] * (10 - idx)) + "\n")

        unsorted_vcf = "".join(hdr_lines + body_lines)

        # Confirm check_order FAILS on unsorted input
        bad_audit = tmp / "bad.audit.json"
        r_bad = run_helper(["check_order", "-", str(fai), str(bad_audit), str(SAMPLES_TSV)], unsorted_vcf)
        assert r_bad.returncode != 0, "check_order should reject unsorted VCF"
        bad_data = json.loads(bad_audit.read_text(encoding="utf-8"))
        assert bad_data["backward_edges"] == 11, f"expected 11 backward edges, got {bad_data['backward_edges']}"
        assert bad_data["header_contig_backward_edges"] == 11

        # Run decorate_fai -> GNU sort -> undecorate_vcf
        hdr_out = tmp / "header.vcf"
        presort_json = tmp / "presort.json"
        r_dec = run_helper(["decorate_fai", str(fai), str(hdr_out), str(presort_json)], unsorted_vcf)
        assert r_dec.returncode == 0, f"decorate_fai failed: {r_dec.stderr}"
        pre = json.loads(presort_json.read_text(encoding="utf-8"))
        assert pre["records"] == len(body_lines)
        assert pre["pre_sort_backward_edges"] == 11
        assert pre["pre_sort_header_contig_backward_edges"] == 11

        env = os.environ.copy()
        env["LC_ALL"] = "C"
        r_sort = subprocess.run(
            [GNU_SORT_EXE, "-t", "\t", "-k1,1n", "-k2,2n", "-s"],
            input=r_dec.stdout.encode("utf-8"),
            capture_output=True,
            env=env,
        )
        assert r_sort.returncode == 0, f"sort failed: {r_sort.stderr}"

        r_undec = run_helper(["undecorate_vcf", str(hdr_out)], r_sort.stdout, binary=True)
        assert r_undec.returncode == 0, f"undecorate_vcf failed: {r_undec.stderr}"
        sorted_vcf = r_undec.stdout.decode("utf-8")

        # Verify check_order PASSES with 0 backward edges, 0 header backward edges, exact record count & multiset
        good_audit = tmp / "good.audit.json"
        r_good = run_helper(
            ["check_order", "-", str(fai), str(good_audit), str(SAMPLES_TSV), str(presort_json)],
            sorted_vcf,
        )
        assert r_good.returncode == 0, f"check_order failed on sorted VCF: {r_good.stderr}"
        gd = json.loads(good_audit.read_text(encoding="utf-8"))
        assert gd["status"] == "PASS"
        assert gd["backward_edges"] == 0
        assert gd["contig_reentries"] == 0
        assert gd["unknown_contigs"] == 0
        assert gd["header_contig_backward_edges"] == 0
        assert gd["records"] == len(body_lines)

        sorted_body = [l + "\n" for l in sorted_vcf.splitlines() if not l.startswith("#")]
        assert sorted(sorted_body) == sorted(body_lines), "Multiset of VCF body lines changed!"

        # Negative checks: record count mismatch, wrong sample order, contig reentry, unknown contig
        r_cnt = run_helper(["check_order", "-", str(fai), str(tmp / "c.json"), str(SAMPLES_TSV), "999"], sorted_vcf)
        assert r_cnt.returncode != 0

        swapped_hdr = sorted_vcf.replace("JYPT12-5\tJYPT12-4", "JYPT12-4\tJYPT12-5")
        r_smp = run_helper(["check_order", "-", str(fai), str(tmp / "s.json"), str(SAMPLES_TSV)], swapped_hdr)
        assert r_smp.returncode != 0

        # Zero-record VCF through decorate_fai -> sort -> undecorate_vcf
        empty_vcf = "".join(hdr_lines)
        hdr_out2 = tmp / "header_empty.vcf"
        pre2 = tmp / "pre_empty.json"
        r_d0 = run_helper(["decorate_fai", str(fai), str(hdr_out2), str(pre2)], empty_vcf)
        assert r_d0.returncode == 0 and r_d0.stdout == ""
        r_u0 = run_helper(["undecorate_vcf", str(hdr_out2)], b"", binary=True)
        assert r_u0.returncode == 0
        assert "#CHROM\tPOS\t" in r_u0.stdout.decode("utf-8")
    print("[PASS] test_fai_sort_and_order_audit")


def test_stageA_rebuild_exhaustive():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        contigs = [("SYMB_1", "ACGTACGTACGTACGTACGT"), ("SYMB_2", "TGCATGCATGCATGCATGCA")]
        _, fai = make_fai(tmp, contigs)
        evdir = tmp / "samples"
        evdir.mkdir()

        # Use 2 samples S1, S2 to test every Stage A decision branch cleanly
        # Sites:
        # 1) SYMB_1:1 A->G : S1 native(1, GQ=99), S2 trusted pure ref (ref='=', DP=10, AD=10, ADF=5, ADR=5, MX=0, SAF=0)
        # 2) SYMB_1:5 A->G,T (multiallelic): S1 trusted pure ref (ref='A', alt='.', DP=8, AD=8, ADF=., ADR=.), S2 withdrawn nonref_count_present (alt='G', DP=10, AD=7,3)
        # 3) SYMB_1:9 A->C : S1 trusted via RLE [7,12], S2 withdrawn ref_count_ne_effective_depth (DP=10, AD=8)
        # 4) SYMB_1:11 G->T : S1 trusted via SAME RLE [7,12], S2 withdrawn mx_or_saf_conflict (MX=1)
        # 5) SYMB_1:15 G->A : S1 withdrawn adf_adr_conflict (ADF+ADR != AD), S2 withdrawn ad_incomplete (AD=.)
        # 6) SYMB_1:17 A->T : S1 withdrawn dp_zero (DP=0), S2 withdrawn ref_mismatch (ev.ref='C')
        # 7) SYMB_2:3 G->A : S1 no_evidence, S2 withdrawn saf>0 (MX=0, SAF=0.25)
        ev_hdr = "chrom\tstart\tend\tref\talt\tDP\tAD\tADF\tADR\tGQ\tMX\tSAF\n"
        s1_ev = [
            "SYMB_1\t5\t5\tA\t.\t8\t8\t.\t.\t40\t0\t0\n",
            "SYMB_1\t7\t12\t=\t.\t6\t6\t3\t3\t35\t0\t0\n",
            "SYMB_1\t15\t15\tG\t.\t10\t10\t4\t4\t50\t0\t0\n",
            "SYMB_1\t17\t17\tA\t.\t0\t0\t0\t0\t10\t0\t0\n",
        ]
        s2_ev = [
            "SYMB_1\t1\t1\t=\t.\t10\t10\t5\t5\t50\t0\t0\n",
            "SYMB_1\t5\t5\tA\tG\t10\t7,3\t4,1\t3,2\t20\t0\t0.3\n",
            "SYMB_1\t9\t9\t=\t.\t10\t8\t4\t4\t20\t0\t0\n",
            "SYMB_1\t11\t11\t=\t.\t10\t10\t5\t5\t50\t1\t0\n",
            "SYMB_1\t15\t15\t=\t.\t10\t.\t.\t.\t10\t0\t0\n",
            "SYMB_1\t17\t17\tC\t.\t10\t10\t5\t5\t50\t0\t0\n",
            "SYMB_2\t3\t3\t=\t.\t10\t10\t5\t5\t50\t0\t0.25\n",
        ]
        for sname, rows in [("S1", s1_ev), ("S2", s2_ev)]:
            sd = evdir / sname
            sd.mkdir()
            with gzip.open(sd / "reference_evidence.tsv.gz", "wt", encoding="utf-8", newline="\n") as f:
                f.write(ev_hdr + "".join(rows))

        vcf_in = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=SYMB_1,length=20>\n"
            "##contig=<ID=SYMB_2,length=20>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
            "SYMB_1\t1\t.\tA\tG\t60\t.\tDP=20;AC=1\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t1:10:0,10:0,5:0,5:99:0:0\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t5\t.\tA\tG,T\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t9\t.\tA\tC\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t11\t.\tG\tT\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t15\t.\tG\tA\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t17\t.\tA\tT\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_2\t3\t.\tG\tA\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
        )
        audit = tmp / "stageA.audit.tsv"
        r = run_helper(["rebuild", str(fai), str(evdir), str(audit)], vcf_in)
        assert r.returncode == 0, f"Stage A rebuild failed: {r.stderr}"

        recs = [l.split("\t") for l in r.stdout.splitlines() if not l.startswith("#")]
        assert len(recs) == 7

        def cell(rec, idx):
            return dict(zip(rec[8].split(":"), rec[9 + idx].split(":")))

        # Site 1: S1 native, S2 trusted ref (GQ=., AD=10,0 derived zero!)
        c10, c11 = cell(recs[0], 0), cell(recs[0], 1)
        assert c10["GT"] == "1" and c10["GQ"] == "99" and c10["GTSRC"] == "native"
        assert c11["GT"] == "0" and c11["GQ"] == "." and c11["GTSRC"] == "evidence_ref" and c11["AD"] == "10,0" and c11["ADF"] == "5,0"
        assert recs[0][7] == "."  # stale DP/AC stripped

        # Site 2: S1 trusted (multiallelic derived zero AD=8,0,0, ADF/ADR stay .,.,.), S2 withdrawn nonref_count_present (unlisted T -> '.' NOT '0'!)
        c20, c21 = cell(recs[1], 0), cell(recs[1], 1)
        assert c20["GT"] == "0" and c20["GTSRC"] == "evidence_ref" and c20["AD"] == "8,0,0" and c20["ADF"] == ".,.,."
        assert c21["GT"] == "." and c21["GTSRC"] == "withdrawn" and c21["GTWHY"] == "nonref_count_present"
        assert c21["AD"] == "7,3,." and c21["EVID_ALT"] == "G" and c21["EVID_AD"] == "7,3" and c21["GQ"] == "."

        # Site 3 & 4: S1 RLE [7,12] covers BOTH pos 9 and pos 11!
        assert cell(recs[2], 0)["GT"] == "0" and cell(recs[2], 0)["GTSRC"] == "evidence_ref"
        assert cell(recs[3], 0)["GT"] == "0" and cell(recs[3], 0)["GTSRC"] == "evidence_ref"
        assert cell(recs[2], 1)["GT"] == "." and cell(recs[2], 1)["GTWHY"] == "ref_count_ne_effective_depth"
        assert cell(recs[3], 1)["GT"] == "." and cell(recs[3], 1)["GTWHY"] == "mx_or_saf_conflict" and cell(recs[3], 1)["MX"] == "1"

        # Site 5: S1 adf_adr_conflict, S2 ad_incomplete
        assert cell(recs[4], 0)["GT"] == "." and cell(recs[4], 0)["GTWHY"] == "adf_adr_conflict"
        assert cell(recs[4], 1)["GT"] == "." and cell(recs[4], 1)["GTWHY"] == "ad_incomplete"

        # Site 6: S1 dp_zero, S2 ref_mismatch
        assert cell(recs[5], 0)["GT"] == "." and cell(recs[5], 0)["GTWHY"] == "dp_zero_or_negative"
        assert cell(recs[5], 1)["GT"] == "." and cell(recs[5], 1)["GTWHY"] == "ref_mismatch"

        # Site 7: S1 no_evidence, S2 saf>0 conflict
        assert cell(recs[6], 0)["GT"] == "." and cell(recs[6], 0)["GTSRC"] == "no_evidence"
        assert cell(recs[6], 1)["GT"] == "." and cell(recs[6], 1)["GTWHY"] == "mx_or_saf_conflict"

        # Out-of-order target VCF MUST fail with target_vcf_out_of_order
        ooo_vcf = vcf_in.replace(
            "SYMB_2\t3\t.\tG\tA\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n",
            "SYMB_2\t3\t.\tG\tA\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t18\t.\tC\tT\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\t.:.:.:.:.:.:.:.\n",
        )
        r_ooo = run_helper(["rebuild", str(fai), str(evdir), str(tmp / "ooo.tsv")], ooo_vcf)
        assert r_ooo.returncode != 0 and "target_vcf_out_of_order" in r_ooo.stderr

        # Duplicate Stage A must fail
        r_dup = run_helper(["rebuild", str(fai), str(evdir), str(tmp / "dup.tsv")], r.stdout)
        assert r_dup.returncode != 0 and "GTSRC" in r_dup.stderr

        # Trailing out-of-order evidence after last VCF site must be caught by validate_rest()
        with gzip.open(evdir / "S1" / "reference_evidence.tsv.gz", "wt", encoding="utf-8", newline="\n") as f:
            f.write(ev_hdr + "".join(s1_ev) + "SYMB_2\t10\t12\t=\t.\t5\t5\t2\t3\t20\t0\t0\nSYMB_2\t11\t13\t=\t.\t5\t5\t2\t3\t20\t0\t0\n")
        r_ov = run_helper(["rebuild", str(fai), str(evdir), str(tmp / "ov.tsv")], vcf_in)
        assert r_ov.returncode != 0 and "evidence_overlap" in r_ov.stderr
    print("[PASS] test_stageA_rebuild_exhaustive")


def test_stageB_refcheck_and_stageC_cohort():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        # Line 1: ACGTACGTAC (1..10), Line 2: GTACGTACGT (11..20), Line 3: AACC (21..24)
        seq1 = "ACGTACGTACGTACGTACGTAACC"
        seq2 = "ttggccaaTTGGCCAA"
        fa, fai = make_fai(tmp, [("SYMB_1", seq1), ("SYMB_2", seq2)])

        good_vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
            "SYMB_1\t1\t.\tA\tG\t50\t.\t.\tGT:MX\t0:0\t1:0\t.:1\n"
            "SYMB_1\t11\t.\tG\tA,C\t50\t.\t.\tGT:MX\t1:0\t2:0\t0:0\n"
            "SYMB_1\t24\t.\tC\tT\t50\t.\t.\tGT:MX\t.:0\t.:0\t.:0\n"
            "SYMB_2\t1\t.\tT\tA\t50\t.\t.\tGT:MX\t1:0\t1:0\t1:0\n"
        )
        rep = tmp / "refcheck.tsv"
        r = run_helper(["refcheck", "-", str(fa), str(fai), str(rep)], good_vcf)
        assert r.returncode == 0, f"refcheck failed on valid SNPs: {r.stderr}"
        assert "n_errors\t0" in rep.read_text(encoding="utf-8")

        # Negative refcheck tests
        bad_cases = [
            ("REF mismatch", "SYMB_1\t1\t.\tC\tG\t50\t.\t.\tGT\t1\n"),
            ("REF indel", "SYMB_1\t1\t.\tAC\tG\t50\t.\t.\tGT\t1\n"),
            ("ALT indel", "SYMB_1\t1\t.\tA\tGT\t50\t.\t.\tGT\t1\n"),
            ("symbolic ALT", "SYMB_1\t1\t.\tA\t<NON_REF>\t50\t.\t.\tGT\t1\n"),
            ("ALT == REF", "SYMB_1\t1\t.\tA\tA\t50\t.\t.\tGT\t1\n"),
            ("duplicate ALT", "SYMB_1\t1\t.\tA\tG,G\t50\t.\t.\tGT\t1\n"),
            ("missing ALT", "SYMB_1\t1\t.\tA\t.\t50\t.\t.\tGT\t1\n"),
            ("POS out of range", "SYMB_1\t25\t.\tA\tG\t50\t.\t.\tGT\t1\n"),
            ("unknown contig", "SYMB_99\t1\t.\tA\tG\t50\t.\t.\tGT\t1\n"),
        ]
        for label, bad_row in bad_cases:
            bv = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + bad_row
            rb = run_helper(["refcheck", "-", str(fa), str(fai), str(tmp / "bad_ref.tsv")], bv)
            assert rb.returncode != 0, f"refcheck should fail on {label}"

        # Stage C cohort recount test
        rc = run_helper(["cohort"], good_vcf)
        assert rc.returncode == 0, f"cohort failed: {rc.stderr}"
        crecs = [l.split("\t") for l in rc.stdout.splitlines() if not l.startswith("#")]
        assert "AC=1;AN=2;AF=0.5;NS=2;F_MISSING=0.33333333;MIX_SUSPECT" == crecs[0][7], crecs[0][7]
        assert "AC=1,1;AN=3;AF=0.33333333,0.33333333;NS=3;F_MISSING=0" == crecs[1][7], crecs[1][7]
        assert "AC=0;AN=0;AF=.;NS=0;F_MISSING=1" == crecs[2][7], crecs[2][7]
        assert "AC=3;AN=3;AF=1;NS=3;F_MISSING=0" == crecs[3][7], crecs[3][7]

        # Reject diploid GT and out-of-range allele
        r_dip = run_helper(["cohort"], "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nSYMB_1\t1\t.\tA\tG\t50\t.\t.\tGT\t0/1\n")
        assert r_dip.returncode != 0
        r_oob = run_helper(["cohort"], "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nSYMB_1\t1\t.\tA\tG\t50\t.\t.\tGT\t2\n")
        assert r_oob.returncode != 0
    print("[PASS] test_stageB_refcheck_and_stageC_cohort")


def test_depth_medians_and_formal_verifier():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        hist = tmp / "all_depth_hist.tsv"
        # JHP-2: DP=0 has 1000 sites (excluded), DP=6 has 4, DP=7 has 3, DP=8 has 4 -> positive total=11, median=7, 2x=14
        hist.write_text(
            "sample\tDP\tsites\n"
            "JHP-2\t0\t1000\n"
            "JHP-2\t6\t4\n"
            "JHP-2\t7\t3\n"
            "JHP-2\t8\t4\n"
            "JYPT12-3\t0\t500\n"
            "JYPT12-3\t10\t10\n",
            encoding="utf-8",
            newline="\n",
        )
        out = tmp / "medians.tsv"
        r = run_helper(["depth_medians", str(hist), str(out)])
        assert r.returncode == 0, r.stderr
        rows = [l.split("\t") for l in out.read_text(encoding="utf-8").splitlines()]
        assert rows[1] == ["JHP-2", "11", "7", "14"], rows
        assert rows[2] == ["JYPT12-3", "10", "10", "20"], rows

        # Import verify_formal_standalone and test boundary rules + full 4-dataset cross-verification
        sys.path.insert(0, str(FORMAL_DIR))
        import verify_formal_standalone as vf

        # A9 JHP-2 (min=4, max=14)
        assert vf.classify_cell_independent({"GT": "0", "DP": "4", "AD": "4,0", "MX": "0"}, "JHP-2") == ("0", "keep")
        assert vf.classify_cell_independent({"GT": "0", "DP": "3", "AD": "3,0", "MX": "0"}, "JHP-2") == (".", "dp_low")
        assert vf.classify_cell_independent({"GT": "1", "DP": "14", "AD": "0,14", "MX": "0"}, "JHP-2") == ("1", "keep")
        assert vf.classify_cell_independent({"GT": "1", "DP": "15", "AD": "0,15", "MX": "0"}, "JHP-2") == (".", "dp_high")
        assert vf.classify_cell_independent({"GT": "1", "DP": "10", "AD": "1,9", "MX": "0"}, "JHP-2") == ("1", "keep")
        assert vf.classify_cell_independent({"GT": "1", "DP": "9", "AD": "1,8", "MX": "0"}, "JHP-2") == (".", "gt_not_major_or_frac_lt_0.9")
        assert vf.classify_cell_independent({"GT": "0", "DP": "10", "AD": "1,9", "MX": "0"}, "JHP-2") == (".", "gt_not_major_or_frac_lt_0.9")
        assert vf.classify_cell_independent({"GT": "1", "DP": "10", "AD": "0,10", "MX": "1"}, "JHP-2") == (".", "mx_flagged")
        assert vf.classify_cell_independent({"GT": "1", "DP": "10", "AD": "0,9", "MX": "0"}, "JHP-2") == (".", "dp_ad_mismatch")
        # Low-depth JYP-2 (min=1, no upper cap)
        assert vf.classify_cell_independent({"GT": "1", "DP": "1", "AD": "0,1", "MX": "0"}, "JYP-2") == ("1", "keep")
        assert vf.classify_cell_independent({"GT": "0", "DP": "500", "AD": "500,0", "MX": "0"}, "JYP-2") == ("0", "keep")
        assert vf.classify_cell_independent({"GT": "0", "DP": "10", "AD": "10,0", "MX": "1"}, "JYP-2") == (".", "mx_flagged")

        # Synthesize a complete formal_out directory and run verify_outputs(bcftools=None)
        froot = tmp / "formal_out"
        (froot / "work").mkdir(parents=True)
        (froot / "output").mkdir(parents=True)
        hdr = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=SYMB_1,length=100>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES_12) + "\n"
        )
        # Site 1: A9 complete 9/9, MAC=2 (2 ALT, 7 REF), low-depth 1 missing
        # SAMPLES_12 order: JYPT12-5(A9), JYPT12-4(A9), JYPT12-3(A9), JYP-4(low), JYP-2(low), JYP-1(A9),
        #                   JHPT8-4(A9), JHPT8-3(low), JHPT8-2(A9), JHP-5(A9), JHP-4(A9), JHP-2(A9)
        s1_cells = [
            "1:10:0,10:0:native", "1:10:0,10:0:native", "0:10:10,0:0:evidence_ref",
            ".:.:.:.:no_evidence", "1:2:0,2:0:native", "0:10:10,0:0:evidence_ref",
            "0:10:10,0:0:evidence_ref", "0:1:1,0:0:evidence_ref", "0:10:10,0:0:evidence_ref",
            "0:10:10,0:0:evidence_ref", "0:10:10,0:0:evidence_ref", "0:10:10,0:0:evidence_ref",
        ]
        # Site 2: A9 8/9 (JYPT12-5 masked by MX=1!), MAC=1 (JYPT12-4=1, rest 7=0)
        s2_cells = [
            "1:10:0,10:1:native", "1:10:0,10:0:native", "0:10:10,0:0:evidence_ref",
            ".:.:.:.:no_evidence", ".:.:.:.:no_evidence", "0:10:10,0:0:evidence_ref",
            "0:10:10,0:0:evidence_ref", ".:.:.:.:no_evidence", "0:10:10,0:0:evidence_ref",
            "0:10:10,0:0:evidence_ref", "0:10:10,0:0:evidence_ref", "0:10:10,0:0:evidence_ref",
        ]
        src_lines = [
            "SYMB_1\t10\t.\tA\tG\t60\t.\tAC=3;AN=11;AF=0.272727;NS=11;F_MISSING=0.083333\tGT:DP:AD:MX:GTSRC\t" + "\t".join(s1_cells) + "\n",
            "SYMB_1\t20\t.\tC\tT\t50\t.\tAC=2;AN=9;AF=0.222222;NS=9;F_MISSING=0.25;MIX_SUSPECT\tGT:DP:AD:MX:GTSRC\t" + "\t".join(s2_cells) + "\n",
        ]
        (froot / "work" / "selected_source.vcf").write_text(hdr + "".join(src_lines), encoding="utf-8", newline="\n")

        # Expected outputs:
        # A9_mac1: site1 + site2 (2); A9_mac2: site1 (1); A9_complete9_mac1: site1 (1); A9_complete9_mac2: site1 (1)
        out_hdr = hdr.replace(
            "#CHROM\t",
            '##FORMAT=<ID=C15FT,Number=1,Type=String,Description="reason">\n#CHROM\t',
        )
        out_s1 = (
            "SYMB_1\t10\t.\tA\tG\t60\t.\tC15_A9_AN=9;C15_A9_AC=2;C15_A9_MAC=2;C15_A9_NMISS=0;"
            "AC=3;AN=11;AF=0.27272727;NS=11;F_MISSING=0.08333333\tGT:DP:AD:MX:GTSRC:C15FT\t"
            + "\t".join([c + (":already_missing" if c.startswith(".") else ":keep") for c in s1_cells]) + "\n"
        )
        s2_out_cells = []
        for idx, c in enumerate(s2_cells):
            if idx == 0:
                s2_out_cells.append("." + c[1:] + ":mx_flagged")
            elif c.startswith("."):
                s2_out_cells.append(c + ":already_missing")
            else:
                s2_out_cells.append(c + ":keep")
        out_s2 = (
            "SYMB_1\t20\t.\tC\tT\t50\t.\tMIX_SUSPECT;C15_A9_AN=8;C15_A9_AC=1;C15_A9_MAC=1;C15_A9_NMISS=1;"
            "AC=1;AN=8;AF=0.125;NS=8;F_MISSING=0.33333333\tGT:DP:AD:MX:GTSRC:C15FT\t"
            + "\t".join(s2_out_cells) + "\n"
        )
        ds_rows = {
            "A9_mac1.all12": [out_s1, out_s2],
            "A9_mac2.all12": [out_s1],
            "A9_complete9_mac1.all12": [out_s1],
            "A9_complete9_mac2.all12": [out_s1],
        }
        for ds, rows_ds in ds_rows.items():
            with gzip.open(froot / "output" / f"{ds}.vcf.gz", "wt", encoding="utf-8", newline="\n") as f:
                f.write(out_hdr + "".join(rows_ds))

        (froot / "work" / "step_counts.tsv").write_text(
            "stage\tn_sites\n"
            "A9_mac1.all12\t2\n"
            "A9_mac2.all12\t1\n"
            "A9_complete9_mac1.all12\t1\n"
            "A9_complete9_mac2.all12\t1\n",
            encoding="utf-8",
            newline="\n",
        )
        miss_lines = ["stage\tsample\tgroup\tn_sites\tn_missing\tmissing_rate\n"]
        for ds, n_s in [("A9_mac1.all12", 2), ("A9_mac2.all12", 1), ("A9_complete9_mac1.all12", 1), ("A9_complete9_mac2.all12", 1)]:
            for s in SAMPLES_12:
                grp = "A9" if s in vf.MEDIAN else "lowdepth_exploratory"
                if ds == "A9_mac1.all12":
                    m = {"JYPT12-5": 1, "JYP-4": 2, "JYP-2": 1, "JHPT8-3": 1}.get(s, 0)
                else:
                    m = {"JYP-4": 1}.get(s, 0)
                miss_lines.append(f"{ds}\t{s}\t{grp}\t{n_s}\t{m}\t{m / n_s:.12g}\n")
        (froot / "work" / "sample_missingness.tsv").write_text("".join(miss_lines), encoding="utf-8", newline="\n")

        res = vf.verify_outputs(froot, bcftools=None)
        assert res["status"] == "PASS"
    print("[PASS] test_depth_medians_and_formal_verifier")


def test_bash_m1_pipe_and_other_modes():
    assert BASH_EXE is not None and GNU_SORT_EXE is not None
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        # 0. Verify exact `bash -euo pipefail -c '... sort -t "$(printf "\t")" ...'` quoting as written in joint_snp.sh
        probe_sh = tmp / "probe_sort.sh"
        probe_sh.write_text(
            '#!/usr/bin/env bash\nset -euo pipefail\n'
            'bash -euo pipefail -c \'\n'
            '  printf "2\\t10\\tb\\n1\\t20\\ta\\n1\\t5\\tc\\n" \\\n'
            '    | LC_ALL=C "$1" -t "$(printf "\\t")" -k1,1n -k2,2n -s\n'
            '\' _ "$1"\n',
            encoding="utf-8",
            newline="\n",
        )
        r_probe = subprocess.run([BASH_EXE, str(probe_sh), GNU_SORT_EXE], capture_output=True, text=True)
        assert r_probe.returncode == 0 and r_probe.stdout == "1\t5\tc\n1\t20\ta\n2\t10\tb\n", (
            r_probe.returncode, r_probe.stdout, r_probe.stderr
        )
        # Also syntax-check every nested `bash -euo pipefail -c '...'` block inside joint_snp.sh
        sh_text = JOINT_SH.read_text(encoding="utf-8")
        nested = re.findall(r"bash -euo pipefail -c '\n(.*?)\n      ' _ ", sh_text, re.S)
        assert len(nested) == 3, f"expected 3 nested bash -c pipelines (M1/M2/M4), got {len(nested)}"
        for idx_n, body_n in enumerate(nested):
            r_in = subprocess.run([BASH_EXE, "-n"], input=body_n, capture_output=True, text=True)
            assert r_in.returncode == 0, f"nested bash -c #{idx_n} syntax error: {r_in.stderr}"

        # 1. Test exact bash -euo pipefail M1 sort snippet used in joint_snp.sh
        contigs = [("HOST_1", "ACGTACGTACGT"), ("SYMB_1", "ACGTACGTACGTACGTACGT"), ("SYMB_2", "TGCATGCATGCATGCATGCA")]
        _, fai = make_fai(tmp, contigs)
        unsorted = tmp / "unsorted.vcf"
        sorted_out = tmp / "sorted.vcf"
        hdr_out = tmp / "header.vcf"
        pre_json = tmp / "presort.json"
        sort_tmp = tmp / "sort_tmp"
        sort_tmp.mkdir()
        unsorted.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=SYMB_2,length=20>\n"
            "##contig=<ID=SYMB_1,length=20>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES_12) + "\n"
            "SYMB_2\t10\t.\tG\tA\t50\t.\t.\tGT\t" + "\t".join(["1"] + ["."] * 11) + "\n"
            "SYMB_1\t15\t.\tG\tT\t50\t.\t.\tGT\t" + "\t".join(["."] + ["1"] + ["."] * 10) + "\n"
            "SYMB_1\t5\t.\tA\tC\t50\t.\t.\tGT\t" + "\t".join(["."] + ["1"] + ["."] * 10) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        # Run exact bash snippet (replacing bcftools with cat)
        cmd = [
            BASH_EXE, "-e", "-u", "-o", "pipefail", "-c",
            'cat "$1" '
            '| "$2" "$3" decorate_fai "$4" "$5" "$6" '
            '| LC_ALL=C "$7" -t "$(printf "\\t")" -k1,1n -k2,2n -s -T "$8" -S 64M --parallel=2 '
            '| "$2" "$3" undecorate_vcf "$5" > "$9"',
            "_",
            str(unsorted), sys.executable, str(HELPER_PY), str(fai),
            str(hdr_out), str(pre_json), GNU_SORT_EXE, str(sort_tmp), str(sorted_out),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True)
        assert r.returncode == 0, f"bash M1 pipe failed: {r.stderr}"
        audit_json = tmp / "m1.audit.json"
        r_chk = run_helper(["check_order", str(sorted_out), str(fai), str(audit_json), str(SAMPLES_TSV), str(pre_json)])
        assert r_chk.returncode == 0, f"check_order after bash M1 pipe failed: {r_chk.stderr}"
        body = [l.split("\t")[:2] for l in sorted_out.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
        assert body == [["SYMB_1", "5"], ["SYMB_1", "15"], ["SYMB_2", "10"]], body

        # 2. Test reference + preflight (with 12 dummy fq.gz + host.fna + symb.tgz)
        import tarfile
        raw_dir = tmp / "raw"
        raw_dir.mkdir()
        for s in SAMPLES_12:
            for end in (1, 2):
                with gzip.open(raw_dir / f"{s}_R{end}.fq.gz", "wt", encoding="utf-8", newline="\n") as fq:
                    fq.write(f"@{s}_read1/{end}\nACGTACGTAC\n+\nIIIIIIIIII\n")
        host_fa = tmp / "host.fna"
        host_fa.write_text(">h1 desc\nacgtACGT\n", encoding="utf-8", newline="\n")
        symb_fna = tmp / "SymbC15_plutea_v2.1.fna"
        symb_fna.write_text(">s1\nTGCATGCA\n", encoding="utf-8", newline="\n")
        symb_tgz = tmp / "SymbC15_plutea_v2.1.fna.tgz"
        with tarfile.open(symb_tgz, "w:gz") as tf:
            tf.add(symb_fna, arcname="SymbC15_plutea_v2.1.fna")

        r_pre = run_helper([
            "preflight", str(SAMPLES_TSV), str(raw_dir), str(host_fa), str(symb_tgz),
            "", "1G", "4", "5", "200", "30", "0.25", "4G", "20",
        ])
        assert r_pre.returncode == 0 and r_pre.stdout.strip() == "SymbC15_plutea_v2.1.fna", (r_pre.stdout, r_pre.stderr)

        comb_fa = tmp / "comb.fa"
        cmap = tmp / "cmap.tsv"
        r_ref = run_helper(["reference", str(host_fa), str(symb_tgz), "SymbC15_plutea_v2.1.fna", str(comb_fa), str(cmap)])
        assert r_ref.returncode == 0, r_ref.stderr
        assert ">HOST_h1\nACGTACGT\n>SYMB_s1\nTGCATGCA\n" == comb_fa.read_text(encoding="utf-8")

        # 3. Test evidence -> rebuild round-trip (ensuring evidence RLE output feeds cleanly into Stage A rebuild)
        mix_gz = tmp / "mixed_suspects.tsv.gz"
        with gzip.open(mix_gz, "wt", encoding="utf-8", newline="\n") as mf:
            mf.write("sample\tchrom\tpos\tref\talt\tDP\tAD\tADF\tADR\tsecond_allele_fraction\n")
            mf.write("S1\tSYMB_1\t5\tA\tG\t10\t7,3\t4,1\t3,2\t0.3\n")
        ev_out = tmp / "ev_samples" / "S1" / "reference_evidence.tsv.gz"
        ev_out.parent.mkdir(parents=True)
        call_stream = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "SYMB_1\t1\t.\tA\t.\t.\t.\t.\tGT:DP:AD:ADF:ADR:GQ\t0:10:10:5:5:50\n"
            "SYMB_1\t2\t.\tC\t.\t.\t.\t.\tGT:DP:AD:ADF:ADR:GQ\t0:10:10:5:5:50\n"
            "SYMB_1\t5\t.\tA\tG\t.\t.\t.\tGT:DP:AD:ADF:ADR:GQ\t0:10:7,3:4,1:3,2:20\n"
        )
        r_ev = run_helper(["evidence", str(mix_gz), str(fai), str(ev_out)], call_stream)
        assert r_ev.returncode == 0, r_ev.stderr
        # Feed generated evidence directly into Stage A rebuild
        target_vcf = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=SYMB_1,length=20>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "SYMB_1\t1\t.\tA\tG\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t2\t.\tC\tT\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\n"
            "SYMB_1\t5\t.\tA\tG\t60\t.\t.\tGT:DP:AD:ADF:ADR:GQ:MX:SAF\t.:.:.:.:.:.:.:.\n"
        )
        r_rb = run_helper(["rebuild", str(fai), str(tmp / "ev_samples"), str(tmp / "rt.audit.tsv")], target_vcf)
        assert r_rb.returncode == 0, r_rb.stderr
        rbrecs = [l.split("\t") for l in r_rb.stdout.splitlines() if not l.startswith("#")]
        gts = [dict(zip(rec[8].split(":"), rec[9].split(":"))) for rec in rbrecs]
        assert gts[0]["GT"] == "0" and gts[0]["GTSRC"] == "evidence_ref"
        assert gts[1]["GT"] == "0" and gts[1]["GTSRC"] == "evidence_ref"
        assert gts[2]["GT"] == "." and gts[2]["GTSRC"] == "withdrawn" and gts[2]["GTWHY"] == "nonref_count_present"
    print("[PASS] test_bash_m1_pipe_and_other_modes")


def test_batch_6sample_mode():
    """Verify 6-sample batch mode, resume checkpoints, premature-merge guards, and strict pilot parsing."""
    import tarfile

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        host = tmp / "host.fna"
        host.write_text(">h1\nACGTACGT\n", encoding="utf-8", newline="\n")
        sf = tmp / "SymbC15.fna"
        sf.write_text(">s1\nTGCATGCA\n", encoding="utf-8", newline="\n")
        tgz = tmp / "symb.fna.tgz"
        with tarfile.open(tgz, "w:gz") as tf:
            tf.add(sf, arcname="SymbC15.fna")

        def make_case(sub: str, present: list[str], completed: list[str], ready: list[str] = (), empty_cp: list[str] = ()):
            d = tmp / sub
            raw = d / "raw"
            cp = d / "cp"
            raw.mkdir(parents=True)
            cp.mkdir(parents=True)
            for s in present:
                for end in (1, 2):
                    with gzip.open(raw / f"{s}_R{end}.fq.gz", "wt", encoding="utf-8", newline="\n") as fq:
                        fq.write(f"@{s}/{end}\nACGTACGTAC\n+\nIIIIIIIIII\n")
            for s in completed:
                (cp / f"{s}.complete").write_text("2026-12-10T00:00:00+08:00\n", encoding="utf-8")
            for s in ready:
                (cp / f"{s}.ready_to_delete").write_text("2026-12-10T00:00:00+08:00\n", encoding="utf-8")
            for s in empty_cp:
                (cp / f"{s}.complete").write_text("", encoding="utf-8")
            return raw, cp

        def run_pre(raw: Path, cp: Path, extra_env: dict[str, str]):
            env = os.environ.copy()
            for k in ("BATCH_ALLOW_MISSING_RAW", "BATCH_CHECKPOINT_DIR", "BATCH_MODE", "BATCH_PILOT_LIST"):
                env.pop(k, None)
            env.update(extra_env)
            return subprocess.run(
                [
                    sys.executable, str(HELPER_PY), "preflight",
                    str(SAMPLES_TSV), str(raw), str(host), str(tgz),
                    "", "1G", "4", "5", "200", "30", "0.25", "4G", "20",
                ],
                capture_output=True, text=True, encoding="utf-8", env=env,
            )

        # 1. Default BATCH_ALLOW_MISSING_RAW=NO rejects missing raw
        raw1, cp1 = make_case("c1", SAMPLES_12[:6], [])
        r = run_pre(raw1, cp1, {"BATCH_CHECKPOINT_DIR": str(cp1), "BATCH_MODE": "pilot", "BATCH_PILOT_LIST": ",".join(SAMPLES_12[:6])})
        assert r.returncode != 0

        # 2. Invalid BATCH_ALLOW_MISSING_RAW (e.g., lowercase 'yes') is rejected loudly
        r = run_pre(raw1, cp1, {
            "BATCH_ALLOW_MISSING_RAW": "yes", "BATCH_CHECKPOINT_DIR": str(cp1),
            "BATCH_MODE": "pilot", "BATCH_PILOT_LIST": ",".join(SAMPLES_12[:6]),
        })
        assert r.returncode != 0 and "YES" in r.stderr

        # 3. Batch 1 pilot (6 present, 6 absent) PASSES
        r = run_pre(raw1, cp1, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp1),
            "BATCH_MODE": "pilot", "BATCH_PILOT_LIST": ",".join(SAMPLES_12[:6]),
        })
        assert r.returncode == 0, r.stderr

        # 4. Batch 2 call (first 6 .complete & deleted, last 6 present) PASSES
        raw2, cp2 = make_case("c2", SAMPLES_12[6:], SAMPLES_12[:6])
        r = run_pre(raw2, cp2, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp2),
            "BATCH_MODE": "call", "BATCH_PILOT_LIST": "JHP-2",
        })
        assert r.returncode == 0, r.stderr

        # 5. Premature call with only 11/12 ready FAILS
        raw3, cp3 = make_case("c3", SAMPLES_12[6:11], SAMPLES_12[:6])
        r = run_pre(raw3, cp3, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp3),
            "BATCH_MODE": "call", "BATCH_PILOT_LIST": "JHP-2",
        })
        assert r.returncode != 0

        # 6. Merge-only call with all 12 .complete and empty raw/ PASSES
        raw4, cp4 = make_case("c4", [], SAMPLES_12)
        r = run_pre(raw4, cp4, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp4),
            "BATCH_MODE": "call", "BATCH_PILOT_LIST": "JHP-2",
        })
        assert r.returncode == 0, r.stderr

        # 7. 0-byte .complete is REJECTED by preflight (consistent with bash -s)
        raw5, cp5 = make_case("c5", SAMPLES_12[1:], [], empty_cp=[SAMPLES_12[0]])
        r = run_pre(raw5, cp5, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp5),
            "BATCH_MODE": "call", "BATCH_PILOT_LIST": "JHP-2",
        })
        assert r.returncode != 0, "0-byte .complete must not pass preflight"

        # 8. Non-empty .ready_to_delete allows interrupted cleanup resume when raw was deleted
        raw6, cp6 = make_case("c6", SAMPLES_12[1:], [], ready=[SAMPLES_12[0]])
        r = run_pre(raw6, cp6, {
            "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp6),
            "BATCH_MODE": "call", "BATCH_PILOT_LIST": "JHP-2",
        })
        assert r.returncode == 0, r.stderr

        # 9. Malformed pilot lists MUST fail in preflight (spaces, empty, trailing comma, duplicates, unknown)
        for bad_pilot in [
            "JYPT12-5 JYPT12-4",
            "JHP-2, JHP-4",
            "",
            ",",
            ",,,",
            "JHP-2,",
            ",JHP-2",
            "JHP-2,,JHP-4",
            "JHP-2,JHP-2",
            "JHP-2,UNKNOWN-1",
        ]:
            r = run_pre(raw4, cp4, {
                "BATCH_ALLOW_MISSING_RAW": "YES", "BATCH_CHECKPOINT_DIR": str(cp4),
                "BATCH_MODE": "pilot", "BATCH_PILOT_LIST": bad_pilot,
            })
            assert r.returncode != 0, f"Malformed pilot list should be rejected: {bad_pilot!r}"

        # 10. Verify bash validate_pilot_list in joint_snp.sh rejects space-separated/duplicate/empty lists
        assert BASH_EXE is not None
        sh_text = JOINT_SH.read_text(encoding="utf-8")
        assert 'export BATCH_ALLOW_MISSING_RAW="${BATCH_ALLOW_MISSING_RAW:-NO}"' in sh_text
        m_fn = re.search(r"(validate_pilot_syntax\(\) \{.*?\n\})\n", sh_text, re.S)
        assert m_fn, "validate_pilot_syntax / validate_pilot_list missing from joint_snp.sh"
        m_fn2 = re.search(r"(validate_pilot_list\(\) \{.*?\n\})\n", sh_text, re.S)
        assert m_fn2
        fn_defs = m_fn.group(1) + "\n" + m_fn2.group(1) + "\n"
        for bad_pilot in ["JYPT12-5 JYPT12-4", "JHP-2, JHP-4", "", ",", "JHP-2,", "JHP-2,,JHP-4", "JHP-2,JHP-2", "JHP-999"]:
            probe = (
                "set -euo pipefail\n"
                "die() { echo \"ERR:$*\" >&2; exit 1; }\n"
                f"SAMPLES=({' '.join(SAMPLES_12)})\n"
                + fn_defs
                + f'validate_pilot_list "{bad_pilot}"\n'
            )
            rb = subprocess.run([BASH_EXE, "-c", probe], capture_output=True, text=True)
            assert rb.returncode != 0, f"bash validate_pilot_list accepted bad input {bad_pilot!r}"
        ok_probe = (
            "set -euo pipefail\n"
            "die() { echo \"ERR:$*\" >&2; exit 1; }\n"
            f"SAMPLES=({' '.join(SAMPLES_12)})\n"
            + fn_defs
            + f'validate_pilot_list "{",".join(SAMPLES_12[:6])}"\n'
            + 'echo "${#PILOT_LIST[@]}:${PILOT_LIST[0]}:${PILOT_LIST[5]}"\n'
        )
        rb_ok = subprocess.run([BASH_EXE, "-c", ok_probe], capture_output=True, text=True)
        assert rb_ok.returncode == 0 and rb_ok.stdout.strip() == "6:JYPT12-5:JYP-1", (rb_ok.stdout, rb_ok.stderr)
    print("[PASS] test_batch_6sample_mode")


if __name__ == "__main__":
    test_lf_and_sync_and_syntax()
    test_legacy_backfill_disabled()
    test_fai_sort_and_order_audit()
    test_stageA_rebuild_exhaustive()
    test_stageB_refcheck_and_stageC_cohort()
    test_depth_medians_and_formal_verifier()
    test_bash_m1_pipe_and_other_modes()
    test_batch_6sample_mode()
    print("\nALL TESTS PASSED!")
