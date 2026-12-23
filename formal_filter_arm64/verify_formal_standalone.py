#!/usr/bin/env python3
"""Independent standalone Python verifier for C15 formal filter outputs.

Verifies all 4 output VCF.gz files against retained selected_source.vcf and independent
Python implementation of the frozen A9 Q30 / DP4 / 2x-median-cap / AD / major>=0.9 / MX=1
rules, plus CSI index counts, sample missingness tables, and step counts.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

MEDIAN = {
    "JHP-2": 7,
    "JHP-4": 9,
    "JHP-5": 9,
    "JHPT8-2": 9,
    "JHPT8-4": 10,
    "JYP-1": 7,
    "JYPT12-3": 10,
    "JYPT12-4": 7,
    "JYPT12-5": 8,
}
LOW_DEPTH = {"JYP-2", "JYP-4", "JHPT8-3"}
DATASETS = [
    "A9_mac1.all12",
    "A9_mac2.all12",
    "A9_complete9_mac1.all12",
    "A9_complete9_mac2.all12",
]
COHORT_INFO = {"AC", "AN", "AF", "NS", "F_MISSING"}


def read_table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def info_dict(value: str) -> dict[str, str | None]:
    return {
        p.split("=", 1)[0]: (p.split("=", 1)[1] if "=" in p else None)
        for p in value.split(";")
        if p not in ("", ".")
    }


def vcf_records(stream):
    names = None
    for line in stream:
        if line.startswith("#CHROM\t"):
            names = line.rstrip("\r\n").split("\t")[9:]
        elif not line.startswith("#"):
            assert names is not None, "VCF body before #CHROM"
            yield names, line.rstrip("\r\n").split("\t")


def sample_dicts(fields: list[str]):
    keys = fields[8].split(":")
    result = []
    for raw in fields[9:]:
        values = raw.split(":")
        assert len(values) <= len(keys), f"FORMAT width mismatch: {len(values)} > {len(keys)}"
        result.append(dict(zip(keys, values + ["."] * (len(keys) - len(values)))))
    return keys, result


def classify_cell_independent(d: dict[str, str], sample: str) -> tuple[str, str]:
    """Return (masked_gt, reason_code) using frozen formal filter rules."""
    gt = d.get("GT", ".")
    if gt in (".", ""):
        return ".", "already_missing"
    assert gt in ("0", "1"), f"unexpected haploid biallelic GT={gt!r} for {sample}"
    dp_s = d.get("DP", ".")
    if dp_s in (".", "") or not dp_s.isdigit():
        return ".", "dp_missing"
    dp = int(dp_s)
    is_a9 = sample in MEDIAN
    lo = 4 if is_a9 else 1
    if dp < lo:
        return ".", "dp_low"
    if is_a9 and dp > MEDIAN[sample] * 2:
        return ".", "dp_high"
    if d.get("MX", ".") == "1":
        return ".", "mx_flagged"
    ad_s = d.get("AD", ".")
    parts = ad_s.split(",") if ad_s not in (".", "") else []
    if len(parts) != 2 or not all(p.isdigit() for p in parts):
        return ".", "ad_incomplete"
    ad0, ad1 = int(parts[0]), int(parts[1])
    ad_sum = ad0 + ad1
    if ad_sum <= 0:
        return ".", "ad_zero"
    if dp != ad_sum:
        return ".", "dp_ad_mismatch"
    called_ad = ad0 if gt == "0" else ad1
    other_ad = ad1 if gt == "0" else ad0
    if called_ad < other_ad or called_ad * 10 < ad_sum * 9:
        return ".", "gt_not_major_or_frac_lt_0.9"
    return gt, "keep"


def mask_source_record(fields: list[str], names: list[str]):
    keys, cells = sample_dicts(fields)
    masked, reasons = [], []
    for name, d in zip(names, cells):
        mgt, reason = classify_cell_independent(d, name)
        masked.append(mgt)
        reasons.append(reason)
    called_a9 = [int(g) for n, g in zip(names, masked) if n in MEDIAN and g != "."]
    an = len(called_a9)
    ac = sum(called_a9)
    mac = min(ac, an - ac)
    return keys, cells, masked, reasons, an, ac, mac


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_outputs(root: Path, bcftools: str | None = "bcftools") -> dict:
    work = root / "work"
    counts = {r["stage"]: int(r["n_sites"]) for r in read_table(work / "step_counts.tsv")}
    rates = read_table(work / "sample_missingness.tsv")
    for r in rates:
        n, m = int(r["n_sites"]), int(r["n_missing"])
        assert n == counts[r["stage"]] and 0 <= m <= n
        if n:
            assert abs(float(r["missing_rate"]) - m / n) < 1e-10
        else:
            assert r["missing_rate"] == "NA"

    checks = []
    artifacts = []
    for idx_ds, dataset in enumerate(DATASETS):
        gz_path = root / "output" / f"{dataset}.vcf.gz"
        csi_path = root / "output" / f"{dataset}.vcf.gz.csi"
        if bcftools:
            proc = subprocess.Popen(
                [bcftools, "view", "-Ov", "--no-version", str(gz_path)],
                stdout=subprocess.PIPE,
                text=True,
                encoding="utf-8",
            )
            stream = proc.stdout
        else:
            proc = None
            stream = gzip.open(gz_path, "rt", encoding="utf-8")

        try:
            actual = vcf_records(stream)
            n = 0
            missing = Counter()
            with (work / "selected_source.vcf").open(encoding="utf-8") as source:
                for names, fields in vcf_records(source):
                    assert len(names) == 12 and set(names) == set(MEDIAN) | LOW_DEPTH
                    keys, cells, masked, reasons, an, ac, mac = mask_source_record(fields, names)
                    selected = (
                        (9 - an <= 1)
                        and (mac >= (2 if idx_ds % 2 else 1))
                        and (idx_ds < 2 or an == 9)
                    )
                    if not selected:
                        continue
                    actual_names, out = next(actual)
                    assert actual_names == names
                    assert out[:7] == fields[:7], (dataset, fields[:2], "site fields changed")
                    outkeys, outcells = sample_dicts(out)
                    assert outkeys == keys + ["C15FT"], (dataset, outkeys, keys)
                    for name, old, new, gt, reason in zip(names, cells, outcells, masked, reasons):
                        assert new["GT"] == gt and new["C15FT"] == reason, (dataset, name, fields[:2], new["GT"], gt, new["C15FT"], reason)
                        assert {k: v for k, v in new.items() if k not in {"GT", "C15FT"}} == {
                            k: v for k, v in old.items() if k != "GT"
                        }, (dataset, name, "original evidence modified")
                        missing[name] += int(gt == ".")
                    info, oldinfo = info_dict(out[7]), info_dict(fields[7])
                    assert {
                        k: v for k, v in info.items() if k not in COHORT_INFO and not k.startswith("C15_A9_")
                    } == {k: v for k, v in oldinfo.items() if k not in COHORT_INFO}, (dataset, fields[:2], "INFO mismatch")
                    all_called = [int(g) for g in masked if g != "."]
                    all_an, all_ac = len(all_called), sum(all_called)
                    for tag, value in {
                        "AN": all_an,
                        "AC": all_ac,
                        "NS": all_an,
                        "C15_A9_AN": an,
                        "C15_A9_AC": ac,
                        "C15_A9_MAC": mac,
                        "C15_A9_NMISS": 9 - an,
                    }.items():
                        assert int(info[tag]) == value, (dataset, tag, fields[:2], info[tag], value)
                    assert abs(float(info["AF"]) - all_ac / all_an) < 5e-6
                    assert abs(float(info["F_MISSING"]) - (12 - all_an) / 12) < 5e-6
                    assert (
                        len(fields[3]) == 1
                        and len(fields[4]) == 1
                        and fields[3].upper() in "ACGT"
                        and fields[4].upper() in "ACGT"
                        and fields[3].upper() != fields[4].upper()
                        and math.isfinite(float(fields[5]))
                        and float(fields[5]) >= 30.0
                    )
                    n += 1
            assert next(actual, None) is None, f"{dataset}: extra records in output"
        finally:
            if proc is not None:
                assert proc.wait() == 0, f"bcftools view failed on {gz_path}"
            else:
                stream.close()

        assert n == counts[dataset], (dataset, n, counts[dataset])
        for r in rates:
            if r["stage"] == dataset:
                assert missing[r["sample"]] == int(r["n_missing"]), (dataset, r["sample"])
        csi_checked = False
        if bcftools and csi_path.is_file():
            indexed = int(subprocess.check_output([bcftools, "index", "-n", str(gz_path)], text=True).strip())
            assert indexed == n, (dataset, indexed, n)
            csi_checked = True
        checks.append({
            "dataset": dataset,
            "records": n,
            "samples": 12,
            "source_GT_evidence_and_INFO_checked": True,
            "CSI_count_matched": csi_checked,
        })
        for ap in (gz_path, csi_path):
            if ap.is_file():
                artifacts.append({"path": str(ap), "bytes": ap.stat().st_size, "sha256": sha256_file(ap)})

    acc_dir = root / "acceptance"
    acc_dir.mkdir(parents=True, exist_ok=True)
    result = {
        "status": "PASS",
        "datasets": checks,
        "counts": counts,
        "artifacts": artifacts,
        "all_record_checks_against_independent_Python_rules": True,
    }
    (acc_dir / "output_verification.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n"
    )
    return result


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: verify_formal_standalone.py <formal_out_dir> [bcftools_bin]")
    out_root = Path(sys.argv[1])
    bcf = sys.argv[2] if len(sys.argv) >= 3 else "bcftools"
    res = verify_outputs(out_root, bcf)
    print(json.dumps(res, indent=2, ensure_ascii=False))
