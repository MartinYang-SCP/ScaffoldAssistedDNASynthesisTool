#!/usr/bin/env python
"""把一次设计的 target oligos + staples 汇总成一张下单表。

用法：

    python tools/make_order_sheet.py \
        --design outputs/design_52nt --version 52nt \
        --out outputs/order_52nt.csv

输出列：version, name, type, group, length, sequence,
five_prime_modification, three_prime_modification, target_start, target_end, notes

- target fragments：5′-OH / 3′-OH（来自 target_oligos.csv）；
- staples：默认 5′-OH / 3′-OH，未标修饰；
- CSV 里的 sequence 就是按 5′→3′ 直接下单的序列。
"""

from __future__ import annotations

import argparse
import csv
import pathlib
from typing import Any


COLUMNS = [
    "version", "name", "type", "group", "length", "sequence",
    "five_prime_modification", "three_prime_modification",
    "target_start", "target_end", "notes",
]


def _read(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def _five_prime(value: str) -> str:
    text = str(value).strip().lower()
    if text in ("", "no", "none", "-", "oh"):
        return "5'-OH"
    return str(value)


def _three_prime(value: str) -> str:
    text = str(value).strip().lower()
    if text in ("", "oh", "none", "-"):
        return "3'-OH"
    return str(value)


def build_rows(design_dir: pathlib.Path, version: str) -> list[dict[str, Any]]:
    target_length = 1200
    target_rows = _read(design_dir / "target_oligos.csv")
    staple_rows = _read(design_dir / "staples.csv")
    if not target_rows:
        raise ValueError(f"{design_dir}/target_oligos.csv 为空")

    # 用 target.fasta 的实际长度，避免把 1200 写死
    fasta = (design_dir / "target.fasta").read_text(encoding="ascii")
    target_length = sum(len(line.strip()) for line in fasta.splitlines()
                        if not line.startswith(">"))

    rows: list[dict[str, Any]] = []
    for row in target_rows:
        start = int(row["target_start"])
        end = int(row["target_end"])
        notes = []
        if row.get("oligo_type") == "boundary_spanning":
            notes.append("boundary_spanning")
        if end > target_length:
            notes.append("closing fragment (wraps to 0)")
            notes.append("includes B 4-nt linker")
        rows.append({
            "version": version,
            "name": row["oligo_id"],
            "type": "target_fragment",
            "group": row["group"],
            "length": row["length"],
            "sequence": row["sequence"],
            "five_prime_modification": _five_prime(
                row.get("five_prime_modification", "no")
            ),
            "three_prime_modification": _three_prime(
                row.get("three_prime_modification", "OH")
            ),
            "target_start": start,
            "target_end": end,
            "notes": "; ".join(notes),
        })

    for row in staple_rows:
        rows.append({
            "version": version,
            "name": row["staple_id"],
            "type": "staple",
            "group": row["group"],
            "length": row["total_length"],
            "sequence": row["sequence"],
            "five_prime_modification": "5'-OH",
            "three_prime_modification": "3'-OH",
            "target_start": row["target_start"],
            "target_end": row["target_end"],
            "notes": "13 nt scaffold + 26 nt target; unmodified",
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="生成下单表（target oligos + staples）")
    parser.add_argument("--design", required=True, help="设计输出目录，如 outputs/design_52nt")
    parser.add_argument("--version", required=True, help="版本标签，如 52nt / 26nt")
    parser.add_argument("--out", required=True, help="输出 CSV 路径")
    args = parser.parse_args(argv)

    rows = build_rows(pathlib.Path(args.design), args.version)
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    target_count = sum(1 for r in rows if r["type"] == "target_fragment")
    staple_count = sum(1 for r in rows if r["type"] == "staple")
    print(f"{out}: {target_count} target fragments + {staple_count} staples")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
