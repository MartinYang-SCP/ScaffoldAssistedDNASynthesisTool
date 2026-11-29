#!/usr/bin/env python
"""逐条核对 target oligos 能否精确拼回目标环。

检查三件事：

1. 每条 oligo 的序列 == target 在 `[target_start, target_end)` 上的切片
   （跨原点按环状处理）；
2. 所有 oligo 按 target 坐标首尾相接后，覆盖全长、无缺口/重叠；
3. 拼接结果旋转到 0 位后 == `target.fasta`；可选地与 SnapGene 原文件正链比对。

用法：

    python tools/verify_reconstruction.py \
        --target data/target.fasta \
        --oligos outputs/demo/target_oligos.csv \
        --snapgene "minimalplasmid(1).dna"
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ssdna.io import load_fasta, load_snapgene  # noqa: E402
from ssdna.sequence import get_circular_subsequence  # noqa: E402


def verify(
    target_path: pathlib.Path,
    oligos_path: pathlib.Path,
    snapgene_path: pathlib.Path | None = None,
) -> int:
    target = load_fasta(target_path).sequence
    target_length = len(target)

    with oligos_path.open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        print(f"FAIL: {oligos_path} 没有记录")
        return 1
    rows.sort(key=lambda row: int(row["target_start"]))

    piece_errors: list[str] = []
    chain_errors: list[str] = []
    covered = 0
    for row in rows:
        oligo_id = row.get("oligo_id", "?")
        start = int(row["target_start"])
        end = int(row["target_end"])
        span = (end - start) % target_length or target_length
        sequence = row["sequence"].strip().upper()
        expected = get_circular_subsequence(target, start % target_length, span)
        if len(sequence) != span:
            piece_errors.append(
                f"{oligo_id}: 序列长 {len(sequence)}，但坐标跨度是 {span}"
            )
        if sequence != expected:
            piece_errors.append(f"{oligo_id}: 序列与 target[{start}:{end}] 不一致")
        covered += span

    if covered != target_length:
        piece_errors.append(f"总覆盖 {covered} nt ≠ target {target_length} nt")

    # 首尾相接：上一条的 end 必须等于下一条的 start；最后一条接回第一条
    for current, following in zip(rows, rows[1:] + rows[:1]):
        current_end = int(current["target_end"]) % target_length
        following_start = int(following["target_start"]) % target_length
        if current_end != following_start:
            chain_errors.append(
                f"{current['oligo_id']} 结束于 {current_end}，"
                f"但 {following['oligo_id']} 起于 {following_start}"
            )

    reconstructed = "".join(row["sequence"].strip().upper() for row in rows)
    first_start = int(rows[0]["target_start"]) % target_length
    rotated_target = target[first_start:] + target[:first_start]
    recon_ok = reconstructed == rotated_target

    snapgene_note = "未检查"
    snapgene_ok = True
    if snapgene_path is not None:
        snapgene = load_snapgene(snapgene_path)
        if target == snapgene.sequence:
            snapgene_note = "一致（正链）"
        else:
            rotated_source = (snapgene.sequence * 2)[
                first_start : first_start + target_length
            ]
            if target == rotated_source:
                snapgene_note = f"一致（正链，旋转 {first_start} nt）"
            else:
                snapgene_ok = False
                snapgene_note = "不一致"
                chain_errors.append(
                    f"target.fasta 与 {snapgene_path.name} 的正链不一致"
                )

    print(f"target        : {target_length} nt  ({target_path})")
    print(f"target oligos : {len(rows)} 条  ({oligos_path})")
    print(f"覆盖          : {covered} / {target_length} nt")
    print(f"逐条切片      : {'OK' if not piece_errors else 'FAIL'}")
    print(f"首尾相接      : {'OK' if not chain_errors else 'FAIL'}")
    print(
        "环状拼接      : "
        + (f"OK（旋转 {first_start} nt）" if recon_ok else "FAIL")
    )
    print(f"原文件正链    : {snapgene_note}")

    errors = piece_errors + chain_errors
    if not recon_ok:
        errors.append("拼接结果不等于 target 的环状旋转")
    if not snapgene_ok:
        errors.append(f"target.fasta 与 {snapgene_path.name} 的正链不一致")
    if errors:
        print("\n问题：")
        for error in errors:
            print(f"  - {error}")
        print("\nRESULT: FAIL")
        return 1
    print("\nRESULT: PASS")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="核对 target oligos 能否精确拼回目标环")
    parser.add_argument("--target", default="data/target.fasta")
    parser.add_argument("--oligos", default="outputs/demo/target_oligos.csv")
    parser.add_argument("--snapgene", default=None,
                        help="可选：原始 .dna 文件，额外比对正链")
    args = parser.parse_args(argv)
    return verify(
        pathlib.Path(args.target),
        pathlib.Path(args.oligos),
        pathlib.Path(args.snapgene) if args.snapgene else None,
    )


if __name__ == "__main__":
    raise SystemExit(main())
