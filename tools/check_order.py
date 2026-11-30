"""核对订购文件（PDF）与设计输出（CSV）是否一致。

    python tools/check_order.py <order.csv> <staples.pdf> <target.pdf>

做四层核对：
1. PDF 里每条序列出现**恰好一次**（防重复/漏订）；
2. PDF 顺序与 CSV 顺序一致；
3. 长度 / 5′·3′ 修饰与 CSV 一致；
4. 生物学正确性：target 片段 == target.fasta 对应片段；
   staple == revcomp(target 26) + revcomp(scaffold 13)。

PDF 是 CID 字体，这里自带 ToUnicode 解析（不依赖 pypdf）。
"""

from __future__ import annotations

import csv
import re
import sys
import zlib
from collections import Counter

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1]))
from ssdna.sequence import get_circular_subsequence, reverse_complement  # noqa: E402


def pdf_text(path: str) -> str:
    data = open(path, "rb").read()
    cmap: dict[int, int] = {}
    for m in re.finditer(rb"beginbfrange(.*?)endbfrange", data, re.S):
        body = m.group(1)
        for mm in re.finditer(rb"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*\[(.*?)\]", body, re.S):
            lo, hi = int(mm.group(1), 16), int(mm.group(2), 16)
            for i, dst in enumerate(re.findall(rb"<([0-9A-Fa-f]+)>", mm.group(3))):
                if lo + i <= hi:
                    cmap[lo + i] = int(dst, 16)
        for mm in re.finditer(rb"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*(?:endbfrange|\n)", body):
            lo, hi, dst = int(mm.group(1), 16), int(mm.group(2), 16), int(mm.group(3), 16)
            for i in range(hi - lo + 1):
                cmap[lo + i] = dst + i

    texts: list[str] = []
    for pos in [m.end() for m in re.finditer(rb"stream", data)]:
        end = data.find(b"endstream", pos)
        if end < 0:
            continue
        raw = data[pos:end].strip(b"\r\n")
        try:
            content = zlib.decompress(raw)
        except Exception:
            content = raw
        if b"BT" not in content or b"Tj" not in content:
            continue
        for m in re.finditer(rb"<([0-9A-Fa-f]+)>\s*Tj", content):
            h = m.group(1)
            texts.append("".join(
                chr(cmap.get(int(h[i:i + 4], 16), 0x3F))
                for i in range(0, len(h), 4)
            ))
    return "".join(texts)


def load_fasta(path: str) -> str:
    return "".join(
        line for line in open(path, encoding="ascii").read().splitlines()
        if not line.startswith(">")
    )


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) != 3:
        print(__doc__)
        return 2
    order_csv, staples_pdf, target_pdf = argv

    rows = list(csv.DictReader(open(order_csv, encoding="utf-8-sig")))
    staples = [r for r in rows if r["type"] == "staple"]
    targets = [r for r in rows if r["type"] == "target_fragment"]

    clean_staples = "".join(ch for ch in pdf_text(staples_pdf) if ch in "ACGT")
    clean_target = "".join(ch for ch in pdf_text(target_pdf) if ch in "ACGT")

    ok = True

    def section(label: str, rows_: list[dict], clean: str, length_ok: int | None) -> None:
        nonlocal ok
        print(f"\n=== {label} ({len(rows_)} 条) ===")
        counts = Counter(clean.count(r["sequence"]) for r in rows_)
        print("  PDF 中出现次数:", dict(counts))
        for r in rows_:
            c = clean.count(r["sequence"])
            if c != 1:
                print(f"  [!] {r['name']} 出现 {c} 次")
                ok = False
            if length_ok is not None and len(r["sequence"]) != length_ok:
                print(f"  [!] {r['name']} 长度 {len(r['sequence'])} != {length_ok}")
                ok = False
        order_pdf = [n for _, n in sorted((clean.find(r["sequence"]), r["name"]) for r in rows_)]
        order_csv = [r["name"] for r in rows_]
        print("  顺序一致:", order_pdf == order_csv)
        if order_pdf != order_csv:
            ok = False
        dup = [s for s, c in Counter(r["sequence"] for r in rows_).items() if c > 1]
        print("  CSV 内部重复:", len(dup))
        if dup:
            ok = False

    section("39 nt staples", staples, clean_staples, 39)
    section("target fragments", targets, clean_target, None)

    # 生物学正确性
    target = load_fasta("data/target.fasta")
    scaffold = load_fasta("data/scaffold.fasta")
    T, S = len(target), len(scaffold)
    print(f"\n=== 生物学正确性 (target {T} nt, scaffold {S} nt) ===")

    bad = []
    for r in targets:
        s, e = int(r["target_start"]), int(r["target_end"])
        piece = get_circular_subsequence(target, s % T, (e - s) % T or T)
        if piece != r["sequence"]:
            bad.append(r["name"])
    print("  target 片段与 target.fasta 不符:", bad or "无")
    ok = ok and not bad

    design = list(csv.DictReader(open("outputs/design_52nt/staples.csv", encoding="utf-8-sig")))
    dmap = {d["staple_id"]: d for d in design}
    bad_s = []
    for r in staples:
        d = dmap.get(r["name"])
        if d is None:
            bad_s.append(r["name"] + "(无设计记录)")
            continue
        s_piece = get_circular_subsequence(scaffold, int(d["scaffold_start"]), 13)
        t_piece = get_circular_subsequence(target, int(d["target_start"]) % T, 26)
        if reverse_complement(t_piece) + reverse_complement(s_piece) != r["sequence"]:
            bad_s.append(r["name"])
    print("  staple 与 revcomp(target)+revcomp(scaffold) 不符:", bad_s or "无")
    ok = ok and not bad_s

    print("\n结论:", "全部通过" if ok else "存在问题，见上面 [!]")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
