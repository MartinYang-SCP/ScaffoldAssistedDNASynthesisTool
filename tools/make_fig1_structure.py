"""fig1 v4：用「一条 target 线 + 下方 scaffold 线」画位置关系。

为什么这样画：
- target 是 **一条** 0–1200 的链（A/B 只是颜色分段），不是两条平行线；
- scaffold 的 46 个 13 nt 块，偶数块 j=2k 垂直连 A 的第 k 个 26 nt 臂（0,26,52…），
  奇数块 j=2k+1 斜跨连 B 的第 k 个 26 nt 臂（600,626,652…）；
- 所以 staple 呈 zigzag：A 垂直、B 斜跨，这才是「两组 staple」的几何来源。

    python tools/make_fig1_structure.py
"""

from __future__ import annotations

import pathlib

from PIL import Image, ImageDraw, ImageFont

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FONT = r"C:\Windows\Fonts\msyh.ttc"
FONT_BOLD = r"C:\Windows\Fonts\msyhbd.ttc"

W, H = 1900, 1500
BLACK = (30, 30, 30)
GRAY = (120, 120, 120)
RED = (200, 50, 45)
BLUE = (45, 105, 175)
ORANGE = (225, 125, 20)
SCAFFOLD_C = (110, 110, 110)

# 统一比例：1 nt = 1.0 px（target 1200 → 1200 px；scaffold 598 → 598 px）
PX = 1.0
TX0 = 380.0            # target 0 的 x
TY = 300.0             # target 线 y
SY = 640.0             # scaffold 线 y
SX0 = 380.0            # scaffold 覆盖区起点（与 target 0 对齐）
TARGET_L = 1200
COVERED = 598
N_DRAW = 5             # 画 5 对（A/B 各 5 条），其余省略


def font(size: int, bold: bool = False):
    return ImageFont.truetype(FONT_BOLD if bold else FONT, size)


def dashed(d, p1, p2, fill, width=4, dash=14, gap=9):
    x1, y1 = p1
    x2, y2 = p2
    total = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
    if total == 0:
        return
    ux, uy = (x2 - x1) / total, (y2 - y1) / total
    pos = 0.0
    while pos < total:
        end = min(pos + dash, total)
        d.line([(x1 + ux * pos, y1 + uy * pos), (x1 + ux * end, y1 + uy * end)],
               fill=fill, width=width)
        pos = end + gap


def figure1() -> pathlib.Path:
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)

    d.text((50, 36), "图 1 | scaffold–staple–target 的位置关系（zigzag）与环形拓扑",
           font=font(38, True), fill=BLACK)
    d.text((50, 92), "target 是一条 0–1200 的链（A/B 按颜色分段）；scaffold 的 13 nt 块交替连 A（垂直）与 B（斜跨）。",
           font=font(20), fill=(90, 90, 90))

    # ---------------- target 线（0–1200，A/B 分段） ----------------
    t_end = TX0 + TARGET_L * PX
    a_end = TX0 + 600 * PX
    d.line([(TX0, TY), (a_end, TY)], fill=BLUE, width=8)
    d.line([(a_end, TY), (t_end, TY)], fill=ORANGE, width=8)
    d.text((TX0, TY - 40), "A 组 0–600（5′→3′ 左→右）", font=font(20, True), fill=BLUE, anchor="la")
    d.text((a_end + 8, TY - 40), "B 组 600–1200", font=font(20, True), fill=ORANGE, anchor="la")
    d.text((TX0 - 12, TY), "0 / 5′", font=font(18, True), fill=BLACK, anchor="rm")
    d.text((t_end + 12, TY), "1200 / 3′", font=font(18, True), fill=BLACK, anchor="lm")
    d.line([(a_end, TY - 18), (a_end, TY + 18)], fill=(80, 80, 80), width=2)
    d.text((a_end, TY + 26), "600", font=font(16), fill=(80, 80, 80), anchor="ma")

    # ---------------- scaffold 线（598 nt 覆盖，46 块） ----------------
    s_end = SX0 + COVERED * PX
    d.line([(SX0, SY), (s_end, SY)], fill=SCAFFOLD_C, width=10)
    d.text((SX0, SY + 46), "scaffold 598 nt 被覆盖（660 nt 线性的 [0,598)）", font=font(19, True),
           fill=SCAFFOLD_C, anchor="la")
    d.text((s_end + 12, SY), "…余 62 nt", font=font(16), fill=GRAY, anchor="lm")

    # 块刻度 + j 编号（每 13 nt）
    block = 13 * PX
    for j in range(0, 47):
        x = SX0 + j * block
        if x > s_end:
            break
        if j % 2 == 0:
            d.line([(x, SY - 5), (x, SY + 5)], fill=(200, 200, 200), width=1)

    # ---------------- staple：偶数块 -> A（垂直），奇数块 -> B（斜跨） ----------------
    for k in range(N_DRAW):
        # A：块 j=2k，连 target 26k
        xs = SX0 + (2 * k) * block + block / 2
        xt = TX0 + (26 * k) * PX + 13 * PX
        d.line([(xs, SY), (xt, TY)], fill=RED, width=4)
        # B：块 j=2k+1，连 target 600+26k
        xs2 = SX0 + (2 * k + 1) * block + block / 2
        xt2 = TX0 + (600 + 26 * k) * PX + 13 * PX
        d.line([(xs2, SY), (xt2, TY)], fill=RED, width=4)

    # 第一条 A / B staple 的 13/26 标注
    d.text((SX0 - 12, SY - 28), "13 nt\n贴 scaffold", font=font(14), fill=(150, 60, 55),
           anchor="rm")
    d.text((TX0 - 12, TY - 66), "26 nt 贴目标", font=font(14), fill=(150, 60, 55), anchor="rm")
    # B staple 斜跨标注
    d.text((SX0 + 520, (SY + TY) / 2 + 40), "B staple 斜跨到 600+", font=font(15),
           fill=(150, 60, 55), anchor="la")

    # 省略号
    d.text((s_end - 120, SY - 34), "…… 共 46 块（A 23 / B 23）", font=font(16), fill=GRAY, anchor="la")

    # ---------------- 环形拓扑（右下） ----------------
    cx, cy, r = 1480, 1120, 190
    d.arc([cx - r, cy - r, cx + r, cy + r], 180, 360, fill=BLUE, width=12)   # 上半 A
    d.arc([cx - r, cy - r, cx + r, cy + r], 0, 180, fill=ORANGE, width=12)   # 下半 B
    d.text((cx, cy - r - 26), "A（0–600）", font=font(18, True), fill=BLUE, anchor="mm")
    d.text((cx, cy + r + 26), "B（600–1200）", font=font(18, True), fill=ORANGE, anchor="mm")
    d.text((cx + r + 12, cy + 6), "J1\nA 3′→B 5′", font=font(16, True), fill=(60, 60, 60), anchor="la")
    d.text((cx - r - 12, cy + 6), "J2\nB 3′→A 5′", font=font(16, True), fill=(60, 60, 60), anchor="ra")
    d.text((cx, cy - 10), "目标环 1200 nt", font=font(20, True), fill=BLACK, anchor="mm")
    d.text((cx, cy + 22), "46 staple / 598 nt scaffold", font=font(15), fill=GRAY, anchor="mm")

    # ---------------- 图例 ----------------
    ly = 900
    d.rectangle([50, ly, 1020, 1330], outline=(200, 200, 200), width=2, fill=(252, 252, 252))
    d.text((75, ly + 16), "图例", font=font(21, True), fill=BLACK)
    items = [
        ("蓝 = A 组 target 0–600（同一链的前半段）", BLUE),
        ("橙 = B 组 target 600–1200（同一链的后半段）", ORANGE),
        ("灰 = scaffold 598 nt 被覆盖（660 nt 线性的 [0,598)）", SCAFFOLD_C),
        ("红 = staple 39 nt = 26（贴目标）+ 13（贴 scaffold）", RED),
    ]
    for i, (text, color) in enumerate(items):
        y = ly + 54 + i * 38
        d.line([(80, y + 9), (118, y + 9)], fill=color, width=6)
        d.text((132, y), text, font=font(17), fill=(40, 40, 40), anchor="la")

    d.text((75, ly + 218), "位置关系（zigzag 的来源）：", font=font(17, True), fill=BLACK, anchor="la")
    notes = [
        "scaffold 第 j 个 13 nt 块：偶数 j=2k 连 A 第 k 臂（0,26,52…），垂直；",
        "奇数 j=2k+1 连 B 第 k 臂（600,626,652…），斜跨到 600+。",
        "两条 A staple 之间正好夹一条 B staple —— 这就是 A/B 交替。",
        "A/B 在环上连续：J1 = A 3′→B 5′，J2 = B 3′→A 5′（首尾交叉）。",
        "J1/J2 不是 nick：应由一条 boundary-spanning oligo 连续覆盖。",
    ]
    for i, text in enumerate(notes):
        d.text((80, ly + 248 + i * 25), text, font=font(14), fill=(60, 60, 60), anchor="la")

    out = OUT / "fig1_structure_redraw.png"
    img.save(out)
    return out


def main() -> int:
    print(figure1())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
