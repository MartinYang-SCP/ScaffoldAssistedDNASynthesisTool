"""重画 fig1：A/B 首尾交叉成环 + 660 nt 线性 scaffold。

    python tools/make_fig1_structure.py

关键更正：
- scaffold 是 **660 nt 线性**（不是 1.2 kb 环状）；
- J1/J2 是 A/B 首尾**交叉**相接：J1 = A 3′ → B 5′，J2 = B 3′ → A 5′；
  （旧图画成左右两条不交叉的弧，像"兽首"，已改）
"""

from __future__ import annotations

import pathlib

from PIL import Image, ImageDraw, ImageFont

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FONT = r"C:\Windows\Fonts\msyh.ttc"
FONT_BOLD = r"C:\Windows\Fonts\msyhbd.ttc"

W, H = 1700, 1540
BLACK = (25, 25, 25)
GRAY = (120, 120, 120)
RED = (200, 50, 45)
BLUE = (45, 105, 175)
LIGHT = (235, 235, 235)


def font(size: int, bold: bool = False):
    return ImageFont.truetype(FONT_BOLD if bold else FONT, size)


def dashed(d, p1, p2, fill, width=4, dash=16, gap=10):
    x1, y1 = p1
    x2, y2 = p2
    total = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
    if total == 0:
        return
    ux, uy = (x2 - x1) / total, (y2 - y1) / total
    pos = 0.0
    while pos < total:
        end = min(pos + dash, total)
        d.line([(x1 + ux * pos, y1 + uy * pos),
                (x1 + ux * end, y1 + uy * end)], fill=fill, width=width)
        pos = end + gap


def arrow_head(d, xy, direction, color, size=14):
    x, y = xy
    dx, dy = direction
    d.polygon([(x, y), (x - size * dx - size * 0.5 * dy, y - size * dy + size * 0.5 * dx),
               (x - size * dx + size * 0.5 * dy, y - size * dy - size * 0.5 * dx)],
              fill=color)


def figure1() -> pathlib.Path:
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)

    d.text((60, 40), "图 1 | A/B 首尾交叉成环、5′→3′ 方向与 660 nt 线性 scaffold",
           font=font(38, True), fill=BLACK)
    d.text((60, 96), "J1 = A 3′ → B 5′（右上→左下），J2 = B 3′ → A 5′（右下→左上）；两条虚线交叉，才构成闭环。",
           font=font(22), fill=(90, 90, 90))

    # ---------------- A 组（顶部） ----------------
    ax1, ax2, ay = 240, 1420, 250
    d.line([(ax1, ay), (ax2, ay)], fill=BLACK, width=7)
    arrow_head(d, (ax2, ay), (1, 0), BLACK)
    d.text((ax1 - 10, ay - 45), "A 组（5′→3′）", font=font(24, True), fill=BLACK, anchor="lm")
    d.text((ax1 - 15, ay + 15), "5′", font=font(26, True), fill=BLACK, anchor="rm")
    d.text((ax2 + 15, ay - 40), "3′", font=font(26, True), fill=BLACK, anchor="lm")
    # nick
    nx = 900
    d.line([(nx, ay - 22), (nx, ay + 22)], fill=(90, 90, 90), width=3)
    d.text((nx, ay + 30), "nick", font=font(18), fill=(90, 90, 90), anchor="ma")

    # ---------------- B 组（底部） ----------------
    bx1, bx2, by = 240, 1420, 610
    d.line([(bx1, by), (bx2, by)], fill=BLACK, width=7)
    arrow_head(d, (bx2, by), (1, 0), BLACK)
    d.text((bx1 - 10, by + 45), "B 组（5′→3′）", font=font(24, True), fill=BLACK, anchor="lm")
    d.text((bx1 - 15, by - 15), "5′", font=font(26, True), fill=BLACK, anchor="rm")
    d.text((bx2 + 15, by + 40), "3′", font=font(26, True), fill=BLACK, anchor="lm")
    d.line([(nx, by - 22), (nx, by + 22)], fill=(90, 90, 90), width=3)
    d.text((nx, by - 42), "nick", font=font(18), fill=(90, 90, 90), anchor="ma")

    # ---------------- 首尾交叉 J1 / J2 ----------------
    # J1：A 右端(3′) -> B 左端(5′)
    dashed(d, (ax2, ay), (bx1, by), fill=(60, 60, 60), width=4)
    # J2：B 右端(3′) -> A 左端(5′)
    dashed(d, (bx2, by), (ax1, ay), fill=(60, 60, 60), width=4)
    # 交叉点
    cx, cy = (ax1 + ax2) / 2, (ay + by) / 2
    d.ellipse([cx - 34, cy - 34, cx + 34, cy + 34], fill="white", outline=(60, 60, 60), width=3)
    d.text((cx, cy), "×", font=font(34, True), fill=(60, 60, 60), anchor="mm")

    d.text((ax2 + 12, ay + 12), "J1\nA 3′→B 5′", font=font(20, True), fill=(60, 60, 60),
           anchor="la")
    d.text((bx2 + 12, by - 60), "J2\nB 3′→A 5′", font=font(20, True), fill=(60, 60, 60),
           anchor="la")

    # ---------------- staple 折返（右侧细节） ----------------
    sx1, sx2 = 240, 620
    sy = 900
    d.line([(sx1, sy), (sx2, sy)], fill=RED, width=6)
    arrow_head(d, (sx2, sy), (1, 0), RED)
    f_return = 960
    d.line([(sx2, sy), (sx2, f_return)], fill=RED, width=5)
    d.line([(sx2, f_return), (sx1, f_return)], fill=RED, width=6)
    arrow_head(d, (sx1, f_return), (-1, 0), RED)
    d.text((sx2 + 14, sy - 30), "staple 39 nt", font=font(20, True), fill=RED, anchor="la")
    d.text((sx2 + 14, sy + 6), "26 nt 贴目标", font=font(18), fill=RED, anchor="la")
    d.text((sx2 + 14, f_return - 6), "13 nt 贴 scaffold", font=font(18), fill=RED, anchor="la")
    d.text(((sx1 + sx2) / 2, sy - 26), "折返点", font=font(17), fill=(150, 60, 55), anchor="ma")

    # ---------------- scaffold（660 nt 线性） ----------------
    gx1, gx2, gy = 720, 1420, 1080
    d.line([(gx1, gy), (gx2, gy)], fill=BLUE, width=9)
    d.text((gx1 - 12, gy), "5′", font=font(24, True), fill=BLUE, anchor="rm")
    d.text((gx2 + 12, gy), "3′", font=font(24, True), fill=BLUE, anchor="lm")
    d.text(((gx1 + gx2) / 2, gy - 40), "scaffold 660 nt 线性单链（不闭合成环）",
           font=font(21, True), fill=BLUE, anchor="ma")
    d.text(((gx1 + gx2) / 2, gy + 34), "覆盖 598 nt（46 条 staple × 13 nt），余 62 nt 冗余",
           font=font(18), fill=(90, 90, 90), anchor="ma")

    # ---------------- 图例 ----------------
    ly = 1200
    d.rectangle([55, ly, W - 55, H - 40], outline=(200, 200, 200), width=2, fill=(252, 252, 252))
    d.text((80, ly + 20), "图例", font=font(22, True), fill=BLACK)
    items = [
        ("黑 = 目标 oligo（A/B 两组，各带 nick；5′→3′，左→右）", BLACK),
        ("红 = staple，39 nt = 26（贴目标）+ 13（贴 scaffold），同一连续链", RED),
        ("蓝 = scaffold，660 nt 线性单链", BLUE),
        ("灰虚线 = 首尾交叉连接：J1 是 A 3′→B 5′，J2 是 B 3′→A 5′（交叉，不是两侧平行）", (60, 60, 60)),
    ]
    for i, (text, color) in enumerate(items):
        y = ly + 62 + i * 44
        d.line([(85, y + 10), (125, y + 10)], fill=color, width=5)
        d.text((140, y), text, font=font(20), fill=(40, 40, 40), anchor="la")
    d.text((85, ly + 62 + 4 * 44 + 8),
           "注意：J1/J2 本身不是 nick——它们应由一条 boundary-spanning oligo 连续覆盖；"
           "「坐标相邻」不等于「已共价连接」。",
           font=font(19), fill=(150, 40, 40), anchor="la")

    out = OUT / "fig1_structure_redraw.png"
    img.save(out)
    return out


def main() -> int:
    print(figure1())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
