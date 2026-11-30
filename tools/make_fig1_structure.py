"""fig1 v5：按手绘参考重画 —— A 上、scaffold 中、B 下，staple 折返，X 虚线首尾交叉。

结构（与参考图一致）：
- 顶部 A 组目标片段（黑，5′→3′ 左→右，带 nick）；
- 中间 scaffold（蓝，5′→3′ 左→右）；
- 底部 B 组目标片段（黑，5′→3′ 左→右，带 nick）；
- 红色 staple 折返：26 nt 贴 A/B，13 nt 贴 scaffold；
- 黑色虚线 X：J1 = A 3′→B 5′（右上→左下），J2 = B 3′→A 5′（右下→左上）。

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

W, H = 1900, 1450
BLACK = (30, 30, 30)
GRAY = (110, 110, 110)
RED = (200, 50, 45)
BLUE = (45, 105, 175)
LIGHT_BLUE = (200, 220, 240)

X0, X1 = 520.0, 1700.0       # 三条链的共同左右端点
AY, SY, BY = 230.0, 560.0, 900.0


def font(size: int, bold: bool = False):
    return ImageFont.truetype(FONT_BOLD if bold else FONT, size)


def dashed(d, p1, p2, fill, width=4, dash=15, gap=10):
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


def arrow(d, p, direction, color, size=12):
    x, y = p
    dx, dy = direction
    d.polygon([(x, y),
               (x - size * dx - size * 0.55 * dy, y - size * dy + size * 0.55 * dx),
               (x - size * dx + size * 0.55 * dy, y - size * dy - size * 0.55 * dx)],
              fill=color)


def strand(d, y, color, width, label_5, label_3, note):
    d.line([(X0, y), (X1, y)], fill=color, width=width)
    d.text((X0 - 14, y), label_5, font=font(22, True), fill=color, anchor="rm")
    d.text((X1 + 14, y), label_3, font=font(22, True), fill=color, anchor="lm")
    if note:
        d.text((X0 + 12, y - 34), note, font=font(16, True), fill=color, anchor="la")


def nick(d, x, y):
    d.line([(x, y - 20), (x, y + 20)], fill=(90, 90, 90), width=3)
    d.text((x, y - 26), "nick", font=font(14), fill=(90, 90, 90), anchor="ma")


def staple(d, x_right, y_near, y_far, arm26=110, arm13=55, up=True):
    """画一条折返 staple：26 nt 贴着目标（near），13 nt 贴着 scaffold（far）。

    up=True：26 nt 在上（A 组），折返向下到 scaffold；
    up=False：26 nt 在下（B 组），折返向上到 scaffold。
    """
    sign = -1 if up else 1
    y26 = y_near + sign * 55
    y13 = y_far - sign * 55
    x_left = x_right - arm26

    # 26 nt 臂（与目标反向平行）
    d.line([(x_right, y26), (x_left, y26)], fill=RED, width=4)
    arrow(d, (x_left, y26), (-1, 0), RED)
    # 折返
    d.line([(x_left, y26), (x_left, y13)], fill=RED, width=4)
    # 13 nt 臂（与 scaffold 反向平行）
    d.line([(x_left, y13), (x_left + arm13, y13)], fill=RED, width=4)
    arrow(d, (x_left + arm13, y13), (1, 0), RED)


def figure1() -> pathlib.Path:
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)

    d.text((50, 30), "图 1 | A 上 / scaffold 中 / B 下：staple 折返 + 首尾交叉成环",
           font=font(36, True), fill=BLACK)
    d.text((50, 84), "J1 = A 3′→B 5′（右上→左下），J2 = B 3′→A 5′（右下→左上）；两条虚线交叉，才闭环。",
           font=font(19), fill=(90, 90, 90))

    # 顶部 A 组
    strand(d, AY, BLACK, 7, "5′", "3′", "" )
    nick(d, 1110, AY)
    # 中间 scaffold
    strand(d, SY, BLUE, 9, "5′", "3′", "" )
    # 底部 B 组
    strand(d, BY, BLACK, 7, "5′", "3′", "" )
    nick(d, 1110, BY)

    # staple：A 组 3 条（26 nt 贴 A，13 nt 贴 scaffold）
    for xr in (1620, 1380, 1140):
        staple(d, xr, AY, SY, up=True)
    # staple：B 组 3 条（26 nt 贴 B，13 nt 贴 scaffold）
    for xr in (1620, 1380, 1140):
        staple(d, xr, BY, SY, up=False)

    # 首尾交叉虚线
    dashed(d, (X1, AY), (X0, BY), fill=(40, 40, 40), width=3)   # J1: A 3′ -> B 5′
    dashed(d, (X1, BY), (X0, AY), fill=(40, 40, 40), width=3)   # J2: B 3′ -> A 5′
    cx, cy = (X0 + X1) / 2, (AY + BY) / 2
    d.ellipse([cx - 26, cy - 26, cx + 26, cy + 26], fill="white", outline=(40, 40, 40), width=2)
    d.text((cx, cy), "×", font=font(26, True), fill=(40, 40, 40), anchor="mm")
    d.text((X1 + 16, AY + 26), "J1\nA 3′→B 5′", font=font(17, True), fill=(40, 40, 40), anchor="la")
    d.text((X1 + 16, BY - 66), "J2\nB 3′→A 5′", font=font(17, True), fill=(40, 40, 40), anchor="la")

    # 标注 26/13
    d.text((1628, AY + 52), "26 nt 贴 A", font=font(14), fill=(150, 60, 55), anchor="la")
    d.text((1628, SY - 70), "13 nt 贴 scaffold", font=font(14), fill=(150, 60, 55), anchor="la")
    d.text((1628, BY - 82), "26 nt 贴 B", font=font(14), fill=(150, 60, 55), anchor="la")

    # ---------------- 图例 ----------------
    ly = 1030
    d.rectangle([50, ly, 1010, 1410], outline=(200, 200, 200), width=2, fill=(252, 252, 252))
    d.text((75, ly + 16), "图例", font=font(21, True), fill=BLACK)
    items = [
        ("黑 = 目标片段（A 上 / B 下，5′→3′ 左→右，各带 nick）", BLACK),
        ("蓝 = scaffold 660 nt 线性（5′→3′ 存储方向）", BLUE),
        ("红 = staple 39 nt = 26（贴 A/B）+ 13（贴 scaffold），折返成 U 形", RED),
        ("黑虚线 = 首尾交叉：J1 = A 3′→B 5′，J2 = B 3′→A 5′", (40, 40, 40)),
    ]
    for i, (text, color) in enumerate(items):
        y = ly + 56 + i * 40
        d.line([(80, y + 9), (118, y + 9)], fill=color, width=6)
        d.text((132, y), text, font=font(17), fill=(40, 40, 40), anchor="la")

    notes = [
        "A、B 在环上是同一条链的两段：A 的 3′ 接 B 的 5′（J1），B 的 3′ 接 A 的 5′（J2）。",
        "staple 的 13 nt 块在 scaffold 上 A/B 交替（A 23 + B 23 = 46 条）。",
        "J1/J2 不是 nick：应由一条 boundary-spanning oligo 连续覆盖。",
    ]
    for i, text in enumerate(notes):
        d.text((80, ly + 232 + i * 25), text, font=font(14), fill=(60, 60, 60), anchor="la")

    out = OUT / "fig1_structure_redraw.png"
    img.save(out)
    return out


def main() -> int:
    print(figure1())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
