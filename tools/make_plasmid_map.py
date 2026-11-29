"""画 target 质粒图谱（环形），标出扩增位点 / 功能区 / 目标片段。

    python tools/make_plasmid_map.py

输出：
    docs/figures/plasmid_no_ars.png     1200 nt，ColE1 ori（大肠扩增）
    docs/figures/plasmid_with_ars.png   1470 nt，加 ARS1（酵母扩增）+ 170 nt 缺口示意

用 PIL 画（与 tools/make_figures.py 一致，不依赖 matplotlib）。
"""

from __future__ import annotations

import math
import pathlib
import sys

from PIL import Image, ImageDraw, ImageFont

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ssdna.io import load_snapgene  # noqa: E402

FIG = ROOT / "docs" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

TARGET = load_snapgene(ROOT / "minimalplasmid(1).dna", backend="raw").sequence
L = len(TARGET)
ARS_LEN = 270

# minimalplasmid 的功能区（0-based 半开）
FEATURES = [
    ("ColE1 ori", 78, 667, (76, 120, 168)),
    ("BleoR", 691, 1066, (245, 133, 24)),
    ("MCS", 0, 37, (150, 150, 150)),
    ("MCS", 1181, 1200, (150, 150, 150)),
]
CUTS = [82, 160, 240, 320, 400, 480, 560, 640, 720, 800, 880, 958, 1044, 1162]
BOUNDARY = {0, 13}

SIZE = 1000
CENTER = (SIZE // 2, SIZE // 2)
FONT = r"C:\Windows\Fonts\msyh.ttc"
FONT_BOLD = r"C:\Windows\Fonts\msyhbd.ttc"


def font(size: int, bold: bool = False):
    return ImageFont.truetype(FONT_BOLD if bold else FONT, size)


def ang(pos: float, length: int) -> float:
    """target 坐标 -> PIL 角度（0=3 点，顺时针；顶部为 270）。"""
    return (270.0 + 360.0 * pos / length) % 360.0


def arc(d, start, end, length, r, width, color, alpha=255):
    """画一段圆弧（不填充），跨原点时拆成两段。"""
    color = tuple(color) + (alpha,) if len(color) == 3 else color
    bbox = [CENTER[0] - r, CENTER[1] - r, CENTER[0] + r, CENTER[1] + r]
    if end <= start:
        # 跨原点：拆成 [start, length) + [0, end)
        d.arc(bbox, ang(start, length), ang(length, length) % 360, fill=color, width=width)
        d.arc(bbox, ang(0, length), ang(end, length), fill=color, width=width)
    else:
        d.arc(bbox, ang(start, length), ang(end, length), fill=color, width=width)


def text_at(d, pos, length, r, s, size, color=(30, 30, 30), bold=False, anchor="mm"):
    a = math.radians(ang(pos, length))
    x = CENTER[0] + r * math.cos(a)
    y = CENTER[1] + r * math.sin(a)
    d.text((x, y), s, font=font(size, bold), fill=color, anchor=anchor)


def base(title: str, subtitle: str) -> tuple[Image.Image, ImageDraw.ImageDraw]:
    img = Image.new("RGB", (SIZE, SIZE), "white")
    d = ImageDraw.Draw(img)
    d.text((CENTER[0], 26), title, font=font(30, True), fill=(20, 20, 20), anchor="mm")
    d.text((CENTER[0], SIZE - 30), subtitle, font=font(18), fill=(90, 90, 90), anchor="mm")
    # 外圈
    d.ellipse([CENTER[0] - 420, CENTER[1] - 420, CENTER[0] + 420, CENTER[1] + 420],
              outline=(51, 51, 51), width=2)
    return img, d


def draw_features(d, length: int) -> None:
    for name, start, end, color in FEATURES:
        arc(d, start, end, length, 400, 34, color)
    # MCS 跨原点（[0,37) 与 [1181,1200)），顶部两个标签会重叠，改在图例说明
    text_at(d, (78 + 667) / 2, length, 430, "ColE1 ori", 21)
    text_at(d, (691 + 1066) / 2, length, 430, "BleoR", 21)


def draw_fragments(d, length: int, cuts: list[int], boundary: set[int]) -> None:
    n = len(cuts)
    for i in range(n):
        start = cuts[i]
        end = cuts[(i + 1) % n] + (length if i == n - 1 else 0)
        color = (228, 87, 86) if i in boundary else (114, 183, 178)
        arc(d, start, end, length, 330, 30, color)
    for cut in cuts:
        a = math.radians(ang(cut, length))
        d.line([CENTER[0] + 310 * math.cos(a), CENTER[1] + 310 * math.sin(a),
                CENTER[0] + 350 * math.cos(a), CENTER[1] + 350 * math.sin(a)],
               fill=(40, 40, 40), width=2)


def figure_no_ars() -> pathlib.Path:
    img, d = base("目标质粒（无 ARS）— 大肠扩增",
                  f"{L} nt 环状 · ColE1 ori 供大肠扩增 · 14 条片段（红=跨交界 2 条）")
    draw_features(d, L)
    draw_fragments(d, L, CUTS, BOUNDARY)
    d.text(CENTER, "1200 nt", font=font(64, True), fill=(20, 20, 20), anchor="mm")
    d.text((CENTER[0], CENTER[1] + 60), "46 staple / 598 nt scaffold",
           font=font(20), fill=(90, 90, 90), anchor="mm")
    d.text((CENTER[0], CENTER[1] + 94), "14 片段（80–120 nt）",
           font=font(20), fill=(90, 90, 90), anchor="mm")
    out = FIG / "plasmid_no_ars.png"
    img.save(out)
    return out


def figure_with_ars() -> pathlib.Path:
    length = L + ARS_LEN
    img, d = base("目标质粒 + ARS1（酵母）— 170 nt 缺口",
                  f"{length} nt · 绿=ARS1 270 bp @[1200,1470) · 蓝=ColE1 ori · 红=170 nt 无法闭合")
    # 原有功能区（ARS 接在 1200 之后，原坐标不变）
    for name, start, end, color in FEATURES:
        arc(d, start, end, length, 400, 34, color)
    text_at(d, (78 + 667) / 2, length, 420, "ColE1 ori", 20)
    text_at(d, (691 + 1066) / 2, length, 420, "BleoR", 20)
    # ARS 弧段
    arc(d, 1200, 1470, length, 400, 34, (84, 162, 75))
    text_at(d, 1335, length, 440, "ARS1", 22, (26, 107, 26))
    # 内环：可锚定 0-1300（浅绿）+ 缺口 1300-1470（红）
    arc(d, 0, 1300, length, 330, 28, (176, 208, 176))
    arc(d, 1300, 1470, length, 330, 28, (214, 39, 40))
    text_at(d, 1385, length, 270, "缺口\n170 nt", 16, (176, 0, 0))
    d.text(CENTER, "1470 nt", font=font(60, True), fill=(20, 20, 20), anchor="mm")
    d.text((CENTER[0], CENTER[1] + 58), "50 staple（上限）/ 650 nt scaffold",
           font=font(20), fill=(90, 90, 90), anchor="mm")
    d.text((CENTER[0], CENTER[1] + 92), "1300 nt 可锚定，170 nt 无法闭合",
           font=font(20), fill=(176, 0, 0), anchor="mm")
    out = FIG / "plasmid_with_ars.png"
    img.save(out)
    return out


def main() -> int:
    print(figure_no_ars())
    print(figure_with_ars())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
