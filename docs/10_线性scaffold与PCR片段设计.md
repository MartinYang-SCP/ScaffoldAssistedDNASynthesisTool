# 线性 scaffold、目标片段与 ARS 方案（第三轮，最终澄清）

> **三轮澄清后的定稿**：
> 1. scaffold 是 **660 nt 线性单链**；
> 2. 硫代磷酸引物用来**合成 660 scaffold**，**不是**扩增目标片段；
> 3. 目标片段是 **80–120 nt 的化学合成 oligo**（14 条）；
> 4. target 取 minimalplasmid **正链**；
> 5. ARS 方案：另出一份含 ARS1 的序列文件，但 **660 nt scaffold 不足以闭合 1470 nt**，故只作参考、不推荐。

## 一、输入事实（定稿）

| 项 | 内容 |
|---|---|
| scaffold | 660 nt **线性**单链，GC 49.4%，`data/scaffold.fasta` |
| target | 1200 nt（minimalplasmid 正链），`data/target_no_ars.fasta` |
| staple | 39 nt = 13（贴 scaffold）+ 26（贴目标） |
| 覆盖 | 46 条 staple（A 23 / B 23），覆盖 scaffold 598 / 660 nt |
| target 分组 | A=[0,598)、B=[598,1200)：A 正好 23 条臂；B 602 nt，23 条臂覆盖 598，末尾 4 nt 不锚定 |
| 目标片段 | **14 条** 78–120 nt 化学合成 oligo，2 条跨交界 |
| 引物 | 目标片段**不需要 PCR 引物**；硫代磷酸引物属于 scaffold 合成（另案） |

## 二、目标片段为什么是 14 条（不是 4 条）

- 化学合成的准确度随长度下降，**80–120 nt 是性价比最高的区间**；
- 26 nt 臂按组铺：A 从 0、B 从 598。`598 = 23×26` 是 26 的倍数，
  所以接缝是全局 `26k`（0, 26, ..., 1196），不存在两组错位；
- 14 条切点长度为 78–120 nt，均避开 `26k`；1044 距最近接缝 1040 为 4 nt，
  满足 `nick_seam_clearance=3`；
- 14 条里只有 2 条跨 A/B 交界（段1 跨 J1=598、段14 跨 J2=0），其余 12 条普通。
- 4 条 × 300 nt 是 PCR 方案，已被澄清弃用（硫代磷酸引物不用于目标片段）。

## 三、ARS 方案：为什么推荐放弃

### 长度硬约束

| 版本 | target 长度 | 需要 staple | scaffold 需要 | 实际 |
|---|---|---|---|---|
| 无 ARS | 1200 nt | 46 | 598 nt | 660 nt 够（余 62） |
| 含 ARS1 | 1470 nt | 57 | 741 nt | **只有 660 nt** |

含 ARS 时 target 覆盖 26×57=1482 nt，需要 13×57=741 nt scaffold；实际 660 nt 最多只能给
50 条 staple（650 nt），覆盖 1300 nt，**剩 170 nt 无法闭合**。因此：
- 若坚持加 ARS，必须把 scaffold 从 660 nt 加长到 ≥741 nt；
- 否则环状目标会留 170 nt 缺口，组装不成立。

### 已生成的文件

- `data/target_no_ars.fasta` — 1200 nt，ColE1 ori 供大肠扩增（**推荐使用**）；
- `data/target_with_ars.fasta` — 1470 nt，ARS1 270 bp 接在 [1200,1470)，**仅作序列参考**；
- 图谱：`docs/figures/plasmid_no_ars.png`（可行）与 `plasmid_with_ars.png`（标出 170 nt 缺口）。

ARS1 序列来自 SGD/OriDB（ARS416，Chr4:462430–462700，270 bp，含 11 bp ACS）。

## 四、正负链

正负链对最终双链质粒**互补等价**；minimalplasmid 只有 ColE1 ori（细菌），**没有酵母 ARS**。
所以「由复制原点决定」不成立——方向由「要表达哪个基因」决定，当前取正链。

## 五、代码改动

1. `design_staples` 支持线性 scaffold（不回绕、越界报错）；
2. 目标片段回到 14 条 78–120 nt（`oligo_cuts` 改回 `[82,…,1162]`）；
3. 删除目标片段 PCR 引物输出（`primers.py` 保留，文档注明用于 scaffold 合成）；
4. 新增 `data/target_no_ars.fasta` / `target_with_ars.fasta`；
5. 新增 `tools/make_plasmid_map.py` + 两张图谱。

## 六、示意图

![图 1：A/B 首尾交叉成环 + 660 nt 线性 scaffold](figures/fig1_structure_redraw.png)

> **图 1 已更正**：J1 = A 3′→B 5′、J2 = B 3′→A 5′，两条虚线**首尾交叉**（旧图画成左右两条平行弧，像"兽首"，已废弃）。

![无 ARS 目标质粒图谱](figures/plasmid_no_ars.png)

## 七、验证

全套 **224 个测试**；本机除 4 个既有的环境相关用例（SnapGene/Biopython 后端、Windows 子进程编码）外通过。`python main.py --config config/design_config.demo.yaml` →
设计 OK、验证 PASS、14 条片段（跨界 2 条）、46 条 staple。
