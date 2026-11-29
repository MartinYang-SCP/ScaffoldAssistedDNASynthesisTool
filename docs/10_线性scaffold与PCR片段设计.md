# scaffold / target / 片段划分：第二轮更正（2026-11-29）

> **两处更正**：
> 1. **scaffold 是线性的**（不是环状）；
> 2. **目标片段改为 PCR 制备的 4 条 ~300 nt 片段**（不再是 80–120 nt 的化学合成 oligo），
>    配套设计硫代磷酸 + 磷酸化引物。

历史文档（00–08）里"scaffold = minimalplasmid 环状 1200 nt"的说法作废；以本文件和
`docs/09` 为准。

## 一、输入事实

| 项 | 内容 |
|---|---|
| scaffold | 660 nt **线性**单链，GC 49.4%，`data/scaffold.fasta` |
| target | 1200 nt（`minimalplasmid(1).dna` 正链，`data/target.fasta`），环状 |
| staple | 39 nt = 13（贴 scaffold）+ 26（贴目标） |
| 覆盖 | 46 条 staple（A 23 / B 23），覆盖 scaffold **598 / 660 nt** |
| target 分组 | A=[0,600)、B=[600,1200)，各 23 条臂覆盖 598、各余 2 nt 不锚定 |
| target 片段 | **4 条**：[300,601)、[601,900)、[900,1199)、[1199,1500)；段1/段4 跨交界 |
| 引物 | 每个片段一对：forward 5′ 硫代磷酸 ×3；reverse 5′ 磷酸化 |

## 二、为什么是 4 段 × 300 nt（以及它与「450–600 nt」的冲突）

老师建议合成单元 450–600 nt。1200 nt 若分 4 段，平均就是 **300 nt/段**，落在建议下限之下。
几何上这是有硬约束的：

- 环状 1200 nt、两个交界（J1=600、J2=0）；要有 **2 条 boundary-spanning 片段**，
  至少需要 4 段（段1 跨 J1、段4 跨 J2，其余两段普通）；
- 4 段均匀 300 nt 且段1 跨 600、段4 跨 0 **不可能**：段1 跨 600 要求切点 c1 靠近 500–600，
  而段4 跨 0 要求 c4 靠近 1200，两者间距不足 900。实际最均匀解是 `[300,601,900,1199]`
  → 段长 **301 / 299 / 299 / 301**。

若严格要 450–600，只能 **2 段 × 600**（两段都跨交界、没有普通段）或 **3 段 × 400**。
当前实现选 4 段（用户倾向），配置里改 `oligo_cuts` 即可切换到 3 段/2 段。

## 三、引物设计（λ exonuclease 法制备单链）

每个片段两条引物：

- **forward**：`target[start, start+20)`，5′ 端 3 个硫代磷酸（PS）修饰 → 保护正链不被消化；
- **reverse**：`revcomp(target[end−20, end))`，5′ 端磷酸化（`/5Phos/`）→ λ exonuclease 从负链
  5′ 端消化负链。

PCR 得到双链后，λ exonuclease 从 5′-P 端消化负链，留下带 PS 的正链单链，即目标片段。

**注意**：本工具只**设计**引物，不模拟 PCR/酶切；引物 Tm/GC/二级结构/特异性仍需 IDT 或实验确认。

## 四、target 正负链

当前取 `minimalplasmid(1).dna` 的**正链**。正负链对「最终双链质粒」是**互补等价**的
（正链修复后得到同一双链分子），真正决定方向的是：

1. **是否含酵母复制原点**（minimalplasmid 只有 ColE1 ori，**没有**酵母 ARS）；
2. **要表达哪个基因**（启动子—编码链方向）。

所以「由复制原点决定」不成立——除非有单链特异的 ori。若是在酵母中扩增，需另加 ARS 或整合；
若要表达 BleoR，取与启动子一致的正链即可。这 4 点仍待实验确认。

## 五、代码改动

1. `ssdna/design.py`：`design_staples` 支持线性 scaffold（不回绕、越界报错）；
   `run_design` 增加引物生成；`write_outputs` 输出 `primers.csv`。
2. `ssdna/primers.py`（新增）：引物设计 + Tm/GC 体检。
3. `data/scaffold.fasta` header 标注 linear；`config/*.yaml` 改线性 + 4 段切点。
4. `tests/test_primers.py`（新增）：引物序列/修饰/跨原点 + 线性 scaffold 测试。

## 六、验证

全套 **219 个测试通过**；`python main.py --config config/design_config.demo.yaml` →
设计 OK、验证 PASS、4 条片段（跨界 2 条）、46 条 staple、8 条引物。
