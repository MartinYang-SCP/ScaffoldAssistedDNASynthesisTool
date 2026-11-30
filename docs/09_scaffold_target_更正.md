# scaffold / target 更正（2026-11-29）

> **重大更正**：之前把 `minimalplasmid(1).dna` 当成了 scaffold。实际上：
> - **scaffold** = 实验室提供的 **660 nt 线性单链**（本文件末尾的序列）；
> - **target** = `minimalplasmid(1).dna` 的 **1200 nt 序列**。

本文件记录这次语义翻转，以及由此牵连的改动与仍需确认的点。历史文档（00–08）里
把 minimalplasmid 当 scaffold 的说法**作废**，但作为历史保留；以本文件为准。

## 一、新的输入事实

| 项 | 内容 |
|---|---|
| scaffold | 660 nt 线性单链，GC 49.4%，序列即单链本体（`data/scaffold.fasta`） |
| target | 1200 nt（`minimalplasmid(1).dna` 的**正链**，`data/target.fasta`），环状 |
| staple | 仍为 39 nt = 13 nt（贴 scaffold）+ 26 nt（贴目标） |
| 覆盖 | n = 46 条 staple（A 23 / B 23），覆盖 scaffold **598 / 660 nt**（余 62 nt 冗余） |
| target 分段 | A=[0,598)、B=[598,1200)：A 正好 23 条臂；B 602 nt，23 条臂覆盖 598，末尾 4 nt 不锚定 |
| target oligo | 23 条（跨界 2 条），长度 52–56 nt；切点在 13 mod 26，nick 居中 |

## 二、代码改动

1. `main.py`：scaffold 支持 FASTA（拓扑从配置读 `circular`）；target 支持 `.dna`
   （取文件里存储的正链）。
2. `ssdna/design.py`：`DEFAULT_CONFIG.scaffold.file` 改为 `data/scaffold.fasta`；
   `design.main()` 同样支持 FASTA scaffold。
3. `data/`：新增 `scaffold.fasta`（660 nt）、`target.fasta`（1200 nt）；删除旧的
   `data/scaffold.dna`（那是 minimalplasmid 的错误副本）。
4. `config/design_config.demo.yaml`：改为真实数据（scaffold 660 / target 1200）。
5. **连带修了一个 bug**：`suggest_oligo_cuts` 对**环状**目标的闭合段（跨原点那段）
   长度判断错误——之前生成的最后一条 oligo 221 nt、超过 max_length 120。现在环状
   闭合段按 `(L − 末切点) + 首切点` 计算。当前定稿用 23 条 52–56 nt、切点 13 mod 26。

## 三、测试

全套 **209 个测试通过**。受影响的是把 `data/scaffold.dna` 当夹具的 engine 测试，
已改为用 `data/scaffold.fasta`（660 nt 环状）加载；`test_workflow` 的数据资产断言
改为「scaffold 660 / target = minimalplasmid 正链」。

## 四、仍需你确认的点

1. **scaffold 是环状吗？** 整个设计以"环状 ssDNA scaffold"为前提，本文件默认环状。
2. **target 取正链还是负链？** minimalplasmid 是双链质粒，当前取的是文件里存储的
   正链。若实验室的目标单链其实是负链，需要把 `data/target.fasta` 换成反向互补序列。
3. **A/B 分界是否 598/602？** 当前用 598（A=598、B=602），让 B 组第一条 26 nt 臂
   紧接 A 的 598，接缝对齐全局 `26k`；B 末尾留 4 nt。若要别的分法（如按某个
   功能元件边界），改 `group_boundaries` 即可。
4. **scaffold 的 62 nt 冗余段**留在哪一端没有指定——当前覆盖区从 `covered_start=0`
   开始铺，冗余在 [598, 660)。可用 `--scan-phase` 看不同起点的 Tm 分布再定。

以上 4 点都是**实验事实**，程序不猜，等你确认后再定稿。
