"""PCR 引物设计：用「一条硫代磷酸引物 + 一条磷酸化引物」制备单链 scaffold。

**用途澄清**：硫代磷酸引物是用于合成 660 nt scaffold 的，**不是**扩增目标片段。
目标片段是 80–120 nt 的化学合成 oligo，直接订购即可，不需要 PCR。

老师方案：用 PCR 扩增 660 nt 的双链 scaffold 片段，再用 λ exonuclease 从 5′-磷酸端
消化掉一条链，得到单链 scaffold。

- **forward 引物**：序列 = 目标正链 ``[start, start+L)``，5′ 端带 n 个硫代磷酸（PS）修饰。
  PS 保护正链不被 λ exonuclease 消化。
- **reverse 引物**：序列 = ``revcomp(目标正链 [end-L, end))``，5′ 端磷酸化（``/5Phos/``）。
  磷酸端让 λ exonuclease 从负链 5′ 开始消化负链。

结果：PCR 产物是双链，消化后只剩带 PS 的正链单链——即我们要的目标片段。

注意：本模块只**设计**引物，不模拟 PCR 或酶切；引物是否好用（Tm、二级结构、特异性）
仍需 IDT/实验确认。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable

from .sequence import get_circular_subsequence, gc_content, reverse_complement
from .thermo import tm_nn

__all__ = ["Primer", "design_primers", "design_scaffold_primers", "PRIMER_COLUMNS"]

PRIMER_COLUMNS = [
    "primer_id", "fragment_id", "direction", "sequence", "length", "tm_c",
    "gc_percent", "target_start", "target_end", "five_prime_modification", "notes",
]

DEFAULT_PRIMER_LENGTH = 20
DEFAULT_PS_BASES = 3


@dataclass
class Primer:
    primer_id: str
    fragment_id: str
    direction: str  # "forward" | "reverse"
    sequence: str
    target_start: int
    target_end: int
    five_prime_modification: str
    notes: str = ""
    length: int = 0
    tm: float | None = None
    gc: float = 0.0

    def __post_init__(self) -> None:
        if self.length == 0:
            self.length = len(self.sequence)


def _qc(sequence: str) -> tuple[float | None, float, str]:
    """返回 (Tm, GC%, 提示)。只提示、不自动改写序列。"""
    tm = tm_nn(sequence)
    gc = gc_content(sequence)
    notes: list[str] = []
    if gc < 0.40:
        notes.append("GC<40%")
    elif gc > 0.60:
        notes.append("GC>60%")
    if tm is not None and tm < 55:
        notes.append("Tm<55°C")
    elif tm is not None and tm > 72:
        notes.append("Tm>72°C")
    tail = sequence[-5:]
    if tail.count("G") + tail.count("C") >= 4:
        notes.append("3′端GC过高")
    return tm, gc, "; ".join(notes)


def design_primers(
    target_sequence: str,
    fragments: Iterable[Any],
    *,
    primer_length: int = DEFAULT_PRIMER_LENGTH,
    ps_bases: int = DEFAULT_PS_BASES,
    topology: str = "circular",
) -> list[Primer]:
    """给每个目标片段设计一对引物。

    ``fragments`` 需要有 ``oligo_id`` / ``target_start`` / ``target_end`` 属性
    （即 :class:`TargetOligo`）。``primer_length`` 是引物长度；``ps_bases`` 是
    forward 引物 5′ 端的硫代磷酸碱基数。
    """
    if topology not in ("circular", "linear"):
        raise ValueError(f"未知拓扑：{topology!r}")
    sequence = target_sequence
    L = len(sequence)
    primers: list[Primer] = []

    for fragment in fragments:
        frag_id = getattr(fragment, "oligo_id", None) or getattr(fragment, "fragment_id", "?")
        start = int(fragment.target_start)
        end = int(fragment.target_end)  # 可能 > L（跨原点）
        span = (end - start) % L or L
        if span < 2 * primer_length:
            raise ValueError(
                f"{frag_id} 只有 {span} nt，短于两条 {primer_length} nt 引物所需的最小长度"
            )

        # forward：正链 [start, start+L)
        fwd_seq = get_circular_subsequence(sequence, start % L, primer_length,
                                           circular=topology == "circular")
        fwd_tm, fwd_gc, fwd_note = _qc(fwd_seq)
        primers.append(Primer(
            primer_id=f"{frag_id}_F",
            fragment_id=frag_id,
            direction="forward",
            sequence=fwd_seq,
            target_start=start % L,
            target_end=(start + primer_length) % L or L,
            five_prime_modification=f"phosphorothioate x{ps_bases} (5′)",
            notes=fwd_note or "保留正链；PS 端抗 λ exonuclease",
            tm=fwd_tm,
            gc=fwd_gc,
        ))

        # reverse：revcomp(正链 [end-L, end))
        rev_start = (end - primer_length) % L
        rev_tmpl = get_circular_subsequence(sequence, rev_start, primer_length,
                                            circular=topology == "circular")
        rev_seq = reverse_complement(rev_tmpl)
        rev_tm, rev_gc, rev_note = _qc(rev_seq)
        primers.append(Primer(
            primer_id=f"{frag_id}_R",
            fragment_id=frag_id,
            direction="reverse",
            sequence=rev_seq,
            target_start=rev_start,
            target_end=end % L or L,
            five_prime_modification="5′-phosphate (/5Phos/)",
            notes=rev_note or "负链 5′ 磷酸化；λ exonuclease 从此端消化负链",
            tm=rev_tm,
            gc=rev_gc,
        ))

    return primers


def primers_to_dicts(primers: list[Primer]) -> list[dict[str, Any]]:
    return [
        {
            "primer_id": p.primer_id,
            "fragment_id": p.fragment_id,
            "direction": p.direction,
            "sequence": p.sequence,
            "length": p.length,
            "tm_c": round(p.tm, 2) if p.tm is not None else None,
            "gc_percent": round(100 * p.gc, 1),
            "target_start": p.target_start,
            "target_end": p.target_end,
            "five_prime_modification": p.five_prime_modification,
            "notes": p.notes,
        }
        for p in primers
    ]
