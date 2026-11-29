"""PCR 引物设计与线性 scaffold 的回归测试。"""

from __future__ import annotations

import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
_VENDORED = ROOT / "build" / "pylibs"
if _VENDORED.exists():
    sys.path.insert(0, str(_VENDORED))

from ssdna import design  # noqa: E402
from ssdna.io import load_fasta, load_snapgene  # noqa: E402
from ssdna.primers import design_primers  # noqa: E402
from ssdna.sequence import get_circular_subsequence, reverse_complement  # noqa: E402

TARGET = load_fasta(ROOT / "data" / "target.fasta").sequence
SCAFFOLD = load_fasta(ROOT / "data" / "scaffold.fasta", topology="linear")


def _fragments():
    return design.design_target_oligos(
        TARGET,
        [{"region_id": "target_A", "group": "A", "start": 0, "end": 600},
         {"region_id": "target_B", "group": "B", "start": 600, "end": 1200}],
        {"cuts": [300, 601, 900, 1199], "topology": "circular"},
        [{"junction_id": "J1", "position": 600}, {"junction_id": "J2", "position": 0}],
    )[1]


class TestPrimerDesign(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.fragments = _fragments()
        cls.primers = design_primers(TARGET, cls.fragments, topology="circular")
        cls.by_id = {p.primer_id: p for p in cls.primers}

    def test_one_pair_per_fragment(self) -> None:
        self.assertEqual(len(self.primers), 2 * len(self.fragments))
        for fragment in self.fragments:
            self.assertIn(f"{fragment.oligo_id}_F", self.by_id)
            self.assertIn(f"{fragment.oligo_id}_R", self.by_id)

    def test_forward_is_target_prefix(self) -> None:
        for fragment in self.fragments:
            primer = self.by_id[f"{fragment.oligo_id}_F"]
            expected = get_circular_subsequence(
                TARGET, fragment.target_start, primer.length)
            self.assertEqual(primer.sequence, expected)
            self.assertEqual(primer.direction, "forward")

    def test_reverse_is_revcomp_of_target_suffix(self) -> None:
        for fragment in self.fragments:
            primer = self.by_id[f"{fragment.oligo_id}_R"]
            template = get_circular_subsequence(
                TARGET, primer.target_start, primer.length)
            self.assertEqual(primer.sequence, reverse_complement(template))
            self.assertEqual(primer.direction, "reverse")

    def test_modifications(self) -> None:
        for primer in self.primers:
            if primer.direction == "forward":
                self.assertIn("phosphorothioate", primer.five_prime_modification)
            else:
                self.assertIn("phosphate", primer.five_prime_modification)

    def test_wrap_fragment_primers(self) -> None:
        """跨原点的片段（T04）引物要按环状坐标取。"""
        wrap = next(f for f in self.fragments if f.target_end > len(TARGET))
        fwd = self.by_id[f"{wrap.oligo_id}_F"]
        self.assertEqual(fwd.target_start, wrap.target_start)
        # 起点 1199，20 nt 应该跨到 0 之后
        self.assertLess(fwd.target_end, fwd.target_start)

    def test_too_short_fragment_rejected(self) -> None:
        class Fake:
            oligo_id = "X"
            target_start = 0
            target_end = 30

        with self.assertRaises(ValueError):
            design_primers(TARGET, [Fake()], primer_length=20)


class TestLinearScaffold(unittest.TestCase):
    def test_linear_tiling_does_not_wrap(self) -> None:
        fragments = _fragments()
        staples, checks = design.design_staples(
            SCAFFOLD, fragments,
            {"scaffold_binding_length": 13, "target_binding_length": 26,
             "group_spans": {"A": [0, 600], "B": [600, 1200]}},
            target_sequence=TARGET,
            working_sequence=SCAFFOLD.sequence,
        )
        self.assertFalse([c for c in checks if c.level == "error"])
        self.assertEqual(len(staples), 46)
        for staple in staples:
            site = staple.scaffold_binding_region
            self.assertGreaterEqual(site.start, 0)
            self.assertLessEqual(site.end, SCAFFOLD.length)

    def test_overflow_is_rejected(self) -> None:
        """覆盖区超出线性 scaffold 长度时要报错。"""
        fragments = _fragments()
        _, checks = design.design_staples(
            SCAFFOLD, fragments,
            {"scaffold_binding_length": 13, "target_binding_length": 26,
             "covered_start": 100,  # 100+598=698 > 660
             "group_spans": {"A": [0, 600], "B": [600, 1200]}},
            target_sequence=TARGET,
            working_sequence=SCAFFOLD.sequence,
        )
        self.assertTrue(any(c.code == "scaffold_overflow" for c in checks))


class TestFourFragments(unittest.TestCase):
    def test_two_boundary_spanning(self) -> None:
        fragments = _fragments()
        boundary = [f for f in fragments if f.oligo_type == "boundary_spanning"]
        self.assertEqual(len(fragments), 4)
        self.assertEqual(len(boundary), 2)

    def test_lengths_near_300(self) -> None:
        for fragment in _fragments():
            self.assertGreaterEqual(fragment.length, 250)
            self.assertLessEqual(fragment.length, 400)


if __name__ == "__main__":
    unittest.main()
