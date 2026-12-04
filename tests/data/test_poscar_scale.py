import tempfile
import unittest
from pathlib import Path

from dpgen.data.gen import poscar_scale


class TestPoscarScale(unittest.TestCase):
    def _run_scale(self, poscar: str, scale: float) -> list[str]:
        with tempfile.TemporaryDirectory() as tmpdir:
            source = Path(tmpdir) / "POSCAR.in"
            target = Path(tmpdir) / "POSCAR.out"
            source.write_text(poscar)
            poscar_scale(source, target, scale)
            return target.read_text().splitlines()

    def test_selective_cartesian_coordinates_and_flags(self):
        """Selective Dynamics moves the coordinate start and preserves T/F flags."""
        poscar = """Mg
1.0
1 0 0
0 1 0
0 0 1
Mg
1
Selective dynamics
Cartesian
0.25 0.50 0.75 T F T
"""
        scaled = self._run_scale(poscar, 2.0)
        self.assertEqual(scaled[8], "Cartesian")
        self.assertEqual(
            scaled[9],
            "5.0000000000000000e-01 1.0000000000000000e+00 "
            "1.5000000000000000e+00 T F T",
        )

    def test_selective_direct_scales_lattice_factor(self):
        """Direct coordinates scale via line 2 while leaving Selective Dynamics intact."""
        poscar = """Mg
1.0
1 0 0
0 1 0
0 0 1
Mg
1
Selective dynamics
  direct
0.25 0.50 0.75 T F T
"""
        scaled = self._run_scale(poscar, 1.5)
        self.assertAlmostEqual(float(scaled[1]), 1.5)
        self.assertEqual(scaled[9], "0.25 0.50 0.75 T F T")

    def test_cartesian_k_alias_and_whitespace(self):
        """VASP accepts leading whitespace and 'K'/'k' as Cartesian."""
        poscar = """Mg
1.0
1 0 0
0 1 0
0 0 1
Mg
1
  Kartesian
0.25 0.50 0.75
"""
        scaled = self._run_scale(poscar, 2.0)
        self.assertEqual(
            scaled[8],
            "5.0000000000000000e-01 1.0000000000000000e+00 1.5000000000000000e+00",
        )

    def test_unknown_coordinate_style_raises(self):
        poscar = """Mg
1.0
1 0 0
0 1 0
0 0 1
Mg
1
Selective dynamics
Invalid
0.25 0.50 0.75 T F T
"""
        with self.assertRaisesRegex(RuntimeError, "Unknown poscar style at line 9"):
            self._run_scale(poscar, 2.0)

    def test_negative_target_volume_factor_scales_consistently(self):
        """Negative line-2 target volume scales identically for Direct and Cartesian."""
        for selective in (False, True):
            sel_line = "Selective dynamics\n" if selective else ""
            flags = " T F T" if selective else ""
            for style in ("Direct", "Cartesian"):
                with self.subTest(selective=selective, style=style):
                    poscar = (
                        "Mg\n"
                        "-8.0\n"
                        "1 0 0\n"
                        "0 1 0\n"
                        "0 0 1\n"
                        "Mg\n"
                        "1\n"
                        f"{sel_line}"
                        f"{style}\n"
                        f"0.25 0.50 0.75{flags}\n"
                    )
                    scaled = self._run_scale(poscar, 2.0)
                    factor = float(scaled[1])
                    self.assertGreater(factor, 0.0)
                    cell = [
                        [float(x) for x in scaled[ii].split()] for ii in range(2, 5)
                    ]
                    # Volume must scale from 8 to 8 * 2^3 = 64 in all cases.
                    vol = (factor**3) * abs(cell[0][0] * cell[1][1] * cell[2][2])
                    self.assertAlmostEqual(vol, 64.0)
                    coord_idx = 9 if selective else 8
                    if selective:
                        self.assertTrue(scaled[coord_idx].endswith("T F T"))


if __name__ == "__main__":
    unittest.main()
