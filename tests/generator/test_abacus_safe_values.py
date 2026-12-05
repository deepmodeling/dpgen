import tempfile
import unittest
from pathlib import Path

from dpgen.generator.lib.abacus_scf import (
    _parse_abacus_binary,
    get_abacus_input_parameters,
    make_abacus_scf_input,
)


class TestAbacusSafeValues(unittest.TestCase):
    def test_plane_wave_scf_input(self):
        params = {
            "basis_type": "pw",
            "device": "cpu",
            "ks_solver": "dav_subspace",
            "ecutwfc": 100,
            "scf_thr": 1e-7,
            "symmetry": 1,
            "smearing_method": "cold",
            "smearing_sigma": 0.01,
            "mixing_type": "broyden",
            "mixing_beta": 0.4,
            "cal_force": True,
            "cal_stress": True,
        }
        expected = """INPUT_PARAMETERS
calculation scf
basis_type pw
device cpu
ks_solver dav_subspace
ecutwfc 100.000000
scf_thr 1.000000e-07
symmetry 1
smearing_method cold
smearing_sigma 0.010000
mixing_type broyden
mixing_beta 0.400000
cal_force 1
cal_stress 1
"""
        self.assertEqual(make_abacus_scf_input(params), expected)

    def test_lcao_gpu_input_from_file(self):
        source = """INPUT_PARAMETERS
calculation scf
basis_type lcao
device gpu
ks_solver cusolver
symmetry -1  # Displaced structure
gamma_only 0
kspacing 0.2
smearing_method gauss
smearing_sigma 0.003
cal_force 1
cal_stress 1
"""
        expected = """INPUT_PARAMETERS
calculation scf
basis_type lcao
device gpu
ks_solver cusolver
symmetry -1
gamma_only 0
kspacing 0.200000
smearing_method gauss
smearing_sigma 0.003000
cal_force 1
cal_stress 1
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "INPUT"
            path.write_text(source)
            params = get_abacus_input_parameters(path)
        actual = make_abacus_scf_input(params)
        self.assertEqual(
            [line.rstrip() for line in actual.splitlines()], expected.splitlines()
        )

    def test_invalid_input_parameters(self):
        cases = (
            ("ks_solver", "cusovler", AssertionError),
            ("symmetry", 2, ValueError),
            ("symmetry", 0.5, ValueError),
            ("symmetry", "invalid", ValueError),
            ("kspacing", [0.2, 0.2], AssertionError),
            ("smearing_sigma", -0.01, AssertionError),
            ("cal_force", 2, ValueError),
        )
        for field, value, error in cases:
            with self.subTest(field=field, value=value):
                with self.assertRaisesRegex(error, field):
                    make_abacus_scf_input({field: value})

    def test_symmetry_values(self):
        cases = (
            (-1, (-1, -1.0, "-1", " -1 ")),
            (0, (0, 0.0, False, "0", "false", "F", "no", "n", " off ")),
            (1, (1, 1.0, True, "1", "true", "T", "yes", "y", " ON ")),
        )
        for expected, values in cases:
            for value in values:
                with self.subTest(value=value, value_type=type(value).__name__):
                    self.assertEqual(
                        make_abacus_scf_input({"symmetry": value}),
                        f"INPUT_PARAMETERS\ncalculation scf\nsymmetry {expected}\n",
                    )

    def test_binary_string_values(self):
        cases = {
            "1": 1,
            "true": 1,
            "T": 1,
            "0": 0,
            "false": 0,
            "F": 0,
        }
        for value, expected in cases.items():
            with self.subTest(value=value):
                self.assertEqual(_parse_abacus_binary(value, "option"), expected)

    def test_python_expression_is_rejected_without_execution(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            marker = Path(tmpdir) / "eval-ran"
            payload = (
                f"__import__('pathlib').Path({str(marker)!r}).write_text('ran') or 1"
            )

            for field, error in (
                ("gamma_only", ValueError),
                ("symmetry", ValueError),
            ):
                with self.subTest(field=field):
                    with self.assertRaisesRegex(error, field):
                        make_abacus_scf_input({field: payload})

            self.assertFalse(marker.exists())


if __name__ == "__main__":
    unittest.main()
