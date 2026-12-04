import tempfile
import unittest
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

import dpdata
import numpy as np

from dpgen.generator.lib.cp2k import default_config, make_cp2k_input
from dpgen.generator.post_fp import post_fp_dpdata


def _sample_labeled_system() -> dpdata.LabeledSystem:
    return dpdata.LabeledSystem(
        data={
            "atom_names": ["H"],
            "atom_numbs": [1],
            "atom_types": np.array([0], dtype=int),
            "cells": np.eye(3, dtype=float).reshape(1, 3, 3),
            "coords": np.zeros((1, 1, 3), dtype=float),
            "energies": np.array([-1.0], dtype=float),
            "forces": np.zeros((1, 1, 3), dtype=float),
            "orig": np.zeros(3, dtype=float),
        }
    )


class TestCp2kInput(unittest.TestCase):
    def test_user_config_does_not_mutate_defaults(self):
        system = {
            "cells": np.eye(3).reshape(1, 3, 3),
            "atom_names": ["H"],
            "atom_types": np.array([0]),
        }
        original_defaults = deepcopy(default_config)

        first_input = make_cp2k_input(system, {"GLOBAL": {"PROJECT": "FIRST"}})
        second_input = make_cp2k_input(system, {})

        self.assertIn("PROJECT FIRST", first_input)
        self.assertIn("PROJECT DPGEN", second_input)
        self.assertEqual(default_config, original_defaults)

    def test_post_fp_cp2k_skips_unconverged_and_empty_outputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            work_path = Path(tmpdir)
            converged = work_path / "task.000.000000" / "output"
            unconverged = work_path / "task.000.000001" / "output"
            empty_parsed = work_path / "task.000.000002" / "output"
            for path in (converged, unconverged, empty_parsed):
                path.parent.mkdir(parents=True)
            converged.write_text("SCF run converged\n")
            unconverged.write_text("WARNING: SCF run NOT converged\n")
            empty_parsed.write_text("incomplete output\n")

            parsed_sources = []
            sample_sys = _sample_labeled_system()
            empty_sys = dpdata.LabeledSystem()

            def fake_labeled_system(source, fmt=None, type_map=None):
                parsed_sources.append(Path(source).parent.name)
                if Path(source) == converged:
                    return sample_sys
                return empty_sys

            with patch(
                "dpgen.generator.post_fp.dpdata.LabeledSystem",
                side_effect=fake_labeled_system,
            ):
                post_fp_dpdata(
                    str(work_path),
                    {"fp_style": "cp2k", "type_map": ["H"]},
                )

            # Unconverged output is skipped before invoking dpdata.LabeledSystem.
            self.assertEqual(parsed_sources, ["task.000.000000", "task.000.000002"])
            fail_log = (work_path / "000.fp-fail.log").read_text()
            self.assertIn(str(unconverged), fail_log)
            self.assertIn("SCF run NOT converged", fail_log)
            collected = dpdata.MultiSystems().from_deepmd_npy(
                str(work_path / "data.000")
            )
            self.assertEqual(collected.get_nframes(), 1)


if __name__ == "__main__":
    unittest.main()
