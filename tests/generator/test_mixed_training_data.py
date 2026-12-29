import json
import tempfile
import unittest
from pathlib import Path

import dpdata
import h5py
import numpy as np

from dpgen.generator.run import make_train, run_train
from dpgen.util import set_directory


class TestMixedTrainingData(unittest.TestCase):
    def test_mixed_initial_data_and_standard_fp_data(self):
        # Deliberately use a different type order in the FP data.
        type_map = ["O", "H"]
        labeled = dpdata.LabeledSystem(
            data={
                "atom_names": ["H", "O"],
                "atom_numbs": [1, 1],
                "atom_types": np.array([0, 1]),
                "cells": np.eye(3)[None] * 10,
                "coords": np.arange(6.0).reshape(1, 2, 3),
                "orig": np.zeros(3),
                "energies": np.array([-1.0]),
                "forces": np.arange(6.0).reshape(1, 2, 3) + 0.5,
            }
        )
        for one_h5 in (False, True):
            with (
                self.subTest(one_h5=one_h5),
                tempfile.TemporaryDirectory() as tmpdir,
                set_directory(Path(tmpdir)),
            ):
                dpdata.MultiSystems(labeled, type_map=type_map).to_deepmd_npy_mixed(
                    "initial"
                )
                fp_path = Path("iter.000000/02.fp/data.000")
                labeled.to_deepmd_npy(fp_path)
                jdata = {
                    "numb_models": 1,
                    "init_data_prefix": "initial",
                    "init_data_sys": ["."],
                    "fp_task_min": 1,
                    "model_devi_jobs": [{}],
                    "sys_configs": [[]],
                    "type_map": type_map,
                    "default_training_param": {
                        "model": {"descriptor": {"type": "se_atten"}},
                        "training": {},
                    },
                    "one_h5": one_h5,
                }
                make_train(0, jdata, {"deepmd_version": "2.2.11"})
                make_train(1, jdata, {"deepmd_version": "2.2.11"})

                task = Path("iter.000001/00.train/000")
                training = json.loads((task / "input.json").read_text())["training"][
                    "training_data"
                ]
                self.assertEqual(training["batch_size"], [1, 1])
                self.assertEqual(len(training["systems"]), 2)
                fp_system = training["systems"][1]
                if one_h5:
                    filename, group = fp_system.split("#")
                    with h5py.File(task / filename, "r") as h5:
                        real_types = h5[group]["set.000/real_atom_types.npy"][:]
                    fp_format = "deepmd/hdf5"
                else:
                    real_types = np.load(
                        task / fp_system / "set.000/real_atom_types.npy"
                    )
                    fp_format = "deepmd/npy"
                np.testing.assert_array_equal(real_types, [[1, 0]])
                staged = dpdata.LabeledSystem(str(task / fp_system), fmt=fp_format)
                self.assertEqual(staged.get_atom_names(), type_map)
                for field in ("cells", "coords", "energies", "forces"):
                    np.testing.assert_array_equal(staged[field], labeled[field])
                self.assertFalse((fp_path / "set.000/real_atom_types.npy").exists())
                np.testing.assert_array_equal(np.loadtxt(fp_path / "type.raw"), [0, 1])
                if not one_h5:
                    with tempfile.TemporaryDirectory() as remote_root:
                        run_train(
                            1,
                            jdata,
                            {
                                "api_version": "1.0",
                                "deepmd_version": "2.2.11",
                                "train_command": (
                                    f"test -f {fp_system}/set.000/real_atom_types.npy"
                                    f" && test -f {fp_system}/set.000/force.npy"
                                    " && touch frozen_model.pb lcurve.out model.ckpt.meta"
                                    " model.ckpt.index model.ckpt.data-00000-of-00001 checkpoint"
                                ),
                                "train_machine": {
                                    "batch_type": "shell",
                                    "local_root": "./",
                                    "remote_root": remote_root,
                                    "context_type": "local",
                                },
                                "train_resources": {"group_size": 1},
                            },
                        )
                        self.assertTrue((task / "frozen_model.pb").is_file())
