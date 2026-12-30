import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import dpdata
import h5py
import numpy as np

from dpgen.generator.run import make_train, run_train
from dpgen.util import convert_training_data_to_hdf5, set_directory


class TestMixedTrainingData(unittest.TestCase):
    def test_hdf5_writer_omitting_real_atom_types(self):
        # Emulate dpdata 0.2.23-0.2.25 even when running with a newer writer.
        write = dpdata.LabeledSystem.to

        def legacy_write(system, fmt, group):
            write(system, fmt, group, set_size=1)
            for name in ("set.000", "set.001"):
                group[name].pop("real_atom_types.npy", None)

        with tempfile.TemporaryDirectory() as tmpdir, set_directory(Path(tmpdir)):
            frames = Path("mixed/set.000")
            frames.mkdir(parents=True)
            Path("mixed/type.raw").write_text("0\n0\n")
            Path("mixed/type_map.raw").write_text("O\nH\n")
            np.save(frames / "coord.npy", np.arange(12.0).reshape(2, 6))
            np.save(frames / "box.npy", np.tile(np.eye(3).reshape(1, 9), (2, 1)))
            np.save(frames / "energy.npy", [-1.0, -2.0])
            np.save(frames / "real_atom_types.npy", [[1, 0], [0, 1]])
            Path("input.json").write_text(
                json.dumps({"training": {"systems": ["mixed"]}})
            )
            with patch.object(dpdata.LabeledSystem, "to", legacy_write):
                convert_training_data_to_hdf5(["input.json"], "data.hdf5")
            with h5py.File("data.hdf5", "r") as h5:
                np.testing.assert_array_equal(
                    h5["mixed/set.000/real_atom_types.npy"][:], [[1, 0]]
                )
                np.testing.assert_array_equal(
                    h5["mixed/set.001/real_atom_types.npy"][:], [[0, 1]]
                )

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
        for one_h5, initial in ((False, "."), (True, "."), (True, "mixed.h5")):
            with (
                self.subTest(one_h5=one_h5, initial=initial),
                tempfile.TemporaryDirectory() as tmpdir,
                set_directory(Path(tmpdir)),
            ):
                if initial == ".":
                    dpdata.MultiSystems(labeled, type_map=type_map).to_deepmd_npy_mixed(
                        "initial"
                    )
                else:
                    Path("initial").mkdir()
                    labeled.to_deepmd_hdf5("initial/mixed.h5#/system")
                    with h5py.File("initial/mixed.h5", "r+") as h5:
                        system = h5["system"]
                        system["type.raw"][:] = 0
                        system["type_map.raw"][:] = np.array(type_map, dtype="S")
                        system["set.000/real_atom_types.npy"] = [[1, 0]]
                fp_path = Path("iter.000000/02.fp/data.000")
                labeled.to_deepmd_npy(fp_path)
                jdata = {
                    "numb_models": 1,
                    "init_data_prefix": "initial",
                    "init_data_sys": [initial],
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
                    for path in training["systems"]:
                        filename, group = path.split("#")
                        with h5py.File(task / filename, "r") as h5:
                            # Older readers infer the map length from zero placeholders.
                            self.assertEqual(
                                h5[group]["type_map.raw"].asstr()[:].tolist(), type_map
                            )
                            np.testing.assert_array_equal(
                                h5[group]["set.000/real_atom_types.npy"][:], [[1, 0]]
                            )
                    fp_format = "deepmd/hdf5"
                else:
                    real_types = np.load(
                        task / fp_system / "set.000/real_atom_types.npy"
                    )
                    np.testing.assert_array_equal(real_types, [[1, 0]])
                    fp_format = "deepmd/npy"
                staged = dpdata.LabeledSystem(str(task / fp_system), fmt=fp_format)
                if not one_h5:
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
