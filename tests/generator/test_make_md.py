import copy
import glob
import json
import os
import re
import shutil
import sys
import unittest
from unittest.mock import patch

import dpdata
import numpy as np

from dpgen.generator.run import (
    _read_model_devi_file,
    parse_cur_job_sys_revmat,
    revise_lmp_input_pair_coeff,
)

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
__package__ = "generator"
import tempfile

from .comp_sys import test_atom_names, test_atom_types, test_cell, test_coord
from .context import (
    find_only_one_key,
    machine_file,
    machine_file_v1,
    make_model_devi,
    my_file_cmp,
    param_amber_file,
    param_file,
    param_pimd_file,
    parse_cur_job,
    parse_cur_job_revmat,
    revise_by_keys,
    revise_lmp_input_dump,
    revise_lmp_input_model,
    revise_lmp_input_plm,
    run_model_devi,
)


def _make_fake_models(idx, numb_models):
    train_dir = os.path.join("iter.%06d" % idx, "00.train")  # noqa: UP031
    os.makedirs(train_dir, exist_ok=True)
    pwd = os.getcwd()
    os.chdir(train_dir)
    for ii in range(numb_models):
        os.makedirs("%03d" % ii, exist_ok=True)  # noqa: UP031
        with open(os.path.join("%03d" % ii, "forzen_model.pb"), "w") as fp:  # noqa: UP031
            fp.write(str(ii))
        if not os.path.isfile("graph.%03d.pb" % ii):  # noqa: UP031
            os.symlink(
                os.path.join("%03d" % ii, "forzen_model.pb"),  # noqa: UP031
                "graph.%03d.pb" % ii,  # noqa: UP031  # noqa: UP031
            )
    os.chdir(pwd)


def _check_confs(testCase, idx, jdata):
    md_dir = os.path.join("iter.%06d" % idx, "01.model_devi")  # noqa: UP031
    tasks = glob.glob(os.path.join(md_dir, "task.*"))
    tasks.sort()
    cur_job = jdata["model_devi_jobs"][idx]
    sys_idx = cur_job["sys_idx"]
    sys_configs = jdata["sys_configs"]
    poscars = []
    for ii in sys_idx:
        sys_poscars = []
        for ss in sys_configs[ii]:
            tmp_poscars = sorted(glob.glob(ss))
            sys_poscars += tmp_poscars
        poscars.append(sys_poscars)
    for ii in tasks:
        conf_file = os.path.join(ii, "conf.lmp")
        l_conf_file = os.path.basename(os.readlink(conf_file))
        poscar_file = poscars[int(l_conf_file.split(".")[0])][
            int(l_conf_file.split(".")[1])
        ]
        sys_0 = dpdata.System(conf_file, type_map=jdata["type_map"])
        sys_1 = dpdata.System(poscar_file, type_map=jdata["type_map"])
        test_atom_names(testCase, sys_0, sys_1)
        test_atom_types(testCase, sys_0, sys_1)
        test_cell(testCase, sys_0, sys_1)
        test_coord(testCase, sys_0, sys_1)


def _check_pb(testCase, idx):
    md_dir = os.path.join("iter.%06d" % idx, "01.model_devi")  # noqa: UP031
    tr_dir = os.path.join("iter.%06d" % idx, "00.train")  # noqa: UP031
    md_pb = glob.glob(os.path.join(md_dir, "grapb*pb"))
    tr_pb = glob.glob(os.path.join(tr_dir, "grapb*pb"))
    md_pb.sort()
    tr_pb.sort()
    for ii, jj in zip(md_pb, tr_pb, strict=True):
        my_file_cmp(testCase, ii, jj)


def _check_traj_dir(testCase, idx):
    md_dir = os.path.join("iter.%06d" % idx, "01.model_devi")  # noqa: UP031
    tasks = glob.glob(os.path.join(md_dir, "task.*"))
    tasks.sort()
    for ii in tasks:
        testCase.assertTrue(os.path.isdir(os.path.join(ii, "traj")))


def _get_lammps_pt(lmp_input):
    with open(lmp_input) as fp:
        for ii in fp:
            if "variable" in ii and "TEMP" in ii and "TEMP_NBEADS" not in ii:
                lt = float(ii.split()[3])
            if "variable" in ii and "PRES" in ii:
                lp = float(ii.split()[3])
    return lt, lp


def _check_pt(testCase, idx, jdata):
    md_dir = os.path.join("iter.%06d" % idx, "01.model_devi")  # noqa: UP031
    tasks = glob.glob(os.path.join(md_dir, "task.*"))
    tasks.sort()
    cur_job = jdata["model_devi_jobs"][idx]
    ensemble, nsteps, trj_freq, temps, press, pka_e, dt, nbeads = parse_cur_job(cur_job)
    testCase.assertTrue(ensemble, "npt")
    # get poscars
    sys_idx = cur_job["sys_idx"]
    sys_configs = jdata["sys_configs"]
    poscars = []
    for ii in sys_idx:
        sys_poscars = []
        for ss in sys_configs[ii]:
            tmp_poscars = glob.glob(ss)
            sys_poscars += tmp_poscars
        sys_poscars.sort()
        poscars.append(sys_poscars)
    for sidx, ii in enumerate(poscars):
        count = 0
        for ss in ii:
            for tt in temps:
                for pp in press:
                    task_dir = os.path.join(md_dir, "task.%03d.%06d" % (sidx, count))  # noqa: UP031
                    lt, lp = _get_lammps_pt(os.path.join(task_dir, "input.lammps"))
                    testCase.assertAlmostEqual(lt, tt)
                    testCase.assertAlmostEqual(lp, pp)
                    count += 1


class TestMakeModelDevi(unittest.TestCase):
    def tearDown(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        if os.path.isdir("test_model_devi_pimd"):
            shutil.rmtree("test_model_devi_pimd")

    def test_make_model_devi(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_file) as fp:
            jdata = json.load(fp)
        with open(machine_file) as fp:
            mdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        _check_confs(self, 0, jdata)
        _check_traj_dir(self, 0)
        _check_pt(self, 0, jdata)
        # shutil.rmtree('iter.000000')

    def test_make_model_devi_default_pt2_atom_map(self):
        test_dir = os.path.dirname(__file__)
        with open(os.path.join(test_dir, param_file)) as fp:
            jdata = json.load(fp)
        with open(os.path.join(test_dir, machine_file)) as fp:
            mdata = json.load(fp)
        jdata["train_backend"] = "pytorch-exportable"
        jdata["sys_configs_prefix"] = test_dir
        jdata["sys_configs"] = [
            ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000001/POSCAR"]
        ]
        jdata["model_devi_jobs"][0]["sys_idx"] = [0]
        jdata["model_devi_jobs"][0]["temps"] = [50]
        jdata["model_devi_jobs"][0]["press"] = [1.0]
        jdata.pop("model_format", None)

        train_dir = os.path.join("iter.000000", "00.train")
        os.makedirs(train_dir, exist_ok=True)
        for model_index in range(jdata["numb_models"]):
            with open(
                os.path.join(train_dir, f"graph.{model_index:03d}.pt2"), "w"
            ) as fp:
                fp.write("model")

        def copy_link(source, target):
            if not os.path.isabs(source):
                source = os.path.join(os.path.dirname(target), source)
            shutil.copyfile(os.path.normpath(source), target)

        with patch("dpgen.generator.run.os.symlink", side_effect=copy_link):
            make_model_devi(0, jdata, mdata)

        task = sorted(glob.glob("iter.000000/01.model_devi/task.*"))[0]
        with open(os.path.join(task, "input.lammps")) as fp:
            lammps_input = fp.read()
        self.assertEqual(lammps_input.count("atom_modify        map yes"), 1)
        self.assertLess(
            lammps_input.index("atom_modify        map yes"),
            lammps_input.index("read_data"),
        )
        self.assertIn("pair_coeff      * * Mg Al\n", lammps_input)

    def test_make_model_devi_pimd(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_pimd_file) as fp:
            jdata = json.load(fp)
        with open(machine_file) as fp:
            mdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        _check_confs(self, 0, jdata)
        _check_traj_dir(self, 0)
        _check_pt(self, 0, jdata)

    def test_make_model_devi_nopbc_npt(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_file) as fp:
            jdata = json.load(fp)
            jdata["model_devi_nopbc"] = True
        with open(machine_file) as fp:
            mdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        cwd = os.getcwd()
        with self.assertRaises(RuntimeError):
            make_model_devi(0, jdata, mdata)
        os.chdir(cwd)

    def test_make_model_devi_nopbc_nvt(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_file) as fp:
            jdata = json.load(fp)
            jdata["model_devi_nopbc"] = True
            jdata["model_devi_jobs"][0]["ensemble"] = "nvt"
        with open(machine_file) as fp:
            mdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        # _check_confs(self, 0, jdata)
        _check_traj_dir(self, 0)
        _check_pt(self, 0, jdata)
        # shutil.rmtree('iter.000000')

    def test_run_model_devi(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_file) as fp:
            jdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, {})
        with tempfile.TemporaryDirectory() as remote_root:
            run_model_devi(
                0,
                jdata,
                {
                    "api_version": "1.0",
                    "model_devi_command": (
                        "test -f input.lammps"
                        "&& touch model_devi.out log.lammps traj/0.lammpstrj"
                        "&& echo lmp"
                    ),
                    "model_devi_machine": {
                        "batch_type": "shell",
                        "local_root": "./",
                        "remote_root": remote_root,
                        "context_type": "local",
                    },
                    "model_devi_resources": {
                        "group_size": 1,
                    },
                    "model_devi_group_size": 1,
                },
            )

    def test_run_model_devi_pimd(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_pimd_file) as fp:
            jdata = json.load(fp)
        with open(machine_file_v1) as fp:
            mdata = json.load(fp)
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        with tempfile.TemporaryDirectory() as remote_root:
            run_model_devi(
                0,
                jdata,
                {
                    "api_version": "1.0",
                    "model_devi_command": (
                        "touch model_devi1.out model_devi2.out model_devi3.out model_devi4.out log.lammps.0 log.lammps.1 log.lammps.2 log.lammps.3"
                        "&& echo lmp"
                    ),
                    "model_devi_machine": {
                        "batch_type": "shell",
                        "local_root": "./",
                        "remote_root": remote_root,
                        "context_type": "local",
                    },
                    "model_devi_group_size": 1,
                    "model_devi_resources": {
                        "group_size": 1,
                        "cpu_per_node": 4,
                    },
                },
            )

    def test_read_model_devi_file_pimd(self):
        path = "test_model_devi_pimd"
        if os.path.isdir(path):
            shutil.rmtree(path)
        os.makedirs(path, exist_ok=True)
        path = os.path.join(path, "iter.000000/01.model_devi/task.000.000000")
        os.makedirs(os.path.join(path, "traj"), exist_ok=True)
        for i in range(4):
            for j in range(0, 5, 2):
                with open(os.path.join(path, f"traj/{j}.lammpstrj{i + 1}"), "a") as fp:
                    fp.write(f"{i} {j}\n")
        model_devi_array = np.zeros([3, 7])
        model_devi_array[:, 0] = np.array([0, 2, 4])
        model_devi_total_array = np.zeros([12, 7])
        total_steps = np.array([0, 2, 4, 5, 7, 9, 10, 12, 14, 15, 17, 19])
        model_devi_total_array[:, 0] = total_steps
        for i in range(4):
            model_devi_array[:, 4] = 0.1 * (i + 1) * np.arange(1, 4)
            model_devi_total_array[i * 3 : (i + 1) * 3, 4] = model_devi_array[:, 4]
            np.savetxt(
                os.path.join(path, f"model_devi{i + 1}.out"),
                model_devi_array,
                fmt="%.12e",
            )
        # The relative-force normalization output is not a PIMD bead file.
        # It must not be matched by the bead-file discovery regex.
        with open(os.path.join(path, "model_devi_avgf.out"), "w") as fp:
            fp.write("this file is intentionally not numeric\n")
        _read_model_devi_file(path)
        model_devi_out = np.loadtxt(os.path.join(path, "model_devi.out"))
        traj_files = glob.glob(os.path.join(path, "traj/*.lammpstrj"))
        traj_files = sorted(
            traj_files, key=lambda x: int(re.search(r"(\d+).lammpstrj", x).group(1))
        )
        for idx, traj in enumerate(traj_files):
            traj_content = np.loadtxt(traj)
            ibead = idx // 3
            istep = (idx % 3) * 2
            np.testing.assert_array_almost_equal(traj_content, np.array([ibead, istep]))
        np.testing.assert_array_almost_equal(model_devi_out, model_devi_total_array)
        for istep in total_steps:
            self.assertTrue(
                os.path.isfile(os.path.join(path, f"traj/{istep}.lammpstrj"))
            )

    def test_read_model_devi_file_ignores_auxiliary_outputs(self):
        """Standard MD ignores model_devi_avgf.out and non-bead numeric-prefix files."""
        with tempfile.TemporaryDirectory() as path:
            expected = np.array(
                [
                    [0, 0.01, 0, 0, 0.02, 0, 0],
                    [10, 0.03, 0, 0, 0.04, 0, 0],
                ]
            )
            np.savetxt(os.path.join(path, "model_devi.out"), expected, fmt="%.12e")
            for aux in ("model_devi_avgf.out", "model_devi1_backup.out"):
                with open(os.path.join(path, aux), "w") as fp:
                    fp.write("this file is intentionally not numeric\n")
            actual = _read_model_devi_file(path)
            np.testing.assert_array_almost_equal(actual, expected)

    def test_read_model_devi_file_missing(self):
        with tempfile.TemporaryDirectory() as path:
            with self.assertRaisesRegex(
                FileNotFoundError, "No model deviation output found"
            ):
                _read_model_devi_file(path)

    def test_read_model_devi_file_keeps_last_row_per_timestep(self):
        """Intermediate model evaluations must not select stale structures."""
        with tempfile.TemporaryDirectory() as task_path:
            model_devi = np.array(
                [
                    [0, 0.01, 0, 0, 0.02, 0, 0],
                    [10, 0.03, 0, 0, 0.04, 0, 0],
                    [10, 0.05, 0, 0, 0.06, 0, 0],
                    [20, 0.07, 0, 0, 0.08, 0, 0],
                    [20, 0.09, 0, 0, 0.10, 0, 0],
                    [20, 0.11, 0, 0, 0.12, 0, 0],
                ]
            )
            np.savetxt(os.path.join(task_path, "model_devi.out"), model_devi)

            result = _read_model_devi_file(task_path)

        np.testing.assert_array_equal(result, model_devi[[0, 2, 5]])


class TestMakeModelDeviRevMat(unittest.TestCase):
    def tearDown(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")

    def test_make_model_devi(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        jdata = {
            "type_map": ["Mg", "Al"],
            "mass_map": [24, 27],
            "init_data_prefix": "data",
            "init_data_sys": ["deepmd"],
            "init_batch_size": [16],
            "sys_configs_prefix": os.getcwd(),
            "sys_configs": [
                ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000001/POSCAR"],
                ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000000/POSCAR"],
            ],
            "numb_models": 4,
            "shuffle_poscar": False,
            "model_devi_f_trust_lo": 0.050,
            "model_devi_f_trust_hi": 0.150,
            "model_devi_plumed": True,
            "model_devi_jobs": [
                {
                    "sys_idx": [0, 1],
                    "traj_freq": 10,
                    "template": {"lmp": "lmp/input.lammps", "plm": "lmp/input.plumed"},
                    "rev_mat": {
                        "lmp": {"V_NSTEPS": [1000], "V_TEMP": [50, 100]},
                        "plm": {"V_DIST0": [3, 4]},
                    },
                    "sys_rev_mat": {
                        "0": {"lmp": {"V_PRES": [1, 10]}, "plm": {"V_DIST1": [5, 6]}},
                        "1": {
                            "lmp": {"V_PRES": [1, 5, 10]},
                            "plm": {"V_DIST1": [5, 6, 7]},
                        },
                    },
                }
            ],
        }
        mdata = {"deepmd_version": "1"}
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        _check_confs(self, 0, jdata)
        _check_traj_dir(self, 0)
        # check the first task
        md_dir = os.path.join("iter.%06d" % 0, "01.model_devi")  # noqa: UP031
        tasks = glob.glob(os.path.join(md_dir, "task.*"))
        tasks.sort()
        # each system contains 2 frames
        self.assertEqual(
            len(tasks),
            (
                len(jdata["model_devi_jobs"][0]["rev_mat"]["lmp"]["V_NSTEPS"])
                * len(jdata["model_devi_jobs"][0]["rev_mat"]["lmp"]["V_TEMP"])
                * len(jdata["model_devi_jobs"][0]["rev_mat"]["plm"]["V_DIST0"])
                * (
                    len(
                        jdata["model_devi_jobs"][0]["sys_rev_mat"]["0"]["lmp"]["V_PRES"]
                    )
                    * len(
                        jdata["model_devi_jobs"][0]["sys_rev_mat"]["0"]["plm"][
                            "V_DIST1"
                        ]
                    )
                    + len(
                        jdata["model_devi_jobs"][0]["sys_rev_mat"]["1"]["lmp"]["V_PRES"]
                    )
                    * len(
                        jdata["model_devi_jobs"][0]["sys_rev_mat"]["1"]["plm"][
                            "V_DIST1"
                        ]
                    )
                )
                * 2
            ),
        )

        cur_job = jdata["model_devi_jobs"][0]
        rev_keys = ["V_NSTEPS", "V_TEMP", "V_PRES", "V_DIST0", "V_DIST1"]
        rev_matrix = []
        # 2 systems with each 2 frames
        for i0 in cur_job["rev_mat"]["lmp"]["V_NSTEPS"]:
            for i1 in cur_job["rev_mat"]["lmp"]["V_TEMP"]:
                for i3 in cur_job["rev_mat"]["plm"]["V_DIST0"]:
                    for i2 in cur_job["sys_rev_mat"]["0"]["lmp"]["V_PRES"]:
                        for i4 in cur_job["sys_rev_mat"]["0"]["plm"]["V_DIST1"]:
                            rev_matrix.append([i0, i1, i2, i3, i4])
        for i0 in cur_job["rev_mat"]["lmp"]["V_NSTEPS"]:
            for i1 in cur_job["rev_mat"]["lmp"]["V_TEMP"]:
                for i3 in cur_job["rev_mat"]["plm"]["V_DIST0"]:
                    for i2 in cur_job["sys_rev_mat"]["0"]["lmp"]["V_PRES"]:
                        for i4 in cur_job["sys_rev_mat"]["0"]["plm"]["V_DIST1"]:
                            rev_matrix.append([i0, i1, i2, i3, i4])
        for i0 in cur_job["rev_mat"]["lmp"]["V_NSTEPS"]:
            for i1 in cur_job["rev_mat"]["lmp"]["V_TEMP"]:
                for i3 in cur_job["rev_mat"]["plm"]["V_DIST0"]:
                    for i2 in cur_job["sys_rev_mat"]["1"]["lmp"]["V_PRES"]:
                        for i4 in cur_job["sys_rev_mat"]["1"]["plm"]["V_DIST1"]:
                            rev_matrix.append([i0, i1, i2, i3, i4])
        for i0 in cur_job["rev_mat"]["lmp"]["V_NSTEPS"]:
            for i1 in cur_job["rev_mat"]["lmp"]["V_TEMP"]:
                for i3 in cur_job["rev_mat"]["plm"]["V_DIST0"]:
                    for i2 in cur_job["sys_rev_mat"]["1"]["lmp"]["V_PRES"]:
                        for i4 in cur_job["sys_rev_mat"]["1"]["plm"]["V_DIST1"]:
                            rev_matrix.append([i0, i1, i2, i3, i4])
        numb_rev = len(rev_matrix)
        for ii in range(len(tasks)):
            with open(os.path.join(tasks[ii], "job.json")) as fp:
                rev_values = rev_matrix[ii % numb_rev]
                job_recd = json.load(fp)
                for kk in job_recd.keys():
                    kidx = rev_keys.index(kk)
                    self.assertEqual(rev_values[kidx], job_recd[kk])

        cwd_ = os.getcwd()
        os.chdir(tasks[0])
        with open("input.lammps") as fp:
            lines = fp.readlines()
            for ii in lines:
                if "variable" in ii and "TEMP" in ii:
                    self.assertEqual("variable TEMP equal 50", " ".join(ii.split()))
                if "variable" in ii and "PRES" in ii:
                    self.assertEqual("variable PRES equal 1", " ".join(ii.split()))
                if "variable" in ii and "NSTEPS" in ii:
                    self.assertEqual("variable NSTEPS equal 1000", " ".join(ii.split()))
        with open("input.plumed") as fp:
            lines = fp.readlines()
            for ii in lines:
                if "RESTRAINT" in ii:
                    self.assertEqual(
                        "RESTRAINT ARG=d1,d2 AT=3,5 KAPPA=150.0,150.0 LABEL=restraint",
                        " ".join(ii.split()),
                    )
        os.chdir(cwd_)

    def test_make_model_devi_null(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        jdata = {
            "type_map": ["Mg", "Al"],
            "mass_map": [24, 27],
            "init_data_prefix": "data",
            "init_data_sys": ["deepmd"],
            "init_batch_size": [16],
            "sys_configs_prefix": os.getcwd(),
            "sys_configs": [
                ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000001/POSCAR"],
                ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000000/POSCAR"],
            ],
            "numb_models": 4,
            "shuffle_poscar": False,
            "model_devi_f_trust_lo": 0.050,
            "model_devi_f_trust_hi": 0.150,
            "model_devi_plumed": True,
            "model_devi_jobs": [
                {
                    "sys_idx": [0, 1],
                    "traj_freq": 10,
                    "template": {"lmp": "lmp/input.lammps", "plm": "lmp/input.plumed"},
                }
            ],
        }
        mdata = {"deepmd_version": "1"}
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        _check_confs(self, 0, jdata)
        _check_traj_dir(self, 0)
        # check the first task
        md_dir = os.path.join("iter.%06d" % 0, "01.model_devi")  # noqa: UP031
        tasks = glob.glob(os.path.join(md_dir, "task.*"))
        # 4 accounts for 2 systems each with 2 frames
        self.assertEqual(len(tasks), (4))
        tasks.sort()
        cwd_ = os.getcwd()
        os.chdir(tasks[0])
        with open("input.lammps") as fp:
            lines = fp.readlines()
            for ii in lines:
                if "variable" in ii and "TEMP" in ii:
                    self.assertEqual("variable TEMP equal V_TEMP", " ".join(ii.split()))
                if "variable" in ii and "PRES" in ii:
                    self.assertEqual("variable PRES equal V_PRES", " ".join(ii.split()))
                if "variable" in ii and "NSTEPS" in ii:
                    self.assertEqual(
                        "variable NSTEPS equal V_NSTEPS", " ".join(ii.split())
                    )
        with open("input.plumed") as fp:
            lines = fp.readlines()
            for ii in lines:
                if "RESTRAINT" in ii:
                    self.assertEqual(
                        "RESTRAINT ARG=d1,d2 AT=V_DIST0,V_DIST1 KAPPA=150.0,150.0 LABEL=restraint",
                        " ".join(ii.split()),
                    )
        os.chdir(cwd_)

    def test_default_pt2_template_with_atom_map(self):
        test_dir = os.path.dirname(__file__)
        with open(os.path.join(test_dir, "lmp", "input.lammps")) as fp:
            template = fp.read()
        template = template.replace(
            "read_data       conf.lmp",
            "atom_modify     map yes\nread_data       conf.lmp",
        )
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".lammps", dir=".", delete=False
        ) as fp:
            fp.write(template)
            template_path = os.path.abspath(fp.name)
        self.addCleanup(os.remove, template_path)

        jdata = {
            "type_map": ["Mg", "Al"],
            "mass_map": [24, 27],
            "init_data_prefix": "data",
            "init_data_sys": ["deepmd"],
            "init_batch_size": [16],
            "sys_configs_prefix": test_dir,
            "sys_configs": [
                ["data/al.fcc.02x02x02/01.scale_pert/sys-0032/scale*/000001/POSCAR"]
            ],
            "numb_models": 1,
            "shuffle_poscar": False,
            "model_devi_f_trust_lo": 0.050,
            "model_devi_f_trust_hi": 0.150,
            "train_backend": "pytorch-exportable",
            "model_devi_jobs": [
                {
                    "sys_idx": [0],
                    "traj_freq": 10,
                    "template": {"lmp": template_path},
                }
            ],
        }
        train_path = os.path.join("iter.000000", "00.train")
        os.makedirs(train_path, exist_ok=True)
        with open(os.path.join(train_path, "graph.000.pt2"), "w") as fp:
            fp.write("model")

        def copy_link(source, target):
            if not os.path.isabs(source):
                source = os.path.join(os.path.dirname(target), source)
            shutil.copyfile(os.path.normpath(source), target)

        with patch("dpgen.generator.run.os.symlink", side_effect=copy_link):
            make_model_devi(0, jdata, {"deepmd_version": "3.2"})
        task = sorted(glob.glob("iter.000000/01.model_devi/task.*"))[0]
        with open(os.path.join(task, "input.lammps")) as fp:
            lines = fp.readlines()
        atom_map_index = next(
            index for index, line in enumerate(lines) if "atom_modify" in line
        )
        read_data_index = next(
            index for index, line in enumerate(lines) if "read_data" in line
        )
        self.assertLess(atom_map_index, read_data_index)


class TestParseCurJobRevMat(unittest.TestCase):
    def setUp(self):
        self.cur_job = {
            "sys_idx": [0, 1],
            "template": {"lmp": "lmp/input.lammps", "plm": "lmp/input.plumed"},
            "rev_mat": {
                "lmp": {"V_NSTEPS": [1000], "V_TEMP": [50, 100], "V_PRES": [1, 10]},
                "plm": {"V_DIST0": [3, 4], "V_DIST1": [5, 6]},
            },
        }
        self.ref_matrix = []
        for i0 in self.cur_job["rev_mat"]["lmp"]["V_NSTEPS"]:
            for i1 in self.cur_job["rev_mat"]["lmp"]["V_TEMP"]:
                for i2 in self.cur_job["rev_mat"]["lmp"]["V_PRES"]:
                    for i3 in self.cur_job["rev_mat"]["plm"]["V_DIST0"]:
                        for i4 in self.cur_job["rev_mat"]["plm"]["V_DIST1"]:
                            self.ref_matrix.append([i0, i1, i2, i3, i4])
        self.ref_keys = ["V_NSTEPS", "V_TEMP", "V_PRES", "V_DIST0", "V_DIST1"]
        self.ref_nlmp = 3

    def test_parse_cur_job(self):
        rk, rm, nl = parse_cur_job_revmat(self.cur_job, use_plm=True)
        self.assertEqual(rk, self.ref_keys)
        self.assertEqual(nl, self.ref_nlmp)
        self.assertEqual(rm, self.ref_matrix)


class TestParseCurJobSysRevMat(unittest.TestCase):
    def setUp(self):
        self.cur_job = {
            "sys_idx": [0, 1],
            "template": {"lmp": "lmp/input.lammps", "plm": "lmp/input.plumed"},
            "rev_mat": {
                "lmp": {"V_NSTEPS": [1000], "V_TEMP": [50, 100]},
                "plm": {"V_DIST0": [3, 4]},
            },
            "sys_rev_mat": {
                "0": {"lmp": {"V_PRES": [1, 10]}, "plm": {"V_DIST1": [5, 6]}},
                "1": {"lmp": {"V_PRES": [1, 10, 20]}, "plm": {"V_DIST1": [5, 6, 7]}},
            },
        }
        self.sys_ref_matrix = [[], []]
        for i0 in self.cur_job["sys_rev_mat"]["0"]["lmp"]["V_PRES"]:
            for i1 in self.cur_job["sys_rev_mat"]["0"]["plm"]["V_DIST1"]:
                self.sys_ref_matrix[0].append([i0, i1])
        for i0 in self.cur_job["sys_rev_mat"]["1"]["lmp"]["V_PRES"]:
            for i1 in self.cur_job["sys_rev_mat"]["1"]["plm"]["V_DIST1"]:
                self.sys_ref_matrix[1].append([i0, i1])
        self.sys_ref_keys = ["V_PRES", "V_DIST1"]
        self.sys_ref_nlmp_0 = 1
        self.sys_ref_nlmp_1 = 1

    def test_parse_cur_job(self):
        rk0, rm0, nl0 = parse_cur_job_sys_revmat(self.cur_job, 0, use_plm=True)
        rk1, rm1, nl1 = parse_cur_job_sys_revmat(self.cur_job, 1, use_plm=True)
        self.assertEqual(rk0, self.sys_ref_keys)
        self.assertEqual(nl0, self.sys_ref_nlmp_0)
        self.assertEqual(rm0, self.sys_ref_matrix[0])
        self.assertEqual(rk1, self.sys_ref_keys)
        self.assertEqual(nl1, self.sys_ref_nlmp_1)
        self.assertEqual(rm1, self.sys_ref_matrix[1])


class MakeModelDeviByReviseMatrix(unittest.TestCase):
    def test_revise_lmp_input_pair_coeff_adds_type_map(self):
        jdata = {"type_map": ["C", "Cl", "H", "O"]}
        cases = (
            ("pair_coeff\n", "pair_coeff      * * C Cl H O\n"),
            ("pair_coeff * *\n", "pair_coeff      * * C Cl H O\n"),
            (
                "pair_coeff * * deepmd\n",
                "pair_coeff      * * deepmd C Cl H O\n",
            ),
        )

        for pair_coeff, expected in cases:
            with self.subTest(pair_coeff=pair_coeff):
                lines = ["pair_style deepmd graph.pb\n", pair_coeff]
                result = revise_lmp_input_pair_coeff(lines, jdata)
                self.assertEqual(result[1], expected)

    def test_revise_lmp_input_pair_coeff_preserves_explicit_mapping(self):
        jdata = {"type_map": ["C", "Cl", "H", "O"]}
        cases = (
            "pair_coeff * * H O\n",
            "pair_coeff * * deepmd H O\n",
        )

        for pair_coeff in cases:
            with self.subTest(pair_coeff=pair_coeff):
                lines = ["pair_style deepmd graph.pb\n", pair_coeff]
                result = revise_lmp_input_pair_coeff(lines, jdata)
                self.assertEqual(result[1], pair_coeff)

    def test_revise_lmp_input_pair_coeff_selects_deepmd_in_hybrid(self):
        jdata = {"type_map": ["C", "Cl", "H", "O"]}
        lines = [
            "pair_style hybrid/overlay deepmd graph.pb zero 10.0\n",
            "pair_coeff * * zero 10.0\n",
            "pair_coeff * * deepmd\n",
        ]

        result = revise_lmp_input_pair_coeff(lines, jdata)

        self.assertEqual(result[1], "pair_coeff * * zero 10.0\n")
        self.assertEqual(result[2], "pair_coeff      * * deepmd C Cl H O\n")

    def test_revise_lmp_input_pair_coeff_ignores_other_pair_styles(self):
        """Only the DeepMD stage receives the configured element mapping."""
        jdata = {"type_map": ["C", "Cl", "H", "O"]}
        prefix = [
            "pair_style soft 1.0\n",
            "pair_coeff * * 10.0\n",
            "run 100\n",
        ]
        suffix = ["pair_style zero 10.0\n", "pair_coeff * *\n"]
        for coeff_lines in ([], ["pair_coeff * *\n"]):
            with self.subTest(coeff_lines=coeff_lines):
                lines = prefix + ["pair_style deepmd graph.pb\n"] + coeff_lines + suffix
                expected = (
                    prefix
                    + [
                        "pair_style deepmd graph.pb\n",
                        "pair_coeff      * * C Cl H O\n",
                    ]
                    + suffix
                )

                result = revise_lmp_input_pair_coeff(lines, jdata)
                self.assertEqual(result, expected)
                self.assertEqual(revise_lmp_input_pair_coeff(result, jdata), expected)

    def test_revise_lmp_input_pair_coeff_d3_stays_in_deepmd_stage(self):
        """D3 coefficients from other stages neither suppress nor receive edits."""
        jdata = {
            "type_map": ["C", "Cl", "H", "O"],
            "lmp_d3": {"enable": True},
        }
        other_stage = [
            "pair_style hybrid/overlay zero 10.0 dispersion/d3 zero pbe 10 10\n",
            "pair_coeff * * zero\n",
            "pair_coeff * * dispersion/d3 H O C Cl\n",
            "run 100\n",
        ]
        deepmd_style = (
            "pair_style hybrid/overlay deepmd graph.pt2 dispersion/d3 zero pbe 10 10\n"
        )
        # Exercise insertion as well as updates, including the index shift when
        # an existing D3 coefficient follows a newly inserted DeepMD coefficient.
        for coeff_lines in (
            [],
            ["pair_coeff * *\n"],
            ["pair_coeff * * dispersion/d3\n"],
            ["pair_coeff * * deepmd\n", "pair_coeff * * dispersion/d3\n"],
        ):
            with self.subTest(coeff_lines=coeff_lines):
                lines = other_stage + [deepmd_style] + coeff_lines + other_stage
                expected = (
                    other_stage
                    + [
                        deepmd_style,
                        "pair_coeff      * * deepmd C Cl H O\n",
                        "pair_coeff      * * dispersion/d3 C Cl H O\n",
                    ]
                    + other_stage
                )

                result = revise_lmp_input_pair_coeff(lines, jdata)
                self.assertEqual(result, expected)
                self.assertEqual(revise_lmp_input_pair_coeff(result, jdata), expected)

    def test_revise_lmp_input_pair_coeff_d3_is_idempotent(self):
        jdata = {
            "type_map": ["C", "Cl", "H", "O"],
            "lmp_d3": {"enable": True},
        }
        lines = ["pair_style deepmd graph.pb\n", "pair_coeff * *\n"]

        result = revise_lmp_input_pair_coeff(lines, jdata)
        result = revise_lmp_input_pair_coeff(result, jdata)

        self.assertEqual(result.count("pair_coeff      * * deepmd C Cl H O\n"), 1)
        self.assertEqual(
            result.count("pair_coeff      * * dispersion/d3 C Cl H O\n"), 1
        )

    def test_find_only_one_key_1(self):
        lines = ["aaa bbb ccc\n", "bbb ccc\n", "ccc bbb ccc\n"]
        idx = find_only_one_key(lines, ["bbb", "ccc"])
        self.assertEqual(idx, 1)

    def test_find_only_one_key_0(self):
        lines = ["aaa bbb\n", "bbb aaa\n", "ccc ddd\n"]
        with self.assertRaises(RuntimeError):
            idx = find_only_one_key(lines, ["ccc", "eee"])

    def test_find_only_one_key_2(self):
        lines = ["aaa bbb\n", "bbb ccc\n", "bbb ccc\n", "fff eee\n"]
        with self.assertRaises(RuntimeError):
            idx = find_only_one_key(lines, ["bbb", "ccc"])

    def test_revise_lmp_input_model_0(self):
        lines = ["foo\n", "pair_style deepmd  aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)
        lines = revise_lmp_input_model(lines, ["model0", "model1"], 10, "0.1")
        for ii in [0, 2, 3]:
            self.assertEqual(lines[ii], ref_lines[ii])
        tmp = " ".join(lines[1].split())
        self.assertEqual(tmp, "pair_style deepmd model0 model1 10 model_devi.out")

    def test_revise_lmp_input_model_1(self):
        lines = ["foo\n", "pair_style deepmd aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)
        lines = revise_lmp_input_model(lines, ["model0", "model1"], 10, "1")
        for ii in [0, 2, 3]:
            self.assertEqual(lines[ii], ref_lines[ii])
        tmp = " ".join(lines[1].split())
        self.assertEqual(
            tmp, "pair_style deepmd model0 model1 out_freq 10 out_file model_devi.out"
        )

    def test_revise_lmp_input_dump(self):
        lines = ["foo\n", "dump dpgen_dump ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)
        lines = revise_lmp_input_dump(lines, 10)
        for ii in [0, 2, 3]:
            self.assertEqual(lines[ii], ref_lines[ii])
        tmp = " ".join(lines[1].split())
        self.assertEqual(
            tmp, "dump dpgen_dump all custom 10 traj/*.lammpstrj id type x y z"
        )

    def test_revise_lmp_input_plm(self):
        lines = ["foo\n", "fix dpgen_plm ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)
        lines = revise_lmp_input_plm(lines, "input.plumed")
        for ii in [0, 2, 3]:
            self.assertEqual(lines[ii], ref_lines[ii])
        tmp = " ".join(lines[1].split())
        self.assertEqual(
            tmp,
            "fix dpgen_plm all plumed plumedfile input.plumed outfile output.plumed",
        )

    def test_revise_by_key(self):
        lines = ["foo\n", "aaa\n", "bar\n", "bbb\n", "\n"]
        ref_lines = copy.deepcopy(lines)
        lines = revise_by_keys(lines, ["aaa", "bbb"], ["ccc", "ddd"])
        for ii in [0, 2, 4]:
            self.assertEqual(lines[ii], ref_lines[ii])
        tmp = " ".join(lines[1].split())
        self.assertEqual(tmp, "ccc")
        tmp = " ".join(lines[3].split())
        self.assertEqual(tmp, "ddd")

    def test_revise_lmp_input_model_with_relative_params_v1(self):
        """Test that revise_lmp_input_model properly handles use_relative and epsilon for DeepMD v1+."""
        lines = ["foo\n", "pair_style deepmd aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)

        # Create jdata with relative parameters
        jdata = {
            "use_relative": True,
            "epsilon": 1.5,
            "use_relative_v": True,
            "epsilon_v": 2.0,
        }

        lines_result = revise_lmp_input_model(
            lines, ["model0", "model1"], 10, "1", jdata=jdata
        )

        # Check that other lines remain unchanged
        for ii in [0, 2, 3]:
            self.assertEqual(lines_result[ii], ref_lines[ii])

        # The pair_style line should include relative keywords
        tmp = " ".join(lines_result[1].split())
        expected = "pair_style deepmd model0 model1 out_freq 10 out_file model_devi.out relative 1.5 relative_v 2.0"
        self.assertEqual(tmp, expected)

    def test_revise_lmp_input_model_with_partial_relative_params_v1(self):
        """Test with only use_relative enabled."""
        lines = ["foo\n", "pair_style deepmd aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)

        # Create jdata with only force relative parameters
        jdata = {"use_relative": True, "epsilon": 1.0}

        lines_result = revise_lmp_input_model(
            lines, ["model0", "model1"], 10, "1", jdata=jdata
        )

        # Check that other lines remain unchanged
        for ii in [0, 2, 3]:
            self.assertEqual(lines_result[ii], ref_lines[ii])

        # The pair_style line should include relative keyword for force only
        tmp = " ".join(lines_result[1].split())
        expected = "pair_style deepmd model0 model1 out_freq 10 out_file model_devi.out relative 1.0"
        self.assertEqual(tmp, expected)

    def test_revise_lmp_input_model_without_relative_params_v1(self):
        """Test behavior when no relative parameters are provided (should work as before)."""
        lines = ["foo\n", "pair_style deepmd aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)

        # No jdata provided
        lines_result = revise_lmp_input_model(lines, ["model0", "model1"], 10, "1")

        # Check that other lines remain unchanged
        for ii in [0, 2, 3]:
            self.assertEqual(lines_result[ii], ref_lines[ii])

        # The pair_style line should be the basic version
        tmp = " ".join(lines_result[1].split())
        expected = "pair_style deepmd model0 model1 out_freq 10 out_file model_devi.out"
        self.assertEqual(tmp, expected)

    def test_revise_lmp_input_model_with_relative_and_ele_temp(self):
        """Test that relative parameters work together with electron temperature."""
        lines = ["foo\n", "pair_style deepmd aaa ccc fff\n", "bar\n", "\n"]
        ref_lines = copy.deepcopy(lines)

        # Create jdata with relative parameters
        jdata = {"use_relative": True, "epsilon": 1.0}

        lines_result = revise_lmp_input_model(
            lines, ["model0", "model1"], 10, "1", use_ele_temp=1, jdata=jdata
        )

        # Check that other lines remain unchanged
        for ii in [0, 2, 3]:
            self.assertEqual(lines_result[ii], ref_lines[ii])

        # The pair_style line should include both relative and electron temperature
        tmp = " ".join(lines_result[1].split())
        expected = "pair_style deepmd model0 model1 out_freq 10 out_file model_devi.out relative 1.0 fparam ${ELE_TEMP}"
        self.assertEqual(tmp, expected)


class TestMakeMDAMBER(unittest.TestCase):
    def tearDown(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")

    def test_make_model_devi(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        with open(param_amber_file) as fp:
            jdata = json.load(fp)
        with open(machine_file) as fp:
            mdata = json.load(fp)
        # TODO: these should be normalized in the main program
        jdata["sys_configs_prefix"] = os.path.abspath(jdata["sys_configs_prefix"])
        jdata["disang_prefix"] = os.path.abspath(jdata["disang_prefix"])
        jdata["mdin_prefix"] = os.path.abspath(jdata["mdin_prefix"])
        jdata["parm7_prefix"] = os.path.abspath(jdata["mdin_prefix"])
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        self._check_input(0)

    def test_restart_from_iter(self):
        if os.path.isdir("iter.000000"):
            shutil.rmtree("iter.000000")
        if os.path.isdir("iter.000001"):
            shutil.rmtree("iter.000001")
        with open(param_amber_file) as fp:
            jdata = json.load(fp)
        with open(machine_file) as fp:
            mdata = json.load(fp)
        jdata["model_devi_jobs"].append(
            {
                "sys_idx": [0],
                "restart_from_iter": 0,
            }
        )
        jdata["sys_configs_prefix"] = os.path.abspath(jdata["sys_configs_prefix"])
        jdata["disang_prefix"] = os.path.abspath(jdata["disang_prefix"])
        jdata["mdin_prefix"] = os.path.abspath(jdata["mdin_prefix"])
        jdata["parm7_prefix"] = os.path.abspath(jdata["mdin_prefix"])
        _make_fake_models(0, jdata["numb_models"])
        make_model_devi(0, jdata, mdata)
        _check_pb(self, 0)
        self._check_input(0)
        restart_text = "This is the fake restart file to test `restart_from_iter`"
        with open(
            os.path.join(
                "iter.%06d" % 0,  # noqa: UP031
                "01.model_devi",
                "task.000.000000",
                "rc.rst7",
            ),
            "w",
        ) as fw:
            fw.write(restart_text)
        _make_fake_models(1, jdata["numb_models"])
        make_model_devi(1, jdata, mdata)
        _check_pb(self, 1)
        self._check_input(1)
        with open(
            os.path.join(
                "iter.%06d" % 1,  # noqa: UP031
                "01.model_devi",
                "task.000.000000",
                "init.rst7",
            )
        ) as f:
            assert f.read() == restart_text

    def _check_input(self, iter_idx: int):
        md_dir = os.path.join("iter.%06d" % iter_idx, "01.model_devi")  # noqa: UP031
        assert os.path.isfile(os.path.join(md_dir, "init0.mdin"))
        assert os.path.isfile(os.path.join(md_dir, "qmmm0.parm7"))
        tasks = glob.glob(os.path.join(md_dir, "task.*"))
        for tt in tasks:
            assert os.path.isfile(os.path.join(tt, "init.rst7"))
            assert os.path.isfile(os.path.join(tt, "TEMPLATE.disang"))


if __name__ == "__main__":
    unittest.main()
