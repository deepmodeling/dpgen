#!/usr/bin/env python3

import random
import re

import dpdata
import numpy as np
import scipy.constants as pc
from packaging.version import Version


def _sample_sphere():
    while True:
        vv = np.array([np.random.normal(), np.random.normal(), np.random.normal()])
        vn = np.linalg.norm(vv)
        if vn < 0.2:
            continue
        return vv / vn


def conditioning_variable_names(conditioning, location, item):
    """Return stable LAMMPS variable names for one conditioning item."""
    # Derive variable names from the unique item name rather than source so
    # multiple items sharing a source never overwrite each other's variables.
    base = re.sub(r"[^A-Za-z0-9_]", "_", item["name"]).upper()
    prefix = f"DPGEN_{location.upper()}_{base}"
    if item["dim"] == 1:
        return [prefix]
    return [f"{prefix}_{idx}" for idx in range(item["dim"])]


def conditioning_keywords(conditioning):
    """Return pair-style fparam/aparam keywords for conditioning."""
    parts = []
    for location in ("fparam", "aparam"):
        variables = []
        for item in conditioning.get(location, []):
            variables.extend(conditioning_variable_names(conditioning, location, item))
        if variables:
            parts.append(
                location + " " + " ".join(f"${{{name}}}" for name in variables)
            )
    return " ".join(parts)


def make_lammps_input(
    ensemble,
    conf_file,
    graphs,
    nsteps,
    dt,
    neidelay,
    trj_freq,
    mass_map,
    temp,
    jdata,
    tau_t=0.1,
    pres=None,
    tau_p=0.5,
    pka_e=None,
    ele_temp_f=None,
    ele_temp_a=None,
    conditioning=None,
    param_values=None,
    max_seed=1000000,
    nopbc=False,
    deepmd_version="0.1",
    nbeads=None,
):
    has_conditioning = bool(
        isinstance(conditioning, dict)
        and (conditioning.get("fparam") or conditioning.get("aparam"))
    )
    if has_conditioning and Version(deepmd_version) < Version("1"):
        raise RuntimeError(
            "generic conditioning is only supported by deepmd-kit >= 1.0.0, please upgrade your deepmd-kit"
        )
    if (ele_temp_f is not None or ele_temp_a is not None) and Version(
        deepmd_version
    ) < Version("1"):
        raise RuntimeError(
            "the electron temperature is only supported by deepmd-kit >= 1.0.0, please upgrade your deepmd-kit"
        )
    if ele_temp_f is not None and ele_temp_a is not None:
        raise RuntimeError(
            "the frame style ele_temp and atom style ele_temp should not be set at the same time"
        )
    ret = "variable        NSTEPS          equal %d\n" % nsteps  # noqa: UP031
    if nbeads is not None:
        if nbeads <= 0:
            raise ValueError(
                "The number of beads should be positive. Check your nbeads setting."
            )
        power = 1
        while power < nbeads:
            power *= 10
        ret += "variable        ibead           uloop %d pad\n" % (power - 1)  # noqa: UP031
    if nbeads is not None or jdata.get("model_format") == "pt2":
        ret += "atom_modify        map yes\n"
    ret += "variable        THERMO_FREQ     equal %d\n" % trj_freq  # noqa: UP031
    ret += "variable        DUMP_FREQ       equal %d\n" % trj_freq  # noqa: UP031
    ret += f"variable        TEMP            equal {temp:f}\n"
    if nbeads is not None:
        ret += "variable        TEMP_NBEADS            equal %f\n" % (temp * nbeads)
    if ele_temp_f is not None:
        ret += f"variable        ELE_TEMP        equal {ele_temp_f:f}\n"
    if ele_temp_a is not None:
        ret += f"variable        ELE_TEMP        equal {ele_temp_a:f}\n"
    if has_conditioning:
        param_values = param_values or {}
        for location in ("fparam", "aparam"):
            for item in conditioning.get(location, []):
                value = param_values.get(item["source"], param_values.get(item["name"]))
                if value is None:
                    raise ValueError(
                        f"missing value for conditioning source {item['source']!r}"
                    )
                values = np.asarray(value, dtype=float).reshape(-1)
                if values.size != item["dim"]:
                    raise ValueError(
                        f"conditioning source {item['source']!r} has width "
                        f"{values.size}, expected {item['dim']}"
                    )
                for name, scalar in zip(
                    conditioning_variable_names(conditioning, location, item),
                    values,
                    strict=True,
                ):
                    ret += f"variable        {name:<16} equal {scalar:f}\n"
    ret += f"variable        PRES            equal {pres:f}\n"
    ret += f"variable        TAU_T           equal {tau_t:f}\n"
    ret += f"variable        TAU_P           equal {tau_p:f}\n"
    ret += "\n"
    ret += "units           metal\n"
    if nopbc:
        ret += "boundary        f f f\n"
    else:
        ret += "boundary        p p p\n"
    ret += "atom_style      atomic\n"
    ret += "\n"
    ret += "neighbor        1.0 bin\n"

    # Build neigh_modify command with applicable options
    neigh_modify_one = jdata.get("lmp_neigh_modify_one")
    neigh_modify_options = []
    if neidelay is not None:
        neigh_modify_options.append(f"delay {neidelay}")
    if neigh_modify_one is not None:
        neigh_modify_options.append(f"one {neigh_modify_one}")

    if neigh_modify_options:
        ret += f"neigh_modify    {' '.join(neigh_modify_options)}\n"
    ret += "\n"
    ret += "box          tilt large\n"
    if nbeads is None:
        ret += f'if "${{restart}} > 0" then "read_restart dpgen.restart.*" else "read_data {conf_file}"\n'
    else:
        ret += f'if "${{restart}} > 0" then "read_restart dpgen.restart${{ibead}}.*" else "read_data {conf_file}"\n'
    ret += "change_box   all triclinic\n"
    for jj in range(len(mass_map)):
        ret += "mass            %d %f\n" % (jj + 1, mass_map[jj])  # noqa: UP031
    graph_list = ""
    for ii in graphs:
        graph_list += ii + " "

    # Check if D3 dispersion is configured
    lmp_d3 = jdata.get("lmp_d3", {})
    d3_enabled = lmp_d3.get("enable", False) if lmp_d3 else False

    if d3_enabled:
        # Build D3 parameter string from validated arguments
        d3_params = f"{lmp_d3['damping_function']} {lmp_d3['functional']} {lmp_d3['cutoff']} {lmp_d3['cn_cutoff']}"

    if Version(deepmd_version) < Version("1"):
        # 0.x
        if d3_enabled:
            ret += f"pair_style      hybrid/overlay deepmd {graph_list} ${{THERMO_FREQ}} model_devi.out dispersion/d3 {d3_params}\n"
        else:
            ret += (
                f"pair_style      deepmd {graph_list} ${{THERMO_FREQ}} model_devi.out\n"
            )
    else:
        # 1.x
        keywords = ""
        if jdata.get("use_clusters", False):
            keywords += "atomic "
        if jdata.get("use_relative", False):
            keywords += "relative {} ".format(jdata["epsilon"])
        if jdata.get("use_relative_v", False):
            keywords += "relative_v {} ".format(jdata["epsilon_v"])
        if ele_temp_f is not None:
            keywords += "fparam ${ELE_TEMP}"
        if ele_temp_a is not None:
            keywords += "aparam ${ELE_TEMP}"
        if has_conditioning:
            conditioning_text = conditioning_keywords(conditioning)
            if conditioning_text:
                keywords += conditioning_text + " "

        if d3_enabled:
            # Use hybrid/overlay with D3
            if nbeads is None:
                ret += f"pair_style      hybrid/overlay deepmd {graph_list} out_freq ${{THERMO_FREQ}} out_file model_devi.out {keywords} dispersion/d3 {d3_params}\n"
            else:
                ret += f"pair_style      hybrid/overlay deepmd {graph_list} out_freq ${{THERMO_FREQ}} out_file model_devi${{ibead}}.out {keywords} dispersion/d3 {d3_params}\n"
        else:
            # Standard deepmd only
            if nbeads is None:
                ret += f"pair_style      deepmd {graph_list} out_freq ${{THERMO_FREQ}} out_file model_devi.out {keywords}\n"
            else:
                ret += f"pair_style      deepmd {graph_list} out_freq ${{THERMO_FREQ}} out_file model_devi${{ibead}}.out {keywords}\n"

    # Use DP-GEN's LAMMPS type order when it is available. Direct callers that
    # omit type_map retain the historical bare pair_coeff behavior.
    type_map_str = " ".join(jdata.get("type_map", []))
    type_map_args = f" {type_map_str}" if type_map_str else ""
    if d3_enabled:
        ret += f"pair_coeff      * * deepmd{type_map_args}\n"
        ret += f"pair_coeff      * * dispersion/d3 {type_map_str}\n"
    else:
        ret += f"pair_coeff      * *{type_map_args}\n"
    ret += "\n"
    ret += "thermo_style    custom step temp pe ke etotal press vol lx ly lz xy xz yz\n"
    ret += "thermo          ${THERMO_FREQ}\n"
    model_devi_merge_traj = jdata.get("model_devi_merge_traj", False)
    if nbeads is None:
        if model_devi_merge_traj is True:
            ret += "dump            1 all custom ${DUMP_FREQ} all.lammpstrj id type x y z fx fy fz\n"
            ret += 'if "${restart} > 0" then "dump_modify     1 append yes"\n'
        else:
            ret += "dump            1 all custom ${DUMP_FREQ} traj/*.lammpstrj id type x y z fx fy fz\n"
    else:
        if model_devi_merge_traj is True:
            ret += "dump            1 all custom ${DUMP_FREQ} all.lammpstrj${ibead} id type x y z fx fy fz\n"
            ret += 'if "${restart} > 0" then "dump_modify     1 append yes"\n'
        else:
            ret += "dump            1 all custom ${DUMP_FREQ} traj/*.lammpstrj${ibead} id type x y z fx fy fz\n"
    if nbeads is None:
        ret += "restart         10000 dpgen.restart\n"
    else:
        ret += "restart         10000 dpgen.restart${ibead}\n"
    ret += "\n"
    if pka_e is None:
        if nbeads is None:
            ret += (
                'if "${restart} == 0" then "velocity        all create ${TEMP} %d"'  # noqa: UP031
                % (random.randrange(max_seed - 1) + 1)
            )
        else:
            ret += (
                'if "${restart} == 0" then "velocity        all create ${TEMP_NBEADS} %d"'  # noqa: UP031
                % (random.randrange(max_seed - 1) + 1)
            )
    else:
        sys = dpdata.System(conf_file, fmt="lammps/lmp")
        sys_data = sys.data
        pka_mass = mass_map[sys_data["atom_types"][0] - 1]
        pka_vn = (
            pka_e
            * pc.electron_volt
            / (0.5 * pka_mass * 1e-3 / pc.Avogadro * (pc.angstrom / pc.pico) ** 2)
        )
        pka_vn = np.sqrt(pka_vn)
        print(pka_vn)
        pka_vec = _sample_sphere()
        pka_vec *= pka_vn
        ret += "group           first id 1\n"
        ret += f'if "${{restart}} == 0" then "velocity        first set {pka_vec[0]:f} {pka_vec[1]:f} {pka_vec[2]:f}"\n'
        ret += "fix	       2 all momentum 1 linear 1 1 1\n"
    ret += "\n"
    if ensemble.split("-")[0] == "npt":
        assert pres is not None
        if nopbc:
            raise RuntimeError(f"ensemble {ensemble} is conflicting with nopbc")
    if nbeads is None:
        if ensemble == "npt" or ensemble == "npt-i" or ensemble == "npt-iso":
            ret += "fix             1 all npt temp ${TEMP} ${TEMP} ${TAU_T} iso ${PRES} ${PRES} ${TAU_P}\n"
        elif ensemble == "npt-a" or ensemble == "npt-aniso":
            ret += "fix             1 all npt temp ${TEMP} ${TEMP} ${TAU_T} aniso ${PRES} ${PRES} ${TAU_P}\n"
        elif ensemble == "npt-t" or ensemble == "npt-tri":
            ret += "fix             1 all npt temp ${TEMP} ${TEMP} ${TAU_T} tri ${PRES} ${PRES} ${TAU_P}\n"
        elif ensemble == "nvt":
            ret += "fix             1 all nvt temp ${TEMP} ${TEMP} ${TAU_T}\n"
        elif ensemble == "nve":
            ret += "fix             1 all nve\n"
        else:
            raise RuntimeError("unknown emsemble " + ensemble)
    else:
        if ensemble == "npt" or ensemble == "npt-i" or ensemble == "npt-iso":
            ret += "fix 1 all pimd/langevin fmmode physical ensemble npt integrator obabo thermostat PILE_L ${ibead} temp ${TEMP} tau ${TAU_T} scale 1.0 barostat BZP iso ${PRES} taup ${TAU_P}\n"
        elif ensemble == "npt-a" or ensemble == "npt-aniso":
            ret += "fix 1 all pimd/langevin fmmode physical ensemble npt integrator obabo thermostat PILE_L ${ibead} temp ${TEMP} tau ${TAU_T} scale 1.0 barostat BZP aniso ${PRES} taup ${TAU_P}\n"
        elif ensemble == "nvt":
            ret += "fix 1 all pimd/langevin fmmode physical ensemble nvt integrator obabo thermostat PILE_L ${ibead} temp ${TEMP} tau ${TAU_T} scale 1.0\n"
        elif ensemble == "nve":
            ret += "fix 1 all pimd/langevin fmmode physical ensemble nve integrator obabo temp ${TEMP}\n"
        else:
            raise RuntimeError(
                "unknown emsemble "
                + ensemble
                + " for fix pimd/langevin\nrefer to https://docs.lammps.org/fix_pimd.html for more information"
            )
    if nopbc:
        ret += "velocity        all zero linear\n"
        ret += "fix             fm all momentum 1 linear 1 1 1\n"
    ret += "\n"
    ret += f"timestep        {dt:f}\n"
    ret += "run             ${NSTEPS} upto\n"
    return ret


# ret = make_lammps_input ("npt", "al.lmp", ['graph.000.pb', 'graph.001.pb'], 20000, 20, [27], 1000, pres = 1.0)
# print (ret)
# cvt_lammps_conf('POSCAR', 'tmp.lmp')


def get_dumped_forces(file_name):
    with open(file_name) as fp:
        lines = fp.read().split("\n")
    natoms = None
    for idx, ii in enumerate(lines):
        if "ITEM: NUMBER OF ATOMS" in ii:
            natoms = int(lines[idx + 1])
            break
    if natoms is None:
        raise RuntimeError(
            "wrong dump file format, cannot find number of atoms", file_name
        )
    idfx = None
    for idx, ii in enumerate(lines):
        if "ITEM: ATOMS" in ii:
            keys = ii
            keys = keys.replace("ITEM: ATOMS", "")
            keys = keys.split()
            idfx = keys.index("fx")
            idfy = keys.index("fy")
            idfz = keys.index("fz")
            break
    if idfx is None:
        raise RuntimeError("wrong dump file format, cannot find dump keys", file_name)
    ret = []
    for ii in range(idx + 1, idx + natoms + 1):
        words = lines[ii].split()
        ret.append([float(words[ii]) for ii in [idfx, idfy, idfz]])
    ret = np.array(ret)
    return ret


def get_all_dumped_forces(file_name):
    with open(file_name) as fp:
        lines = fp.read().split("\n")

    ret = []
    exist_natoms = False
    exist_atoms = False

    for idx, ii in enumerate(lines):
        if "ITEM: NUMBER OF ATOMS" in ii:
            natoms = int(lines[idx + 1])
            exist_natoms = True

        if "ITEM: ATOMS" in ii:
            keys = ii
            keys = keys.replace("ITEM: ATOMS", "")
            keys = keys.split()
            idfx = keys.index("fx")
            idfy = keys.index("fy")
            idfz = keys.index("fz")
            exist_atoms = True

            single_traj = []
            for jj in range(idx + 1, idx + natoms + 1):
                words = lines[jj].split()
                single_traj.append([float(words[jj]) for jj in [idfx, idfy, idfz]])
            single_traj = np.array(single_traj)
            ret.append(single_traj)

    if exist_natoms is False:
        raise RuntimeError(
            "wrong dump file format, cannot find number of atoms", file_name
        )
    if exist_atoms is False:
        raise RuntimeError("wrong dump file format, cannot find dump keys", file_name)
    return ret


if __name__ == "__main__":
    ret = get_dumped_forces("40.lammpstrj")
    print(ret)
