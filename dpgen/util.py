#!/usr/bin/env python
import json
import os
import re
from contextlib import (
    contextmanager,
)
from pathlib import Path

import dpdata
import h5py
import numpy as np
from dargs import Argument
from dpdata.data_type import Axis, DataType

from dpgen import dlog

"""
some common utilities for generator, auto_test and data
"""

# constants define
MaxLength = 70


def sepline(ch="-", sp="-", screen=False):
    r"""Seperate the output by '-'."""
    if screen:
        print(ch.center(MaxLength, sp))
    else:
        dlog.info(ch.center(MaxLength, sp))


def box_center(ch="", fill=" ", sp="|"):
    r"""Put the string at the center of |  |."""
    strs = ch.center(MaxLength, fill)
    dlog.info(sp + strs[1 : len(strs) - 1 :] + sp)


def expand_sys_str(root_dir: str | Path) -> list[str]:
    """Recursively iterate over directories taking those that contain `type.raw` file.

    If root_dir is a file but not a directory, it will be assumed as an HDF5 file.

    Parameters
    ----------
    root_dir : Union[str, Path]
        starting directory

    Returns
    -------
    List[str]
        list of string pointing to system directories

    Raises
    ------
    RuntimeError
        No system was found in the directory
    """
    root_dir = Path(root_dir)
    if root_dir.is_dir():
        matches = [str(d) for d in root_dir.rglob("*") if (d / "type.raw").is_file()]
        if (root_dir / "type.raw").is_file():
            matches.append(str(root_dir))
    elif root_dir.is_file():
        # HDF5 file
        with h5py.File(root_dir, "r") as f:
            # list of keys in the h5 file
            f_keys = ["/"]
            f.visit(lambda x: f_keys.append("/" + x))
        matches = [
            f"{root_dir}#{d}" for d in f_keys if str(Path(d) / "type.raw") in f_keys
        ]
    else:
        raise OSError(f"{root_dir} does not exist.")
    if len(matches) == 0:
        raise RuntimeError(f"{root_dir} does not contain any systems!")
    return matches


def normalize(arginfo: Argument, data: dict, strict_check: bool = True) -> dict:
    """Normalize and check input data.

    Parameters
    ----------
    arginfo : dargs.Argument
        argument information
    data : dict
        input data
    strict_check : bool, default=True
        strict check data or not

    Returns
    -------
    dict
        normalized data
    """
    data = arginfo.normalize_value(data, trim_pattern="_*")
    arginfo.check_value(data, strict=strict_check)
    return data


def is_mixed_hdf5_system(group: h5py.Group) -> bool:
    """Check for per-frame atom types in a DeePMD HDF5 system."""
    return any(
        name.startswith("set.") and "real_atom_types.npy" in group[name]
        for name in group
    )


def _copy_hdf5_system(source: h5py.Group, target: h5py.Group) -> None:
    if not is_mixed_hdf5_system(source):
        dpdata.LabeledSystem(source, fmt="deepmd/hdf5").to("deepmd/hdf5", target)
        return

    # dpdata 0.2.23-0.2.25 drops real types and truncates the type map on read.
    # Copy the sets and metadata together, excluding nested systems.
    for name, item in source.items():
        if isinstance(item, h5py.Dataset) or name.startswith("set."):
            source.copy(name, target, expand_soft=True, expand_external=True)


def convert_training_data_to_hdf5(input_files: list[str], h5_file: str):
    """Convert training data to HDF5 format and update the input files.

    Parameters
    ----------
    input_files : list of str
        DeePMD-kit input file names
    h5_file : str
        HDF5 file name
    """
    systems = []
    h5_dir = Path(h5_file).parent.absolute()
    cwd = Path.cwd().absolute()
    for ii in input_files:
        ii = Path(ii)
        dd = ii.parent.absolute()
        with open(ii, "r+") as f:
            jinput = json.load(f)
            if "training_data" in jinput["training"]:
                # v2.0
                p_sys = jinput["training"]["training_data"]["systems"]
            else:
                # v1.x
                p_sys = jinput["training"]["systems"]
            for ii, pp in enumerate(p_sys):
                if "#" in pp:
                    # HDF5 file
                    p1, p2 = pp.split("#")
                    ff = os.path.normpath(str((dd / p1).absolute().relative_to(cwd)))
                    pp = ff + "#" + p2
                    new_pp = os.path.normpath(os.path.relpath(ff, h5_dir)) + p2
                else:
                    pp = os.path.normpath(str((dd / pp).absolute().relative_to(cwd)))
                    new_pp = os.path.normpath(os.path.relpath(pp, h5_dir))
                p_sys[ii] = (
                    os.path.normpath(os.path.relpath(h5_file, dd)) + "#/" + str(new_pp)
                )
                systems.append(pp)
            f.seek(0)
            json.dump(jinput, f, indent=4)
            # The rewritten configuration can be shorter than the original.
            # Remove any bytes left after the new JSON document.
            f.truncate()
    systems = list(set(systems))

    dlog.info("Combining %d training systems to %s...", len(systems), h5_file)

    with h5py.File(h5_file, "w") as f:
        for ii in systems:
            if "#" in ii:
                filename, path = ii.split("#")
                group = f.create_group(os.path.relpath(filename, h5_dir) + path)
                with h5py.File(filename, "r") as source:
                    _copy_hdf5_system(source[path or "/"], group)
            else:
                pp = os.path.normpath(os.path.relpath(ii, h5_dir))
                group = f.create_group(str(pp))
                s = dpdata.LabeledSystem(ii, fmt="deepmd/npy")
                s.to("deepmd/hdf5", group)
                # dpdata 0.2.23-0.2.25 omits mixed atom types when writing HDF5.
                # The writer can split frames differently from the NumPy sets.
                if "real_atom_types" not in s.data:
                    continue
                start = 0
                sets = (name for name in group if name.startswith("set."))
                for name in sorted(sets, key=lambda name: int(name[4:])):
                    subset = group[name]
                    end = start + len(subset["coord.npy"])
                    if "real_atom_types.npy" not in subset:
                        subset["real_atom_types.npy"] = s["real_atom_types"][start:end]
                    start = end


@contextmanager
def set_directory(path: Path):
    """Sets the current working path within the context.

    Parameters
    ----------
    path : Path
        The path to the cwd

    Yields
    ------
    None

    Examples
    --------
    >>> with set_directory("some_path"):
    ...    do_something()
    """
    cwd = Path().absolute()
    path.mkdir(exist_ok=True, parents=True)
    try:
        os.chdir(path)
        yield
    finally:
        os.chdir(cwd)


def load_file(filename: str | os.PathLike) -> dict:
    """Load data from a JSON or YAML file.

    Parameters
    ----------
    filename : str or os.PathLike
        The filename to load data from, whose suffix should be .json, .yaml, or .yml

    Returns
    -------
    dict
        The data loaded from the file

    Raises
    ------
    ValueError
        If the file format is not supported
    """
    filename = str(filename)
    if filename.endswith(".json"):
        with open(filename) as fp:
            data = json.load(fp)
    elif filename.endswith(".yaml") or filename.endswith(".yml"):
        from ruamel.yaml import YAML

        yaml = YAML(typ="safe", pure=True)
        with open(filename) as fp:
            data = yaml.load(fp)
    else:
        raise ValueError(f"Unsupported file format: {filename}")
    return data


def has_conditioning(conditioning) -> bool:
    """Return whether a normalized conditioning mapping has any active entries."""
    return bool(
        isinstance(conditioning, dict)
        and (conditioning.get("fparam") or conditioning.get("aparam"))
    )


def normalize_conditioning(jdata):
    """Normalize generic frame/atom conditioning declarations.

    ``conditioning`` is a mapping with ``fparam`` and ``aparam`` lists. Each
    item contains ``name``, ``source`` and a positive integer ``dim``. The
    source is read from the FP task's ``job.json`` metadata.
    """
    raw = jdata.get("conditioning")
    use_ele_temp = jdata.get("use_ele_temp", 0)
    if raw == {}:
        raw = None
    if raw is not None and not isinstance(raw, dict):
        raise TypeError("conditioning must be a mapping when provided")
    if raw and use_ele_temp:
        raise ValueError(
            "conditioning and nonzero use_ele_temp cannot be configured together"
        )
    if raw is None:
        if use_ele_temp == 0:
            return {"fparam": [], "aparam": []}
        if use_ele_temp == 1:
            raw = {"fparam": [{"name": "ele_temp", "source": "ele_temp", "dim": 1}]}
        elif use_ele_temp == 2:
            raw = {"aparam": [{"name": "ele_temp", "source": "ele_temp", "dim": 1}]}
        else:
            raise RuntimeError("invalid setting for use_ele_temp " + str(use_ele_temp))
    normalized = {"fparam": [], "aparam": []}
    for location in ("fparam", "aparam"):
        entries = raw.get(location, [])
        if entries is None:
            entries = []
        if not isinstance(entries, list):
            raise TypeError(f"conditioning.{location} must be a list")
        names = set()
        sanitized_names = set()
        for entry in entries:
            if not isinstance(entry, dict):
                raise TypeError(f"conditioning.{location} entries must be mappings")
            name = entry.get("name")
            source = entry.get("source", name)
            dim = entry.get("dim", 1)
            if not isinstance(name, str) or not name:
                raise ValueError(f"conditioning.{location} entry needs a name")
            if not isinstance(source, str) or not source:
                raise ValueError(f"conditioning.{location}.{name} entry needs a source")
            if not isinstance(dim, int) or isinstance(dim, bool) or dim <= 0:
                raise ValueError(
                    f"conditioning.{location}.{name}.dim must be a positive integer"
                )
            if name in names:
                raise ValueError(
                    f"conditioning.{location} contains duplicate name {name!r}"
                )
            sanitized = re.sub(r"[^A-Za-z0-9_]", "_", name).upper()
            if sanitized in sanitized_names:
                raise ValueError(
                    f"conditioning.{location} name {name!r} collides with another "
                    f"LAMMPS variable prefix {sanitized!r}"
                )
            names.add(name)
            sanitized_names.add(sanitized)
            normalized[location].append({"name": name, "source": source, "dim": dim})
    return normalized


def extract_conditioning_arrays(job_data, conditioning, natoms, nframes=1):
    """Read configured conditioning values from one FP job metadata mapping."""
    arrays = {}
    for location in ("fparam", "aparam"):
        values = []
        for item in conditioning[location]:
            params = job_data.get("params", {})
            if not isinstance(params, dict):
                raise RuntimeError("job.json.params must be a mapping")
            value = params.get(
                item["source"],
                params.get(
                    item["name"],
                    job_data.get(item["source"], job_data.get(item["name"])),
                ),
            )
            if value is None:
                raise RuntimeError(
                    f"conditioning source {item['source']!r} is missing from job.json"
                )
            array = np.asarray(value, dtype=float).reshape(-1)
            if array.size != item["dim"]:
                raise RuntimeError(
                    f"conditioning source {item['source']!r} has width "
                    f"{array.size}, expected {item['dim']}"
                )
            if not np.all(np.isfinite(array)):
                raise RuntimeError(
                    f"conditioning source {item['source']!r} contains non-finite values"
                )
            values.extend(array.tolist())
        if values:
            if location == "fparam":
                arrays[location] = np.tile(
                    np.asarray(values, dtype=float), (nframes, 1)
                ).reshape(nframes, -1)
            else:
                arrays[location] = np.tile(
                    np.asarray(values, dtype=float), (nframes, natoms, 1)
                ).reshape(nframes, natoms, -1)
    return arrays


def setup_conditioning(conditioning):
    """Register generic DeePMD frame/atom parameter data types."""
    fdim = sum(item["dim"] for item in conditioning.get("fparam", []))
    adim = sum(item["dim"] for item in conditioning.get("aparam", []))
    if fdim:
        dtype = DataType(
            "fparam",
            np.ndarray,
            shape=(Axis.NFRAMES, fdim),
            required=False,
        )
        dpdata.System.register_data_type(dtype)
        dpdata.LabeledSystem.register_data_type(dtype)
    if adim:
        dtype = DataType(
            "aparam",
            np.ndarray,
            shape=(Axis.NFRAMES, Axis.NATOMS, adim),
            required=False,
        )
        dpdata.System.register_data_type(dtype)
        dpdata.LabeledSystem.register_data_type(dtype)


def setup_ele_temp(atomic: bool):
    """Set electronic temperature as required input data.

    Parameters
    ----------
    atomic : bool
        Whether to use atomic temperature or frame temperature
    """
    if atomic:
        ele_temp_data_type = DataType(
            "aparam",
            np.ndarray,
            shape=(Axis.NFRAMES, Axis.NATOMS, 1),
            required=False,
        )
    else:
        ele_temp_data_type = DataType(
            "fparam",
            np.ndarray,
            shape=(Axis.NFRAMES, 1),
            required=False,
        )

    dpdata.System.register_data_type(ele_temp_data_type)
    dpdata.LabeledSystem.register_data_type(ele_temp_data_type)
