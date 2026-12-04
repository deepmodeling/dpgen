import textwrap

from dargs import Argument, Variant
from dargs.dargs import ArgumentValueError

from dpgen.arginfo import general_mdata_arginfo


def run_mdata_arginfo() -> Argument:
    """Generate arginfo for dpgen run mdata.

    Returns
    -------
    Argument
        arginfo
    """
    arginfo = general_mdata_arginfo("run_mdata", ("train", "model_devi", "fp"))
    train = arginfo.sub_fields["train"]
    train.sub_fields["export_command"] = Argument(
        "export_command",
        str,
        optional=True,
        doc=(
            "DeePMD command used to freeze and compress pt2 models on the "
            "model-deviation machine. Defaults to train.command."
        ),
    )
    return arginfo


# basics
def basic_args() -> list[Argument]:
    doc_type_map = "Atom types. Reminder: The elements in param.json, type.raw and data.lmp(when using lammps) should be in the same order."
    doc_mass_map = 'Standard atomic weights (default: "auto"). if one want to use isotopes, or non-standard element names, chemical symbols, or atomic number in the type_map list, please customize the mass_map list instead of using "auto".'
    doc_use_ele_temp = "Currently only support fp_style vasp. \n\n\
- 0: no electron temperature. \n\n\
- 1: eletron temperature as frame parameter. \n\n\
- 2: electron temperature as atom parameter."
    doc_conditioning = (
        "Generic DeePMD conditioning declarations. Use fparam/aparam lists of "
        "{name, source, dim} mappings; source values are read from FP job.json."
    )

    return [
        Argument("type_map", list[str], optional=False, doc=doc_type_map),
        Argument(
            "mass_map",
            [list[float], str],
            optional=True,
            default="auto",
            doc=doc_mass_map,
        ),
        Argument("use_ele_temp", int, optional=True, default=0, doc=doc_use_ele_temp),
        Argument("conditioning", dict, optional=True, default={}, doc=doc_conditioning),
    ]


def data_args() -> list[Argument]:
    doc_init_data_prefix = "Prefix of initial data directories."
    doc_init_data_sys = "Paths of initial data. The path can be either a system diretory containing NumPy files or an HDF5 file. You may use either absolute or relative path here. Systems will be detected recursively in the directories or the HDF5 file."
    doc_sys_format = "Format of sys_configs."
    doc_init_batch_size = "Each number is the batch_size of corresponding system for training in init_data_sys. One recommended rule for setting the sys_batch_size and init_batch_size is that batch_size mutiply number of atoms ot the stucture should be larger than 32. If set to auto, batch size will be 32 divided by number of atoms. This argument will not override the mixed batch size in `default_training_param`."
    doc_sys_configs_prefix = "Prefix of sys_configs."
    doc_sys_configs = "2D list. Containing directories of structures to be explored in iterations for each system. Wildcard characters are supported here."
    doc_sys_batch_size = "Each number is the batch_size for training of corresponding system in sys_configs. If set to auto, batch size will be 32 divided by number of atoms. This argument will not override the mixed batch size in `default_training_param`."

    return [
        Argument("init_data_prefix", str, optional=True, doc=doc_init_data_prefix),
        Argument("init_data_sys", list[str], optional=False, doc=doc_init_data_sys),
        Argument(
            "sys_format", str, optional=True, default="vasp/poscar", doc=doc_sys_format
        ),
        Argument(
            "init_batch_size",
            [list[int | str], str],
            optional=True,
            doc=doc_init_batch_size,
        ),
        Argument("sys_configs_prefix", str, optional=True, doc=doc_sys_configs_prefix),
        Argument(
            "sys_configs",
            list[list[str]],
            optional=False,
            doc=doc_sys_configs,
        ),
        Argument(
            "sys_batch_size",
            list[int | str],
            optional=True,
            doc=doc_sys_batch_size,
        ),
    ]


# Training


def training_args_common() -> list[Argument]:
    doc_numb_models = "Number of models to be trained in 00.train. 4 is recommend."
    return [
        Argument("numb_models", int, optional=False, doc=doc_numb_models),
    ]


def training_args_dp() -> list[Argument]:
    """Traning arguments.

    Returns
    -------
    list[dargs.Argument]
        List of training arguments.
    """
    doc_train_backend = textwrap.dedent(
        """\
        The DeePMD-kit training backend. Supported values are ``tensorflow``,
        ``pytorch``, ``pytorch-exportable`` (or its ``pt-expt`` alias), and ``jax``.
        The PyTorch-exportable backend and DPA4 ``pt2`` export require DeePMD-kit
        3.2 or later.
        """
    )
    doc_model_format = textwrap.dedent(
        """\
        The frozen model format. Defaults are ``pb`` for TensorFlow, ``pth`` for
        PyTorch, ``pt2`` for PyTorch-exportable model deviation with LAMMPS,
        and ``savedmodel`` for JAX. PyTorch ``pt2`` is the DPA4 export;
        PyTorch-exportable ``pt2`` is the graph export used by DPA4C. The
        PyTorch-exportable ``pte`` format is not supported by LAMMPS. Freeze
        and export use the training backend; cross-backend checkpoint conversion
        is not supported.
        """
    )
    doc_training_iter0_model_path = "The model used to init the first iter training. Number of element should be equal to numb_models."
    doc_training_init_model = "Iteration > 0, the model parameters will be initilized from the model trained at the previous iteration. Iteration == 0, the model parameters will be initialized from training_iter0_model_path."
    doc_default_training_param = textwrap.dedent(
        """\
        Training parameters for DeePMD-kit in 00.train. A dictionary is reused
        for every committee member. A list supplies one independent dictionary
        per member and its length must equal ``numb_models``. Cross-architecture
        committees share the global ``train_backend`` and ``model_format``.
        DPA4 uses ``model.use_compile`` and ``model.enable_tf32`` with the PyTorch backend.
        DPA4C uses ``training.enable_compile`` and ``training.enable_tf32`` with
        the PyTorch-exportable backend. See the `DeePMD-kit documentation
        <https://docs.deepmodeling.com/projects/deepmd/>`_.
        """
    )
    doc_dp_train_skip_neighbor_stat = "Append --skip-neighbor-stat flag to dp train."
    doc_dp_compress = "Use dp compress to compress the model."
    doc_training_reuse_iter = "The minimal index of iteration that continues training models from old models of last iteration."
    doc_reusing = " This option is only adopted when continuing training models from old models. This option will override default parameters."
    doc_training_reuse_old_ratio = (
        textwrap.dedent(
            """\
        The probability proportion of old data during training. It can be:\n
        - float: directly assign the probability of old data;
        - `auto:f`: automatic probability, where f is the new-to-old ratio;
        - `auto`: equivalent to `auto:10`.
    """
        )
        + doc_reusing
    )
    doc_training_reuse_numb_steps = "Number of training batch." + doc_reusing
    doc_training_reuse_start_lr = (
        "The learning rate the start of the training." + doc_reusing
    )
    doc_training_reuse_decay_steps = (
        "The decay steps of learning rate during training." + doc_reusing
    )
    doc_training_reuse_start_pref_e = (
        "The prefactor of energy loss at the start of the training." + doc_reusing
    )
    doc_training_reuse_start_pref_f = (
        "The prefactor of force loss at the start of the training." + doc_reusing
    )
    doc_model_devi_activation_func = "The activation function in the model. The shape of list should be (N_models, 2), where 2 represents the embedding and fitting network. This option will override default parameters."
    doc_srtab_file_path = "The path of the table for the short-range pairwise interaction which is needed when using DP-ZBL potential"
    doc_one_h5 = "When using DeePMD-kit, all of the input data will be merged into one HDF5 file."
    doc_training_init_frozen_model = "At interation 0, initilize the model parameters from the given frozen models. Number of element should be equal to numb_models."
    doc_training_finetune_model = "At interation 0, finetune the model parameters from the given frozen models. Number of element should be equal to numb_models."

    return [
        Argument(
            "train_backend",
            str,
            optional=True,
            default="tensorflow",
            doc=doc_train_backend,
        ),
        Argument(
            "model_format",
            str,
            optional=True,
            doc=doc_model_format,
        ),
        Argument(
            "training_iter0_model_path",
            list[str],
            optional=True,
            doc=doc_training_iter0_model_path,
        ),
        Argument(
            "training_init_model", bool, optional=True, doc=doc_training_init_model
        ),
        Argument(
            "default_training_param",
            [dict, list[dict]],
            optional=False,
            doc=doc_default_training_param,
        ),
        Argument(
            "dp_train_skip_neighbor_stat",
            bool,
            optional=True,
            default=False,
            doc=doc_dp_train_skip_neighbor_stat,
        ),
        Argument(
            "dp_compress", bool, optional=True, default=False, doc=doc_dp_compress
        ),
        Argument(
            "training_reuse_iter",
            [None, int],
            optional=True,
            doc=doc_training_reuse_iter,
        ),
        Argument(
            "training_reuse_old_ratio",
            [str, float],
            default="auto",
            optional=True,
            doc=doc_training_reuse_old_ratio,
        ),
        Argument(
            "training_reuse_numb_steps",
            [None, int],
            alias=["training_reuse_stop_batch"],
            optional=True,
            default=None,
            doc=doc_training_reuse_numb_steps,
        ),
        Argument(
            "training_reuse_start_lr",
            [None, float],
            optional=True,
            default=None,
            doc=doc_training_reuse_start_lr,
        ),
        Argument(
            "training_reuse_decay_steps",
            [None, int],
            optional=True,
            default=None,
            doc=doc_training_reuse_decay_steps,
        ),
        Argument(
            "training_reuse_start_pref_e",
            [None, float, int],
            optional=True,
            default=None,
            doc=doc_training_reuse_start_pref_e,
        ),
        Argument(
            "training_reuse_start_pref_f",
            [None, float, int],
            optional=True,
            default=None,
            doc=doc_training_reuse_start_pref_f,
        ),
        Argument(
            "model_devi_activation_func",
            [None, list[list[str]]],
            optional=True,
            doc=doc_model_devi_activation_func,
        ),
        Argument("srtab_file_path", str, optional=True, doc=doc_srtab_file_path),
        Argument("one_h5", bool, optional=True, default=False, doc=doc_one_h5),
        Argument(
            "training_init_frozen_model",
            list[str],
            optional=True,
            doc=doc_training_init_frozen_model,
        ),
        Argument(
            "training_finetune_model",
            list[str],
            optional=True,
            doc=doc_training_finetune_model,
        ),
    ]


def training_args() -> Variant:
    doc_mlp_engine = "Machine learning potential engine. Currently, only DeePMD-kit (defualt) is supported."
    doc_dp = "DeePMD-kit."
    return Variant(
        "mlp_engine",
        [
            Argument("dp", dict, training_args_dp(), doc=doc_dp),
        ],
        default_tag="dp",
        doc=doc_mlp_engine,
    )


# Exploration
def model_devi_jobs_template_args() -> Argument:
    doc_template = (
        "Give an input file template for the supported engine software adopted in 01.model_devi. "
        "Through user-defined template, any freedom (function) that is permitted by the engine "
        "software could be inherited (invoked) in the workflow."
    )
    doc_template_lmp = "The path to input.lammps template. Instructions can be found in `LAMMPS documentation <https://docs.lammps.org/>`_."
    doc_template_plm = "The path to input.plumed template. Instructions can be found in `PLUMED documentation <https://www.plumed.org/doc>`_."

    args = [
        Argument("lmp", str, optional=True, doc=doc_template_lmp),
        Argument("plm", str, optional=True, doc=doc_template_plm),
    ]
    return Argument(
        "template", dict, args, [], optional=True, repeat=False, doc=doc_template
    )


def model_devi_jobs_rev_mat_args() -> Argument:
    doc_rev_mat = (
        "revise matrix for revising variable(s) defined in the template into the specific values (iteration-resolved)."
        " Values will be broadcasted for all tasks within the iteration invoking this key."
    )
    doc_rev_mat_lmp = "revise matrix for revising variable(s) defined in the lammps template into the specific values (iteration-resolved)."
    doc_rev_mat_plm = "revise matrix for revising variable(s) defined in the plumed template into specific values(iteration-resolved)"

    args = [
        Argument("lmp", dict, optional=True, doc=doc_rev_mat_lmp),
        Argument("plm", dict, optional=True, doc=doc_rev_mat_plm),
    ]
    return Argument(
        "rev_mat", dict, args, [], optional=True, repeat=False, doc=doc_rev_mat
    )


def model_devi_jobs_args() -> list[Argument]:
    # this may be not correct
    doc_sys_rev_mat = (
        "system-resolved revise matrix for revising variable(s) defined in the template into specific values. "
        "Values should be individually assigned to each system adopted by this iteration, through a dictionary "
        "where first-level keys are values of sys_idx of this iteration."
    )
    doc_sys_idx = "Systems to be selected as the initial structure of MD and be explored. The index corresponds exactly to the sys_configs."
    doc_temps = "Temperature (K) in MD."
    doc_press = "Pressure (Bar) in MD. Required when ensemble is npt."
    doc_trj_freq = "Frequecy of trajectory saved in MD."
    doc_nsteps = "Running steps of MD. It is not optional when not using a template."
    doc_nbeads = "Number of beads in PIMD. If not given, classical MD will be performed. Only supported for LAMMPS version >= 20230615."
    doc_ensemble = "Determining which ensemble used in MD, options include “npt” and “nvt”. It is not optional when not using a template."
    doc_dt = "Timestep for this MD job. Overrides the workflow-wide model_devi_dt."
    doc_neidelay = "delay building until this many steps since last build."
    doc_taut = "Coupling time of thermostat (ps)."
    doc_taup = "Coupling time of barostat (ps)."
    doc_model_devi_f_trust_lo = "Lower bound of forces for the selection. If dict, should be set for each index in sys_idx, respectively."
    doc_model_devi_f_trust_hi = "Upper bound of forces for the selection. If dict, should be set for each index in sys_idx, respectively."
    doc_model_devi_v_trust_lo = "Lower bound of virial for the selection. If dict, should be set for each index in sys_idx, respectively. Should be used with DeePMD-kit v2 or above."
    doc_model_devi_v_trust_hi = "Upper bound of virial for the selection. If dict, should be set for each index in sys_idx, respectively. Should be used with DeePMD-kit v2 or above."

    args = [
        model_devi_jobs_template_args(),
        model_devi_jobs_rev_mat_args(),
        Argument("sys_rev_mat", dict, optional=True, doc=doc_sys_rev_mat),
        Argument("sys_idx", list[int], optional=False, doc=doc_sys_idx),
        Argument("temps", [list[float], list[dict]], optional=True, doc=doc_temps),
        Argument("press", list[float], optional=True, doc=doc_press),
        Argument("trj_freq", int, optional=False, doc=doc_trj_freq),
        Argument("nsteps", int, optional=True, doc=doc_nsteps),
        Argument("nbeads", int, optional=True, doc=doc_nbeads),
        Argument("ensemble", str, optional=True, doc=doc_ensemble),
        Argument("dt", float, optional=True, doc=doc_dt),
        Argument("neidelay", int, optional=True, doc=doc_neidelay),
        Argument("taut", float, optional=True, doc=doc_taut),
        Argument("taup", float, optional=True, doc=doc_taup),
        Argument(
            "model_devi_f_trust_lo",
            [float, dict],
            optional=True,
            doc=doc_model_devi_f_trust_lo,
        ),
        Argument(
            "model_devi_f_trust_hi",
            [float, dict],
            optional=True,
            doc=doc_model_devi_f_trust_hi,
        ),
        Argument(
            "model_devi_v_trust_lo",
            [float, dict],
            optional=True,
            doc=doc_model_devi_v_trust_lo,
        ),
        Argument(
            "model_devi_v_trust_hi",
            [float, dict],
            optional=True,
            doc=doc_model_devi_v_trust_hi,
        ),
    ]

    doc_model_devi_jobs = "Settings for exploration in 01.model_devi. Each dict in the list corresponds to one iteration. The index of model_devi_jobs exactly accord with index of iterations"
    return Argument(
        "model_devi_jobs", list, args, [], repeat=True, doc=doc_model_devi_jobs
    )


def model_devi_lmp_args() -> list[Argument]:
    doc_model_devi_dt = "Timestep for MD. 0.002 is recommend."
    doc_model_devi_skip = "Number of structures skipped for fp in each MD."
    doc_model_devi_f_trust_lo = "Lower bound of forces for the selection. If list or dict, should be set for each index in sys_configs, respectively."
    doc_model_devi_f_trust_hi = "Upper bound of forces for the selection. If list or dict, should be set for each index in sys_configs, respectively."
    doc_model_devi_v_trust_lo = "Lower bound of virial for the selection. If list or dict, should be set for each index in sys_configs, respectively. Should be used with DeePMD-kit v2 or above."
    doc_model_devi_v_trust_hi = "Upper bound of virial for the selection. If list or dict, should be set for each index in sys_configs, respectively. Should be used with DeePMD-kit v2 or above."
    doc_model_devi_adapt_trust_lo = (
        "Adaptively determines the lower trust levels of force and virial. This option should be used together with model_devi_numb_candi_f, model_devi_numb_candi_v and optionally with model_devi_perc_candi_f and model_devi_perc_candi_v. dpgen will make two sets:\n\n\
- 1. From the frames with force model deviation lower than model_devi_f_trust_hi, select max(model_devi_numb_candi_f, model_devi_perc_candi_f*n_frames) frames with largest force model deviation. \n\n\
- 2. From the frames with virial model deviation lower than model_devi_v_trust_hi, select max(model_devi_numb_candi_v, model_devi_perc_candi_v*n_frames) frames with largest virial model deviation. \n\n\
The union of the two sets is made as candidate dataset."
    )
    doc_model_devi_numb_candi_f = "See model_devi_adapt_trust_lo."
    doc_model_devi_numb_candi_v = "See model_devi_adapt_trust_lo."
    doc_model_devi_perc_candi_f = "See model_devi_adapt_trust_lo."
    doc_model_devi_perc_candi_v = "See model_devi_adapt_trust_lo."
    doc_model_devi_f_avg_relative = "Normalized the force model deviations by the RMS force magnitude along the trajectory. This key should not be used with use_relative."
    doc_model_devi_recovery = (
        "Opt-in recovery for failed exploration tasks. Set enabled=true to "
        "validate task outputs. To salvage prefix frames from failed tasks, also "
        "set salvage_prefix=true and choose nonzero max_failed_tasks and "
        "max_failed_ratio budgets. Recovery requires a DPDispatcher build with "
        "the failed-result policy API (continue_on_failure, raise_on_failure, "
        "and include_failed_results)."
    )
    doc_model_devi_clean_traj = "If type of model_devi_clean_traj is bool type then it denote whether to clean traj folders in MD since they are too large. If it is Int type, then the most recent n iterations of traj folders will be retained, others will be removed."
    doc_model_devi_merge_traj = "If model_devi_merge_traj is set as True, only all.lammpstrj will be generated, instead of lots of small traj files."
    doc_model_devi_nopbc = "Assume open boundary condition in MD simulations."
    doc_model_devi_plumed = ""  # looking forward to update
    doc_model_devi_plumed_path = ""  # looking forward to update
    doc_shuffle_poscar = "Shuffle atoms of each frame before running simulations. The purpose is to sample the element occupation of alloys."
    doc_use_relative = "Calculate relative force model deviation."
    doc_epsilon = (
        "The level parameter for computing the relative force model deviation."
    )
    doc_use_relative_v = "Calculate relative virial model deviation."
    doc_epsilon_v = (
        "The level parameter for computing the relative virial model deviation."
    )
    doc_lmp_d3 = "D3 dispersion configuration for LAMMPS. When present, all sub-parameters are required."
    doc_lmp_d3_enable = "Enable D3 dispersion correction. If false, D3 will be disabled even if other parameters are present."
    doc_lmp_d3_damping_function = "Damping function for D3 dispersion. Options include 'original', 'zerom', 'bj', 'bjm'."
    doc_lmp_d3_functional = "Exchange-correlation functional for D3 dispersion. The functional should match that used to train MLPs."
    doc_lmp_d3_cutoff = "Cutoff radius for D3 dispersion (in Angstrom)."
    doc_lmp_d3_cn_cutoff = "Coordination number cutoff for D3 dispersion (in Angstrom)."
    doc_lmp_neigh_modify_one = "Maximum number of neighbors of one atom for 'neigh_modify one N' command. Helps with D3 compatibility."

    return [
        model_devi_jobs_args(),
        Argument("model_devi_dt", float, optional=False, doc=doc_model_devi_dt),
        Argument("model_devi_skip", int, optional=False, doc=doc_model_devi_skip),
        Argument(
            "model_devi_f_trust_lo",
            [float, list[float], dict],
            optional=False,
            doc=doc_model_devi_f_trust_lo,
        ),
        Argument(
            "model_devi_f_trust_hi",
            [float, list[float], dict],
            optional=False,
            doc=doc_model_devi_f_trust_hi,
        ),
        Argument(
            "model_devi_v_trust_lo",
            [float, list[float], dict],
            optional=True,
            default=1e10,
            doc=doc_model_devi_v_trust_lo,
        ),
        Argument(
            "model_devi_v_trust_hi",
            [float, list[float], dict],
            optional=True,
            default=1e10,
            doc=doc_model_devi_v_trust_hi,
        ),
        Argument(
            "model_devi_adapt_trust_lo",
            bool,
            optional=True,
            doc=doc_model_devi_adapt_trust_lo,
        ),
        Argument(
            "model_devi_numb_candi_f",
            int,
            optional=True,
            doc=doc_model_devi_numb_candi_f,
        ),
        Argument(
            "model_devi_numb_candi_v",
            int,
            optional=True,
            doc=doc_model_devi_numb_candi_v,
        ),
        Argument(
            "model_devi_perc_candi_f",
            float,
            optional=True,
            doc=doc_model_devi_perc_candi_f,
        ),
        Argument(
            "model_devi_perc_candi_v",
            float,
            optional=True,
            doc=doc_model_devi_perc_candi_v,
        ),
        Argument(
            "model_devi_f_avg_relative",
            bool,
            optional=True,
            doc=doc_model_devi_f_avg_relative,
        ),
        Argument(
            "model_devi_recovery",
            dict,
            optional=True,
            default={
                "enabled": False,
                "max_failed_tasks": 0,
                "max_failed_ratio": 0.0,
                "salvage_prefix": False,
                "min_valid_frames": 1,
            },
            doc=doc_model_devi_recovery,
        ),
        Argument(
            "model_devi_clean_traj",
            [bool, int],
            optional=True,
            default=True,
            doc=doc_model_devi_clean_traj,
        ),
        Argument(
            "model_devi_merge_traj",
            bool,
            optional=True,
            default=False,
            doc=doc_model_devi_merge_traj,
        ),
        Argument(
            "model_devi_nopbc",
            bool,
            optional=True,
            default=False,
            doc=doc_model_devi_nopbc,
        ),
        Argument(
            "model_devi_plumed",
            bool,
            optional=True,
            default=False,
            doc=doc_model_devi_plumed,
        ),
        Argument(
            "model_devi_plumed_path",
            bool,
            optional=True,
            default=False,
            doc=doc_model_devi_plumed_path,
        ),
        Argument(
            "shuffle_poscar", bool, optional=True, default=False, doc=doc_shuffle_poscar
        ),
        Argument(
            "use_relative", bool, optional=True, default=False, doc=doc_use_relative
        ),
        Argument("epsilon", float, optional=True, doc=doc_epsilon),
        Argument(
            "use_relative_v", bool, optional=True, default=False, doc=doc_use_relative_v
        ),
        Argument("epsilon_v", float, optional=True, doc=doc_epsilon_v),
        Argument(
            "lmp_d3",
            dict,
            optional=True,
            doc=doc_lmp_d3,
            sub_fields=[
                Argument("enable", bool, optional=False, doc=doc_lmp_d3_enable),
                Argument(
                    "damping_function",
                    str,
                    optional=False,
                    doc=doc_lmp_d3_damping_function,
                ),
                Argument("functional", str, optional=False, doc=doc_lmp_d3_functional),
                Argument("cutoff", float, optional=False, doc=doc_lmp_d3_cutoff),
                Argument("cn_cutoff", float, optional=False, doc=doc_lmp_d3_cn_cutoff),
            ],
        ),
        Argument(
            "lmp_neigh_modify_one", int, optional=True, doc=doc_lmp_neigh_modify_one
        ),
    ]


def model_devi_amber_args() -> list[Argument]:
    """Amber engine arguments."""
    doc_model_devi_jobs = (
        "List of dicts. The list including the dict for information of each cycle."
    )
    doc_sys_idx = "List of ints. List of systems to run."
    doc_trj_freq = "Frequency to dump trajectory."
    doc_low_level = (
        "Low level method. The value will be filled into mdin file as @qm_theory@."
    )
    doc_cutoff = "Cutoff radius for the DPRc model."
    doc_parm7_prefix = "The path prefix to AMBER PARM7 files."
    doc_parm7 = "List of paths to AMBER PARM7 files. Each file maps to a system."
    doc_mdin_prefix = "The path prefix to AMBER mdin template files."
    doc_mdin = (
        "List of paths to AMBER mdin template files. Each files maps to a system. "
        "In the template, the following keywords will be replaced by the actual value: "
        "`@freq@`: freq to dump trajectory; "
        "`@nstlim@`: total time step to run; "
        "`@qm_region@`: AMBER mask of the QM region; "
        "`@qm_theory@`: The low level QM theory, such as DFTB2; "
        "`@qm_charge@`: The total charge of the QM theory, such as -2; "
        "`@rcut@`: cutoff radius of the DPRc model; "
        "`@GRAPH_FILE0@`, `@GRAPH_FILE1@`, ... : graph files."
    )
    doc_qm_region = (
        "List of strings. AMBER mask of the QM region. Each mask maps to a system."
    )
    doc_qm_charge = (
        "List of ints. Charge of the QM region. Each charge maps to a system."
    )
    doc_nsteps = (
        "List of ints. The number of steps to run. Each number maps to a system."
    )
    doc_r = (
        "2D or 3D list of floats. Constrict values for the enhanced sampling. "
        "The first dimension maps to systems. "
        "The second dimension maps to confs in each system. The third dimension is the "
        "constrict value. It can be a single float for 1D or list of floats for nD."
    )
    doc_disang_prefix = "The path prefix to disang prefix."
    doc_disang = (
        "List of paths to AMBER disang files. Each file maps to a sytem. "
        "The keyword RVAL will be replaced by the constrict values, or RVAL1, RVAL2, ... "
        "for an nD system."
    )
    doc_model_devi_f_trust_lo = "Lower bound of forces for the selection. If dict, should be set for each index in sys_idx, respectively."
    doc_model_devi_f_trust_hi = "Upper bound of forces for the selection. If dict, should be set for each index in sys_idx, respectively."
    doc_restart_from_iter = "The iteration index to restart the simulation from. If not given, the simulation is restarted from `sys_configs`."

    return [
        # make model devi args
        Argument(
            "model_devi_jobs",
            list,
            optional=False,
            repeat=True,
            doc=doc_model_devi_jobs,
            sub_fields=[
                Argument("sys_idx", list[int], optional=False, doc=doc_sys_idx),
                Argument("trj_freq", int, optional=False, doc=doc_trj_freq),
                Argument(
                    "restart_from_iter", int, optional=True, doc=doc_restart_from_iter
                ),
            ],
        ),
        Argument("low_level", str, optional=False, doc=doc_low_level),
        Argument("cutoff", float, optional=False, doc=doc_cutoff),
        Argument("parm7_prefix", str, optional=True, doc=doc_parm7_prefix),
        Argument("parm7", list[str], optional=False, doc=doc_parm7),
        Argument("mdin_prefix", str, optional=True, doc=doc_mdin_prefix),
        Argument("mdin", list[str], optional=False, doc=doc_mdin),
        Argument("qm_region", list[str], optional=False, doc=doc_qm_region),
        Argument("qm_charge", list[int], optional=False, doc=doc_qm_charge),
        Argument("nsteps", list[int], optional=False, doc=doc_nsteps),
        Argument(
            "r",
            list[list[float | list[float]]],
            optional=False,
            doc=doc_r,
        ),
        Argument("disang_prefix", str, optional=True, doc=doc_disang_prefix),
        Argument("disang", list[str], optional=False, doc=doc_disang),
        # post model devi args
        Argument(
            "model_devi_f_trust_lo",
            [float, list[float], dict],
            optional=False,
            doc=doc_model_devi_f_trust_lo,
        ),
        Argument(
            "model_devi_f_trust_hi",
            [float, list[float], dict],
            optional=False,
            doc=doc_model_devi_f_trust_hi,
        ),
    ]


def _is_scalar_or_singleton(value) -> bool:
    """Accept legacy one-item lists while rejecting ambiguous CALYPSO values."""
    return not isinstance(value, list) or len(value) == 1


def model_devi_calypso_jobs_args() -> Argument:
    """Return native CALYPSO structure-generation settings."""
    return Argument(
        "model_devi_jobs",
        list,
        repeat=True,
        optional=False,
        doc=(
            "CALYPSO generation settings. Each entry applies to the iterations "
            "listed in times. An empty list is accepted in external-input mode."
        ),
        sub_fields=[
            Argument(
                "times",
                list[int],
                optional=False,
                doc="Iteration indices that use this generation setup.",
            ),
            Argument(
                "NameOfAtoms",
                list[str],
                optional=False,
                doc="Element symbols for all generated species.",
            ),
            Argument(
                "NumberOfAtoms",
                list[int],
                optional=False,
                doc="Atoms of each species in one formula unit.",
            ),
            Argument(
                "NumberOfFormula",
                list[int],
                optional=True,
                default=[1, 1],
                doc="Inclusive minimum and maximum formula units per cell.",
            ),
            Argument(
                "Volume",
                [None, float, int, list[float], list[int]],
                optional=True,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="Volume must be a scalar or a one-item list.",
                doc="Volume per formula unit in cubic Angstrom.",
            ),
            Argument(
                "DistanceOfIon",
                list[list[float]],
                optional=False,
                doc="Square matrix of minimum inter-species distances in Angstrom.",
            ),
            Argument(
                "PsoRatio",
                [float, int, list[float], list[int]],
                optional=True,
                default=0.6,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="PsoRatio must be a scalar or a one-item list.",
                doc="Fraction of structures generated by particle-swarm optimization.",
            ),
            Argument(
                "PopSize",
                [int, list[int]],
                optional=True,
                default=30,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="PopSize must be an integer or a one-item list.",
                doc="CALYPSO population size.",
            ),
            Argument(
                "MaxStep",
                [int, list[int]],
                optional=True,
                default=5,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="MaxStep must be an integer or a one-item list.",
                doc="Maximum particle-swarm optimization steps.",
            ),
            Argument(
                "ICode",
                [int, list[int]],
                optional=True,
                default=1,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="ICode must be an integer or a one-item list.",
                doc="CALYPSO local-optimization interface code.",
            ),
            Argument(
                "Split",
                str,
                optional=True,
                default="T",
                doc="CALYPSO Split flag, written as 'T' or 'F'.",
            ),
            Argument(
                "VSC",
                str,
                optional=True,
                default="F",
                doc="Variable-stoichiometry flag, written as 'T' or 'F'.",
            ),
            Argument(
                "MaxNumAtom",
                [int, list[int]],
                optional=True,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="MaxNumAtom must be an integer or a one-item list.",
                doc="Maximum atoms per cell when VSC is enabled.",
            ),
            Argument(
                "CtrlRange",
                list[list[int]],
                optional=True,
                doc="Per-species atom-count ranges when VSC is enabled.",
            ),
            Argument(
                "PSTRESS",
                list[float],
                optional=True,
                default=[0.001],
                doc="Target pressures in GPa; one CALYPSO directory is made per value.",
            ),
            Argument(
                "fmax",
                [float, int, list[float], list[int]],
                optional=True,
                default=0.01,
                extra_check=_is_scalar_or_singleton,
                extra_check_errmsg="fmax must be a scalar or a one-item list.",
                doc="Force convergence threshold in eV/Angstrom.",
            ),
            Argument(
                "task_min",
                int,
                optional=True,
                doc="Per-job override of the minimum number of labeling tasks.",
            ),
            Argument(
                "model_devi_f_trust_lo",
                [float, dict],
                optional=True,
                doc="Per-job lower force-deviation threshold.",
            ),
            Argument(
                "model_devi_f_trust_hi",
                [float, dict],
                optional=True,
                doc="Per-job upper force-deviation threshold.",
            ),
            Argument(
                "model_devi_v_trust_lo",
                [float, dict],
                optional=True,
                doc="Per-job lower virial-deviation threshold.",
            ),
            Argument(
                "model_devi_v_trust_hi",
                [float, dict],
                optional=True,
                doc="Per-job upper virial-deviation threshold.",
            ),
        ],
    )


def model_devi_calypso_args() -> list[Argument]:
    """Return model-deviation arguments supported by CALYPSO workflows."""
    common_names = {
        "model_devi_skip",
        "model_devi_f_trust_lo",
        "model_devi_f_trust_hi",
        "model_devi_v_trust_lo",
        "model_devi_v_trust_hi",
        "model_devi_adapt_trust_lo",
        "model_devi_numb_candi_f",
        "model_devi_numb_candi_v",
        "model_devi_perc_candi_f",
        "model_devi_perc_candi_v",
        "model_devi_clean_traj",
        "shuffle_poscar",
    }
    common_args = [
        argument for argument in model_devi_lmp_args() if argument.name in common_names
    ]
    return [
        model_devi_calypso_jobs_args(),
        *common_args,
        Argument(
            "model_devi_dt",
            float,
            optional=True,
            doc="Accepted for compatibility; CALYPSO does not run MD timesteps.",
        ),
        Argument(
            "calypso_input_path",
            str,
            optional=True,
            doc="Directory containing user-provided CALYPSO input.dat files.",
        ),
        Argument(
            "model_devi_max_iter",
            int,
            optional=True,
            doc="Last iteration generated when calypso_input_path is used.",
        ),
        Argument(
            "vsc",
            bool,
            optional=True,
            default=False,
            doc="Use variable-stoichiometry input files in external-input mode.",
        ),
    ]


def model_devi_gromacs_jobs_args() -> Argument:
    """Return per-iteration exploration settings used by GROMACS."""
    return Argument(
        "model_devi_jobs",
        list,
        repeat=True,
        doc=(
            "GROMACS exploration settings. Each entry corresponds to one "
            "DP-GEN iteration."
        ),
        sub_fields=[
            Argument(
                "sys_idx",
                list[int],
                optional=False,
                doc="Indices of systems selected from sys_configs.",
            ),
            Argument(
                "temps",
                list[float],
                optional=True,
                doc="Temperatures written to ref_t/ref-t in the MDP file.",
            ),
            Argument(
                "press",
                list[float],
                optional=True,
                doc="Accepted for compatibility; pressure is configured by the MDP file.",
            ),
            Argument(
                "trj_freq",
                int,
                optional=False,
                doc="Frequency for trajectory, log, and energy output.",
            ),
            Argument("nsteps", int, optional=False, doc="Number of GROMACS MD steps."),
            Argument(
                "ensemble",
                str,
                optional=True,
                doc="Accepted for compatibility; the MDP file controls the ensemble.",
            ),
            Argument(
                "lambdas",
                list[float],
                optional=True,
                extra_check=lambda values: all(0.0 <= value <= 1.0 for value in values),
                extra_check_errmsg=(
                    "All lambda values must be in the inclusive range [0, 1]."
                ),
                doc="Deep potential scaling factors in the inclusive range [0, 1].",
            ),
            Argument(
                "dt",
                float,
                optional=True,
                doc="Per-iteration timestep overriding model_devi_dt.",
            ),
        ],
    )


def model_devi_gromacs_args() -> list[Argument]:
    """Return model-deviation arguments supported by the GROMACS engine."""
    common_names = {
        "model_devi_dt",
        "model_devi_skip",
        "model_devi_f_trust_lo",
        "model_devi_f_trust_hi",
        "model_devi_v_trust_lo",
        "model_devi_v_trust_hi",
        "model_devi_adapt_trust_lo",
        "model_devi_numb_candi_f",
        "model_devi_numb_candi_v",
        "model_devi_perc_candi_f",
        "model_devi_perc_candi_v",
        "model_devi_f_avg_relative",
        "model_devi_clean_traj",
        "shuffle_poscar",
    }
    common_args = [
        argument for argument in model_devi_lmp_args() if argument.name in common_names
    ]
    settings_args = [
        Argument(
            "mdp_filename",
            str,
            optional=False,
            doc="GROMACS molecular-dynamics parameter file.",
        ),
        Argument(
            "topol_filename",
            str,
            optional=False,
            doc="GROMACS topology file.",
        ),
        Argument(
            "conf_filename",
            str,
            optional=False,
            doc="Initial GROMACS coordinate file.",
        ),
        Argument(
            "index_filename",
            str,
            optional=False,
            doc="DeepMD atom-index file.",
        ),
        Argument(
            "type_filename",
            str,
            optional=False,
            doc="DeepMD atom-type file.",
        ),
        Argument(
            "ref_filename",
            str,
            optional=False,
            doc="Reference TPR file used by trjconv for periodic-boundary processing.",
        ),
        Argument(
            "ndx_filename",
            str,
            optional=True,
            doc="Optional GROMACS index file passed to trjconv.",
        ),
        Argument(
            "model_devi_script",
            str,
            optional=True,
            doc="Optional user file forwarded with each GROMACS task.",
        ),
        Argument(
            "deffnm",
            str,
            optional=True,
            doc="GROMACS output prefix; defaults to 'deepmd' at runtime.",
        ),
        Argument(
            "maxwarn",
            int,
            optional=True,
            doc="Maximum warnings accepted by grompp; defaults to 1.",
        ),
        Argument(
            "traj_filename",
            str,
            optional=True,
            doc="Processed trajectory filename; defaults to 'deepmd_traj.gro'.",
        ),
        Argument(
            "group_name",
            str,
            optional=True,
            doc="Group selected twice for trjconv; defaults to 'Other'.",
        ),
    ]
    return [
        model_devi_gromacs_jobs_args(),
        *common_args,
        Argument(
            "model_devi_nopbc",
            bool,
            optional=True,
            default=False,
            doc=(
                "Accepted for compatibility with existing inputs. GROMACS "
                "trajectory processing currently applies periodic-boundary handling."
            ),
        ),
        Argument(
            "gromacs_settings",
            dict,
            optional=False,
            sub_fields=settings_args,
            doc="GROMACS input filenames and trajectory-processing settings.",
        ),
    ]


def model_devi_args() -> list[Variant]:
    doc_model_devi_engine = "Engine for the model deviation task."
    doc_amber = "Amber DPRc engine. The command argument in the machine file should be path to sander."
    doc_calypso = (
        "CALYPSO crystal-structure generation and model-deviation workflow. "
        "It supports native per-iteration settings or external input.dat files."
    )
    return [
        Variant(
            "model_devi_engine",
            [
                Argument("lammps", dict, model_devi_lmp_args(), doc="LAMMPS"),
                Argument("amber", dict, model_devi_amber_args(), doc=doc_amber),
                Argument("calypso", dict, model_devi_calypso_args(), doc=doc_calypso),
                Argument(
                    "gromacs",
                    dict,
                    model_devi_gromacs_args(),
                    doc="GROMACS exploration engine.",
                ),
            ],
            default_tag="lammps",
            optional=True,
            doc=doc_model_devi_engine,
        )
    ]


# Labeling
# vasp
def fp_style_vasp_args() -> list[Argument]:
    doc_fp_pp_path = "Directory of psuedo-potential file to be used for 02.fp exists."
    doc_fp_pp_files = "Psuedo-potential file to be used for 02.fp. Note that the order of elements should correspond to the order in type_map."
    doc_fp_incar = "Input file for VASP. INCAR must specify KSPACING and KGAMMA."
    doc_fp_aniso_kspacing = "Set anisotropic kspacing. Usually useful for 1-D or 2-D materials. Only support VASP. If it is setting the KSPACING key in INCAR will be ignored."
    doc_cvasp = (
        "If cvasp is true, DP-GEN will use Custodian to help control VASP calculation."
    )
    doc_fp_skip_bad_box = (
        "Skip configurations with unreasonable simulation box geometries before "
        "first-principles calculations. This parameter accepts a semicolon-separated "
        "string of colon-separated key-value pairs defining geometric criteria. "
        "Example: 'length_ratio:3;height_ratio:3;min_distance:1.0'. "
        "Available criteria: "
        "(1) 'length_ratio': maximum ratio of cell edge lengths (max/min); "
        "(2) 'height_ratio': ratio of maximum cell edge length to minimum "
        "face-to-face distance; "
        "(3) 'wrap_ratio': maximum absolute ratio of off-diagonal to diagonal "
        "cell matrix elements, controlling triclinic wrapping; "
        "(4) 'tilt_ratio': maximum absolute tilt ratio for triclinic cells; "
        "(5) 'min_distance' (alias 'min_dist'): minimum allowed periodic "
        "interatomic distance in Angstrom. Configurations violating any "
        "specified threshold are skipped."
    )

    return [
        Argument("fp_pp_path", str, optional=False, doc=doc_fp_pp_path),
        Argument("fp_pp_files", list[str], optional=False, doc=doc_fp_pp_files),
        Argument("fp_incar", str, optional=False, doc=doc_fp_incar),
        Argument(
            "fp_aniso_kspacing", list[float], optional=True, doc=doc_fp_aniso_kspacing
        ),
        Argument("cvasp", bool, optional=True, doc=doc_cvasp),
        Argument("fp_skip_bad_box", str, optional=True, doc=doc_fp_skip_bad_box),
    ]


# abacus
def fp_style_abacus_args() -> list[Argument]:
    doc_fp_pp_path = "Directory of psuedo-potential or numerical orbital files to be used for 02.fp exists."
    doc_fp_pp_files = "Psuedo-potential file to be used for 02.fp. Note that the order of elements should correspond to the order in type_map."
    doc_fp_orb_files = "numerical orbital file to be used for 02.fp when using LCAO basis. Note that the order of elements should correspond to the order in type_map."
    doc_fp_incar = "Input file for ABACUS. This is optinal but the priority is lower than user_fp_params, and you should not set user_fp_params if you want to use fp_incar."
    doc_fp_kpt_file = 'KPT file for ABACUS.If the "kspacing" or "gamma_only=1" is defined in INPUT or "k_points" is defined, fp_kpt_file will be ignored.'
    doc_fp_dpks_descriptor = (
        "DeePKS descriptor file name. The file should be in pseudopotential directory."
    )
    doc_user_fp_params = "Set the key and value of INPUT."
    doc_k_points = 'Monkhorst-Pack k-grids setting for generating KPT file of ABACUS, such as: [1,1,1,0,0,0]. NB: if "kspacing" or "gamma_only=1" is defined in INPUT, k_points will be ignored.'

    return [
        Argument("fp_pp_path", str, optional=False, doc=doc_fp_pp_path),
        Argument("fp_pp_files", list[str], optional=False, doc=doc_fp_pp_files),
        Argument("fp_orb_files", list[str], optional=True, doc=doc_fp_orb_files),
        Argument("fp_incar", str, optional=True, doc=doc_fp_incar),
        Argument("fp_kpt_file", str, optional=True, doc=doc_fp_kpt_file),
        Argument("fp_dpks_descriptor", str, optional=True, doc=doc_fp_dpks_descriptor),
        Argument("user_fp_params", dict, optional=True, doc=doc_user_fp_params),
        Argument("k_points", list[int], optional=True, doc=doc_k_points),
    ]


# gaussian
def fp_style_gaussian_args() -> list[Argument]:
    """Gaussian fp style arguments.

    Returns
    -------
    list[dargs.Argument]
        list of Gaussian fp style arguments
    """
    doc_keywords = "Keywords for Gaussian input, e.g. force b3lyp/6-31g**. If a list, run multiple steps."
    doc_multiplicity = (
        "Spin multiplicity for Gaussian input. If `auto`, multiplicity will be detected automatically, "
        "with the following rules: when fragment_guesses=True, multiplicity will +1 for each radical, "
        "and +2 for each oxygen molecule; when fragment_guesses=False, multiplicity will be 1 or 2, "
        "but +2 for each oxygen molecule."
    )
    doc_nproc = "The number of processors for Gaussian input."
    doc_charge = "Molecule charge. Only used when charge is not provided by the system."
    doc_fragment_guesses = "Initial guess generated from fragment guesses. If True, `multiplicity` should be `auto`."
    doc_basis_set = "Custom basis set."
    doc_keywords_high_multiplicity = (
        "Keywords for points with multiple raicals. `multiplicity` should be `auto`. "
        "If not set, fallback to normal keywords."
    )

    args = [
        Argument("keywords", [str, list[str]], optional=False, doc=doc_keywords),
        Argument(
            "multiplicity",
            [int, str],
            optional=True,
            default="auto",
            doc=doc_multiplicity,
        ),
        Argument("nproc", int, optional=False, doc=doc_nproc),
        Argument("charge", int, optional=True, default=0, doc=doc_charge),
        Argument(
            "fragment_guesses",
            bool,
            optional=True,
            default=False,
            doc=doc_fragment_guesses,
        ),
        Argument("basis_set", str, optional=True, doc=doc_basis_set),
        Argument(
            "keywords_high_multiplicity",
            [str, list[str]],
            optional=True,
            doc=doc_keywords_high_multiplicity,
        ),
    ]

    doc_use_clusters = (
        "If set to true, clusters will be taken instead of the whole system."
    )
    doc_cluster_cutoff = (
        "The soft cutoff radius of clusters if `use_clusters` is set to true. Molecules will be taken "
        "as whole even if part of atoms is out of the cluster. Use `cluster_cutoff_hard` to only "
        "take atoms within the hard cutoff radius."
    )
    doc_cluster_cutoff_hard = (
        "The hard cutoff radius of clusters if `use_clusters` is set to true. Outside the hard cutoff radius, "
        "atoms will not be taken even if they are in a molecule where some atoms are within the cutoff radius."
    )
    doc_cluster_minify = (
        "If enabled, when an atom within the soft cutoff radius connects a single bond with "
        "a non-hydrogen atom out of the soft cutoff radius, the outer atom will be replaced by a "
        "hydrogen atom. When the outer atom is a hydrogen atom, the outer atom will be "
        "kept. In this case, other atoms out of the soft cutoff radius will be removed."
    )
    doc_fp_params_gaussian = "Parameters for Gaussian calculation."

    return [
        Argument(
            "use_clusters", bool, optional=True, default=False, doc=doc_use_clusters
        ),
        Argument("cluster_cutoff", float, optional=True, doc=doc_cluster_cutoff),
        Argument(
            "cluster_cutoff_hard", float, optional=True, doc=doc_cluster_cutoff_hard
        ),
        Argument(
            "cluster_minify", bool, optional=True, default=False, doc=doc_cluster_minify
        ),
        Argument(
            "fp_params", dict, args, [], optional=False, doc=doc_fp_params_gaussian
        ),
    ]


# siesta
def fp_style_siesta_args() -> list[Argument]:
    doc_ecut = "Define the plane wave cutoff for grid."
    doc_ediff = "Tolerance of Density Matrix."
    doc_kspacing = "Sample factor in Brillouin zones."
    doc_mixingweight = "Proportion a of output Density Matrix to be used for the input Density Matrix of next SCF cycle (linear mixing)."
    doc_NumberPulay = "Controls the Pulay convergence accelerator."
    doc_fp_pp_path = "Directory of psuedo-potential or numerical orbital files to be used for 02.fp exists."
    doc_fp_pp_files = "Psuedo-potential file to be used for 02.fp. Note that the order of elements should correspond to the order in type_map."

    args = [
        Argument("ecut", int, optional=False, doc=doc_ecut),
        Argument("ediff", float, optional=False, doc=doc_ediff),
        Argument("kspacing", float, optional=False, doc=doc_kspacing),
        Argument("mixingWeight", float, optional=False, doc=doc_mixingweight),
        Argument("NumberPulay", int, optional=False, doc=doc_NumberPulay),
    ]

    doc_use_clusters = "If set to true, clusters will be taken instead of the whole system. This option does not work with DeePMD-kit 0.x."
    doc_cluster_cutoff = "The cutoff radius of clusters if use_clusters is set to true."
    doc_fp_params_siesta = "Parameters for siesta calculation."

    return [
        Argument("use_clusters", bool, optional=True, doc=doc_use_clusters),
        Argument("cluster_cutoff", float, optional=True, doc=doc_cluster_cutoff),
        Argument("fp_params", dict, args, [], optional=False, doc=doc_fp_params_siesta),
        Argument("fp_pp_path", str, optional=False, doc=doc_fp_pp_path),
        Argument("fp_pp_files", list[str], optional=False, doc=doc_fp_pp_files),
    ]


# cp2k


def fp_style_cp2k_args() -> list[Argument]:
    doc_user_fp_params = "Parameters for cp2k calculation. find detail in manual.cp2k.org. only the kind section must be set before use. we assume that you have basic knowledge for cp2k input."
    doc_external_input_path = (
        "Conflict with key:user_fp_params.\n"
        "enable the template input provided by user.\n"
        "some rules should be followed, read the following text in detail: \n"
        "\n"
        "1. One must present a KEYWORD ABC in the section CELL so that the DP-GEN can replace the cell on-the-fly. \n"
        "2. One need to add these lines under FORCE_EVAL section to print forces and stresses::\n"
        "\n"
        "    STRESS_TENSOR ANALYTICAL\n"
        "      &PRINT\n"
        "        &FORCES ON\n"
        "        &END FORCES\n"
        "        &STRESS_TENSOR ON\n"
        "        &END STRESS_TENSOR\n"
        "      &END PRINT\n"
        "\n"
    )

    return [
        Argument(
            "user_fp_params",
            dict,
            optional=True,
            doc=doc_user_fp_params,
            alias=["fp_params"],
        ),
        Argument(
            "external_input_path", str, optional=True, doc=doc_external_input_path
        ),
    ]


# amber/diff
def fp_style_amber_diff_args() -> list[Argument]:
    """Arguments for FP style amber/diff.

    Returns
    -------
    list[dargs.Argument]
        list of amber/diff fp style arguments
    """
    doc_fp_params_gaussian = "Parameters for FP calculation."
    doc_high_level = (
        "High level method. The value will be filled into mdin template as @qm_theory@."
    )
    doc_high_level_mdin = (
        "Path to high-level AMBER mdin template file. %qm_theory%, %qm_region%, "
        "and %qm_charge% will be replaced."
    )
    doc_low_level_mdin = (
        "Path to low-level AMBER mdin template file. %qm_theory%, %qm_region%, "
        "and %qm_charge% will be replaced."
    )
    return [
        Argument("high_level", str, optional=False, doc=doc_high_level),
        Argument(
            "fp_params",
            dict,
            optional=False,
            doc=doc_fp_params_gaussian,
            sub_fields=[
                Argument(
                    "high_level_mdin", str, optional=False, doc=doc_high_level_mdin
                ),
                Argument("low_level_mdin", str, optional=False, doc=doc_low_level_mdin),
            ],
        ),
    ]


# pwscf
def fp_style_pwscf_args() -> list[Argument]:
    """Arguments for FP style pwscf (Quantum Espresso).

    Returns
    -------
    list[dargs.Argument]
        list of pwscf fp style arguments
    """
    doc_fp_pp_path = "Directory of psuedo-potential file to be used for 02.fp exists."
    doc_fp_pp_files = "Psuedo-potential file to be used for 02.fp. Note that the order of elements should correspond to the order in type_map."
    doc_user_fp_params = "Parameters for pwscf calculation. Find details at https://www.quantum-espresso.org/Doc/INPUT_PW.html. When user_fp_params is set, the settings in fp_params will be ignored. If one wants to use user_fp_params, kspacing must be set in user_fp_params. kspacing is the spacing between kpoints, and helps to determin KPOINTS in pwscf."
    doc_fp_params = (
        "Parameters for pwscf calculation. It has lower priority than user_fp_params."
    )
    doc_ecut = "ecutwfc in pwscf."
    doc_ediff = "conv_thr and ts_vdw_econv_thr in pwscf."
    doc_kspacing = "The spacing between kpoints. Helps to determin KPOINTS in pwscf."
    doc_smearing = "smearing in pwscf."
    doc_sigma = "degauss in pwscf."

    args = [
        Argument("ecut", float, optional=False, doc=doc_ecut),
        Argument("ediff", float, optional=False, doc=doc_ediff),
        Argument("smearing", str, optional=False, doc=doc_smearing),
        Argument("sigma", float, optional=False, doc=doc_sigma),
        Argument("kspacing", float, optional=False, doc=doc_kspacing),
    ]
    return [
        Argument("fp_pp_path", str, optional=False, doc=doc_fp_pp_path),
        Argument("fp_pp_files", list[str], optional=False, doc=doc_fp_pp_files),
        Argument("fp_params", dict, args, [], optional=True, doc=doc_fp_params),
        Argument("user_fp_params", dict, optional=True, doc=doc_user_fp_params),
    ]


def fp_style_cpx_args() -> list[Argument]:
    """Arguments for FP style cpx (Car-Parrinello Quantum Espresso).

    Returns
    -------
    list[dargs.Argument]
        list of cpx fp style arguments
    """
    doc_fp_params_cpx = "Parameters for FP calculation."
    doc_input_fn = "Input file name for cp.x without file extension (.in). Essentially must be the same as the prefix in the template."
    doc_template = "Template file name. Is used for completing the input file. Should contain all necessary FP configurations besides ATOMIC_POSITIONS and CELL_PARAMETERS"
    return [
        Argument(
            "fp_params",
            dict,
            optional=False,
            doc=doc_fp_params_cpx,
            sub_fields=[
                Argument("input_fn", str, optional=False, doc=doc_input_fn),
                Argument("template_fn", str, optional=False, doc=doc_template),
            ],
        ),
    ]


def fp_style_custom_args() -> list[Argument]:
    """Arguments for FP style custom.

    Returns
    -------
    list[dargs.Argument]
        list of custom fp style arguments
    """
    doc_fp_params_custom = "Parameters for FP calculation."
    doc_input_fmt = "Input dpdata format of the custom FP code. Such format should only need the first argument as the file name."
    doc_output_fmt = "Output dpata format of the custom FP code. Such format should only need the first argument as the file name."
    doc_input_fn = "Input file name of the custom FP code."
    doc_output_fn = "Output file name of the custom FP code."
    return [
        Argument(
            "fp_params",
            dict,
            optional=False,
            doc=doc_fp_params_custom,
            sub_fields=[
                Argument("input_fmt", str, optional=False, doc=doc_input_fmt),
                Argument("input_fn", str, optional=False, doc=doc_input_fn),
                Argument("output_fmt", str, optional=False, doc=doc_output_fmt),
                Argument("output_fn", str, optional=False, doc=doc_output_fn),
            ],
        ),
    ]


def fp_style_pwmat_args() -> list[Argument]:
    """Return first-principles arguments for PWmat labeling."""
    required_generated_keys = {
        "node1",
        "node2",
        "in.atom",
        "ecut",
        "e_error",
        "rho_error",
        "kspacing",
        "flag_symm",
    }

    def has_required_generated_keys(params):
        return required_generated_keys.issubset(params)

    generated_args = [
        Argument("node1", int, optional=False, doc="First PWmat node-grid size."),
        Argument("node2", int, optional=False, doc="Second PWmat node-grid size."),
        Argument(
            "in.atom",
            str,
            optional=False,
            doc="Atom-configuration filename written to the PWmat input.",
        ),
        Argument(
            "ecut",
            [int, float],
            optional=False,
            doc="Plane-wave energy cutoff.",
        ),
        Argument(
            "e_error",
            [int, float],
            optional=False,
            doc="Electronic-energy convergence threshold.",
        ),
        Argument(
            "rho_error",
            [int, float],
            optional=False,
            doc="Charge-density convergence threshold.",
        ),
        Argument(
            "kspacing",
            [int, float],
            optional=False,
            doc="Reciprocal-space spacing used to generate MP_N123.",
        ),
        Argument(
            "flag_symm",
            [int, str],
            optional=True,
            default="NONE",
            doc="PWmat symmetry flag: 0, 1, 2, 3, or 'NONE'.",
        ),
        Argument(
            "icmix",
            [int, float],
            optional=True,
            doc="SCF mixing parameter used to build scf_iter0_2.",
        ),
        Argument(
            "smearing",
            int,
            optional=True,
            doc="PWmat smearing method written to SCF iteration settings.",
        ),
        Argument(
            "sigma",
            [int, float],
            optional=True,
            doc="Smearing width written to SCF iteration settings.",
        ),
        Argument(
            "user_pwmat_params",
            dict,
            optional=True,
            doc="Arbitrary PWmat keys overriding the generated input dictionary.",
        ),
    ]

    return [
        Argument(
            "fp_pp_path",
            str,
            optional=False,
            doc="Directory containing PWmat pseudopotential files.",
        ),
        Argument(
            "fp_pp_files",
            list[str],
            optional=False,
            doc="Pseudopotential filenames ordered consistently with type_map.",
        ),
        Argument(
            "fp_incar",
            str,
            optional=True,
            doc="Existing etot.input template; this takes highest priority.",
        ),
        Argument(
            "user_fp_params",
            dict,
            optional=True,
            extra_check=has_required_generated_keys,
            extra_check_errmsg=(
                "user_fp_params must define node1, node2, in.atom, ecut, "
                "e_error, rho_error, kspacing, and flag_symm"
            ),
            doc=(
                "Compatibility input mapping. The current generator consumes "
                "node1, node2, in.atom, ecut, e_error, rho_error, kspacing, and "
                "flag_symm, regenerates etot.input, and ignores other keys."
            ),
        ),
        Argument(
            "fp_params",
            dict,
            optional=True,
            sub_fields=generated_args,
            doc=(
                "Parameters used by make_pwmat_input_user_dict when neither "
                "fp_incar nor user_fp_params is supplied."
            ),
        ),
    ]


class _FpStyleVariant(Variant):
    """Validate cross-field requirements for first-principles backends."""

    def get_choice(self, argdict: dict, path: list[str] | None = None) -> Argument:
        """Return the selected backend after validating PWmat input sources.

        Dargs flattens variant fields into their parent mapping, so a regular
        field-level extra check cannot express this at-least-one constraint.
        """
        choice = super().get_choice(argdict, path)
        input_sources = {"fp_incar", "user_fp_params", "fp_params"}
        if choice.name == "pwmat" and input_sources.isdisjoint(argdict):
            raise ArgumentValueError(
                path,
                "PWmat requires at least one input source: fp_incar, "
                "user_fp_params, or fp_params.",
            )
        return choice


def fp_style_variant_type_args() -> Variant:
    doc_fp_style = "Software for First Principles."
    doc_amber_diff = (
        "Amber/diff style for DPRc models. Note: this fp style "
        "only supports to be used with model_devi_engine `amber`, "
        "where some arguments are reused. "
        "The command argument in the machine file should be path to sander. "
        "One should also install dpamber and make it visible in the PATH."
    )
    doc_custom = (
        "Custom FP code. You need to provide the input and output file format and name. "
        "The command argument in the machine file should be the script to run custom FP codes. "
        "The extra forward and backward files can be defined in the machine file."
    )
    doc_pwmat = (
        "PWmat density-functional labeling. The machine command should invoke "
        "the site-specific PWmat executable."
    )

    return _FpStyleVariant(
        "fp_style",
        [
            Argument("vasp", dict, fp_style_vasp_args()),
            Argument("gaussian", dict, fp_style_gaussian_args()),
            Argument("siesta", dict, fp_style_siesta_args()),
            Argument("cp2k", dict, fp_style_cp2k_args()),
            Argument("abacus", dict, fp_style_abacus_args()),
            Argument(
                "amber/diff", dict, fp_style_amber_diff_args(), doc=doc_amber_diff
            ),
            Argument("pwmat", dict, fp_style_pwmat_args(), doc=doc_pwmat),
            Argument("pwscf", dict, fp_style_pwscf_args()),
            Argument("cpx", dict, fp_style_cpx_args()),
            Argument("custom", dict, fp_style_custom_args(), doc=doc_custom),
        ],
        optional=False,
        doc=doc_fp_style,
    )


def fp_args() -> list[Argument]:
    doc_fp_task_max = "Maximum number of structures to be calculated in each system in 02.fp of each iteration. If the number of candidate structures exceeds `fp_task_max`, `fp_task_max` structures will be randomly picked from the candidates and labeled."
    doc_fp_task_min = "Skip the training in the next iteration if the number of structures is no more than `fp_task_min`."
    doc_fp_accurate_threshold = "If the accurate ratio is larger than this number, no fp calculation will be performed, i.e. fp_task_max = 0."
    doc_fp_accurate_soft_threshold = "If the accurate ratio is between this number and fp_accurate_threshold, the fp_task_max linearly decays to zero."
    doc_fp_cluster_vacuum = "If the vacuum size is smaller than this value, this cluster will not be chosen for labeling."
    doc_detailed_report_make_fp = (
        "If set to true, a detailed report will be generated for each iteration."
    )
    doc_ratio_failed = "Check the ratio of unsuccessfully terminated jobs. If too many FP tasks are not converged, RuntimeError will be raised."

    return [
        Argument("fp_task_max", int, optional=False, doc=doc_fp_task_max),
        Argument("fp_task_min", int, optional=False, doc=doc_fp_task_min),
        Argument(
            "fp_accurate_threshold", float, optional=True, doc=doc_fp_accurate_threshold
        ),
        Argument(
            "fp_accurate_soft_threshold",
            float,
            optional=True,
            doc=doc_fp_accurate_soft_threshold,
        ),
        Argument("fp_cluster_vacuum", float, optional=True, doc=doc_fp_cluster_vacuum),
        Argument(
            "detailed_report_make_fp",
            bool,
            optional=True,
            default=True,
            doc=doc_detailed_report_make_fp,
        ),
        Argument("ratio_failed", float, optional=True, doc=doc_ratio_failed),
    ]


def run_jdata_arginfo() -> Argument:
    """Argument information for dpgen run mdata.

    Returns
    -------
    Argument
        argument information
    """
    doc_run_jdata = "param.json file"
    return Argument(
        "run_jdata",
        dict,
        sub_fields=basic_args() + data_args() + training_args_common() + fp_args(),
        sub_variants=[
            training_args(),
            *model_devi_args(),
            fp_style_variant_type_args(),
        ],
        doc=doc_run_jdata,
    )
