from __future__ import print_function
from contextlib import contextmanager
from pyorbit.subroutines.common import np
from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.io_subroutines import (
    pyde_save_to_pickle,
    pyde_load_from_cpickle,
    emcee_save_to_cpickle,
    emcee_load_from_cpickle,
    emcee_flatchain,
    emcee_write_dummy_file,
    starting_point_load_from_cpickle,
    emcee_simpler_load_from_cpickle,
)
import pyorbit.subroutines.results_analysis as results_analysis
import os
import sys
import multiprocessing
from time import perf_counter, time

import pyorbit.common.gpu_backend as gpu_backend
# __all__ = ["pyorbit_emcee"]


def _fbatch_2d_results(mc, theta):
    """F-batch: per-walker (lnprob, log_priors) results for the emcee
    vectorize=True 2-D (nwalkers, ndim) ``log_prob_fn`` call.

    Cardinal rule (the batch must never change a fit, and the recorded blob
    must be bit-equal to the per-theta wrapper on EVERY row):

    * finite rows keep the batched (lnprob, log_priors);
    * every non-finite row resolves through the EXACT per-theta path for
      that row, and its blob (the per-theta log_priors) is what gets
      recorded. This is the F1 fix: for a finite-prior row whose batched
      likelihood is -inf, per-theta mode records the FINITE log_priors --
      the old ``blobs[bad] = -inf`` masking diverged from per-theta mode on
      exactly that class of rows;
    * the lnprob for a non-finite row is the batched value (non-finite) in
      both modes -- it is never flipped to finite here, so emcee's
      accept/reject stream is untouched.

    Returns the list of ``(lnprob, log_priors)`` tuples emcee 3's
    ``compute_log_prob`` expects (one per walker).
    """
    lnprobs = np.asarray(mc.lnprob_batch(theta), dtype=np.double)
    blobs = np.asarray(mc._lnprob_batch_priors(theta), dtype=np.double)
    bad = ~np.isfinite(lnprobs)
    if bad.any():
        for i in np.nonzero(bad)[0]:
            log_priors_i, _log_likelihood_i = mc.log_priors_likelihood(theta[i])
            blobs[i] = float(log_priors_i)
    return list(zip(lnprobs.tolist(), blobs.tolist()))


def _emcee_vectorize_gate(version_str):
    """F-batch emcee major-version gate (FIX 2).

    The 2-D vectorized contract used by :func:`_fbatch_2d_results` is only
    validated against emcee 3.x (3.1.6). The decision is a pure function of
    the version string so it can be unit-checked with any fake version.

    Returns ``(ok, message)``: ``ok`` is True only for the validated major;
    ``message`` is the single log line emitted (one line) when gating off.
    Never raises on a malformed version -- an unparseable version gates off.
    """
    try:
        major = int(str(version_str).strip().split(".")[0])
    except Exception:
        return False, (
            "emcee version '{0}' not validated for the 2-D vectorized "
            "path; falling back to per-theta".format(version_str or "unknown")
        )
    if major == 3:
        return True, ""
    return False, (
        "emcee {0} not validated for the 2-D vectorized path; "
        "falling back to per-theta".format(version_str)
    )


def _jax_in_use(mc=None):
    """True when JAX computes in this process (gpu: true, tinygp models): it has then started its threads.

    Importing PyORBIT imports JAX, which starts nothing; what counts is whether JAX has set up a back-end, which it
    does at its first computation. If this JAX cannot be asked, the answer is taken from the models of the fit.
    """
    if gpu_backend.gpu_enabled():
        return True
    bridge = sys.modules.get("jax._src.xla_bridge")
    if bridge is None:
        return False
    try:
        return bool(bridge.backends_are_initialized())
    except Exception:
        models = getattr(mc, "models", None) or {}
        return any("tinygp" in type(model).__module__ for model in models.values())


def _acf_workers(num_threads, mc=None):
    """Processes for the autocorrelation report of a save (the numbers do not depend on the count).

    Workers are forked only from a process in which JAX does not compute: JAX is multithreaded and a fork from
    such a process can deadlock (JAX warns about it). Asked at every report, because a model starts JAX when it
    is first evaluated.
    """
    return 1 if _jax_in_use(mc) else num_threads


def _fast_tinygp_requested(config_in):
    """PyORBIT-fast: use the batched tinygp likelihood also without a GPU.

    YAML   parameters: fast_tinygp_batch: True/False   (default False)
    env    PYORBIT_FAST_TINYGP=1   enables it
    With gpu: true it is used without asking (see pyorbit_emcee).
    """
    env = str(os.environ.get("PYORBIT_FAST_TINYGP", "")).strip().lower()
    if env in ("1", "true", "yes", "on", "y", "t"):
        return True
    try:
        return bool(config_in["parameters"].get("fast_tinygp_batch", False))
    except (KeyError, AttributeError, TypeError):
        return False


def _fast_vectorize_requested(config_in):
    """PyORBIT-fast: evaluate all the walkers in one call on threads (compiled
    log-probability) instead of one walker per call in a pool of processes.

    YAML   parameters: fast_vectorize: True/False   (default True)
    env    PYORBIT_FAST_VECTORIZE=0   disables it (pool of processes, as PyORBIT 12)
    """
    env = str(os.environ.get("PYORBIT_FAST_VECTORIZE", "")).strip().lower()
    if env in ("0", "false", "no", "off", "n", "f"):
        return False
    try:
        return bool(config_in["parameters"].get("fast_vectorize", True))
    except (KeyError, AttributeError, TypeError):
        return True


def _emcee_set_sampler_mode(sampler, vectorized):
    """Point an emcee 3 EnsembleSampler to the per-walker or to the vectorized
    module-level log-probability function.

    The sampler is always pickled in per-walker mode (log_priors_likelihood_blob,
    vectorize=False), as PyORBIT 12 does on the CPU, so that sampler.p can be
    continued by an unmodified PyORBIT and with PYORBIT_FAST=0; the vectorized
    mode is set again after every save and reload."""
    if sampler is None or not hasattr(sampler, "log_prob_fn"):
        return
    fn = log_priors_likelihood_blob_vectorized if vectorized else log_priors_likelihood_blob
    sampler.vectorize = bool(vectorized)
    if hasattr(sampler.log_prob_fn, "f"):
        sampler.log_prob_fn.f = fn
    else:
        from emcee.ensemble import _FunctionWrapper

        sampler.log_prob_fn = _FunctionWrapper(fn, None, None)
    if vectorized:
        sampler.pool = None


def _emcee_solver_option(config_in, key, default):
    """Read an option from the emcee solver section of the YAML (same section
    names as pars_input); ``default`` when it is not given."""
    value = default
    try:
        conf_solver = config_in["solver"]
        for conf_name in ["mcmc", "affine", "emcee"]:
            if (
                conf_name in conf_solver
                and conf_solver[conf_name] is not None
                and key in conf_solver[conf_name]
            ):
                value = conf_solver[conf_name][key]
    except (KeyError, TypeError, AttributeError):
        pass
    return value


def _emcee_chunk_lengths(nsteps_todo, nsave, thin, exact_nsteps):
    """Lengths of the successive ``run_mcmc`` calls when ``nsave`` > 0.

    ``exact_nsteps`` False: ``ceil(nsteps_todo / nsave)`` chunks of ``nsave``
    steps, i.e. up to ``nsave - 1`` steps more than requested (with
    nsteps 200000 and nsave 150000: 300000 steps).

    ``exact_nsteps`` True: chunks of ``nsave`` steps (rounded down to a
    multiple of ``thin``) and a last chunk with the remainder, the total being
    ``nsteps_todo`` rounded up to a multiple of ``thin``. emcee stores one
    sample every ``thin`` steps counted from the beginning of each ``run_mcmc``
    call, so chunk lengths that are multiples of ``thin`` keep the chain
    regularly thinned and ``completed_nsteps = chain.shape[1] * thin`` exact.
    """
    nsteps_todo = int(nsteps_todo)
    nsave = int(nsave)
    thin = max(1, int(thin))
    if not exact_nsteps:
        return [nsave] * int(np.ceil(nsteps_todo / nsave))
    total = int(np.ceil(nsteps_todo / thin)) * thin
    chunk = max(thin, (nsave // thin) * thin)
    lengths = [chunk] * (total // chunk)
    if total % chunk:
        lengths.append(total % chunk)
    return lengths


def pyorbit_emcee(config_in, input_datasets=None, return_output=None, *, _mpi_pool=None):

    try:
        import emcee
    except:
        print("ERROR: emcee not installed, this will not work")
        quit()

    moves_definition = {
        "stretch": emcee.moves.StretchMove,
        "differential_evolution": emcee.moves.DEMove,
        "de_snooker": emcee.moves.DESnookerMove,
        "de": emcee.moves.DEMove,
        "walk": emcee.moves.WalkMove,
        "gaussian": emcee.moves.GaussianMove,
        "kde": emcee.moves.KDEMove,
    }
    run_options = {
        name: _emcee_solver_option(config_in, name, default)
        for name, default in ModelContainerEmcee.run_option_defaults.items()
    }

    os.environ["OMP_NUM_THREADS"] = "1"
    parameters = config_in["parameters"]
    if _mpi_pool is None:
        try:
            num_threads = int(parameters.get("cpu_threads", multiprocessing.cpu_count()))
        except (TypeError, ValueError):
            print("Invalid cpu_threads, switching back to 1 CPU")
            num_threads = 1
        mp_context = multiprocessing.get_context(parameters.get("mp_method", "fork"))
    else:
        num_threads = 1

    @contextmanager
    def sampling_pool(use_process_pool):
        if _mpi_pool is not None:
            # MPIPool workers wait when the pool is constructed and exit when
            # rank zero closes it. Each MPI launch can therefore run one stage.
            with _mpi_pool() as pool:
                yield pool
        elif use_process_pool:
            if mp_context.get_start_method() != "fork":
                raise ValueError("PyDE + emcee process pools require parameters.mp_method: fork")
            with mp_context.Pool(num_threads) as pool:
                yield pool
        else:
            yield None

    optimize_dir_output = "./" + config_in["output"] + "/optimize/"
    pyde_dir_output = "./" + config_in["output"] + "/pyde/"
    emcee_dir_output = "./" + config_in["output"] + "/emcee/"

    reloaded_optimize = False
    reloaded_pyde = False
    reloaded_emcee = False

    emcee_skip_check = False

    try:
        mc, population, starting_point, theta_dict = pyde_load_from_cpickle(
            pyde_dir_output, prefix=""
        )
        reloaded_pyde = True
    except FileNotFoundError:
        pass

    try:
        (
            mc,
            starting_point,
            population,
            prob,
            sampler_chain,
            sampler_lnprobability,
            _,
            theta_dict,
            prior,
        ) = emcee_load_from_cpickle(emcee_dir_output)
        reloaded_emcee = True
    except FileNotFoundError:
        pass

    try:
        optimize_point, _, optimize_theta_dict = starting_point_load_from_cpickle(
            optimize_dir_output
        )
        reloaded_optimize = True
    except FileNotFoundError:
        pass

    print()
    print("reloaded_optimize: ", reloaded_optimize)
    print("reloaded_pyde: ", reloaded_pyde)
    print("reloaded_emcee: ", reloaded_emcee)
    print()
    if _mpi_pool is None:
        print("Number of multiprocessing workers:", num_threads)
        print("Multiprocessing method:", mp_context.get_start_method())

    safe_reload = parameters.get("safe_reload", False)
    if _mpi_pool is not None and not safe_reload:
        print("emcee_mpi requires safe_reload, setting it to True")
        safe_reload = True

    print("parameters/safe_reload:", safe_reload)
    print()

    if gpu_backend.gpu_enabled():
        # Forking a worker after the parent has used CUDA is unsafe, and JAX
        # already parallelizes on the GPU, so the multiprocessing pool adds
        # hazard with little gain. Force the single-process path (the
        # use_threading_pool guards below are disabled while the GPU is on).
        print("GPU enabled: single-process (use_threading_pool is ignored).")
        print()

    if reloaded_pyde or reloaded_emcee:
        previous_boundaries = mc.bounds

    if reloaded_emcee:
        if not run_options["store"]:
            raise ValueError("emcee store: false requires a new output name")
        stored_thin_by = mc.emcee_parameters.get("thin_by")
        if run_options["thin_by"] is not None and run_options["thin_by"] != stored_thin_by:
            raise ValueError("Use a new output name to change thin_by on an emcee chain")
        run_options["thin_by"] = stored_thin_by
        print("Requested steps:", mc.emcee_parameters["nsteps"])

        mc.emcee_parameters["completed_nsteps"] = int(
            sampler_chain.shape[1] * mc.emcee_parameters["thin"]
        )

        print("Completed:", mc.emcee_parameters["completed_nsteps"])
        pars_input(config_in, mc, input_datasets, reload_emcee=True)
        print("Total:", mc.emcee_parameters["nsteps"])

        """ There's no need to do anything"""
        flatchain = emcee_flatchain(
            sampler_chain, mc.emcee_parameters["nburn"], mc.emcee_parameters["thin"]
        )
        mc.model_setup()
        mc.print_model_info()
        mc.initialize_logchi2()

        results_analysis.print_bayesian_info(mc)

        results_analysis.print_integrated_ACF(
            sampler_chain, theta_dict, mc.emcee_parameters["thin"], workers=_acf_workers(num_threads, mc)
        )

        """ In case the current startin point comes from a previous analysis """
        mc.emcee_dir_output = emcee_dir_output

        if mc.emcee_parameters["nsteps"] <= mc.emcee_parameters["completed_nsteps"]:
            print("Reference Time: ", mc.reference_time)
            print()
            print("Dimensions = ", mc.ndim)
            print("Nwalkers = ", mc.emcee_parameters["nwalkers"])
            print("Dimensions = ", mc.ndim)
            print("Steps = ", mc.emcee_parameters["nsteps"])
            print()
            print("Original starting point of emcee:")
            print()

            results_analysis.results_summary(
                mc, starting_point, compute_lnprob=True, is_starting_point=True
            )

            print("emcee results:")
            print()

            results_analysis.results_summary(mc, flatchain)

            print()
            print("emcee completed")
            print()

            if return_output:
                return mc, sampler_chain, sampler_lnprobability
            else:
                return

    if reloaded_emcee:
        if not mc.include_priors and not mc.emcee_parameters.get("respects_include_priors"):
            # Earlier drivers included the prior regardless of the stored flag.
            # Continue the saved chain using the same target density.
            print("WARNING: continuing a legacy chain that was sampled with priors")
            mc.include_priors = True
        sampled = mc.emcee_parameters["completed_nsteps"]
        nsteps_todo = (
            mc.emcee_parameters["nsteps"] - mc.emcee_parameters["completed_nsteps"]
        )

        print("Resuming from a previous run:")
        print("Performed steps = ", mc.emcee_parameters["completed_nsteps"])
        print("Final # of steps = ", mc.emcee_parameters["nsteps"])
        print("Steps to be performed = ", nsteps_todo)
        print()

    else:
        mc = ModelContainerEmcee()
        pars_input(config_in, mc, input_datasets)
        thin_by = run_options["thin_by"]
        if thin_by is not None:
            if not isinstance(thin_by, int) or thin_by < 1:
                raise ValueError("emcee thin_by must be a positive integer")
            thin = _emcee_solver_option(config_in, "thin", None)
            if thin is not None and thin != thin_by:
                raise ValueError("Set emcee thin or thin_by, or give them the same value")
            mc.emcee_parameters.update(thin=thin_by, thin_by=thin_by)
        if not run_options["store"] and mc.emcee_parameters["nsave"] > 0:
            raise ValueError("emcee store: false requires nsave: 0")
        mc.emcee_parameters["parameter_names"] = _emcee_solver_option(
            config_in, "parameter_names", mc.sampler_option_defaults["parameter_names"]
        )

        if (
            mc.pyde_parameters["shutdown_jitter"]
            or mc.emcee_parameters["shutdown_jitter"]
        ):
            for dataset_name, dataset in mc.dataset_dict.items():
                dataset.shutdown_jitter()

        # keep track of which version has been used to perform emcee computations
        mc.emcee_parameters["version"] = emcee.__version__[0]
        mc.emcee_parameters["respects_include_priors"] = True

        mc.model_setup()
        mc.print_model_info()
        mc.boundaries_setup()
        mc.initialize_logchi2()

        results_analysis.print_bayesian_info(mc)

        mc.pyde_dir_output = pyde_dir_output
        mc.emcee_dir_output = emcee_dir_output

        mc.emcee_parameters["nwalkers"] = mc.ndim * mc.emcee_parameters["npop_mult"]
        if mc.emcee_parameters["nwalkers"] % 2 == 1:
            mc.emcee_parameters["nwalkers"] += 1

        os.makedirs(mc.emcee_dir_output, exist_ok=True)

        state = None
        sampled = 0
        nsteps_todo = mc.emcee_parameters["nsteps"]

    emcee_input_moves = mc.emcee_parameters.get("moves", "stretch")

    if not reloaded_emcee:
        move_weights = (
            emcee_input_moves if isinstance(emcee_input_moves, dict) else {emcee_input_moves: 1.0}
        )
        if not move_weights or move_weights.keys() - moves_definition.keys():
            raise ValueError(
                "Invalid emcee moves {!r}. Available moves: {}".format(
                    emcee_input_moves, ", ".join(moves_definition)
                )
            )
        move_options = _emcee_solver_option(config_in, "move_options", mc.sampler_option_defaults["move_options"]) or {}
        if move_options.keys() - move_weights.keys():
            raise ValueError("emcee move_options keys must name moves selected in moves")
        if "gaussian" in move_weights and "cov" not in move_options.get("gaussian", {}):
            raise ValueError("emcee move_options.gaussian requires cov")
        emcee_moves = [
            (moves_definition[name](**move_options.get(name, {})), weight)
            for name, weight in move_weights.items()
        ]

    parameter_names = mc.emcee_parameters.get("parameter_names")
    parameter_indices = (
        parameter_names if isinstance(parameter_names, dict)
        else {name: index for index, name in enumerate(parameter_names or [])}
    )

    legacy_options = ("multirun", "multirun_iter")
    if any(_emcee_solver_option(config_in, key, None) is not None for key in legacy_options):
        print("WARNING: multirun and multirun_iter are unused by emcee")

    global log_priors_likelihood

    def log_priors_likelihood(theta):
        return mc(theta)

    global log_priors_likelihood_blob

    def log_priors_likelihood_blob(theta):
        if isinstance(theta, dict):
            coordinates = np.empty(mc.ndim)
            for name, indices in parameter_indices.items():
                coordinates[indices] = theta[name]
            theta = coordinates
        log_priors, log_likelihood = mc.log_priors_likelihood(theta)
        if not mc.include_priors:
            return log_likelihood, 0.0
        return log_priors + log_likelihood, log_priors

    """ F-batch (GPU-only, additive): when the container is structurally
        batchable on GPU, route the full (nwalkers, ndim) batch through the
        proven mc.lnprob_batch() seam -- ONE jitted dispatch for the whole
        ensemble instead of one per walker -- via emcee 3 vectorize=True.

        Cardinal rule: strictly additive. The per-theta blob wrapper above
        stays the exact fallback: every container that is not
        GPU-batchable (gpu disabled, priors excluded from lnprob, or a
        structure without a proven batch counterpart) keeps today's
        vectorize=False behaviour, byte-identical. lnprob_batch is never
        allowed to raise: any un-batchable term falls back to the exact
        per-theta evaluations internally (logged with the triggering term).

        Gating: include_priors must be True because lnprob_batch returns
        (priors + likelihood) exactly like the per-theta blob wrapper only
        in that case (its parity proof covers that setting).

        Blob parity (F1 fixed): emcee State iteration (and the 4-way unpack
        in the run_mcmc call below, plus pyde/getresults "sampler_lnprior")
        expects the legacy per-walker (lnprob, log_priors) tuples. The
        recorded blob is now identical in both modes on EVERY row: finite
        rows use the batched log_priors (same closed-form return_priors
        calls, same order -- bit-equal), and every non-finite row resolves
        through the exact per-theta path, so its blob is the per-theta
        log_priors (finite for finite-prior/-inf-likelihood positions,
        -inf for out-of-bounds). Fit, chain, positions, lnprob and
        acceptance are identical in both modes.

        emcee version gate: the 2-D vectorized contract is only validated
        on emcee 3.x; any other emcee major logs one line and falls back
        to the per-theta path (no crash, no dependency change). """
    emcee_vectorize = False
    if parameter_names is None and gpu_backend.gpu_enabled() and bool(getattr(mc, "include_priors", True)):
        try:
            _batch_ok, _batch_why = mc._lnprob_batch_supported()
        except Exception:
            _batch_ok, _batch_why = False, "gate check failed"
        emcee_vectorize = bool(_batch_ok)
        if emcee_vectorize:
            _gate_ok, _gate_msg = _emcee_vectorize_gate(
                getattr(emcee, "__version__", "")
            )
            if not _gate_ok:
                emcee_vectorize = False
                _batch_why = _gate_msg
        if emcee_vectorize:

            def log_priors_likelihood_blob(theta):
                theta = np.asarray(theta)
                if theta.ndim == 2:
                    # emcee vectorize=True passes the full (nwalkers, ndim)
                    # batch -> per-walker (lnprob, log_priors) in one dispatch
                    try:
                        return _fbatch_2d_results(mc, theta)
                    except Exception:
                        # cardinal rule: exact per-theta semantics, never a raise
                        out = []
                        for row in theta:
                            lp, ll = mc.log_priors_likelihood(row)
                            out.append((lp + ll, lp))
                        return out
                # 1-D (defensive; emcee vectorize=True never sends it here)
                log_priors, log_likelihood = mc.log_priors_likelihood(theta)
                return log_priors + log_likelihood, log_priors
        else:
            print(
                "emcee: F-batch vectorized lnprob not available "
                "({0}) -- using the per-theta path".format(
                    "gpu disabled or priors excluded"
                    if not (
                        gpu_backend.gpu_enabled()
                        and bool(getattr(mc, "include_priors", True))
                    )
                    else _batch_why
                )
            )

    """ PyORBIT-fast (CPU): compiled log-probability, checked here against the
        Python implementation before any pool is created (forked workers inherit
        it). When it is available, all the walkers of a step are evaluated in one
        call on cpu_threads threads (emcee and PyDE vectorize=True) and no pool
        of processes is used. Same values as the per-walker functions above. """
    global log_priors_likelihood_vectorized

    def log_priors_likelihood_vectorized(thetas):
        log_priors, log_likelihood = mc.fast_logprob_batch(thetas)
        return log_priors + log_likelihood if mc.include_priors else log_likelihood

    global log_priors_likelihood_blob_vectorized

    def log_priors_likelihood_blob_vectorized(thetas):
        thetas = np.asarray(thetas, dtype=np.double)
        if thetas.ndim != 2:
            return log_priors_likelihood_blob(thetas)
        log_priors, log_likelihood = mc.fast_logprob_batch(thetas)
        if not mc.include_priors:
            log_priors = np.zeros_like(log_likelihood)
        # one (lnprob, log_priors) tuple per walker, as the per-walker function
        return list(zip((log_priors + log_likelihood).tolist(), log_priors.tolist()))

    fast_available = False
    fast_vectorize = False
    _gate_ok, _gate_msg = _emcee_vectorize_gate(getattr(emcee, "__version__", ""))
    fast_vectorize_ok = (
        _mpi_pool is None
        and parameter_names is None
        and _fast_vectorize_requested(config_in)
        and _gate_ok
        and mc.emcee_parameters.get("version", "3") != "2"
    )
    # tinygp multidimensional quasi-periodic GP: the compiled kernel does everything but
    # the GP term on the CPU, and the GP terms of all the walkers of a batch go to one
    # JAX call (pyorbit.fast.tinygp_batch). Used with gpu: true, where that call runs on
    # the GPU. On the CPU a dense GP gains nothing from the batch (and the pool of
    # processes of PyORBIT 12 is then the faster way), so there it is used only on
    # request: parameters: fast_tinygp_batch: True, or PYORBIT_FAST_TINYGP=1. Only for
    # the vectorized evaluation: with one walker per call the code of PyORBIT 12 is kept.
    fast_batched_gp = False
    if fast_vectorize_ok and (gpu_backend.gpu_enabled() or _fast_tinygp_requested(config_in)):
        try:
            from pyorbit import fast as _pyorbit_fast

            fast_batched_gp = bool(_pyorbit_fast.batched_gp_candidate(mc))
        except Exception:
            fast_batched_gp = False
    if _mpi_pool is None and (fast_batched_gp or not gpu_backend.gpu_enabled()):
        fast_available = mc.fast_setup(verbose=True, batched_gp=fast_batched_gp)
        fast_vectorize = fast_available and fast_vectorize_ok
    print("PyORBIT-fast compiled likelihood available:", fast_available)
    if fast_vectorize:
        from pyorbit import fast as pyorbit_fast

        fast_threads = pyorbit_fast.set_num_threads(num_threads)
        print(
            "PyORBIT-fast vectorized evaluation: True, threads used:",
            fast_threads,
            "(no multiprocessing pool)",
        )
    else:
        print("PyORBIT-fast vectorized evaluation: False")
    print()

    if reloaded_emcee:
        state, sampler = emcee_simpler_load_from_cpickle(emcee_dir_output)
        if fast_vectorize or _mpi_pool is not None:
            _emcee_set_sampler_mode(sampler, fast_vectorize)

    """
      emcee:
    npop_mult: 4
    nsteps: 20000
    nburn: 7000
    nsave: 5000
    thin: 100
    moves: 
      de: 0.5
      de_snooker: 0.5
    """

    print("Include priors: ", mc.include_priors)
    print()
    print("Reference Time: ", mc.reference_time)
    print()
    print("Dimensions = ", mc.ndim)
    print("Nwalkers = ", mc.emcee_parameters["nwalkers"])
    print("Moves = ", emcee_input_moves)
    print()

    if mc.emcee_parameters["version"] == "2":
        mc.emcee_parameters["use_threading_pool"] = False

    progress_bar = bool(
        _emcee_solver_option(config_in, "progress_bar", True)
        and parameters.get("progress_bar", True)
    )

    if reloaded_emcee:
        sys.stdout.flush()
        pass
    elif reloaded_pyde:
        theta_dict_legacy = theta_dict.copy()
        population_legacy = population.copy()
        if len(population_legacy) != mc.emcee_parameters["nwalkers"]:
            raise ValueError(
                "Saved PyDE population has {} walkers, but emcee requires {}. "
                "Match solver.pyde.npop_mult and solver.emcee.npop_mult, "
                "or use a new output name.".format(
                    len(population_legacy), mc.emcee_parameters["nwalkers"]
                )
            )

        theta_dict = results_analysis.get_theta_dictionary(mc)
        population = np.zeros(
            [mc.emcee_parameters["nwalkers"], mc.ndim], dtype=np.double
        )

        for theta_name, theta_i in theta_dict.items():
            population[:, theta_i] = population_legacy[:, theta_dict_legacy[theta_name]]
            mc.bounds[theta_i] = previous_boundaries[theta_dict_legacy[theta_name]]

        starting_point = np.median(population, axis=0)
        # print(starting_point)
        # print(population)

        print("Using previous population as starting point. ")
        print()
        sys.stdout.flush()

    elif mc.starting_point_flag or reloaded_optimize:
        if reloaded_optimize:
            print("Using the output from a previous optimize run as starting point")
            theta_dict = results_analysis.get_theta_dictionary(mc)
            starting_point = np.empty(mc.ndim)
            for name, index in theta_dict.items():
                starting_point[index] = optimize_point[optimize_theta_dict[name]]
        else:
            print("Using user-defined starting point from YAML file")
            mc.starting_points_setup()
            starting_point = mc.starting_point

        population = np.zeros(
            [mc.emcee_parameters["nwalkers"], mc.ndim], dtype=np.double
        )

        for jj, val in enumerate(starting_point):
            if np.isfinite(val):
                if mc.emcee_parameters.get("starts_relative_dispersion", True):
                    if val == 0.00:
                        population[:, jj] = np.random.normal(
                            val, 0.0001, size=mc.emcee_parameters["nwalkers"]
                        )
                    else:
                        population[:, jj] = np.random.normal(
                            val,
                            np.abs(val) * 0.0001,
                            size=mc.emcee_parameters["nwalkers"],
                        )
                else:
                    population[:, jj] = np.random.normal(
                        val, 0.0001, size=mc.emcee_parameters["nwalkers"]
                    )

            else:
                population[:, jj] = np.random.uniform(
                    mc.bounds[jj, 0],
                    mc.bounds[jj, 1],
                    size=mc.emcee_parameters["nwalkers"],
                )

        # for ii in range(0, mc.emcee_parameters['nwalkers']):
        #    population[ii, :] = np.random.normal(starting_point, 0.0000001)
        # for ii in range(0, mc.emcee_parameters['nwalkers']):
        #     print(population[ii, :])

        print("to write a synthetic population extremely close to the starting values.")
        print("Undefined values have a uniform random value withing the boundaries.")
        print("WARNING: Initial state check of emcee will ne skipped")
        print()
        emcee_skip_check = True
        sys.stdout.flush()

    else:
        """ None of the previous cases has been satisfied, we have to run PyDE """
        try:
            from pyde.de import DiffEvol
        except (ModuleNotFoundError, ImportError):
            print(
                "ERROR! PyDE is not installed, run first with optimize instead of emcee"
            )
            quit()

        time_start_pyde = time()

        os.makedirs(mc.pyde_dir_output, exist_ok=True)
        use_pyde_process_pool = (
            mc.pyde_parameters["use_threading_pool"]
            and not gpu_backend.gpu_enabled()
            and not fast_vectorize
        )
        print("PyDE running")
        if _mpi_pool is not None:
            print("Using MPI for PyDE")
        elif fast_vectorize:
            print("Using PyORBIT-fast vectorized evaluation for PyDE")
        else:
            print("Using multiprocessing pool for PyDE:", use_pyde_process_pool)
        sys.stdout.flush()

        pyde_options = {"vectorize": True} if fast_vectorize else {}
        with sampling_pool(use_pyde_process_pool) as pool:
            if pool is not None:
                pyde_options["pool"] = pool
            de = DiffEvol(
                log_priors_likelihood_vectorized if fast_vectorize else log_priors_likelihood,
                mc.bounds,
                mc.emcee_parameters["nwalkers"],
                maximize=True,
                **pyde_options,
            )
            de.optimize(int(mc.pyde_parameters["ngen"]))

        population = de.population
        starting_point = np.median(population, axis=0)

        theta_dict = results_analysis.get_theta_dictionary(mc)

        """ bounds redefinition and fix for PyDE anomalous results """
        if mc.recenter_bounds_flag:
            pyde_save_to_pickle(
                mc, population, starting_point, theta_dict, prefix="orig"
            )

            mc.recenter_bounds(starting_point)
            population = mc.fix_population(starting_point, population)
            starting_point = np.median(population, axis=0)

            print("Boundaries redefined after PyDE output")

        pyde_save_to_pickle(mc, population, starting_point, theta_dict)

        time_end_pyde = time()
        print(
            "PyDE completed, it took {0:12.1f} seconds".format(
                time_end_pyde - time_start_pyde
            )
        )
        print()
        sys.stdout.flush()

        if safe_reload:
            print(" safe_reload flag on True, the program will now quit ")
            print(" You have to relaunch it again in order for emcee to work properly")
            print(" No worries, your PyDE results have been saved!")
            quit()

    if reloaded_emcee:
        print("Original starting point of emcee:")
        print()

    results_analysis.results_summary(
        mc, starting_point, compute_lnprob=not (safe_reload), is_starting_point=True
    )
    sys.stdout.flush()

    print()
    print("*************************************************************")
    print()
    print("Running emcee")
    print()
    print("emcee version: ", emcee.__version__)
    if mc.emcee_parameters["version"] == "2":
        print("WARNING: upgrading to version 3 is strongly advised")
    if _mpi_pool is not None:
        print("Using MPI for emcee")
    print()

    if reloaded_emcee:
        print("Using reloaded sampler")
        print()
    else:
        emcee_vec_kwargs = {"vectorize": True} if emcee_vectorize else {}
        if emcee_vectorize:
            print(
                "emcee: vectorize=True -- F-batch lnprob (whole ensemble, "
                "one dispatch per step)"
            )
            print()
        sampler = emcee.EnsembleSampler(
            mc.emcee_parameters["nwalkers"],
            mc.ndim,
            log_priors_likelihood_blob,
            moves=emcee_moves,
            blobs_dtype=_emcee_solver_option(config_in, "blobs_dtype", mc.sampler_option_defaults["blobs_dtype"]),
            parameter_names=parameter_names,
            **emcee_vec_kwargs,
        )
        seed = _emcee_solver_option(config_in, "seed", mc.sampler_option_defaults["seed"])
        if seed is not None:
            sampler.random_state = np.random.RandomState(seed).get_state()
        if fast_vectorize:
            print("Using PyORBIT-fast vectorized evaluation for emcee (vectorize=True)")
            print()
            _emcee_set_sampler_mode(sampler, True)

    # a pool of processes only when the walkers are not evaluated on threads
    use_process_pool = (
        mc.emcee_parameters["use_threading_pool"]
        and not gpu_backend.gpu_enabled()
        and not fast_vectorize
    )

    if _mpi_pool is None:
        print("Using multiprocessing pool for emcee:", use_process_pool)

    def _run_mcmc(population, nsteps, state):
        iterations = int(nsteps)
        thin_by = run_options["thin_by"]
        if thin_by is None:
            thinning = {"thin": mc.emcee_parameters["thin"]}
        else:
            if iterations % thin_by:
                raise ValueError("emcee chunks must be multiples of thin_by when exact_nsteps is false")
            iterations //= thin_by
            thinning = {"thin_by": thin_by}
        skip_check = run_options["skip_initial_state_check"]
        if skip_check is None:
            skip_check = emcee_skip_check
        with sampling_pool(use_process_pool) as pool:
            sampler.pool = pool
            try:
                return sampler.run_mcmc(
                    population,
                    iterations,
                    rstate0=state,
                    progress=progress_bar,
                    progress_kwargs=run_options["progress_kwargs"],
                    tune=run_options["tune"],
                    store=run_options["store"],
                    skip_initial_state_check=skip_check,
                    **thinning,
                )
            finally:
                sampler.pool = None

    def _save_sampler(population, prob, state, theta_dict, sampled):
        # sampler.p in per-walker mode (see _emcee_set_sampler_mode)
        if fast_vectorize:
            _emcee_set_sampler_mode(sampler, False)
        try:
            emcee_save_to_cpickle(
                mc,
                starting_point,
                population,
                prob,
                state,
                sampler,
                theta_dict,
                samples=sampled,
            )
        finally:
            if fast_vectorize:
                _emcee_set_sampler_mode(sampler, True)

    # solver/emcee/exact_nsteps (default True): run the number of steps asked
    # for, not ceil(nsteps / nsave) * nsave. False gives the previous behaviour.
    exact_nsteps = bool(_emcee_solver_option(config_in, "exact_nsteps", True))
    sampling_started = perf_counter()

    if mc.emcee_parameters["nsave"] > 0:
        print("Saving temporary steps")
        print()
        chunk_lengths = _emcee_chunk_lengths(
            nsteps_todo,
            mc.emcee_parameters["nsave"],
            mc.emcee_parameters["thin"],
            exact_nsteps,
        )
        if exact_nsteps:
            legacy_total = int(
                np.ceil(int(nsteps_todo) / int(mc.emcee_parameters["nsave"]))
            ) * int(mc.emcee_parameters["nsave"])
            print(
                "solver/emcee/exact_nsteps: True -> {0:d} steps to be performed, "
                "saved every {1:d} steps".format(
                    int(np.sum(chunk_lengths)),
                    int(chunk_lengths[0]) if chunk_lengths else 0,
                )
            )
            if legacy_total != int(np.sum(chunk_lengths)):
                print(
                    "   (exact_nsteps: False would run {0:d} steps "
                    "= ceil({1:d} / nsave) * nsave)".format(
                        legacy_total, int(nsteps_todo)
                    )
                )
            print()

        target_steps = sampled + nsteps_todo
        for nsteps_chunk in chunk_lengths:
            population, prob, state, prior = _run_mcmc(population, nsteps_chunk, state)

            sampled += int(nsteps_chunk)
            theta_dict = results_analysis.get_theta_dictionary(mc)
            _save_sampler(population, prob, state, theta_dict, sampled)

            flatchain = emcee_flatchain(
                sampler.chain, mc.emcee_parameters["nburn"], mc.emcee_parameters["thin"]
            )

            results_analysis.print_integrated_ACF(
                sampler.chain, theta_dict, mc.emcee_parameters["thin"], workers=_acf_workers(num_threads, mc)
            )

            results_analysis.results_summary(mc, flatchain)

            print()
            print(sampled, "  steps completed, average lnprob:, ", np.median(prob))
            print()
            sys.stdout.flush()

            if safe_reload:
                status = "completed" if sampled >= target_steps else "paused"
                elapsed = perf_counter() - sampling_started
                print(f"emcee {status}, it took {elapsed:12.1f} seconds")
                print(" safe_reload flag on True, the program will now quit ")
                print(
                    " You have to relaunch it again in order for emcee to work properly"
                )
                print(" No worries, your PyDE results have been saved!")
                quit()

            # It turns out that reloading the sampler from the file will
            # result in faster parallelization...
            state, sampler = emcee_simpler_load_from_cpickle(emcee_dir_output)
            if fast_vectorize:
                _emcee_set_sampler_mode(sampler, True)

    else:
        if exact_nsteps:
            # emcee stores nsteps // thin samples: a multiple of thin keeps
            # completed_nsteps = chain.shape[1] * thin >= nsteps (no spurious resume)
            thin_int = max(1, int(mc.emcee_parameters["thin"]))
            nsteps_todo = int(np.ceil(int(nsteps_todo) / thin_int)) * thin_int

        population, prob, state, prior = _run_mcmc(population, nsteps_todo, state)
        if not run_options["store"]:
            elapsed = perf_counter() - sampling_started
            print(f"emcee completed, it took {elapsed:12.1f} seconds (store: false)")
            return (mc, None, None) if return_output else None

        sampled += nsteps_todo

        theta_dict = results_analysis.get_theta_dictionary(mc)
        _save_sampler(population, prob, state, theta_dict, sampled)

        flatchain = emcee_flatchain(
            sampler.chain, mc.emcee_parameters["nburn"], mc.emcee_parameters["thin"]
        )

        results_analysis.print_integrated_ACF(
            sampler.chain, theta_dict, mc.emcee_parameters["thin"], workers=_acf_workers(num_threads, mc)
        )

        results_analysis.results_summary(mc, flatchain)

    print()
    elapsed = perf_counter() - sampling_started
    print(f"emcee completed, it took {elapsed:12.1f} seconds")
    print()

    """ A dummy file is written to let the cpulimit script to proceed with the next step
        Nopt sure if this step is needed anymore
    """
    emcee_write_dummy_file(mc)

    if return_output:
        return mc, sampler.chain, sampler.lnprobability
