from __future__ import print_function
from __future__ import print_function
#from pyorbit.classes.common import *
from pyorbit.classes.model_container_nautilus import ModelContainerNautilus
from pyorbit.subroutines.input_parser import yaml_parser, pars_input
from pyorbit.subroutines.io_subroutines import nested_sampling_save_to_cpickle, \
    nested_sampling_load_from_cpickle, nested_sampling_write_dummy_file, \
    nautilus_results_save_to_cpickle, nautilus_results_load_from_cpickle, \
    nautilus_sampler_save_to_cpickle, nautilus_sampler_load_from_cpickle

import pyorbit.subroutines.results_analysis as results_analysis
import os
import sys
import time
import pickle
import signal
import argparse
import numpy as np
import multiprocessing
from functools import partial
import matplotlib.pyplot as plt
from pyorbit.subroutines.common import np, nested_sampling_prior_compute
from pyorbit.subroutines.common import sine_angle_to_sampler, cosine_angle_to_sampler

__all__ = ["pyorbit_nautilus"]

"""
def show(filepath):
    # open the output (pdf) file for the user
    if os.name == 'mac': subprocess.call(('open', filepath))
    elif os.name == 'nt': os.startfile(filepath)
"""

# What this driver does differently from the one of PyORBIT 12.0.1
#
# nautilus itself is not changed, and neither is the run: with the same random
# seed the points, the bounds, log Z and the posterior are those of the PyORBIT 12
# driver (nautilus is deterministic given its seed, the size of its sampler pool
# and its batch size; all three are kept). What changes is the work around it.
#
#  1. Checkpoints. nautilus rewrites the whole checkpoint.hdf5 after every new
#     bound and updates it in place after every batch of ~100 likelihood calls.
#     Neither write is atomic: a job killed in the middle (the run limit of the
#     batch system) can leave a file that cannot be read, and then every restart
#     fails. Here the checkpoint is written as a whole to a temporary file that
#     is then renamed, at most every checkpoint_every seconds
#     (solver/nested_sampling/checkpoint_every, default 60; never more often
#     than 10 times the time the last write took), at the end of the run, and
#     when the run is asked to stop. The file has the format of nautilus: either
#     driver can continue it.
#  2. Likelihood. With the compiled likelihood (pyorbit.fast) a batch is
#     evaluated in one call on threads, through the vectorized interface of
#     nautilus, which also transforms the batch from the unit cube in one call
#     per parameter instead of one call per parameter and point. The pool
#     nautilus uses for its own work (network training, sampling of the bounds)
#     is still a pool of processes of the same size. Switched off by
#     PYORBIT_FAST_VECTORIZE=0 or parameters/fast_vectorize: False.
#     The pool is created here so that its workers ignore the signals that ask
#     the run to stop; the driver ends them itself, and stops with a message if
#     one of them dies (multiprocessing would wait for ever).
#  3. Status line. nautilus prints two or three status records per batch, each
#     of which sorts every stored likelihood value during the exploration. Here
#     at most one transient record per status_every seconds is printed
#     (solver/nested_sampling/status_every, default 1; 0 = every record); the
#     header and the final record are always printed.
#  4. Stopping. SIGUSR2 (run limit of LSF), SIGTERM and SIGINT make the run stop
#     after the current batch (or the bound under construction), save its
#     checkpoint and exit with status 128 + signal; started again in the same
#     directory, the sampler continues where it stopped, with the same random
#     stream. A second SIGTERM or SIGINT ends the run at once, from the last
#     periodic checkpoint.
#  5. Start-up checks. A checkpoint whose model container is missing or cannot
#     be read is reported instead of silently starting another run (the bare
#     except of PyORBIT 12 built a new model in that case); results.p is
#     written to a temporary file and renamed.
#  6. solver/nested_sampling/seed: <int> makes a run reproducible.
#  7. solver/nested_sampling/nautilus_options: {...} passes other settings of
#     nautilus: n_update, n_like_new_bound, enlarge_per_dim, n_points_min,
#     split_threshold, neural_network_kwargs, n_batch (sampler) and f_live,
#     n_shell, n_eff, n_like_max (run). Unlike everything above they change
#     the sampling.
#  8. f_live, which nautilus recomputes from all stored points after every batch
#     of the exploration (a cost that grows with the square of the number of
#     calls), is updated from the points added since the last evaluation; see
#     the comment in the sampler class. The decision it is used for is always
#     taken with the value of nautilus.
#  9. A Gaussian prior on a parameter sampled in a logarithmic (or sine, cosine)
#     space is accepted, with the transformation the other nested samplers of
#     PyORBIT use; PyORBIT 12 stops with "not implemented yet". The standard
#     activity model (Gaussian prior on Oamp, sampled in Log_Base2) is such a case.
# 10. Two optional speed-ups of nautilus' own work, the building of the bounds,
#     which is most of a run once the likelihood is compiled, and a sub-option of
#     the first. All are OFF unless asked for in solver/nested_sampling/nautilus_options:
#       fast_bounds: true        nautilus_fast_bounds.py: the ellipsoid work, the
#                                passes over the stored points and the shell
#                                association with less repetition, the outer bound
#                                built while the networks train. Same numbers as
#                                nautilus: the run is the same, bit for bit.
#       fast_trainer: float32    nautilus_fast_mlp.py: the network training of
#                    | float64   scikit-learn (same model, same Adam steps, same
#                                stopping rule) as a compiled loop. The rounding
#                                differs, so the networks, the bounds and the
#                                sampling path differ from the default run, as
#                                with another seed. Checkpoints stay readable by
#                                every variant and by PyORBIT 12.
#       speculate: auto | true   (with fast_bounds; 2026-12-09) start the network
#                                training before the split attempt of the first
#                                union, so the attempt (one core) runs beside the
#                                training. Same numbers. A wasted start (the union
#                                does split) costs one training; auto speculates
#                                only while the last attempt took >= 5 % of the
#                                last training, i.e. early in a fit (not on the
#                                first bound of a job: nothing measured yet).
#                                No effect without a process pool. Default false.

_CORRUPT_PICKLE_ERRORS = (pickle.UnpicklingError, EOFError)

_DEFAULT_CHECKPOINT_EVERY = 60

# versions of nautilus whose f_live is the formula the incremental update follows
_F_LIVE_VERSIONS = ('1.0.5', '1.0.6')

_SAMPLER_OPTIONS = ('n_update', 'n_like_new_bound', 'enlarge_per_dim', 'n_points_min', 'split_threshold',
                    'neural_network_kwargs', 'n_batch') + tuple(ModelContainerNautilus.sampler_option_defaults)
_RUN_OPTIONS = ('f_live', 'n_shell', 'n_eff', 'n_like_max') + tuple(ModelContainerNautilus.run_option_defaults)
_SPEEDUP_OPTIONS = ('fast_bounds', 'fast_trainer', 'speculate')


class _SpaceDistribution(object):
    """A prior given for the value of a parameter that is sampled in another space
    (a logarithm, the sine or the cosine of an angle). nautilus.Prior asks a
    distribution for isf only; this one returns it in the space of the sampler:
    the values nested_sampling_prior_compute gives the other nested samplers,
    f(norm.ppf(u)) with f the function of the space."""

    spaces = ('Log_Base2', 'Logarithmic', 'Log_Base10', 'Log_Natural', 'Sine_Angle', 'Cosine_Angle')

    def __init__(self, dist, space):
        if space not in self.spaces:
            raise ValueError('no transformation for the space {0!r}'.format(space))
        self.dist = dist
        self.space = space

    def isf(self, q):
        x = self.dist.isf(q)
        if self.space in ('Log_Base2', 'Logarithmic'):
            return np.log2(x)
        if self.space == 'Log_Base10':
            return np.log10(x)
        if self.space == 'Log_Natural':
            return np.log(x)
        if self.space == 'Sine_Angle':
            return sine_angle_to_sampler(x)
        return cosine_angle_to_sampler(x)


class _StopRun(Exception):
    """raised at a point where the state of the sampler is consistent and saved"""

    def __init__(self, signum):
        Exception.__init__(self, 'stopped by signal {0}'.format(signum))
        self.signum = signum


def _build_nautilus_priors(mc, theta_info):
    from scipy.stats import norm, gamma
    from nautilus import Prior

    joint = mc.joint_prior_plan()
    if joint.groups:
        from pyorbit.samplers.nautilus_joint_prior import NautilusJointPrior
        nautilus_priors = NautilusJointPrior(mc, theta_info)
    else:
        nautilus_priors = Prior()

    for key, value in theta_info.items():
        if value[0] in joint.indices:
            # The joint block transforms this cube coordinate together with its peers.
            nautilus_priors.add_parameter(key)
            continue

        # PyORBIT 12 stops here for every prior other than Uniform on a parameter that
        # is not sampled in the Linear space. A Gaussian prior is accepted now, with
        # the transformation nested_sampling_prior_compute applies for the other
        # nested samplers (_SpaceDistribution); the other cases still stop, with a
        # non-zero exit status.
        if value[1][0] != 'Uniform' and value[3] != 'Linear' \
                and not (value[1][0] == 'Gaussian' and value[3] in _SpaceDistribution.spaces):
            print(f"ERROR for parameter {key}: non-Linear exploration of parameter with non-Uniform priors not implemented yet")
            print(f"Please change to spaces: pam: Linear  for all parameters with non-Uniform priors, or change the priors to Uniform" )
            sys.exit(1)


        if value[1][0] == 'Uniform':
            nautilus_priors.add_parameter(key, dist=(value[1][2][0], value[1][2][1]))
        elif value[1][0] == 'Gaussian' and value[3] != 'Linear':
            nautilus_priors.add_parameter(key, dist=_SpaceDistribution(
                norm(loc=value[1][1][0], scale=value[1][1][1]), value[3]))
            print('{0}: Gaussian prior on the value, sampled in the {1} space (PyORBIT 12 stops here; the '
                  'transformation is that of the other nested samplers)'.format(key, value[3]))
        elif value[1][0] == 'Gaussian':
            nautilus_priors.add_parameter(key, dist=norm(loc=value[1][1][0], scale=value[1][1][1]))
        elif value[1][0] == 'Gamma':
            nautilus_priors.add_parameter(key, dist=gamma(a=value[1][1][0], scale=value[1][1][1]))
        elif value[1][0] == 'Delta':
            nautilus_priors.add_parameter(key, dist=value[1][1][0])
        else:
            raise ValueError(f"Unknown prior type {value[0]} for parameter {key}")
    return nautilus_priors


def _nautilus_loglikelihood(dictionary, mc, theta_columns):
    theta = np.empty(mc.ndim)
    for name, column in theta_columns:
        theta[column] = dictionary[name]
    return mc.nautilus_call(theta)


def _install_speedups(fast_trainer, fast_bounds, speculate, parallel, *, warmup=True):
    trainer = bounds = None
    if fast_trainer:
        from pyorbit.samplers import nautilus_fast_mlp as trainer

        trainer.install(backend='numba', dtype=fast_trainer, do_warmup=warmup)
    if fast_bounds:
        from pyorbit.samplers import nautilus_fast_bounds as bounds

        bounds.install(threads=parallel, speculate=speculate, f32=False)
    return trainer, bounds


def _pool_worker(likelihood=None, speedups=None):
    """Initializer of the workers of the process pool. The batch system (and a
    terminal) signals every process of the job. A signal that asks the run to
    stop (SIGUSR2 at the run limit of LSF, SIGINT, SIGTERM) must not kill the
    workers: the main process would wait for ever for the result of the task
    they were running, and a worker killed while it waits for a task keeps the
    lock of the task queue, which blocks the pool and the interpreter at exit.
    The workers ignore these signals; the driver ends them (_end_pool), and the
    kernel ends them if the driver dies. With a likelihood, the worker keeps it
    the way the pool of nautilus does (nautilus.pool.likelihood_worker)."""
    for signum in (signal.SIGINT, signal.SIGUSR2, signal.SIGTERM):
        signal.signal(signum, signal.SIG_IGN)
    try:
        import ctypes
        # PR_SET_PDEATHSIG: SIGKILL when the process that started this worker is gone
        ctypes.CDLL('libc.so.6', use_errno=True).prctl(1, int(signal.SIGKILL), 0, 0, 0)
        if os.getppid() == 1:
            os._exit(0)
    except Exception:
        pass
    if speedups is not None:
        _install_speedups(*speedups, parallel=True, warmup=False)
    if likelihood is not None:
        from nautilus.pool import initialize_worker
        initialize_worker(likelihood)


def _end_pool(pool):
    """End a pool made with _pool_worker. Its workers ignore SIGTERM, which is
    what Pool.terminate() sends: they are asked to leave (close) and given 30 s;
    a worker that is still there is killed, and the clean-up multiprocessing
    would run at interpreter exit is cancelled, because it would wait for a lock
    that a killed worker may hold."""
    if getattr(pool, '_pf_ended', False):
        return
    pool._pf_ended = True
    finished = getattr(pool, '_pf_finished', None)
    if finished is not None:
        finished.set()          # the workers are about to leave: not a death to report (_watch_workers)
    try:
        pool.close()
        deadline = time.time() + 30.0
        while time.time() < deadline:
            if all(process.exitcode is not None for process in list(pool._pool)):
                break
            time.sleep(0.05)
        stuck = [process for process in list(pool._pool) if process.exitcode is None]
        if not stuck:
            pool.join()
            return
        for process in stuck:
            process.kill()
        pool._terminate.cancel()
    except Exception:
        pass


def _watch_workers(pool, finished, checkpoint):
    """multiprocessing does not notice that a worker died while it ran a task
    (killed at the memory limit, for instance): the result never comes and the
    run waits until its run limit. Stop instead, with a message; the checkpoint
    on disk is complete."""
    try:
        pids = set(process.pid for process in pool._pool)
    except Exception:
        return
    while not finished.wait(5.0):
        try:
            processes = list(pool._pool)
        except Exception:
            continue
        if finished.is_set():
            return
        if (pids - set(process.pid for process in processes)) or any(p.exitcode is not None for p in processes):
            os.write(1, ('\nA worker process of the nautilus pool has died (killed by the system, e.g. at the '
                         'memory limit?). nautilus cannot recover the task it was running, so the run stops here '
                         'instead of waiting for ever. The checkpoint {0} is complete: run again to continue '
                         '(with more memory if that was the cause).\n'.format(checkpoint)).encode())
            os._exit(1)


def _make_sampler_class(Sampler):

    from pathlib import Path

    class PyORBITSampler(Sampler):
        """nautilus.Sampler with atomic, time-throttled checkpoints, a clean stop
        and a throttled status line. Nothing that enters the sampling is touched."""

        _pf = None

        def run(self, f_live=0.01, **kwargs):
            if self._pf is not None:
                self._pf['f_live'] = f_live
            return Sampler.run(self, f_live=f_live, **kwargs)

        def _pf_write(self, filepath, overwrite=False):
            filepath = Path(filepath)
            if filepath.exists() and not overwrite:
                raise RuntimeError("File {} already exists.".format(str(filepath)))
            tmp_filepath = filepath.with_name(filepath.stem + '.tmp' + filepath.suffix)
            Sampler.write(self, tmp_filepath, overwrite=True)
            os.replace(str(tmp_filepath), str(filepath))

        def _pf_checkpoint(self):
            pf = self._pf
            t_start = time.time()
            self._pf_write(pf['checkpoint'], overwrite=True)
            pf['last_write'] = time.time()
            elapsed = pf['last_write'] - t_start
            # never more than ~10 % of the time in writing; one slow write (a stall of
            # the file system) must not suspend the checkpoints for hours
            pf['interval'] = max(pf['every'], min(10.0 * elapsed, 1800.0))
            pf['timers']['checkpoint'] += elapsed
            pf['timers']['n_checkpoints'] += 1

        def _pf_point(self, exploration_batch):
            """called where nautilus writes its checkpoint, i.e. between two batches"""
            pf = self._pf
            stop = pf['stop']['signal'] is not None
            if not stop and time.time() - pf['last_write'] < pf['interval']:
                return
            if exploration_batch and not self.explored and self.f_live <= pf['f_live']:
                # the exploration ends right after this call (nautilus then writes again):
                # a state saved here would draw one more exploration batch when continued
                return
            self._pf_checkpoint()
            if stop:
                raise _StopRun(pf['stop']['signal'])

        def write(self, filepath, overwrite=False):
            pf = self._pf
            if pf is None or os.path.abspath(str(filepath)) != pf['checkpoint']:
                return self._pf_write(filepath, overwrite=overwrite)
            self._pf_point(False)

        def write_shell_update(self, filepath, shell):
            if self._pf is None:
                return Sampler.write_shell_update(self, filepath, shell)
            self._pf_point(True)

        # ---- f_live ------------------------------------------------------------
        # nautilus evaluates f_live (the fraction of the evidence in the live set)
        # after every batch of the exploration, and again for every status record,
        # from scratch: it concatenates and sorts the likelihoods of all the points
        # stored so far. One evaluation costs 0.1 s at 1.2 million calls and 0.5 s
        # at 5 million, so over a run the cost grows with the square of the number
        # of calls. Here the same quantity is kept up to date from the points added
        # since the last evaluation. The result can differ from that of nautilus in
        # the last digits (another order of summation), and the only thing that
        # enters the sampling is the test f_live <= target that ends the
        # exploration: whenever the value is within 1e-6 (relative) of the target,
        # the formula of nautilus is evaluated instead, so the test, and with it the
        # run, is always that of nautilus.
        @property
        def f_live(self):
            pf = self._pf
            if pf is None or not pf['fast_f_live']:
                return Sampler.f_live.fget(self)
            if self.explored:
                return None
            key = (self.n_like, len(self.bounds), self.shell_n.tobytes(), self.shell_log_v.tobytes())
            state = pf['f_live_state']
            if state.get('key') == key:
                return state['value']
            t_start = time.time()
            value = self._pf_f_live(state)
            exact = value is None or not np.isfinite(value) \
                or abs(value - pf['f_live']) <= 1e-6 * abs(pf['f_live'])
            if exact or pf['check_f_live']:
                reference = Sampler.f_live.fget(self)
                if pf['check_f_live'] and value is not None:
                    pf['timers']['f_live_checked'] += 1
                    if not abs(value - reference) <= 1e-9 * max(abs(reference), 1e-300):
                        raise AssertionError('incremental f_live {0!r} differs from the value of nautilus '
                                             '{1!r}'.format(value, reference))
                if exact:
                    value = reference
                    pf['timers']['f_live_exact'] += 1
            state['key'], state['value'] = key, value
            pf['timers']['f_live'] += time.time() - t_start
            return value

        def _pf_f_live(self, state):
            """f_live from per-shell sums and the current live set, both updated with
            the points added since the last call; None when the stored points are not
            in the state the formula of nautilus assumes (it is then left to nautilus)."""
            from scipy.special import logsumexp
            n_shells = len(self.log_l)
            if n_shells == 0 or n_shells != len(self.shell_n):
                return None
            lens = [a.shape[0] for a in self.log_l]
            if lens != [int(n) for n in self.shell_n]:
                return None
            if sum(lens) == 0:
                return 1.0
            last = n_shells - 1
            old_ids = [id(a) for a in self.log_l[:last]]
            keep = state.get('n_shells') == n_shells and state['old_ids'] == old_ids \
                and state['lens'][:last] == lens[:last] and state['lens'][last] <= lens[last]
            if keep and state['lens'][last] > 0:
                # the last shell only grows by appending: its saved part must still be there
                n_old = state['lens'][last]
                tail = self.log_l[last]
                keep = tail[0] == state['first'] and tail[n_old - 1] == state['last_value']
                keep = bool(keep) or (np.isnan(state['first']) and np.isnan(tail[0]))
            if not keep:
                lse = [logsumexp(a) if a.shape[0] else -np.inf for a in self.log_l]
                values = np.concatenate(self.log_l)
                shells = np.repeat(np.arange(n_shells), lens)
                state['lse'] = lse
            else:
                lse = state['lse']
                new = self.log_l[last][state['lens'][last]:]
                if new.shape[0]:
                    lse[last] = np.logaddexp(lse[last], logsumexp(new))
                values = np.concatenate((state['top_values'], new))
                shells = np.concatenate((state['top_shells'], np.full(new.shape[0], last)))
            if values.shape[0] > self.n_live:
                top = np.argpartition(values, values.shape[0] - self.n_live)[values.shape[0] - self.n_live:]
                values, shells = values[top], shells[top]
            state['top_values'], state['top_shells'] = values, shells
            state['n_shells'], state['old_ids'], state['lens'] = n_shells, old_ids, lens
            tail = self.log_l[last]
            state['first'] = tail[0] if lens[last] else np.nan
            state['last_value'] = tail[-1] if lens[last] else np.nan
            log_v = self.shell_log_v - np.log(np.maximum(self.shell_n, 1))
            filled = np.array(lens) > 0
            log_w_all = logsumexp(log_v[filled] + np.array(lse)[filled])
            log_w_live = logsumexp(log_v[shells] + values)
            return float(np.exp(log_w_live - log_w_all))

        # timing only: where the time of the run goes
        def evaluate_likelihood(self, points):
            t_start = time.time()
            try:
                return Sampler.evaluate_likelihood(self, points)
            finally:
                if self._pf is not None:
                    self._pf['timers']['evaluate'] += time.time() - t_start

        def add_bound(self, *args, **kwargs):
            t_start = time.time()
            try:
                return Sampler.add_bound(self, *args, **kwargs)
            finally:
                if self._pf is not None:
                    self._pf['timers']['bounds'] += time.time() - t_start

        def sample_shell(self, *args, **kwargs):
            t_start = time.time()
            try:
                return Sampler.sample_shell(self, *args, **kwargs)
            finally:
                if self._pf is not None:
                    self._pf['timers']['sample_shell'] += time.time() - t_start

        def print_status(self, status='', header=False, end='\n'):
            pf = self._pf
            if pf is not None and end == '\r' and not header and pf['status_every'] > 0:
                now = time.time()
                if now - pf['last_status'] < pf['status_every']:
                    return
                pf['last_status'] = now
            return Sampler.print_status(self, status=status, header=header, end=end)

    return PyORBITSampler


def _checkpoint_settings(save_checkpoint):
    """attributes of a checkpoint that nautilus takes from the arguments of the
    sampler when a run is continued, without comparing them with the file; raises
    OSError / KeyError when the file cannot be read"""
    import h5py
    with h5py.File(save_checkpoint, 'r') as fstream:
        attrs = fstream['sampler'].attrs
        return {key: int(attrs[key]) for key in ('n_dim', 'n_live', 'n_batch', 'n_networks') if key in attrs}


def _batch_requested(config_in):
    """parameters/fast_vectorize: True/False (default True); PYORBIT_FAST_VECTORIZE=0
    switches the batch evaluation off (same switch as for emcee and PyDE)"""
    from pyorbit.fast import env_flag
    if not env_flag('PYORBIT_FAST_VECTORIZE', True):
        return False
    try:
        return bool(config_in['parameters'].get('fast_vectorize', True))
    except (KeyError, AttributeError, TypeError):
        return True


def _save_results(output_directory, results):
    """results.p as nautilus_results_save_to_cpickle writes it, through a temporary
    file: a job killed while it writes leaves no truncated results.p behind"""
    tmp_file = output_directory + 'results.p.tmp'
    with open(tmp_file, 'wb') as fstream:
        pickle.dump(results, fstream)
    os.replace(tmp_file, output_directory + 'results.p')


def pyorbit_nautilus(config_in, input_datasets=None, return_output=None, run_nested=True):

    mp_method = config_in['parameters'].get('mp_method', 'fork')
    mp_context = multiprocessing.get_context(mp_method)

    os.environ["OMP_NUM_THREADS"] = "1"

    reloaded_nautilus = False
    output_directory = './' + config_in['output'] + '/nautilus/'
    save_checkpoint = output_directory + 'checkpoint.hdf5'
    save_checkpoint_tmp = output_directory + 'checkpoint.tmp.hdf5'
    save_sampler = output_directory + 'sample.hdf5'
    results_file = output_directory + 'results.p'

    if not os.path.exists(output_directory):
        os.makedirs(output_directory)

    checkpoint_present = os.path.exists(save_checkpoint)

    try:
        mc = nested_sampling_load_from_cpickle(output_directory)
        reloaded_nautilus = True

        pars_input(config_in, mc, input_datasets, reload_emcee=True)
        mc.output_directory = output_directory

    except FileNotFoundError:
        if checkpoint_present:
            print('ERROR: {0} exists but the model container it was made with (model_container.p) '
                  'does not: the run cannot be continued'.format(save_checkpoint))
            print('       remove the directory {0} to start again from scratch'.format(output_directory))
            raise
        mc = ModelContainerNautilus()

        pars_input(config_in, mc, input_datasets)
        mc.output_directory = output_directory

    except Exception as exc:
        if checkpoint_present:
            # the checkpoint refers to the saved model (boundaries included): a new
            # model would not be consistent with it
            print('ERROR: the nautilus checkpoint in {0} cannot be continued, because the saved model '
                  'container could not be read ({1}: {2})'.format(output_directory, type(exc).__name__, exc))
            print('       remove the directory {0} to start again from scratch'.format(output_directory))
            raise
        print('WARNING: the saved model container could not be read ({0}: {1}), '
              'starting from scratch'.format(type(exc).__name__, exc))
        reloaded_nautilus = False
        mc = ModelContainerNautilus()

        pars_input(config_in, mc, input_datasets)
        mc.output_directory = output_directory

    # Runtime options can be changed without replacing the saved model.
    ns_conf = config_in.get('solver', {}).get('nested_sampling') or {}

    def run_option(name, default):
        return ns_conf.get(name, mc.nested_sampling_parameters.get(name, default))

    nautilus_options = dict(run_option('nautilus_options', None) or {})
    try:
        results = nautilus_results_load_from_cpickle(mc.output_directory)
        unfinished = not results.get('success', True) and 'n_like' in results
        if checkpoint_present and unfinished and nautilus_options.get('n_like_max', np.inf) > results['n_like']:
            print('Continuing the unfinished nautilus run with the current likelihood-call budget')
        else:
            print('nautilus results already saved in the respective directory, run pyorbit_results')
            return mc if return_output else None
    except FileNotFoundError:
        pass
    except _CORRUPT_PICKLE_ERRORS as exc:
        if not checkpoint_present:
            print('ERROR: {0} exists but cannot be read ({1}: {2}) and there is no checkpoint '
                  'to continue from'.format(results_file, type(exc).__name__, exc))
            print('       remove the directory {0} to start again from scratch'.format(output_directory))
            raise
        os.replace(results_file, results_file + '.partial')
        print('{0} cannot be read ({1}): renamed {0}.partial; the results are computed again from '
              'the checkpoint'.format(results_file, type(exc).__name__))
        print()


    if mc.nested_sampling_parameters['shutdown_jitter']:
        'Jitter term not included for evidence calculation'
        print()
        for dataset_name, dataset in mc.dataset_dict.items():
            dataset.shutdown_jitter()

    os.environ["OMP_NUM_THREADS"] = "1"
    try:
        num_threads = int(config_in['parameters'].get('cpu_threads',  multiprocessing.cpu_count()))
    except:
        print(" Something happened when trying to setup multiprocessing, switching back to 1 CPU")
        num_threads = 1

    if reloaded_nautilus:
        mc.model_setup()
        mc.print_model_info()
        #mc.boundaries_setup()
        mc.initialize_logchi2()
    else:
        mc.model_setup()
        mc.print_model_info()
        mc.boundaries_setup()
        mc.initialize_logchi2()

    mc.starting_points_setup()

    save_joint_prior_model = mc.prepare_joint_prior_checkpoint(
        'Nautilus', resuming=checkpoint_present, saved_model=mc if reloaded_nautilus else None,
    )

    results_analysis.print_bayesian_info(mc)
    print('*****************************************************')

    # the compiled log-likelihood is built and checked once, before any pool of
    # processes exists: the workers inherit it
    fast_available = mc.fast_setup(verbose=True)
    print('PyORBIT-fast compiled likelihood available:', fast_available)
    print()

    theta_info_dictionary, _ = results_analysis.get_theta_dictionary_for_nautilus(mc)
    #TODO additional_dictionary is not used, but it could be useful to have it in the future, for example
    # to setup the priors for nautilus for derived parameters
    #
    #print('Theta dictionary:')
    #for key, value in theta_info_dictionary.items():
    #    print(f'  {key}: {value[0]} {value[1]} {value[2]} {value[3]} ')
    #    print(f'                    {value[1][0]} ')
    #    print(f'                    {value[1][1]} ')
    #    print(f'                    {value[1][2]} ')


    discard_exploration = mc.nested_sampling_parameters['discard_exploration']
    nautilus_nlive_multiplier = mc.nested_sampling_parameters['nautilus_nlive_multiplier']

    if 'nlive_mult' in mc.nested_sampling_parameters:
        nlive = int(mc.ndim * mc.nested_sampling_parameters['nlive_mult'] * nautilus_nlive_multiplier)
    elif 'nlive' in mc.nested_sampling_parameters:
        nlive = int(mc.nested_sampling_parameters['nlive'] * nautilus_nlive_multiplier)
    else:
        raise KeyError("nautilus: give either 'nlive' or 'nlive_mult' in solver: nested_sampling "
                       "(the Nautilus model container has no default number of live points)")
    if not isinstance(discard_exploration, (bool, np.bool_)):
        raise ValueError("nautilus: discard_exploration must be True or False, not {0!r} (nautilus only "
                         "checks it at the end of the exploration)".format(discard_exploration))

    n_networks = mc.nested_sampling_parameters['n_networks']
    equal_weight_boost = mc.nested_sampling_parameters['equal_weight_boost']

    timers = {'evaluate': 0.0, 'likelihood': 0.0, 'calls': 0, 'checkpoint': 0.0, 'n_checkpoints': 0,
              'bounds': 0.0, 'sample_shell': 0.0, 'f_live': 0.0, 'f_live_exact': 0, 'f_live_checked': 0}

    nautilus_priors = _build_nautilus_priors(mc, theta_info_dictionary)
    theta_columns = [(key, value[0]) for key, value in theta_info_dictionary.items()]
    nautilus_loglikelihood = partial(_nautilus_loglikelihood, mc=mc, theta_columns=theta_columns)

    # Nautilus passes one array of values per parameter in batch mode.
    def nautilus_loglikelihood_batch(dictionary):

        t_start = time.time()
        thetas = None
        for key, column in theta_columns:
            values = np.asarray(dictionary[key], dtype=np.double)
            if thetas is None:
                thetas = np.zeros((values.shape[0], mc.ndim))
            thetas[:, column] = values
        log_l = mc.nautilus_call_batch(thetas)
        timers['likelihood'] += time.time() - t_start
        timers['calls'] += thetas.shape[0]
        return log_l



    print('Number of live points:', nlive)
    print()
    print('number of multiprocessing threads:', num_threads)

    print()
    print('Reference Time: ', mc.reference_time)
    print()
    print('*************************************************************')
    print()

    try:
        #import nautilus
        from nautilus import Sampler
        from nautilus.pool import likelihood_worker
    except (ModuleNotFoundError,ImportError):
        print("ERROR: nautilus not installed, this will not work")
        quit()


    use_threading_pool = run_option('use_threading_pool', True)
    print('Using threading pool for nautilus:', use_threading_pool)

    print('Setting up nautilus, number of live points = {0:6.0f}'.format(nlive))
    print('                     live points multiplier = {0:3.0f}'.format(nautilus_nlive_multiplier))
    print('                     number of networks = {0:6.0f}'.format(n_networks))
    print('                     equal weights boost = {0:6.0f}'.format(equal_weight_boost))
    print()

    if not use_threading_pool:
        num_threads = None

    checkpoint_every = float(run_option('checkpoint_every', _DEFAULT_CHECKPOINT_EVERY))
    status_every = float(run_option('status_every', 1))
    seed = run_option('seed', None)

    # other settings of nautilus (they change the sampling: the result is as valid,
    # but it is not the run PyORBIT 12 would make)
    sampler_options = dict(mc.sampler_option_defaults)
    run_options = dict(mc.run_option_defaults)
    speedup_options = {}
    for key, value in nautilus_options.items():
        if key in _SAMPLER_OPTIONS:
            sampler_options[key] = value
        elif key in _RUN_OPTIONS:
            run_options[key] = value
        elif key in _SPEEDUP_OPTIONS:
            speedup_options[key] = value
        else:
            raise KeyError('nautilus_options: {0!r} is not one of {1}'.format(
                key, ', '.join(_SAMPLER_OPTIONS + _RUN_OPTIONS + _SPEEDUP_OPTIONS)))
    fast_trainer = speedup_options.get('fast_trainer', False)
    if fast_trainer is True:
        fast_trainer = 'float32'
    if fast_trainer not in (False, None, 'float32', 'float64'):
        raise ValueError('nautilus_options: fast_trainer must be float32, float64 or false, '
                         'not {0!r}'.format(fast_trainer))
    fast_bounds = speedup_options.get('fast_bounds', False)
    if fast_bounds not in (True, False, None):
        raise ValueError('nautilus_options: fast_bounds must be true or false, not {0!r}'.format(fast_bounds))
    # speculate (2026-12-09, needs fast_bounds; same numbers): start the network training before the split
    # attempt of the first union. false (default), true, or auto = only while the split attempt of the last bound
    # took >= 5 % of its training (early in a fit; see nautilus_fast_bounds._speculate)
    speculate = speedup_options.get('speculate', False)
    if speculate not in (True, False, None, 'auto'):
        raise ValueError('nautilus_options: speculate must be true, false or auto, not {0!r}'.format(speculate))
    if speculate and not fast_bounds:
        raise ValueError('nautilus_options: speculate needs fast_bounds: true')
    if nautilus_options:
        if set(nautilus_options) <= {'fast_bounds', 'speculate'}:
            print('nautilus_options:', dict(nautilus_options))
        else:
            print('nautilus_options (not the default nautilus run):', dict(nautilus_options))
        print()

    use_batch = fast_available and _batch_requested(config_in)

    # nautilus treats a pool of None or 1 as no pool
    serial = num_threads in (None, 1)

    # Forked workers inherit these patches. Spawn and forkserver workers
    # install the same settings in their own interpreters.
    note = ''
    if speculate and serial:
        note = '; speculate: {0} has no effect without a process pool'.format(speculate)
        speculate = False
    elif speculate:
        note = '; training started before the split attempt: {0}'.format(speculate)

    trainer, nautilus_fast_bounds = _install_speedups(
        fast_trainer, fast_bounds, speculate, parallel=not serial)
    if trainer is not None:
        print('nautilus network training by nautilus_fast_mlp {0} ({1}, {2}); not the default nautilus '
              'run'.format(trainer.__version__, trainer.CONFIG['backend'], fast_trainer))
    if nautilus_fast_bounds is not None:
        nautilus_fast_bounds.reset_stats()
        print('nautilus bound building and shell bookkeeping by nautilus_fast_bounds version {0} '
              '(same numbers as nautilus {1}){2}'.format(
                  nautilus_fast_bounds.VERSION, nautilus_fast_bounds.nautilus.__version__, note))

    # nautilus derives the batch size from the size of its likelihood pool: the
    # smallest multiple of it that is at least 100. The batch evaluation has no
    # likelihood pool, so the same number is given explicitly.
    pool_size = 1 if serial else num_threads
    if 'n_batch' not in sampler_options:
        sampler_options['n_batch'] = (100 // pool_size + (100 % pool_size != 0)) * pool_size

    # nautilus does not compare its arguments with the checkpoint it continues
    if os.path.exists(save_checkpoint_tmp):
        os.remove(save_checkpoint_tmp)
    if checkpoint_present:
        try:
            saved = _checkpoint_settings(save_checkpoint)
        except (OSError, KeyError) as exc:
            print('ERROR: the checkpoint {0} cannot be read ({1}: {2}). It was probably being written when '
                  'the previous run was killed (nautilus does not write it atomically)'.format(
                      save_checkpoint, type(exc).__name__, exc))
            print('       remove the directory {0} to start again from scratch'.format(output_directory))
            raise
        print('Continuing the nautilus run saved in', save_checkpoint)
        expected = {'n_dim': nautilus_priors.dimensionality(), 'n_live': nlive, 'n_networks': n_networks}
        for key, value in expected.items():
            if key in saved and saved[key] != value:
                if key == 'n_dim':
                    raise ValueError('the checkpoint {0} was made for {1} parameters, the model has {2}'.format(
                        save_checkpoint, saved[key], value))
                print('WARNING: the checkpoint was made with {0} = {1}, the run continues with {2} '
                      '(nautilus uses the new value from here on)'.format(key, saved[key], value))
        if 'n_batch' in saved and saved['n_batch'] != sampler_options['n_batch']:
            print('WARNING: the checkpoint was made with batches of {0} likelihood calls, the run continues '
                  'with {1} (the number of threads changed): the result is as valid, but not the one an '
                  'uninterrupted run would have given'.format(saved['n_batch'], sampler_options['n_batch']))
        print()

    if not reloaded_nautilus:
        nested_sampling_write_dummy_file(mc)
    if not reloaded_nautilus or save_joint_prior_model:
        nested_sampling_save_to_cpickle(mc)

    if serial:
        process_pool = None
    else:
        # the pool nautilus would create from the integer, with workers that survive a stop signal
        import atexit
        import threading
        worker_speedups = None if mp_method == 'fork' else (fast_trainer, fast_bounds, speculate)
        process_pool = mp_context.Pool(
            num_threads, initializer=_pool_worker,
            initargs=(None if use_batch else nautilus_loglikelihood, worker_speedups))
        print('Nautilus worker start method:', mp_context.get_start_method())
        atexit.register(_end_pool, process_pool)
        workers_finished = threading.Event()
        process_pool._pf_finished = workers_finished
        watcher = threading.Thread(target=_watch_workers, args=(process_pool, workers_finished, save_checkpoint))
        watcher.daemon = True
        watcher.start()

    if use_batch:
        # the pool of processes exists: the threads of the compiled likelihood start
        # only now, in the main process
        import pyorbit.fast as pyorbit_fast
        fast_threads = pyorbit_fast.set_num_threads(pool_size)
        likelihood = nautilus_loglikelihood_batch
        pool = (None, process_pool)
        print('Likelihood: batches on {0} thread(s) with the compiled likelihood; pool of nautilus: {1}'.format(
            fast_threads, 'none' if serial else '{0} processes'.format(num_threads)))
    elif serial:
        likelihood = nautilus_loglikelihood
        pool = None
        print('Likelihood: point by point in this process, as in PyORBIT 12')
    else:
        likelihood = likelihood_worker
        pool = process_pool
        print('Likelihood: point by point through the pool of {0} processes, as in PyORBIT 12'.format(num_threads))

    SamplerClass = _make_sampler_class(Sampler)
    # the incremental f_live follows the code of the nautilus versions it was checked
    # against: with another version, or with PYORBIT_FAST_NAUTILUS_FLIVE=0, nautilus
    # computes it. PYORBIT_FAST_NAUTILUS_CHECK=1 compares the two at every evaluation
    # (for tests: it costs what the incremental version saves)
    import nautilus as nautilus_package
    from pyorbit.fast import env_flag
    fast_f_live = getattr(nautilus_package, '__version__', '') in _F_LIVE_VERSIONS \
        and env_flag('PYORBIT_FAST_NAUTILUS_FLIVE', True)
    check_f_live = env_flag('PYORBIT_FAST_NAUTILUS_CHECK', False)
    if seed is not None:
        sampler_options['seed'] = int(seed)
        print('nautilus random seed:', int(seed), '(not used when a checkpoint is continued)')

    sampler = SamplerClass(
        prior=nautilus_priors,
        likelihood=likelihood,
        n_dim=mc.ndim,
        n_live=nlive,
        pool=pool,
        filepath = save_checkpoint,
        n_networks = n_networks,
        vectorized = use_batch,
        **sampler_options
    )

    stop_request = {'signal': None}
    sampler._pf = {'checkpoint': os.path.abspath(save_checkpoint),
                   'every': max(checkpoint_every, 0.0),
                   'interval': min(max(checkpoint_every, 0.0), 60.0),      # the first one early
                   'last_write': time.time(),
                   'status_every': status_every,
                   'last_status': 0.0,
                   'stop': stop_request,
                   'f_live': run_options.get('f_live', 0.01),
                   'fast_f_live': fast_f_live,
                   'check_f_live': check_f_live,
                   'f_live_state': {},
                   'timers': timers}
    print('Checkpoints: every {0:.0f} seconds{1}'.format(
        checkpoint_every, '' if run_option('checkpoint_every', None) is not None
        else ' (default; set solver/nested_sampling/checkpoint_every to change it)'))
    print('Likelihood calls per batch:', sampler.n_batch)
    print()
    sys.stdout.flush()

    def print_timing(elapsed, status):
        print(f'nautilus {status}, it took {elapsed:12.1f} seconds')
        if use_batch:
            print('nautilus timing in this job: likelihood {0:.1f} s ({1:d} calls), transformation of the '
                  'unit cube {2:.1f} s, checkpoints {3:.1f} s ({4:d} written)'.format(
                      timers['likelihood'], timers['calls'], timers['evaluate'] - timers['likelihood'],
                      timers['checkpoint'], timers['n_checkpoints']))
        else:
            print('nautilus timing in this job: transformation of the unit cube and likelihood {0:.1f} s, '
                  'checkpoints {1:.1f} s ({2:d} written)'.format(
                      timers['evaluate'], timers['checkpoint'], timers['n_checkpoints']))
        print('work of nautilus in this job: building the bounds {0:.1f} s, drawing points from the bounds '
              '{1:.1f} s, f_live {2:.1f} s ({3}; {4:d} evaluations by nautilus near the target{5})'.format(
                  timers['bounds'], timers['sample_shell'], timers['f_live'],
                  'incremental' if fast_f_live else 'nautilus', timers['f_live_exact'],
                  ', {0:d} compared'.format(timers['f_live_checked']) if check_f_live else ''))
        if speculate:
            # counts of the main process (the workers do not build bounds) since install() / reset_stats(): this job
            stats = nautilus_fast_bounds.STATS
            print('training started before the split attempt ({0}): {1:d} times, {2:d} of them thrown away because '
                  'the first union did split{3}'.format(
                      speculate, stats.get('speculation_started', 0), stats.get('speculation_wasted', 0),
                      ' ({0:d} with an error, dropped)'.format(stats['speculation_error_dropped'])
                      if stats.get('speculation_error_dropped') else ''))

    def end_pool():
        if process_pool is not None:
            _end_pool(process_pool)

    # Stop requests are handled from here on (before this point nothing has been done
    # in this job, and a signal simply ends the process); the workers of the pool
    # ignore them (_pool_worker). The first SIGUSR2 / SIGTERM / SIGINT asks for a
    # clean stop; a second SIGTERM or SIGINT ends the run at once (it continues later
    # from the last checkpoint, which is always complete).
    def _request_stop(signum, frame):
        if stop_request['signal'] is not None and signum in (signal.SIGINT, signal.SIGTERM):
            if signum == signal.SIGINT:
                raise KeyboardInterrupt
            sys.exit(128 + int(signum))
        stop_request['signal'] = signum

    previous_handlers = {}
    try:
        for signum in (signal.SIGUSR2, signal.SIGTERM, signal.SIGINT):
            previous_handlers[signum] = signal.signal(signum, _request_stop)
    except ValueError:
        # not in the main thread: no clean stop, the periodic checkpoint is the safety net
        previous_handlers = {}

    sampling_started = time.perf_counter()
    try:
        success = sampler.run(discard_exploration=discard_exploration, **run_options)
    except _StopRun as stop:
        print()
        print()
        print('nautilus stopped by signal {0} after {1} likelihood calls; the checkpoint {2} is complete, '
              'run again to continue'.format(stop.signum, sampler.n_like, save_checkpoint))
        print_timing(time.perf_counter() - sampling_started, 'stopped')
        sys.stdout.flush()
        sys.exit(128 + int(stop.signum))
    finally:
        elapsed = time.perf_counter() - sampling_started
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)
        end_pool()

    # the final state, as nautilus leaves it in checkpoint.hdf5 after its last batch
    sampler._pf_checkpoint()
    sampler.write(save_sampler, overwrite=True)
    if sampler.n_like == 0:
        print('Nautilus stopped before evaluating any likelihoods. Rerun with a larger budget.')
        print_timing(elapsed, 'stopped')
        return mc if return_output else None


    print()


    unweighted_points, unweighted_log_w, unweighted_log_l = sampler.posterior()
    unweighted_log_z = sampler.log_z
    points, log_w, log_l = sampler.posterior(return_as_dict=True,
                                                equal_weight=True,
                                                equal_weight_boost=equal_weight_boost)
    effective_sample_size = sampler.effective_sample_size()
    log_z = sampler.log_z

    results = {
        'unweighted_points': unweighted_points,
        'unweighted_log_w': unweighted_log_w,
        'unweighted_log_l': unweighted_log_l,
        'unweighted_log_z': unweighted_log_z,
        'points': points,
        'log_w': log_w,
        'log_l': log_l,
        'log_z': log_z,
        'effective_sample_size': effective_sample_size,
        'success': success,
    }

    # extra entries, not read by pyorbit_results. nautilus gives no uncertainty of
    # log Z; 1/sqrt(N_eff) is a conservative estimate of its statistical error
    results['n_like'] = int(sampler.n_like)
    results['n_bounds'] = len(sampler.bounds)
    results['log_z_err_nominal'] = float(1.0 / np.sqrt(effective_sample_size)) if effective_sample_size > 0 else np.inf

    print('Getting the results')

    #taken from dynesty/dynesty/results.py  but without the nlive point causing an error
    res = ("success: {:}\n"
           "effective_sample_size: {:f}\n"
            "logz: {:6.3f}"
            .format(success, effective_sample_size, log_z))
    print()
    print('Summary\n=======\n'+res)

    print()
    if not success:
        if sampler.n_like >= run_options.get('n_like_max', np.inf):
            print('nautilus stopped at the likelihood-call budget before reaching its targets. '
                  'Increase nautilus_options.n_like_max and rerun to continue from the checkpoint.')
        else:
            print('Nautilus reached its time limit. Rerun to continue from the checkpoint.')
    print('likelihood calls: {0:d}, bounds: {1:d}, nominal error of logz 1/sqrt(N_eff): {2:.3f}'.format(
        results['n_like'], results['n_bounds'], results['log_z_err_nominal']))
    print_timing(elapsed, 'completed' if success else 'stopped')
    print()


    """ A dummy file is created to let the cpulimit script to proceed with the next step"""
    #nested_sampling_write_dummy_file(mc)
    #nested_sampling_save_to_cpickle(mc)
    #nautilus_sampler_save_to_cpickle(mc.output_directory, sampler)
    _save_results(mc.output_directory, results)

    #try:
    #    os.remove(save_checkpoint)
    #except:
    #    pass

    if return_output:
        return mc
    else:
        return
