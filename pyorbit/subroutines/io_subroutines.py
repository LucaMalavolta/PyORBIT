try:
    import cPickle as pickle
except ModuleNotFoundError:
    import pickle
from contextlib import contextmanager
import errno
import os
from pathlib import Path
import shutil

import numpy as np

try:
    FileNotFoundError
except NameError:
    FileNotFoundError = IOError


def funcname(self,  parameter_list):
    pass


def generic_save_to_cpickle(output_directory, dictionary_name, dictionary, postfix=None):
    add_postfix = ('_' + postfix if postfix else '')
    pickle.dump(dictionary, open(output_directory + dictionary_name + add_postfix + ".p", "wb"))

def pyde_write_dummy_file(mc, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    file_dummy = open(mc.pyde_dir_output + add_prefix + "dummy_file", "wb")
    file_dummy.close()


def pyde_save_to_pickle(mc, population, starting_point, theta_dict, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(mc,
        open(mc.pyde_dir_output + add_prefix + "model_container.p", "wb"))
    pickle.dump(population,
        open(mc.pyde_dir_output + add_prefix + "population.p", "wb"))
    pickle.dump(starting_point,
        open(mc.pyde_dir_output + add_prefix + "starting_point.p", "wb"))
    pickle.dump(theta_dict,
        open(mc.pyde_dir_output + add_prefix + "theta_dictionary.p", "wb"))


def pyde_load_from_cpickle(pyde_dir_output, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')

    mc = pickle.load(
        open(pyde_dir_output + add_prefix + "model_container.p", "rb"))
    population = pickle.load(
        open(pyde_dir_output + add_prefix + "population.p", "rb"))
    starting_point = pickle.load(
        open(pyde_dir_output + add_prefix + "starting_point.p", "rb"))
    theta_dict = pickle.load(
        open(pyde_dir_output + add_prefix + "theta_dictionary.p", "rb"))

    #TODO remove safety check in PyORBIT version 13
    if hasattr(mc ,'Tref'):
        mc.reference_time = mc.Tref

    return mc, population, starting_point, theta_dict


def emcee_write_dummy_file(mc, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    file_dummy = open(mc.emcee_dir_output + add_prefix + "dummy_file", "wb")
    file_dummy.close()


@contextmanager
def _emcee_checkpoint_lock(output_dir, add_prefix, *, writing=False):
    lock_path = output_dir / ('.' + add_prefix + 'checkpoint.lock')
    if writing:
        lock_file = lock_path.open('a+b')
    else:
        try:
            lock_file = lock_path.open('rb')
        except FileNotFoundError:
            try:
                lock_file = lock_path.open('a+b')
            except OSError as exc:
                if exc.errno not in (errno.EACCES, errno.EPERM, errno.EROFS):
                    raise
                # A legacy checkpoint in a read-only directory has no lock file.
                yield
                return

    with lock_file:
        if os.name == 'nt':
            import msvcrt

            lock_file.seek(0)
            msvcrt.locking(lock_file.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(lock_file, fcntl.LOCK_EX if writing else fcntl.LOCK_SH)
        yield


@contextmanager
def _emcee_checkpoint_reader(dir_output, prefix):
    output_dir = Path(dir_output)
    add_prefix = prefix + '_' if prefix else ''
    previous_dir = output_dir / ('.' + add_prefix + 'checkpoint-previous')

    with _emcee_checkpoint_lock(output_dir, add_prefix):
        checkpoint_dir = previous_dir if previous_dir.is_dir() else output_dir

        def load(name):
            with (checkpoint_dir / (add_prefix + name + '.p')).open('rb') as stream:
                return pickle.load(stream)

        yield load


def emcee_save_to_cpickle(mc, starting_point, population, prob, state, sampler, theta_dict, samples=None, prefix=None):
    if samples:
        mc.emcee_parameters['nsteps'] = samples

    add_prefix = prefix + '_' if prefix else ''
    output_dir = Path(mc.emcee_dir_output)
    staging_dir = output_dir / ('.' + add_prefix + 'checkpoint-staging')
    previous_dir = output_dir / ('.' + add_prefix + 'checkpoint-previous')
    values = {
        'sampler_lnprior': getattr(sampler, 'blobs', None),
        'theta_dict': theta_dict,
        'model_container': mc,
        'starting_point': starting_point,
        'population': population,
        'prob': prob,
        'state': state,
        'sampler': sampler,
        'sampler_chain': sampler.chain,
        'sampler_lnprobability': sampler.lnprobability,
        'sampler_acceptance_fraction': sampler.acceptance_fraction,
    }
    filenames = [add_prefix + name + '.p' for name in values]

    with _emcee_checkpoint_lock(output_dir, add_prefix, writing=True):
        if staging_dir.exists():
            shutil.rmtree(staging_dir)
        staging_dir.mkdir()
        try:
            for filename, value in zip(filenames, values.values()):
                with (staging_dir / filename).open('wb') as stream:
                    pickle.dump(value, stream)

            staged_previous = staging_dir / 'previous'
            if not previous_dir.exists():
                staged_previous.mkdir()
                for filename in filenames + [add_prefix + 'starting_population.p']:
                    existing = output_dir / filename
                    if existing.is_file():
                        try:
                            os.link(existing.resolve(), staged_previous / filename)
                        except OSError as exc:
                            if exc.errno not in (errno.EACCES, errno.EPERM, errno.ENOSYS, errno.EOPNOTSUPP, errno.EXDEV):
                                raise
                            shutil.copyfile(existing, staged_previous / filename)
                os.replace(staged_previous, previous_dir)

            # While previous_dir exists, readers use the old files even if a
            # writer stopped after publishing only some of the new ones.
            for filename in filenames:
                os.replace(staging_dir / filename, output_dir / filename)
            os.replace(previous_dir, staged_previous)
        finally:
            shutil.rmtree(staging_dir)


def affine_load_from_cpickle(dir_output, prefix=''):
    with _emcee_checkpoint_reader(dir_output, prefix) as load:
        # Optional files and the old population name are used by legacy checkpoints.
        try:
            theta_dict = load('theta_dict')
        except FileNotFoundError:
            theta_dict = None

        mc = load('model_container')
        starting_point = load('starting_point')
        try:
            population = load('population')
        except FileNotFoundError:
            population = load('starting_population')

        prob = load('prob')
        sampler_chain = load('sampler_chain')
        sampler_lnprobability = load('sampler_lnprobability')
        sampler_acceptance_fraction = load('sampler_acceptance_fraction')
        try:
            sampler_lnprior = load('sampler_lnprior')
        except FileNotFoundError:
            sampler_lnprior = None

    #TODO remove safety check in PyORBIT version 13
    if hasattr(mc, 'Tref'):
        mc.reference_time = mc.Tref

    return mc, starting_point, population, prob, \
        sampler_chain, sampler_lnprobability, sampler_acceptance_fraction, theta_dict, sampler_lnprior


def affine_simpler_load_from_cpickle(dir_output, prefix=''):
    try:
        with _emcee_checkpoint_reader(dir_output, prefix) as load:
            state = load('state')
            sampler = load('sampler')
    except (FileNotFoundError, ModuleNotFoundError):
        state = None
        sampler = None

    return state, sampler


def emcee_load_from_cpickle(emcee_dir_output, prefix=''):
    return affine_load_from_cpickle(emcee_dir_output, prefix)

def emcee_simpler_load_from_cpickle(emcee_dir_output, prefix=''):
    return affine_simpler_load_from_cpickle(emcee_dir_output, prefix)


def starting_point_save_to_cpickle(dir_output, starting_point, bounds, theta_dict, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(theta_dict, open(dir_output + add_prefix + "theta_dictionary.p", "wb"))
    pickle.dump(starting_point,
                open(dir_output + add_prefix + "starting_point.p", "wb"))
    pickle.dump(bounds, open(dir_output + add_prefix + "boundaries.p", "wb"))


def starting_point_load_from_cpickle(dir_output, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    theta_dict = pickle.load(open(dir_output + add_prefix + "theta_dictionary.p", "rb"))
    starting_point = pickle.load(
        open(dir_output + add_prefix + "starting_point.p", "rb"))
    bounds = pickle.load(open(dir_output + add_prefix + "boundaries.p", "rb"))
    return starting_point, bounds, theta_dict


def nested_sampling_write_dummy_file(mc, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    file_dummy = open(mc.output_directory + add_prefix + "dummy_file", "wb")
    file_dummy.close()


def nested_sampling_save_to_cpickle(mc, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(mc, open(mc.output_directory + add_prefix + "model_container.p", "wb"))


def nested_sampling_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    mc = pickle.load(open(output_directory + add_prefix + "model_container.p", "rb"))

    #TODO remove safety check in PyORBIT version 13s
    if hasattr(mc ,'Tref'):
        mc.reference_time = mc.Tref

    return mc

def nautilus_results_save_to_cpickle(output_directory, results, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(results, open(output_directory + add_prefix + "results.p", "wb"))


def nautilus_results_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    results = pickle.load(open(output_directory + add_prefix + "results.p", "rb"))
    return results

def nautilus_sampler_save_to_cpickle(output_directory, sampler, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(sampler, open(output_directory + add_prefix + "sampler.p", "wb"))


def nautilus_sampler_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    sampler = pickle.load(open(output_directory + add_prefix + "sampler.p", "rb"))
    return sampler



def dynesty_results_save_to_cpickle(output_directory, results, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(results, open(output_directory + add_prefix + "results.p", "wb"))


def dynesty_results_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    results = pickle.load(open(output_directory + add_prefix + "results.p", "rb"))
    return results

def dynesty_results_maxevidence_save_to_cpickle(output_directory, results, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(results, open(output_directory + add_prefix + "results_maxevidence.p", "wb"))


def dynesty_results_maxevidence_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    results = pickle.load(open(output_directory + add_prefix + "results_maxevidence.p", "rb"))
    return results

def nestle_results_save_to_cpickle(output_directory, results, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(results, open(output_directory + add_prefix + "results.p", "wb"))


def nestle_results_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    results = pickle.load(open(output_directory + add_prefix + "results.p", "rb"))
    return results

def nestle_results_maxevidence_save_to_cpickle(output_directory, results, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(results, open(output_directory + add_prefix + "results_maxevidence.p", "wb"))


def nestle_results_maxevidence_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    results = pickle.load(open(output_directory + add_prefix + "results_maxevidence.p", "rb"))
    return results


def ultranest_sampler_save_to_cpickle(output_directory, sampler, prefix=None):
    add_prefix = (prefix + '_' if prefix else '')
    pickle.dump(sampler, open(output_directory + add_prefix + "sampler.p", "wb"))


def ultranest_sampler_load_from_cpickle(output_directory, prefix=''):
    add_prefix = (prefix + '_' if prefix else '')
    sampler = pickle.load(open(output_directory + add_prefix + "sampler.p", "rb"))
    return sampler

def affine_burnin_check(chain, nburnin, nthin, nwalkers=False):
    nburn = int(nburnin / nthin)
    modified = False

    if not nwalkers:
        _, d, _ = np.shape(chain)
    else:
        v1, v2 = np.shape(chain)
        if v1 == nwalkers:
            d = v2
        else:
            d = v1

    if nburn >= d * 0.99:
        nburn = int(d / 4)
        modified = True

    return nburn, modified


def affine_flatchain(chain, nburnin, nthin):
    """flattening of the emcee chains with removal of burn-in"""
    nburn, _ = affine_burnin_check(chain, nburnin, nthin)
    s = chain[:, nburn:, :].shape
    return chain[:, nburn:, :].reshape(s[0] * s[1], s[2])


def affine_flatlnprob(lnprob, nburnin, nthin, population, nwalkers):

    nburn, _  = affine_burnin_check(lnprob, nburnin, nthin, nwalkers)

    v1, v2 = np.shape(lnprob)
    if v1 == nwalkers:
        s = lnprob[:, nburn:].shape
        return lnprob[:, nburn:].reshape(s[0] * s[1]), lnprob.T
    else:
        s = lnprob[nburn:, :].shape
        return lnprob[nburn:, :].reshape(s[0] * s[1]), lnprob


def emcee_burnin_check(chain, nburnin, nthin, nwalkers=False):
    return affine_burnin_check(chain, nburnin, nthin, nwalkers)

def emcee_flatchain(chain, nburnin, nthin):
    return affine_flatchain(chain, nburnin, nthin)

def emcee_flatlnprob(lnprob, nburnin, nthin, population, nwalkers):
    return affine_flatlnprob(lnprob, nburnin, nthin, population, nwalkers)



def emcee_flatlnprior(lnprior, chain, nburnin, nthin):
    # Prior blobs from emcee are step-major, including for a square chain.
    # Older walker-major arrays keep their original orientation.
    if np.shape(lnprior) == chain.shape[:2][::-1]:
        lnprior = np.transpose(lnprior)
    return emcee_flatlnprob(lnprior, nburnin, nthin, None, chain.shape[0])


def GelmanRubin(chains_T):
    # Courtesy of Luca "Sbuffo" Borsato
    n, M = np.shape(chains_T)

    theta_m = [np.mean(chains_T[:, i_m]) for i_m in range(0, M)]
    theta = np.mean(theta_m)

    d_theta2 = (theta_m - theta) ** 2
    B_n = np.sum(d_theta2) / (M - 1)

    arg_W = [np.sum((chains_T[:, i_m] - theta_m[i_m]) ** 2) / (n - 1) for i_m in range(0, M)]
    W = np.mean(arg_W)

    n_frac = (n - 1) / n
    var_plus = n_frac * W + B_n
    Var = var_plus + (B_n / M)

    Rc = np.sqrt(Var / W)
    return Rc


def GelmanRubin_v2(sampler_chain):
    """
    :param chain_T:
    :return:
    """

    """
    from http://joergdietrich.github.io/emcee-convergence.html
    """
    ssq = np.var(sampler_chain, axis=1, ddof=1)
    W = np.mean(ssq, axis=0)
    theta_b = np.mean(sampler_chain, axis=1)
    theta_bb = np.mean(theta_b, axis=0)
    m = sampler_chain.shape[0] * 1.0
    n = sampler_chain.shape[1] * 1.0
    B = n / (m - 1) * np.sum((theta_bb - theta_b) ** 2, axis=0)
    var_theta = (n - 1) / n * W + 1 / n * B
    Rhat = np.sqrt(var_theta / W)
    return Rhat


def GelmanRubin_v2_trace(sampler_chain, step_sampling):
    """
    Gelman-Rubin trace of a single parameter, in O(nwalkers * nsteps) operations.

    Equivalent to
        np.array([GelmanRubin_v2(sampler_chain[:, :steps]) for steps in step_sampling])
    (which costs O(nwalkers * nsteps**2) and dominated the run time of pyorbit_results
    for long chains), up to floating-point rounding (relative differences ~1e-14).

    :param sampler_chain: 2D array (nwalkers, nsteps) with the chain of one parameter
    :param step_sampling: 1D array of prefix lengths (number of steps used for each value)
    :return: 1D array with the Gelman-Rubin statistic for each prefix length
             (NaN when a prefix has fewer than two steps)

    For each walker, the running sums of the deviations from a per-walker shift (its mean
    over the longest prefix) are accumulated with an extended-precision cumulative sum, so
    that the per-prefix means and sums of squared deviations are not affected by
    catastrophic cancellation.  The between-chain variance is computed with the walker means
    expressed relative to a common reference value, which is again mathematically identical
    to the original expression.
    """
    chain = np.asarray(sampler_chain, dtype=np.double)
    steps = np.asarray(step_sampling, dtype=np.int64).ravel()
    rhat = np.full(np.size(steps), np.nan, dtype=np.double)
    if np.size(steps) == 0:
        return rhat

    m_walkers, n_total = np.shape(chain)
    n_max = int(np.amax(steps))
    if n_max > n_total or np.amin(steps) < 0:
        raise ValueError('step_sampling outside the chain length')
    if n_max < 2:
        return rhat

    chain = chain[:, :n_max]
    # per-walker shift (two-pass formulation): mean of each walker over the longest prefix
    shift = np.mean(chain, axis=1)
    # common reference value for the walker means
    ref_value = np.mean(shift)

    # prefix sums of the shifted values and of their squares, in extended precision
    y = chain.astype(np.longdouble) - shift.astype(np.longdouble)[:, None]
    s1 = np.cumsum(y, axis=1)
    s2 = np.cumsum(y * y, axis=1)
    del y

    sel = (steps >= 2)
    n_sel = steps[sel]
    idx = n_sel - 1
    n_ld = n_sel.astype(np.longdouble)[:, None]

    # (n_steps, nwalkers) arrays, one row per prefix length
    s1_n = s1[:, idx].T
    s2_n = s2[:, idx].T
    del s1, s2
    mean_dev = s1_n / n_ld                      # walker mean - shift
    sum_sq = s2_n - s1_n * mean_dev             # sum of squared deviations from the walker mean
    sum_sq[sum_sq < 0.] = 0.

    n = n_sel.astype(np.double)
    m = m_walkers * 1.0

    # within-chain variance, ddof=1
    ssq = np.ascontiguousarray((sum_sq / (n_ld - 1)).astype(np.double))
    W = np.mean(ssq, axis=1)

    # walker means relative to the common reference value
    theta_b = np.ascontiguousarray(
        ((shift - ref_value).astype(np.longdouble)[None, :] + mean_dev).astype(np.double))
    theta_bb = np.mean(theta_b, axis=1)
    B = n / (m - 1) * np.sum((theta_bb[:, None] - theta_b) ** 2, axis=1)

    with np.errstate(divide='ignore', invalid='ignore'):
        var_theta = (n - 1) / n * W + 1 / n * B
        rhat[sel] = np.sqrt(var_theta / W)
    return rhat
