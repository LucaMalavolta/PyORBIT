"""Conditional RV likelihood and MGIC from Barragan (2026)."""

from functools import lru_cache
from importlib import import_module

import numpy as np
from scipy.linalg import LinAlgError, cholesky, solve_triangular


def conditional_rv_statistics(covariance, variance, residuals, rv, *, compute_smoother=True):
    """Return the conditional RV log density and, if requested, the smoother trace."""
    # With the indicators first, the trailing Cholesky block factors the
    # Schur complement. Whitening the full residual also subtracts the
    # conditional mean, without explicitly forming a covariance inverse.
    rows = np.r_[np.flatnonzero(~rv), np.flatnonzero(rv)]
    n_activity = np.count_nonzero(~rv)
    n_rv = len(rows) - n_activity
    try:
        factor = cholesky(covariance[np.ix_(rows, rows)], lower=True)
        whitened = solve_triangular(factor, residuals[rows], lower=True)[n_activity:]
    except (LinAlgError, ValueError):
        return np.nan, np.nan

    rv_factor = factor[n_activity:, n_activity:]
    loglike = -0.5 * (n_rv * np.log(2 * np.pi) + whitened @ whitened)
    loglike -= np.log(rv_factor.diagonal()).sum()
    if not compute_smoother:
        return loglike, 0.0

    # S = k K^-1 = I - R K^-1. The RV block of K^-1 is the inverse
    # conditional covariance, so only its diagonal is needed (eqs. 14-15).
    inverse_factor = solve_triangular(rv_factor, np.eye(n_rv), lower=True)
    precision_diag = np.einsum("ij,ij->j", inverse_factor, inverse_factor)
    ks = n_rv - variance[rv] @ precision_diag
    return loglike, np.clip(ks, 0, n_rv)


_DENSE_SHARED = {
    "gp_multidimensional_quasiperiodic_activity",
    "gp_multidimensional_quasiperiodic_activity_numba",
    "gp_framework_quasiperiodic_activity",
    "gp_pyaneti_quasiperiodic_activity",
}

_SPLEAF_SHARED = {
    "spleaf_multidimensional_esp_activity",
    "spleaf_multidimensional_esp_activity_slow",
    "spleaf_multidimensional_esp_activity_devel",
}

_TINYGP_SHARED = {
    "tinygp_multidimensional_matern32": (
        "_build_tinygp_multidimensional_matern32", ("prime", "deriv")
    ),
    "tinygp_multidimensional_quasiperiodic_activity": (
        "_build_tinygp_multidimensional", ("prime", "deriv")
    ),
    "tinygp_multidimensional_quasiperiodicsquaredexponential_activity": (
        "_build_tinygp_multidimensional_QPSE",
        ("QP_prime", "QP_deriv", "SE_prime", "SE_deriv"),
    ),
    "tinygp_multidimensional_quasiperiodiccosine_activity": (
        "_build_tinygp_multidimensional_QPCos",
        ("QP_prime", "QP_deriv", "CO_prime", "CO_deriv"),
    ),
    "tinygp_multiquasiperiodic_trainedsquaredexponential_activity": (
        "_build_tinygp_multiQP_trainedSE", ("QP_prime", "QP_deriv", "SE_prime")
    ),
}

_TINYGP_INDEPENDENT = {
    "tinygp_expsquared": "_build_tinygp_expsquared",
    "tinygp_matern32": "_build_tinygp_matern32",
    "tinygp_sho": "_build_tinygp_sho",
    "tinygp_quasiperiodic_activity": "_build_tinygp_quasiperiodic",
    "tinygp_quasiperiodic_derivative_activity": "_build_tinygp_quasiperiodic_derivative",
    "tinygp_quasiperiodiccosine_activity": "_build_tinygp_quasiperiodic_cosine",
    "tinygp_quasiperiodicsquaredexponential_activity": (
        "_build_tinygp_quasiperiodic_squaredexponential"
    ),
}

_DENSE_INDEPENDENT = {
    "gp_quasiperiodic_activity_alternative",
    "gp_quasiperiodic_activity_derivative",
    "gp_quasiperiodic_cosine_activity",
}

_SPLEAF_INDEPENDENT = {"spleaf_esp_activity", "spleaf_esp_activity_slow", "spleaf_sho"}
_GEORGE_INDEPENDENT = {"gp_quasiperiodic_activity", "detrending_matern32"}


def _backend(model):
    return type(model).__module__.rsplit(".", 1)[-1]


@lru_cache(maxsize=None)
def _tinygp_covariance_builder(backend, builder):
    import jax

    build_gp = getattr(import_module("pyorbit.models." + backend), builder)

    @jax.jit
    def covariance(parameters):
        return build_gp(parameters).covariance

    return covariance


def _spleaf_statistics(covariance, variance, residuals, rv, *, compute_smoother=True):
    # The inverse diagonal of an LDL^T factorization can be evaluated on
    # just the RV rows with semiseparable solves and linear memory.
    diagonal = covariance.D
    if np.any(diagonal <= 0) or not np.all(np.isfinite(diagonal)):
        return np.nan, np.nan

    loglike = covariance.loglike(residuals)
    if not compute_smoother:
        return loglike, 0.0

    basis = np.zeros_like(residuals)
    correction = 0.0
    for row in np.flatnonzero(rv & (variance > 0)):
        basis[row] = 1.0
        solved = covariance.solveL(basis)
        correction += variance[row] * np.sum(solved**2 / diagonal)
        basis[row] = 0.0
    n_rv = np.count_nonzero(rv)
    return loglike, np.clip(n_rv - correction, 0, n_rv)


def _shared_spleaf_statistics(model, backend, rv_names, *, compute_smoother):
    from spleaf import cov, term
    from pyorbit.models.spleaf_multidimensional_esp_activity import (
        _spleaf_noise_variance,
        _spleaf_rv_log_likelihood,
    )

    slow = backend == "spleaf_multidimensional_esp_activity_slow"
    variance = model.spleaf_err**2 if slow else _spleaf_noise_variance(model)
    p = model.internal_parameter_values
    kernel = term.ESPKernel(1.0, p["Prot"], p["Pdec"], p["Oamp"], nharm=model.n_harmonics)
    covariance = cov.Cov(
        model.spleaf_time,
        err=term.Error(np.sqrt(variance)),
        GP=term.MultiSeriesKernel(
            kernel, model.spleaf_series_index,
            model.internal_coeff_prime, model.internal_coeff_deriv,
        ),
    )
    rv = np.zeros(model.spleaf_time.size, dtype=bool)
    for name in rv_names:
        rv[model.spleaf_series_index[model._dataset_nindex[name]]] = True
    loglike, ks = _spleaf_statistics(
        covariance, variance, model.spleaf_res, rv, compute_smoother=compute_smoother
    )
    ai_names = [name for name in model._dataset_nindex if name not in rv_names]
    if ai_names:
        loglike -= _spleaf_rv_log_likelihood(model, ai_names, variance)
    if backend == "spleaf_multidimensional_esp_activity_devel":
        loglike -= model._log_scale(rv_names)
    return loglike, ks


def _shared_gp_statistics(model, rv_names, *, compute_smoother):
    backend = _backend(model)
    p = model.internal_parameter_values.copy()
    if backend != "tinygp_multidimensional_matern32" and not model.check_hyperparameter_values(p):
        return np.nan, np.nan

    if backend in _SPLEAF_SHARED:
        return _shared_spleaf_statistics(
            model, backend, rv_names, compute_smoother=compute_smoother
        )

    if backend == "gp_framework_quasiperiodic_activity":
        return conditional_rv_statistics(
            model._compute_cov_matrix(add_diagonal_errors=True),
            model._3ej**2, model._3res, np.arange(model._3res.size) < model._nx0,
            compute_smoother=compute_smoother,
        )

    variance = model._dataset_ej2
    if backend in _TINYGP_SHARED:
        builder, coefficients = _TINYGP_SHARED[backend]
        params = {key: p[key] for key in ("Pdec", "Prot", "Pcyc") if key in p}
        if "Oamp" in p:
            params["gamma"] = 1.0 / (2.0 * p["Oamp"]**2)
        if backend == "tinygp_multidimensional_matern32":
            params["scale"] = p["matern32_scale"]
        params.update(X=model._X, diag=variance)
        params.update({f"coeff_{name}": getattr(model, f"internal_coeff_{name}")
                       for name in coefficients})
        covariance = np.asarray(_tinygp_covariance_builder(backend, builder)(params))
    elif backend == "gp_pyaneti_quasiperiodic_activity":
        indices = list(range(model._added_datasets))
        labels = np.repeat(indices, [end - start for start, end in model._dataset_nindex])
        covariance = model._gp_covariance(indices, model._dataset_x0, labels)
        covariance[np.diag_indices_from(covariance)] += variance
    else:
        covariance = model._compute_cov_matrix()

    return conditional_rv_statistics(
        covariance, variance, model._dataset_res, model._rv_observation_mask(rv_names),
        compute_smoother=compute_smoother,
    )


def _independent_tinygp_covariance(model, backend, p, time, variance):
    params = dict(x0=time, diag=variance)
    if backend in ("tinygp_expsquared", "tinygp_matern32"):
        prefix = backend.removeprefix("tinygp_")
        scale = f"{prefix}_scale"
        if backend == "tinygp_matern32" and "matern32_rho" in p:
            p[scale] = p["matern32_rho"]
        model.update_parameter_values(p, replace_rotation=scale, replace_decay=scale)
        params.update(scale=p[scale], amplitude=p[f"{prefix}_sigma"])
    elif backend == "tinygp_sho":
        model.update_parameter_values(p, replace_rotation="sho_scale", replace_decay="sho_decay")
        if not model.check_hyperparameter_values(p, pam_scale="sho_scale", pam_decay="sho_decay"):
            return None
        omega = 2 * np.pi / p["sho_scale"]
        params.update(omega=omega, quality=omega * p["sho_decay"] / 2, sigma=p["sho_sigma"])
    else:
        model.update_parameter_values(p)
        if not model.check_hyperparameter_values(p):
            return None
        params.update({key: p[key] for key in ("Hamp", "Camp", "Prot", "Pdec", "Pcyc") if key in p})
        params["gamma"] = 1.0 / (2.0 * p["Oamp"]**2)
    return np.asarray(_tinygp_covariance_builder(backend, _TINYGP_INDEPENDENT[backend])(params))


def _independent_spleaf_statistics(model, backend, p, dataset):
    from spleaf import cov, term
    from pyorbit.common import gpu_backend

    if backend == "spleaf_sho":
        model.update_parameter_values(p, replace_rotation="sho_scale", replace_decay="sho_decay")
        if not model.check_hyperparameter_values(p, pam_scale="sho_scale", pam_decay="sho_decay"):
            return np.nan, np.nan
        quality = np.pi * p["sho_decay"] / p["sho_scale"]
        kernel = term.SHOKernel(p["sho_sigma"], p["sho_scale"], quality)
    else:
        model.update_parameter_values(p)
        if not model.check_hyperparameter_values(p):
            return np.nan, np.nan
        kernel = term.ESPKernel(p["Hamp"], p["Prot"], p["Pdec"], p["Oamp"], nharm=model.n_harmonics)

    order = np.argsort(dataset.x0)
    variance = np.asarray(dataset.e)**2 + np.asarray(dataset.jitter)**2
    group_jitter = backend == "spleaf_sho" or (
        backend == "spleaf_esp_activity" and not gpu_backend.gpu_enabled()
    )
    if group_jitter:
        # The CPU likelihood adds each of the instrument jitter terms
        # on its own mask, with the value used by the fitting backend.
        variance = np.asarray(dataset.e)**2
        for mask in model._unsort_jitter_mask[dataset.name_ref]:
            variance[mask] += dataset.jitter[mask][0]**2

    covariance = cov.Cov(
        dataset.x0[order], err=term.Error(np.sqrt(variance[order])), GP=kernel
    )
    return _spleaf_statistics(
        covariance, variance[order], np.asarray(dataset.residuals)[order],
        np.ones(dataset.n, dtype=bool),
    )


def _independent_gp_statistics(model, parameter_values, dataset):
    backend = _backend(model)
    p = parameter_values.copy()
    time = dataset.x0
    variance = np.asarray(dataset.e)**2 + np.asarray(dataset.jitter)**2
    residuals = np.asarray(dataset.residuals)
    rv = np.ones(dataset.n, dtype=bool)

    if backend in _SPLEAF_INDEPENDENT:
        return _independent_spleaf_statistics(model, backend, p, dataset)
    if backend in _TINYGP_INDEPENDENT:
        if backend == "tinygp_sho":
            order = model._sorting_mask[dataset.name_ref]
            time, variance, residuals = time[order], variance[order], residuals[order]
        covariance = _independent_tinygp_covariance(model, backend, p, time, variance)
        if covariance is None:
            return np.nan, np.nan
    elif backend in _DENSE_INDEPENDENT:
        model.update_parameter_values(p)
        if not model.check_hyperparameter_values(p):
            return np.nan, np.nan
        name = dataset.name_ref
        covariance = model._compute_cov_matrix(p, model._dist_t1[name], model._dist_t2[name], variance)
    else:
        # George and celerite expose the kernel used in the existing
        # likelihood. The setup here is invoked only during results.
        loglike = model.lnlk_compute(p, dataset)
        if not np.isfinite(loglike):
            return np.nan, np.nan
        gp = model.gp[dataset.name_ref]
        if backend in _GEORGE_INDEPENDENT:
            coordinates = model.gp_rvector[dataset.name_ref] if backend == "detrending_matern32" else time
            covariance = gp.get_matrix(coordinates)
        else:
            covariance = gp.kernel.get_value(np.subtract.outer(time, time))
        covariance[np.diag_indices_from(covariance)] += variance

    return conditional_rv_statistics(covariance, variance, residuals, rv)


class RvStatistics:
    """Evaluate conditional RV statistics using the model container's residuals."""

    def __init__(self, mc, *, compute_smoother=False):
        self.compute_smoother = compute_smoother
        rv_names = {name for name, dataset in mc.dataset_dict.items()
                    if mc._is_active_rv_dataset(dataset) and dataset.n}
        if not rv_names:
            raise ValueError("the fit has no active RV observations")

        gp_by_dataset = {}
        for name, dataset in mc.dataset_dict.items():
            if dataset.models and not {"none", "None"}.intersection(dataset.models):
                gp_by_dataset[name] = [
                    model_name for model_name in dataset.models
                    if getattr(mc.models[model_name], "internal_likelihood", False)
                ]

        shared = {
            gp_name for name in rv_names for gp_name in gp_by_dataset[name]
            if hasattr(mc.models[gp_name], "delayed_lnlk_computation")
        }
        self.conditioning_datasets = {
            name for name, gps in gp_by_dataset.items()
            if name not in rv_names and shared.intersection(gps)
        }
        self.ndata = sum(mc.dataset_dict[name].n for name in rv_names)
        participating = rv_names | self.conditioning_datasets
        _, self.kp, _ = mc._count_dataset_ndata_ndim(participating)

        # Without an indicator in an RV GP, the existing RV likelihood
        # already gives the conditional density, including for legacy fits.
        if not compute_smoother and not self.conditioning_datasets:
            return

        for gp_name in shared:
            backend = _backend(mc.models[gp_name])
            if backend not in _DENSE_SHARED | _SPLEAF_SHARED | _TINYGP_SHARED.keys():
                raise ValueError(f"unsupported shared GP {gp_name!r} ({backend})")
        if compute_smoother:
            for name in rv_names:
                for gp_name in gp_by_dataset[name]:
                    if gp_name in shared:
                        continue
                    backend = _backend(mc.models[gp_name])
                    if not (backend in _DENSE_INDEPENDENT | _SPLEAF_INDEPENDENT
                            | _GEORGE_INDEPENDENT | _TINYGP_INDEPENDENT.keys()
                            or backend.startswith("celerite2_")):
                        raise ValueError(f"unsupported RV GP {gp_name!r} ({backend})")

        for name in participating:
            if len(gp_by_dataset[name]) > 1:
                raise ValueError(f"multiple GP likelihoods in dataset {name!r}")
            for model_name in mc.dataset_dict[name].models:
                model = mc.models[model_name]
                if getattr(model, "external_dataset", False) or getattr(model, "residuals_analysis", False):
                    raise ValueError(f"unsupported likelihood model {model_name!r} in dataset {name!r}")
                parent = getattr(mc, "parent_models", {}).get(getattr(model, "parent_model", None))
                if getattr(parent, "external_dataset", False):
                    raise ValueError(f"unsupported external likelihood in dataset {name!r}")

    def evaluate(self, mc, theta):
        if not self.compute_smoother and not self.conditioning_datasets:
            return mc.rv_log_likelihood(theta), 0.0

        self.ks = 0.0
        loglike = mc.log_priors_likelihood(
            theta, return_priors=False, rv_only=True, rv_statistics=self
        )
        if not np.isfinite(loglike) or not np.isfinite(self.ks):
            return np.nan, np.nan
        return loglike, self.ks

    def independent_gp(self, model, parameters, dataset):
        try:
            if not self.compute_smoother:
                return model.lnlk_compute(parameters, dataset)

            loglike, ks = _independent_gp_statistics(model, parameters, dataset)
        except LinAlgError:
            return np.nan
        self.ks += ks
        return loglike

    def shared_gp(self, model, rv_names):
        try:
            loglike, ks = _shared_gp_statistics(
                model, rv_names, compute_smoother=self.compute_smoother
            )
        except LinAlgError:
            return np.nan
        self.ks += ks
        return loglike


class RvMgic(RvStatistics):
    """Evaluate the conditional RV likelihood and the smoother trace for MGIC."""

    def __init__(self, mc):
        super().__init__(mc, compute_smoother=True)
