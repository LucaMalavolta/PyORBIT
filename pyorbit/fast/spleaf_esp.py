"""
pyorbit.fast.spleaf_esp -- fused, compiled S+LEAF log-likelihood for PyORBIT's
'spleaf_multidimensional_esp' Gaussian-process model.

This module re-implements, with numba, exactly what PyORBIT's
``SPLEAF_Multidimensional_ESP.lnlk_compute`` evaluates through spleaf::

    cov = spleaf.cov.Cov(t,
            err=term.Error(err),
            GP=term.MultiSeriesKernel(term.ESPKernel(1., Prot, Pdec, Oamp, nharm=nharm),
                                      series_index, alpha, beta),
            jitter_0=term.InstrumentJitter(mask_0, sig_0), ...)
    cov.set_param([Prot, Pdec, Oamp, alpha_0.., beta_0.., sig_0..], cov.param[1:])
    cov.loglike(res)

Fidelity
--------
* Every arithmetic operation of spleaf's kernel assembly (term.py) and of its C
  Cholesky / solveL / chi2 / logdet (libspleaf.c, __init__.py) is reproduced in the
  same order (the spleaf wheel is compiled without FMA and numba is used without
  fastmath, so the semiseparable part is bit-identical when fed the same inputs),
  numpy's pairwise summation is reproduced for the reductions (np.sum).
* The only unavoidable differences are ulp-level ones coming from transcendental
  functions: numpy 1.24 uses its own SIMD implementations of sin/cos/exp/log which
  differ from glibc's (used by numba) by 1-3 ulp, and scipy.special.ive (AMOS) is
  replaced by a series / Hankel-asymptotic implementation accurate to a few ulp.
* nan / inf behaviour follows the same IEEE arithmetic; when a pivot D_i is negative
  or nan spleaf necessarily returns nan (log of it), so we return nan immediately.

Performance
-----------
* The ESP kernel has a single decay rate, so phi[i, s] = exp(-la*dt_i) for every
  semiseparable column: the r x r Cholesky state S is updated with one scalar factor.
* The full history S[n, r, r] that libspleaf stores (3.5 MB for n=608, r=27) is
  replaced by a rolling r x r matrix (stays in L1), the forward solve, chi2 and logdet
  are fused in the same pass, and the U/V rows are generated on the fly.
* Harmonics cos(k nu t), sin(k nu t) are obtained by angle-addition recurrences from
  cos/sin(nu t), corrected exactly for the rounding of the spleaf phase fl(fl(k nu) t)
  (see _harmonics), giving results within a few ulp of the direct evaluation.

Public API
----------
    esp_multiseries_loglike(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                            alpha, beta, jit_sig, res, nharm) -> float   (numba @njit)
    ESPMultiSeriesFast(gp_model)            convenience wrapper (.arrays, .loglike(...))
    building blocks (all @njit):
      esp_kernel_coefficients(Prot, Pdec, Oamp, nharm)
      esp_build_semisep(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                        alpha, beta, jit_sig, nharm) -> (A, U, V, phi)
      semisep_cholesky(A, U, V, phi) -> (D, W)
      semisep_solveL(U, W, phi, y) -> x
      semisep_loglike(A, U, V, phi, y) -> float
      ive_int(nmax, x) -> ive(0..nmax, x)
      np_pairwise_sum(a, lo, n) -> float (numpy-identical summation)
"""
import math
import numpy as np
from numba import njit

__all__ = ['esp_multiseries_loglike', 'ESPMultiSeriesFast', 'esp_kernel_coefficients',
           'esp_build_semisep', 'semisep_cholesky', 'semisep_solveL', 'semisep_loglike',
           'semisep_loglike_scalarphi', 'ive_int', 'np_pairwise_sum', 'build_static_arrays']

# ----------------------------------------------------------------------------------
# Constants, computed with exactly the same Python expressions as spleaf.term.ESKernel
# (defaults coef_la=1.0907260149419182, mu=1.326644517327145) and spleaf.Spleaf.loglike
# ----------------------------------------------------------------------------------
_ES_COEF_LA = 1.0907260149419182
_ES_MU = 1.326644517327145
_ES_COEF_B = 1 / _ES_MU
_ES_COEF_A0 = 2 / 3 * (1 + _ES_COEF_B**2)
_ES_COEF_A = 1 - _ES_COEF_A0
_TWO_PI = float(2 * np.pi)
_LOG_2PI = float(np.log(2.0 * np.pi))       # numpy's own log, as in Spleaf.loglike
_INV_SQRT_2PI = 1.0 / math.sqrt(2.0 * math.pi)

# split constant for Dekker's exact product (2^27 + 1)
_SPLIT = 134217729.0

# vector padding of the semiseparable rank (multiple of 4 doubles = one AVX2 register;
# LLVM uses 256-bit vectors on Skylake-X/Cascade Lake by default)
_PAD = 4

# At large variance contrasts, roundoff in the ESP covariance can dominate
# the white-noise diagonal, especially in densely sampled photometry.
_MAX_ESP_VARIANCE_RATIO = 65536.0

_NJ = dict(cache=True, error_model='numpy', nogil=True)


# ----------------------------------------------------------------------------------
# numpy-identical pairwise summation (numpy/core/src/umath/loops_utils.h.src)
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def _pw_leaf(a, lo, n):
    """numpy pairwise_sum for n <= 128 (8 interleaved accumulators)."""
    if n < 8:
        res = 0.0
        for i in range(n):
            res += a[lo + i]
        return res
    elif n <= 128:
        r0 = a[lo]
        r1 = a[lo + 1]
        r2 = a[lo + 2]
        r3 = a[lo + 3]
        r4 = a[lo + 4]
        r5 = a[lo + 5]
        r6 = a[lo + 6]
        r7 = a[lo + 7]
        i = 8
        nlim = n - (n % 8)
        while i < nlim:
            j = lo + i
            r0 += a[j]
            r1 += a[j + 1]
            r2 += a[j + 2]
            r3 += a[j + 3]
            r4 += a[j + 4]
            r5 += a[j + 5]
            r6 += a[j + 6]
            r7 += a[j + 7]
            i += 8
        res = ((r0 + r1) + (r2 + r3)) + ((r4 + r5) + (r6 + r7))
        while i < n:
            res += a[lo + i]
            i += 1
        return res
    return np.nan  # not reached (n > 128 handled by np_pairwise_sum)


@njit(**_NJ)
def np_pairwise_sum(a, lo, n):
    """sum(a[lo:lo+n]) with exactly numpy's pairwise algorithm (bit-identical np.sum
    for a contiguous float64 vector of length <= 8192).
    numpy's recursion (split at n2 = n//2 - (n//2)%8 when n > 128) is emulated with an
    explicit stack: numba cannot load cached functions that call recursive ones."""
    if n <= 128:
        return _pw_leaf(a, lo, n)
    st_lo = np.empty(64, dtype=np.int64)
    st_n = np.empty(64, dtype=np.int64)
    st_stage = np.empty(64, dtype=np.int64)
    st_val = np.empty(64)
    sp = 0
    st_lo[0] = lo
    st_n[0] = n
    st_stage[0] = 0
    ret = 0.0
    while sp >= 0:
        m = st_n[sp]
        l0 = st_lo[sp]
        if m <= 128:
            ret = _pw_leaf(a, l0, m)
            sp -= 1
            continue
        n2 = m // 2
        n2 -= n2 % 8
        stage = st_stage[sp]
        if stage == 0:
            st_stage[sp] = 1
            sp += 1
            st_lo[sp] = l0
            st_n[sp] = n2
            st_stage[sp] = 0
        elif stage == 1:
            st_val[sp] = ret
            st_stage[sp] = 2
            sp += 1
            st_lo[sp] = l0 + n2
            st_n[sp] = m - n2
            st_stage[sp] = 0
        else:
            ret = st_val[sp] + ret
            sp -= 1
    return ret


@njit(**_NJ)
def _np_sum(a, n):
    """np.sum(a[:n]) (numpy reduces buffers of 8192 elements pairwise, then adds)."""
    if n <= 8192:
        return np_pairwise_sum(a, 0, n)
    res = 0.0
    lo = 0
    while lo < n:
        m = min(8192, n - lo)
        res += np_pairwise_sum(a, lo, m)
        lo += m
    return res


# ----------------------------------------------------------------------------------
# Exponentially scaled modified Bessel functions of integer order, ive(k, x), k=0..nmax
# (replaces scipy.special.ive in spleaf.term._ESP_PKernel._calccoefs)
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def ive_int(nmax, x):
    """Return array [ive(0, x), ..., ive(nmax, x)] for x >= 0 (I_k(x) * exp(-x)).
    Power series for small x, Hankel asymptotic expansion for large x. Relative
    accuracy is a few 1e-16 (validated against scipy.special.ive)."""
    out = np.empty(nmax + 1)
    if not (x >= 0.0):          # nan (or negative, not reachable from 1/(4 eta^2))
        for k in range(nmax + 1):
            out[k] = np.nan
        return out
    for k in range(nmax + 1):
        if x <= 25.0 + 1.5 * k * k:
            # I_k(x) = sum_m (x/2)^(2m+k) / (m! (m+k)!)
            h = 0.5 * x
            t0 = 1.0
            for j in range(1, k + 1):
                t0 *= h / j
            q = h * h
            s = t0
            term = t0
            m = 1
            while True:
                term *= q / (m * (m + k))
                s += term
                if term <= 1e-17 * s:
                    break
                m += 1
                if m > 100000:
                    break
            out[k] = s * math.exp(-x)
        elif x == np.inf:
            out[k] = 0.0
        else:
            # ive(k, x) = 1/sqrt(2 pi x) sum_m (-1)^m prod_{j<=m} (4k^2-(2j-1)^2) / (m! (8x)^m)
            mu = 4.0 * k * k
            s = 1.0
            term = 1.0
            x8 = 8.0 * x
            prev = 2.0
            for m in range(1, 200):
                tj = 2.0 * m - 1.0
                term *= -(mu - tj * tj) / (m * x8)
                at = abs(term)
                if at > prev:
                    break
                s += term
                prev = at
                if at <= 1e-17 * abs(s):
                    break
            out[k] = s * _INV_SQRT_2PI / math.sqrt(x)
    return out


# ----------------------------------------------------------------------------------
# Kernel coefficients (ESKernel._getcoefs, _ESP_PKernel._calccoefs)
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def esp_kernel_coefficients(Prot, Pdec, Oamp, nharm, sig=1.0):
    """Scalar coefficients of ESPKernel(sig, P=Prot, rho=Pdec, eta=Oamp, nharm).

    Returns (la, nu_es, a0_es, a_es, b_es, ap, nuk, AK) with
      la, nu_es           decay rate / frequency of the ES kernel
      a0_es, a_es, b_es   ES amplitudes (Exponential a0, Quasiperiodic a, b)
      ap[0..nharm]        normalised harmonic amplitudes of the periodic part
      nuk[0..nharm]       k * (2 pi / P)  (nuk[0] = 0)
      AK                  kernel variance k(0) exactly as spleaf accumulates it
    """
    # ESKernel(sig, rho=Pdec)
    la = _ES_COEF_LA / Pdec
    nu_es = _ES_MU * la
    var = sig * sig
    a0_es = _ES_COEF_A0 * var
    a_es = _ES_COEF_A * var
    b_es = _ES_COEF_B * var
    # _ESP_PKernel(P=Prot, eta=Oamp, nharm)
    eta2 = Oamp * Oamp
    f = 1 / (4 * eta2)
    bes = ive_int(nharm, f)
    ap = np.empty(nharm + 1)
    for k in range(nharm + 1):
        ap[k] = bes[k]
    ap[0] /= 2
    deno = np_pairwise_sum(ap, 0, nharm + 1)
    for k in range(nharm + 1):
        ap[k] /= deno
    nu = _TWO_PI / Prot
    nuk = np.empty(nharm + 1)
    nuk[0] = 0.0
    for k in range(1, nharm + 1):
        nuk[k] = k * nu
    # variances: ES (0 + a0) + a ; periodic ((0 + ap0) + ap1) + ... ; product
    A1 = (0.0 + a0_es) + a_es
    A2 = 0.0
    for k in range(nharm + 1):
        A2 += ap[k]
    AK = A1 * A2
    return la, nu_es, a0_es, a_es, b_es, ap, nuk, AK


# ----------------------------------------------------------------------------------
# cos / sin of the harmonics  (spleaf: cos(fl(fl(k*nu)*t)), sin(...))
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def _harmonics(ti, nuk, nharm, ch, sh):
    """Fill ch[k] = cos(fl(nuk[k]*ti)), sh[k] = sin(fl(nuk[k]*ti)) for k = 1..nharm.

    k = 1 is evaluated directly. For k >= 2 the angle-addition recurrence from
    theta_1 = fl(nuk[1]*ti) gives cos/sin(k*theta_1) (exact real k*theta_1) to a few ulp;
    the residual delta_k = theta_k - k*theta_1 (theta_k = fl(nuk[k]*ti) is spleaf's
    rounded phase; |delta_k| ~ 1e-13) is computed exactly with a Dekker split and
    applied to first order (the neglected delta^2/2 ~ 1e-26 is far below 1 ulp).
    """
    if nharm < 1:
        return
    th1 = nuk[1] * ti
    c1 = math.cos(th1)
    s1 = math.sin(th1)
    ch[1] = c1
    sh[1] = s1
    if nharm < 2:
        return
    # exact split th1 = hi + lo (hi has <= 26 significant bits => k*hi exact for k < 2^27)
    cs = _SPLIT * th1
    hi = cs - (cs - th1)
    lo = th1 - hi
    ck = c1
    sk = s1
    for k in range(2, nharm + 1):
        cn = ck * c1 - sk * s1
        sn = sk * c1 + ck * s1
        ck = cn
        sk = sn
        thk = nuk[k] * ti
        # delta = thk - k*th1 = (thk - k*hi) - k*lo ; first difference is exact (Sterbenz)
        d = (thk - k * hi) - k * lo
        ch[k] = ck - sk * d
        sh[k] = sk + ck * d


@njit(**_NJ)
def _harmonics_direct(ti, nuk, nharm, ch, sh):
    for k in range(1, nharm + 1):
        th = nuk[k] * ti
        ch[k] = math.cos(th)
        sh[k] = math.sin(th)


# ----------------------------------------------------------------------------------
# Rows of the S+LEAF representation (A_i, U_i, V_i, phi_i)
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def _esp_fill_rows(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                   alpha, beta, jit_sig, nharm, A, U, V, E):
    """Fill A[n], U[n, rp], V[n, rp] (rp >= r; padding columns set to 0) and
    E[n] (E[i] = exp(-la (t_i - t_{i-1})) = phi_{i-1, s} for every s; E[0] = 1),
    reproducing spleaf's Error + MultiSeriesKernel(ESPKernel) + InstrumentJitter
    assembly operation by operation."""
    n = t.shape[0]
    rp = U.shape[1]
    r2 = 2 * nharm + 1
    r = 3 * r2
    r2b = 2 * r2
    la, nu_es, a0_es, a_es, b_es, ap, nuk, AK = esp_kernel_coefficients(Prot, Pdec, Oamp, nharm)
    mla = -la
    # ES kernel, scalar parts (ExponentialKernel._deriv, QuasiperiodicKernel._deriv)
    mla_a0 = mla * a0_es
    da1 = mla * a_es + nu_es * b_es
    db1 = mla * b_es - nu_es * a_es
    # periodic part: g_k = nu_k a_k  (db = -nu_k a_k)
    gk = np.empty(nharm + 1)
    for k in range(nharm + 1):
        gk[k] = nuk[k] * ap[k]
    du2_0 = 0.0 * ap[0]
    ch = np.empty(nharm + 1)
    sh = np.empty(nharm + 1)
    u2 = np.empty(r2)
    v2 = np.empty(r2)
    du2 = np.empty(r2)
    dv2 = np.empty(r2)
    prod = np.empty(r)
    tprev = t[0]
    for i in range(n):
        ti = t[i]
        # ---- ES kernel (Exponential(a0, la) + Quasiperiodic(a, b, la, nu)) ----
        nut = nu_es * ti
        c = math.cos(nut)
        s = math.sin(nut)
        U1_1 = a_es * c + b_es * s
        U1_2 = a_es * s - b_es * c
        dU1_1 = da1 * c + db1 * s
        dU1_2 = da1 * s - db1 * c
        dV1_1 = la * c - nu_es * s
        dV1_2 = la * s + nu_es * c
        # ---- periodic part (Exponential(a_0, 0) + Quasiperiodic(a_k, 0, 0, k nu)) ----
        _harmonics(ti, nuk, nharm, ch, sh)
        u2[0] = ap[0]
        v2[0] = 1.0
        du2[0] = du2_0
        dv2[0] = 0.0
        for k in range(1, nharm + 1):
            ck = ch[k]
            sk = sh[k]
            j = 2 * k - 1
            u2[j] = ap[k] * ck
            v2[j] = ck
            u2[j + 1] = ap[k] * sk
            v2[j + 1] = sk
            du2[j] = -(gk[k] * sk)
            du2[j + 1] = gk[k] * ck
            dv2[j] = -(nuk[k] * sk)
            dv2[j + 1] = nuk[k] * ck
        # ---- ProductKernel (_compute, _deriv) + MultiSeriesKernel combination ----
        sid = series_id[i]
        al = alpha[sid]
        be = beta[sid]
        for k2 in range(r2):
            pu = u2[k2]
            pv = v2[k2]
            pdu = du2[k2]
            pdv = dv2[k2]
            # k1 = 0 : U1 = a0, V1 = 1, dU1 = -la a0, dV1 = la
            uk = a0_es * pu
            vk = 1.0 * pv
            duk = mla_a0 * pu + a0_es * pdu
            dvk = la * pv + 1.0 * pdv
            prod[k2] = duk * dvk
            U[i, k2] = al * uk + be * duk
            V[i, k2] = al * vk + be * dvk
            # k1 = 1 : U1 = a c + b s, V1 = c
            uk = U1_1 * pu
            vk = c * pv
            duk = dU1_1 * pu + U1_1 * pdu
            dvk = dV1_1 * pv + c * pdv
            prod[r2 + k2] = duk * dvk
            U[i, r2 + k2] = al * uk + be * duk
            V[i, r2 + k2] = al * vk + be * dvk
            # k1 = 2 : U1 = a s - b c, V1 = s
            uk = U1_2 * pu
            vk = s * pv
            duk = dU1_2 * pu + U1_2 * pdu
            dvk = dV1_2 * pv + s * pdv
            prod[r2b + k2] = duk * dvk
            U[i, r2b + k2] = al * uk + be * duk
            V[i, r2b + k2] = al * vk + be * dvk
        for k in range(r, rp):
            U[i, k] = 0.0
            V[i, k] = 0.0
        # B = np.sum(dU * dV, axis=1) (numpy pairwise order)
        if r <= 128:
            B = _pw_leaf(prod, 0, r)
        else:
            B = np_pairwise_sum(prod, 0, r)
        # A: ((0 + err^2) + alpha^2 K(0)) + beta^2 B, then + jitter^2
        Ai = (err2[i] + (al * al) * AK) + (be * be) * B
        jt = jit_term_of_point[i]
        if jt >= 0:
            Ai += jit_sig[jt] * jit_sig[jt]
        A[i] = Ai
        # phi = exp(-la dt) (ES columns) x exp(-0 dt) = 1 (periodic columns)
        E[i] = math.exp(mla * (ti - tprev))
        tprev = ti
    E[0] = 1.0


# ----------------------------------------------------------------------------------
# Building block: full S+LEAF representation, identical layout to spleaf's Cov
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def esp_build_semisep(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                      alpha, beta, jit_sig, nharm):
    """Return (A[n], U[n, r], V[n, r], phi[n-1, r]) exactly as spleaf's Cov.A/U/V/phi."""
    n = t.shape[0]
    r = 3 * (2 * nharm + 1)
    A = np.empty(n)
    U = np.empty((n, r))
    V = np.empty((n, r))
    E = np.empty(n)
    _esp_fill_rows(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                   alpha, beta, jit_sig, nharm, A, U, V, E)
    phi = np.empty((max(n - 1, 0), r))
    for i in range(1, n):
        for s in range(r):
            phi[i - 1, s] = E[i]
    return A, U, V, phi


# ----------------------------------------------------------------------------------
# Building blocks: generic semiseparable (b = 0) Cholesky / solve / loglike,
# bit-identical to libspleaf's spleaf_cholesky / spleaf_solveL (no leaf part)
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def semisep_cholesky(A, U, V, phi):
    """C = L D L^T for C = diag(A) + Sep(U, V, phi). Returns (D, W).
    Rolling r x r state (S stored transposed: S2[t, s] = S_spleaf[s, t])."""
    n = A.shape[0]
    r = U.shape[1]
    D = np.empty(n)
    W = np.empty((n, r))
    S2 = np.zeros((r, r))
    aw = np.empty(r)
    SU = np.empty(r)
    D[0] = A[0]
    for s in range(r):
        W[0, s] = V[0, s] / D[0]
    for i in range(1, n):
        Dp = D[i - 1]
        for s in range(r):
            aw[s] = W[i - 1, s] * Dp
            SU[s] = 0.0
        for t_ in range(r):
            wt = W[i - 1, t_]
            ut = U[i, t_]
            pt = phi[i - 1, t_]
            for s in range(r):
                v = (phi[i - 1, s] * pt) * (S2[t_, s] + aw[s] * wt)
                S2[t_, s] = v
                SU[s] += v * ut
        Di = A[i]
        for s in range(r):
            Di -= U[i, s] * (SU[s] + 0.0)
        D[i] = Di
        for s in range(r):
            W[i, s] = (V[i, s] - (SU[s] + 0.0)) / Di
    return D, W


@njit(**_NJ)
def semisep_solveL(U, W, phi, y):
    """x = L^-1 y (spleaf_solveL with b = 0)."""
    n = y.shape[0]
    r = U.shape[1]
    x = np.empty(n)
    f = np.zeros(r)
    x[0] = y[0]
    for i in range(1, n):
        xi = y[i]
        xp = x[i - 1]
        for s in range(r):
            f[s] = phi[i - 1, s] * (f[s] + W[i - 1, s] * xp)
            xi -= U[i, s] * f[s]
        x[i] = xi
    return x


@njit(**_NJ)
def semisep_loglike(A, U, V, phi, y):
    """spleaf Cov.loglike(y) for a b=0 S+LEAF matrix given by (A, U, V, phi)."""
    n = A.shape[0]
    D, W = semisep_cholesky(A, U, V, phi)
    x = semisep_solveL(U, W, phi, y)
    q = np.empty(n)
    lg = np.empty(n)
    for i in range(n):
        q[i] = x[i] * x[i] / D[i]
        lg[i] = math.log(D[i])
    return -0.5 * (_np_sum(q, n) + _np_sum(lg, n) + n * _LOG_2PI)


@njit(**_NJ)
def semisep_loglike_scalarphi(A, U, V, E, y, r):
    """Fused LDL^T + forward solve + chi2 + logdet for a b=0 S+LEAF matrix whose
    phi[i-1, s] = E[i] for every column s (U, V may be zero-padded to rp >= r columns).
    Same operation order as libspleaf (bit-identical D, x, chi2), only a rolling
    r x rp state. Returns spleaf's loglike; nan as soon as a pivot is < 0 or nan."""
    n = A.shape[0]
    if n == 0:
        return 0.0
    rp = U.shape[1]
    Wp = np.zeros(rp)       # W_{i-1}
    aw = np.zeros(rp)       # W_{i-1} * D_{i-1}
    SU = np.zeros(rp)       # S_i U_i
    f = np.zeros(rp)        # forward-solve state
    S2 = np.zeros((r, rp))  # rolling Cholesky state, transposed: S2[t, s] = S[s, t]
    q = np.empty(n)         # x_i^2 / D_i
    lg = np.empty(n)        # log D_i

    Dp = A[0]
    if not (Dp >= 0.0):
        if Dp != 0.0:
            return np.nan
    for s in range(r):
        Wp[s] = V[0, s] / Dp
    xp = y[0]
    q[0] = xp * xp / Dp
    lg[0] = math.log(Dp)

    for i in range(1, n):
        e = E[i]
        e2 = e * e
        # ---- S <- e^2 (S + D_{i-1} w w^T) ;  SU = S U_i  (C order, 4 rows per pass) ----
        for s in range(rp):
            aw[s] = Wp[s] * Dp
            SU[s] = 0.0
        tt = 0
        while tt + 4 <= r:
            w0 = Wp[tt]
            w1 = Wp[tt + 1]
            w2 = Wp[tt + 2]
            w3 = Wp[tt + 3]
            q0 = U[i, tt]
            q1 = U[i, tt + 1]
            q2 = U[i, tt + 2]
            q3 = U[i, tt + 3]
            S0 = S2[tt]
            S1 = S2[tt + 1]
            S2_ = S2[tt + 2]
            S3 = S2[tt + 3]
            for s in range(rp):
                a_s = aw[s]
                x0 = e2 * (S0[s] + a_s * w0)
                x1 = e2 * (S1[s] + a_s * w1)
                x2 = e2 * (S2_[s] + a_s * w2)
                x3 = e2 * (S3[s] + a_s * w3)
                S0[s] = x0
                S1[s] = x1
                S2_[s] = x2
                S3[s] = x3
                SU[s] = (((SU[s] + x0 * q0) + x1 * q1) + x2 * q2) + x3 * q3
            tt += 4
        while tt < r:
            w0 = Wp[tt]
            q0 = U[i, tt]
            S0 = S2[tt]
            for s in range(rp):
                x0 = e2 * (S0[s] + aw[s] * w0)
                S0[s] = x0
                SU[s] += x0 * q0
            tt += 1
        # ---- D_i and forward solve x_i (fused) ----
        xi = y[i]
        for s in range(rp):
            f[s] = e * (f[s] + Wp[s] * xp)
        Di = A[i]
        for s in range(r):
            us = U[i, s]
            Di -= us * (SU[s] + 0.0)
            xi -= us * f[s]
        if not (Di >= 0.0):
            # spleaf: log(D_i) is nan => loglike is nan  (D_i = +-0 continues as in spleaf)
            if Di != 0.0:
                return np.nan
        for s in range(r):
            Wp[s] = (V[i, s] - (SU[s] + 0.0)) / Di
        q[i] = xi * xi / Di
        lg[i] = math.log(Di)
        Dp = Di
        xp = xi

    return -0.5 * (_np_sum(q, n) + _np_sum(lg, n) + n * _LOG_2PI)


# ----------------------------------------------------------------------------------
# Fused ESP multi-series log-likelihood
# ----------------------------------------------------------------------------------
@njit(**_NJ)
def esp_multiseries_loglike(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                            alpha, beta, jit_sig, res, nharm):
    """Log-likelihood of res under the PyORBIT/spleaf 'spleaf_multidimensional_esp'
    covariance (same value as spleaf Cov.set_param(...); Cov.loglike(res)).

    t                 float64[n]  merged, time-sorted times (gp.spleaf_time)
    series_id         int64[n]    series of each merged point
    err2              float64[n]  squared errors (gp.spleaf_err**2)
    jit_term_of_point int64[n]    InstrumentJitter term covering the point, -1 if none
    Prot, Pdec, Oamp  float64     ESPKernel P, rho, eta (sig = 1)
    alpha, beta       float64[nseries]  (PyORBIT con_amp, rot_amp)
    jit_sig           float64[njit]
    res               float64[n]  residuals in merged order
    nharm             int64
    """
    n = t.shape[0]
    if n == 0:
        return 0.0
    r = 3 * (2 * nharm + 1)
    rp = ((r + _PAD - 1) // _PAD) * _PAD
    A = np.empty(n)
    U = np.empty((n, rp))
    V = np.empty((n, rp))
    E = np.empty(n)
    _esp_fill_rows(t, series_id, err2, jit_term_of_point, Prot, Pdec, Oamp,
                   alpha, beta, jit_sig, nharm, A, U, V, E)
    return semisep_loglike_scalarphi(A, U, V, E, res, r)


@njit(**_NJ)
def esp_single_loglike(t, err2, jitter2, Prot, Pdec, Oamp, sig, res, nharm):
    """S+LEAF ESPKernel for one series, without derivative terms."""
    n = len(t)
    la, nu_es, a0_es, a_es, b_es, ap, nuk, variance = esp_kernel_coefficients(Prot, Pdec, Oamp, nharm, sig)
    r2 = 2 * nharm + 1
    r = 3 * r2
    rp = ((r + _PAD - 1) // _PAD) * _PAD
    a = np.empty(n)
    for i in range(n):
        if not (variance <= _MAX_ESP_VARIANCE_RATIO * (err2[i] + jitter2[i])):
            return np.nan
        a[i] = (err2[i] + variance) + jitter2[i]

    u = np.zeros((n, rp))
    v = np.zeros((n, rp))
    phi = np.empty(n)
    ch = np.empty(nharm + 1)
    sh = np.empty(nharm + 1)
    pu = np.empty(r2)
    pv = np.empty(r2)
    pu[0] = ap[0]
    pv[0] = 1.0
    phi[0] = 1.0

    for i in range(n):
        if i:
            phi[i] = math.exp(-la * (t[i] - t[i - 1]))
        c = math.cos(nu_es * t[i])
        s = math.sin(nu_es * t[i])
        es_u1 = a_es * c + b_es * s
        es_u2 = a_es * s - b_es * c
        _harmonics(t[i], nuk, nharm, ch, sh)
        for k in range(1, nharm + 1):
            j = 2 * k - 1
            pu[j] = ap[k] * ch[k]
            pu[j + 1] = ap[k] * sh[k]
            pv[j], pv[j + 1] = ch[k], sh[k]
        for j in range(r2):
            u[i, j] = a0_es * pu[j]
            u[i, r2 + j] = es_u1 * pu[j]
            u[i, 2 * r2 + j] = es_u2 * pu[j]
            v[i, j] = pv[j]
            v[i, r2 + j] = c * pv[j]
            v[i, 2 * r2 + j] = s * pv[j]

    return semisep_loglike_scalarphi(a, u, v, phi, res, r)


@njit(**_NJ)
def sho_loglike(t, err2, jitter2, period, damping_time, sig, res):
    """S+LEAF SHOKernel, including its overdamped branch at Q = 0.5."""
    n = len(t)
    quality = (_TWO_PI / period) * damping_time / 2.0
    variance = sig**2
    decay = math.pi / (period * quality)
    a = np.empty(n)
    u = np.empty((n, 2))
    v = np.empty((n, 2))
    phi = np.empty((n - 1, 2))

    # Match the regularization in S+LEAF's USHOKernel and OSHOKernel.
    if quality > 0.5:
        q = math.sqrt(np.maximum(4.0 * quality**2 - 1.0, 1e-5))
        b = variance / q
        frequency = decay * q
        for i in range(n):
            angle = frequency * t[i]
            c, s = math.cos(angle), math.sin(angle)
            a[i] = (err2[i] + variance) + jitter2[i]
            u[i, 0] = variance * c + b * s
            u[i, 1] = variance * s - b * c
            v[i, 0], v[i, 1] = c, s
            if i:
                factor = math.exp(-decay * (t[i] - t[i - 1]))
                phi[i - 1, 0] = factor
                phi[i - 1, 1] = factor
    else:
        q = math.sqrt(np.maximum(1.0 - 4.0 * quality**2, 1e-5))
        a1 = variance * (1.0 + 1.0 / q) / 2.0
        a2 = variance * (1.0 - 1.0 / q) / 2.0
        decay1 = decay * (1.0 - q)
        decay2 = decay * (1.0 + q)
        for i in range(n):
            a[i] = ((err2[i] + a1) + a2) + jitter2[i]
            u[i, 0], u[i, 1] = a1, a2
            v[i, 0], v[i, 1] = 1.0, 1.0
            if i:
                dt = t[i] - t[i - 1]
                phi[i - 1, 0] = math.exp(-decay1 * dt)
                phi[i - 1, 1] = math.exp(-decay2 * dt)

    return semisep_loglike(a, u, v, phi, res)


# ----------------------------------------------------------------------------------
# Python helpers
# ----------------------------------------------------------------------------------
def build_static_arrays(spleaf_time, spleaf_series_index, spleaf_err, jitter_masks):
    """(t, series_id, err2, jit_term_of_point) from PyORBIT-style fields.
    Raises ValueError if a point is in no / several series or jitter masks overlap."""
    t = np.ascontiguousarray(spleaf_time, dtype=np.float64)
    n = t.shape[0]
    if n > 1 and np.min(t[1:] - t[:-1]) < 0:
        raise ValueError('spleaf_esp: times must be sorted')
    series_id = np.full(n, -1, dtype=np.int64)
    for k, ik in enumerate(spleaf_series_index):
        ik = np.asarray(ik)
        if ik.dtype == bool:
            ik = np.flatnonzero(ik)
        if np.any(series_id[ik] != -1) or len(np.unique(ik)) != len(ik):
            raise ValueError('spleaf_esp: overlapping series indices')
        series_id[ik] = k
    if np.any(series_id < 0):
        raise ValueError('spleaf_esp: some points belong to no series')
    err = np.asarray(spleaf_err, dtype=np.float64)
    err2 = np.ascontiguousarray(err**2)
    jit = np.full(n, -1, dtype=np.int64)
    for j, m in enumerate(jitter_masks):
        m = np.asarray(m)
        if m.dtype == bool:
            if m.shape[0] != n:
                raise ValueError('spleaf_esp: boolean jitter mask of wrong size')
            m = np.flatnonzero(m)
        m = m.astype(np.int64)
        if len(np.unique(m)) != len(m) or np.any(jit[m] != -1):
            raise ValueError('spleaf_esp: overlapping InstrumentJitter masks are not supported')
        jit[m] = j
    return t, series_id, err2, jit


class ESPMultiSeriesFast:
    """Compiled replacement of SPLEAF_Multidimensional_ESP.lnlk_compute.

    fast = ESPMultiSeriesFast(gp)          # gp: PyORBIT SPLEAF_Multidimensional_ESP
    fast.arrays                            # (t, series_id, err2, jit_term_of_point)
    fast.loglike(Prot, Pdec, Oamp, alpha, beta, jit_sig, res)
    """

    def __init__(self, gp_model):
        self.nharm = int(gp_model.n_harmonics)
        self.nseries = int(gp_model._added_datasets)
        self.njit = int(gp_model._added_jitters)
        if len(gp_model.spleaf_series_index) != self.nseries:
            raise ValueError('spleaf_esp: inconsistent number of series')
        if len(gp_model._jitter_mask) != self.njit:
            raise ValueError('spleaf_esp: inconsistent number of jitter terms')
        self.arrays = build_static_arrays(gp_model.spleaf_time, gp_model.spleaf_series_index,
                                          gp_model.spleaf_err, gp_model._jitter_mask)
        self.n = self.arrays[0].shape[0]

    def loglike(self, Prot, Pdec, Oamp, alpha, beta, jit_sig, res):
        t, sid, err2, jit = self.arrays
        return esp_multiseries_loglike(
            t, sid, err2, jit, float(Prot), float(Pdec), float(Oamp),
            np.ascontiguousarray(alpha, dtype=np.float64),
            np.ascontiguousarray(beta, dtype=np.float64),
            np.ascontiguousarray(jit_sig, dtype=np.float64),
            np.ascontiguousarray(res, dtype=np.float64), self.nharm)
