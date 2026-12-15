"""Fourier integration of a Gaussian stellar CCF over the unobscured disc.

Adapted from the analytical stellar_broadening example. The local radial and
tangential macroturbulence components have equal weights and conserve line area.
"""

import numpy as np
from scipy.fft import irfft, next_fast_len, rfftfreq
from scipy.ndimage import map_coordinates
from scipy.special import j0, roots_legendre


def _azimuth_count(phase_bound):
    # Reflection across x=0 gives the cosine average over half the circle.
    return max(32, int(np.ceil(phase_bound / 2 + 8 * np.cbrt(phase_bound) + 16)))


def _differential_transfer(frequency, radius, mu, vsini, alpha, sin_i, cos_i, angle_count):
    azimuth = np.pi * ((np.arange(angle_count) + 0.5) / angle_count - 0.5)
    cos_azimuth, sin_azimuth = np.cos(azimuth), np.sin(azimuth)
    result = np.empty((mu.size, frequency.size))
    block_size = max(1, 2_000_000 // (angle_count * frequency.size))
    for start in range(0, mu.size, block_size):
        rows = slice(start, start + block_size)
        r = radius[rows, None]
        sin_latitude = mu[rows, None] * cos_i + r * sin_azimuth * sin_i
        rotation = r * cos_azimuth * vsini * (1 - alpha * sin_latitude**2)
        phase = rotation[..., None] * (2 * np.pi * frequency)
        np.cos(phase, out=phase)
        result[rows] = phase.mean(axis=1)
    return result


def gaussian_stellar_ccf(velocity, contrast, intrinsic_sigma, instrumental_sigma, *,
                         rv_step, vsini, intensity, macroturbulence, alpha_rotation,
                         i_star, convective_coefficients):
    """Return line flux relative to the continuum on a centred km/s axis.

    The Gaussian local line has depth contrast and width intrinsic_sigma.
    Radial–tangential macroturbulence is specified by its 1/e half-width.
    The instrumental width is a Gaussian standard deviation. The supplied
    intensity function takes mu, the cosine of the angle to the line of sight.
    """
    if not np.isfinite(rv_step) or rv_step <= 0:
        raise ValueError("rv_step must be finite and positive.")
    if any(not np.isfinite(value) or value < 0
           for value in (vsini, intrinsic_sigma, instrumental_sigma, macroturbulence)):
        raise ValueError("CCF widths and projected rotation must be finite and nonnegative.")
    velocity = np.asarray(velocity, dtype=float)
    if contrast == 0 or intrinsic_sigma == 0 or velocity.size == 0:
        return np.zeros_like(velocity)
    sigma = np.hypot(intrinsic_sigma, instrumental_sigma)
    convection = any(convective_coefficients)
    if vsini == 0 and macroturbulence == 0 and not convection:
        return -(contrast * intrinsic_sigma / sigma) * np.exp(-0.5 * (velocity / sigma)**2)

    # Work in the stellar frame. The observed RV zero point only changes where
    # the profile is sampled. Pad the transform through the Gaussian wings.
    rotation_limit = vsini * max(1.0, abs(1 - alpha_rotation))
    convection_limit = sum(abs(coefficient) for coefficient in convective_coefficients)
    velocity_limit = rotation_limit + convection_limit
    half_width = velocity_limit + 8 * np.hypot(sigma, macroturbulence / np.sqrt(2))
    min_step = min(rv_step / 16, half_width / 64)
    step = np.clip(sigma / 4, min_step, rv_step / 4)
    half_bins = int(np.ceil(half_width / step)) + 4
    if half_bins > 2_000_000:
        raise ValueError("Increase rv_step to reduce the size of the CCF Fourier grid.")
    fft_size = next_fast_len(2 * half_bins + 1, real=True)
    full_frequency = rfftfreq(fft_size, d=step)
    # The combined intrinsic and instrumental Gaussian damps higher frequencies.
    frequency = full_frequency[:np.searchsorted(full_frequency, 8 / (2 * np.pi * sigma), side="right")]

    quadrature_scale = max(velocity_limit, macroturbulence)
    order = max(64, int(np.ceil(np.pi * quadrature_scale * frequency[-1])) + 16)
    nodes, weights = roots_legendre(order)
    mu = (nodes + 1) / 2
    radius = np.sqrt(1 - mu**2)
    # The projected disc flux has radial measure mu dmu.
    disc_weights = weights * mu * intensity(mu)
    disc_weights /= disc_weights.sum()
    convective_shift = np.polynomial.polynomial.polyval(mu, (0.0, *convective_coefficients))
    convective_shift -= disc_weights @ convective_shift

    differential = vsini > 0 and alpha_rotation != 0
    inclination = np.deg2rad(i_star)
    sin_i, cos_i = np.sin(inclination), np.cos(inclination)
    block_size = max(1, 200_000 // order)
    if differential:
        slope = rotation_limit + 2 * vsini * abs(alpha_rotation * sin_i)
        max_angles = _azimuth_count(2 * np.pi * slope * frequency[-1])
        block_size = max(1, min(block_size, 2_000_000 // (order * max_angles)))

    transfer = np.zeros(full_frequency.size, dtype=complex)
    for start in range(0, frequency.size, block_size):
        f = frequency[start:start + block_size]
        macro_exponent = -(np.pi * macroturbulence * f)**2
        radial = np.exp(mu[:, None]**2 * macro_exponent)
        tangential = np.exp(radius[:, None]**2 * macro_exponent)
        macro = (radial + tangential) / 2
        if differential:
            active = macro[:, 0] > np.finfo(float).eps
            angle_count = _azimuth_count(2 * np.pi * slope * f[-1])
            rotation = _differential_transfer(
                f, radius[active], mu[active], vsini, alpha_rotation, sin_i, cos_i, angle_count
            )
        else:
            active = slice(None)
            rotation = j0(2 * np.pi * vsini * radius[:, None] * f)
        contribution = rotation * macro[active]
        if convection:
            contribution = contribution * np.exp(-2j * np.pi * convective_shift[active, None] * f)
        transfer[start:start + f.size] = disc_weights[active] @ contribution

    transfer[:frequency.size] *= np.exp(-0.5 * (2 * np.pi * sigma * frequency)**2)
    # The Gaussian convolution preserves the equivalent width of the local line.
    area = contrast * np.sqrt(2 * np.pi) * intrinsic_sigma
    profile = -(area / step) * np.fft.fftshift(irfft(transfer, n=fft_size))
    indices = velocity.reshape(1, -1) / step + fft_size // 2
    return map_coordinates(profile, indices, order=5, mode="constant", cval=0).reshape(velocity.shape)
