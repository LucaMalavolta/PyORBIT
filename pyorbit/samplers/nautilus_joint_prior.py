"""Nautilus adapter for PyORBIT's Gaussian blocks."""

import numpy as np
from nautilus import Prior


class NautilusJointPrior(Prior):
    """Apply joint blocks while keeping the model's existing Nautilus keys."""

    def __init__(self, mc, theta_info):
        super().__init__()
        self.mc = mc
        # Nautilus orders columns by key insertion, whereas the joint blocks use
        # PyORBIT's global sampler indices.
        self.prior_order = np.array([info[0] for info in theta_info.values()], dtype=np.intp)
        self.sampler_order = np.argsort(self.prior_order)

    def unit_to_physical(self, points):
        points = np.asarray(points, dtype=np.double)
        independent = super().unit_to_physical(points)
        theta = independent[..., self.sampler_order]
        self.mc.joint_prior_plan().apply(points[..., self.sampler_order], theta)
        theta = np.where(np.isfinite(theta), theta, self.mc.bounds[:, 0])
        return theta[..., self.prior_order]
