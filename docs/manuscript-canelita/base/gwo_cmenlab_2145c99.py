"""Grey Wolf Optimizer (Mirjalili et al., 2014)."""

import cmenpy as cm
import numpy as np
from cmenpy.context import Context

from cmenlab.collections.common import greedy, uniform_init


@cm.module
class _Kernels:
    @cm.precompile
    def hunt(x: np.ndarray, leaders: np.ndarray, r1: np.ndarray, r2: np.ndarray, a: float) -> np.ndarray:
        """Mean pull of the leaders: ``L - A * |C * L - x|`` with ``A = a(2 r1 - 1)``, ``C = 2 r2``."""
        out = np.empty_like(x)
        for i in range(x.shape[0]):
            for j in range(x.shape[1]):
                total = 0.0
                for k in range(leaders.shape[0]):
                    distance = abs(2.0 * r2[i, k, j] * leaders[k, j] - x[i, j])
                    total += leaders[k, j] - a * (2.0 * r1[i, k, j] - 1.0) * distance
                out[i, j] = total / leaders.shape[0]
        return out


@cm.template
class GWO(_Kernels):
    """Three leaders guide the pack while ``a`` decays linearly from 2 to 0; greedy selection."""

    CATEGORY = "swarm"

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        pop = cm.PopulationSwarm(ctx.buff)
        x = np.array(cm.cast(pop.X), dtype=float)
        leaders = x[np.argsort(np.array(cm.cast(pop.F), dtype=float), kind="stable")[:3]]
        a = 2.0 - 2.0 * (e + 1) / ctx.epochs
        shape = (len(x), len(leaders), x.shape[1])
        new_x = self.hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), a)
        greedy(ctx, ctx.bounds.clip(new_x))
