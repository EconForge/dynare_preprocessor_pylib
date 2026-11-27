"""High-level Python helpers attached to TaylorPerturbation for dyno.experimental.tpsa parity."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import itertools
from typing import Any

import numpy as np


@dataclass
class SecondOrder:
    """Second-order perturbation derivative tensors on the full (y_{t-1}, e_t) space.

    Matches ``dyno.experimental.second_order.SecondOrder`` conventions:
    the coefficient of ``w_i w_j`` in the Taylor series is ``g_ij`` for ``i != j``
    and ``g_ii / 2`` on the diagonal.
    """

    ybar: np.ndarray
    g_x: np.ndarray
    g_e: np.ndarray
    g_xx: np.ndarray
    g_xe: np.ndarray
    g_ee: np.ndarray
    g_ss: np.ndarray


def _draw_shocks(
    self: Any,
    T: int,
    sigma: float = 1.0,
    seed: int | None = None,
    n_draws: int | None = None,
) -> np.ndarray:
    """Draw Gaussian shocks ``u_t = sigma * eps_t``, ``eps_t ~ N(0, Sigma)``.

    Returns shape ``(T, mu)`` when ``n_draws is None`` or ``(n_draws, T, mu)``
    when ``n_draws`` is specified.
    """
    shape = (T, self.mu) if n_draws is None else (n_draws, T, self.mu)
    if self.mu == 0:
        return np.zeros(shape, dtype=float)
    rng = np.random.default_rng(seed)
    L = np.linalg.cholesky(self.Sigma)
    return float(sigma) * rng.standard_normal(shape) @ L.T


def _pruned_simulator(
    self: Any,
    order: int | None = None,
    sigma: float = 1.0,
    obs: Sequence[int] | None = None,
    reduce_exog: bool = True,
    allow_nonlinear_elim: bool = True,
    use_factored: bool = True,
) -> Any:
    """Return a cached ``dyno.experimental.pruning.PrunedSimulator``."""
    try:
        from dyno.experimental.pruning import PrunedSimulator
    except ModuleNotFoundError as exc:
        raise ImportError(
            "Pruned simulation requires `dyno` (`dyno.experimental.pruning.PrunedSimulator`). "
            "Install `dyno` or call `simulate(..., pruned=False)`."
        ) from exc

    k = self.K if order is None else int(order)
    obs_key = None if obs is None else tuple(int(i) for i in obs)
    key = (
        k,
        float(sigma),
        obs_key,
        bool(reduce_exog),
        bool(allow_nonlinear_elim),
        bool(use_factored),
    )
    cache = getattr(self, "_pruned_sim_cache", None)
    if cache is None:
        cache = {}
        self._pruned_sim_cache = cache
    if key not in cache:
        cache[key] = PrunedSimulator(
            self,
            order=k,
            sigma=sigma,
            obs=obs,
            reduce_exog=reduce_exog,
            allow_nonlinear_elim=allow_nonlinear_elim,
            use_factored=use_factored,
        )
    return cache[key]


def _simulate(
    self: Any,
    T: int | None = None,
    shocks: np.ndarray | None = None,
    y_lag: np.ndarray | None = None,
    s0_layers: np.ndarray | None = None,
    sigma: float = 1.0,
    seed: int | None = None,
    n_draws: int | None = None,
    pruned: bool = True,
    order: int | None = None,
    obs: Sequence[int] | None = None,
    return_layers: bool = False,
    chunk_size: int | None = None,
) -> dict[str, np.ndarray]:
    """Simulate the order-``order`` decision rule (pruned or unpruned).

    Returns ``{"y": levels, "e": shocks}`` (plus ``"y_layers"`` when ``return_layers=True``).
    """
    k = self.K if order is None else int(order)
    if shocks is None:
        if T is None:
            raise ValueError("Either `T` or `shocks` must be provided.")
        shocks = self.draw_shocks(T, sigma=sigma, seed=seed, n_draws=n_draws)
    sh = np.asarray(shocks, dtype=float)
    if sh.ndim not in (2, 3):
        raise ValueError(f"shocks must have shape (T, mu) or (B, T, mu), got {sh.shape}")

    if pruned:
        if s0_layers is None and y_lag is not None:
            yl = np.asarray(y_lag, dtype=float)
            if yl.ndim == 1:
                s0_layers = np.zeros((k, self.nx), dtype=float)
                s0_layers[0] = (yl - self.ybar)[self.states]
            else:
                s0_layers = np.zeros((k, yl.shape[0], self.nx), dtype=float)
                s0_layers[0] = (yl - self.ybar)[:, self.states]

        sim = self.pruned_simulator(order=k, sigma=sigma, obs=obs)
        if s0_layers is not None and not sim.compatible_with_s0(s0_layers):
            sim = self.pruned_simulator(
                order=k, sigma=sigma, obs=obs, allow_nonlinear_elim=False
            )
            if not sim.compatible_with_s0(s0_layers):
                sim = self.pruned_simulator(
                    order=k, sigma=sigma, obs=obs, reduce_exog=False
                )

        if return_layers:
            ylayers = sim.simulate(
                sh, s0_layers=s0_layers, return_layers=True, chunk_size=chunk_size
            )
            obs_idx = np.arange(self.n) if obs is None else np.asarray(obs, dtype=int)
            y_sum = self.ybar[obs_idx] + ylayers.sum(axis=-1)
            return {"y": y_sum, "y_layers": ylayers, "e": sh}
        y_sum = sim.simulate(
            sh, s0_layers=s0_layers, return_layers=False, chunk_size=chunk_size
        )
        return {"y": y_sum, "e": sh}

    # Unpruned sequential simulation
    squeeze_B = sh.ndim == 2
    sh3 = sh[None, :, :] if squeeze_B else sh
    B, nT, _ = sh3.shape
    obs_idx = np.arange(self.n) if obs is None else np.asarray(obs, dtype=int)
    if y_lag is None:
        yp = np.broadcast_to(self.ybar, (B, self.n)).copy()
    else:
        yl = np.asarray(y_lag, dtype=float)
        yp = np.broadcast_to(yl, (B, self.n)).copy()
    w = np.zeros((B, self.Nw), dtype=float)
    if not self.deterministic:
        w[:, self.i_sigma] = float(sigma)
    ys = np.empty((B, nT, len(obs_idx)), dtype=float)
    for t in range(nT):
        w[:, : self.nx] = (yp - self.ybar)[:, self.states]
        if self.mu > 0:
            w[:, self.nx : self.nx + self.mu] = sh3[:, t, :]
        yp = self.g(w, order=k)
        ys[:, t, :] = yp[:, obs_idx]
    return {"y": ys[0] if squeeze_B else ys, "e": sh}


def _euler_residual(
    self: Any,
    w: np.ndarray,
    order: int | None = None,
    nq: int = 8,
) -> np.ndarray:
    """Evaluate E f(...) at w = (xhat, u, sigma) by Gauss-Hermite quadrature over eps'."""
    w_arr = np.asarray(w, dtype=float)
    m, nx = self.m, self.nx
    y0 = self.g(w_arr, order)
    y_lag = self.ybar.copy()
    y_lag[self.states] += w_arr[:nx]
    if self.deterministic:
        w1 = (y0 - self.ybar)[self.states]
        y1 = self.g(w1, order)
        return self.eval_f(y1, y0, y_lag, np.zeros(m, dtype=float))

    x, wq = np.polynomial.hermite_e.hermegauss(nq)
    wq = wq / wq.sum()
    L = np.linalg.cholesky(self.Sigma)
    nodes = np.array(list(itertools.product(x, repeat=m))) @ L.T
    weights = np.prod(np.array(list(itertools.product(wq, repeat=m))), axis=1)
    sigma = w_arr[self.i_sigma]
    u_cur = w_arr[nx : nx + m]
    res = np.zeros(self.n, dtype=float)
    for eps, wt in zip(nodes, weights):
        w1 = np.concatenate([(y0 - self.ybar)[self.states], sigma * eps, [sigma]])
        y1 = self.g(w1, order)
        res = res + wt * self.eval_f(y1, y0, y_lag, u_cur)
    return res


def _second_order(self: Any) -> SecondOrder:
    """Derivative tensors of the order-2 truncation on the full (y_{t-1}, e_t) space."""
    if self.K < 2:
        raise ValueError("second_order() requires order >= 2.")
    n, m, nx = self.n, self.m, self.nx
    mu = self.mu
    full = np.concatenate([self.states, n + np.arange(mu)])
    g_vv = np.zeros((n, n + m, n + m), dtype=float)
    C = self.C
    b = self.basis
    for i in range(nx + mu):
        for j in range(i, nx + mu):
            e = np.zeros(b.nvars, dtype=np.int64)
            e[i] += 1
            e[j] += 1
            c = C[:, b.lookup(e)]
            a_idx, b_idx = int(full[i]), int(full[j])
            g_vv[:, a_idx, b_idx] = g_vv[:, b_idx, a_idx] = 2.0 * c if i == j else c
    g_x = np.zeros((n, n), dtype=float)
    g_x[:, self.states] = C[:, 1 : 1 + nx]
    g_e = np.zeros((n, m), dtype=float)
    if mu > 0:
        g_e[:, :mu] = C[:, 1 + nx : 1 + nx + mu]
    g_ss = np.zeros(n, dtype=float) if self.deterministic else 2.0 * self.coef(s=2)
    return SecondOrder(
        ybar=self.ybar.copy(),
        g_x=g_x,
        g_e=g_e,
        g_xx=g_vv[:, :n, :n],
        g_xe=g_vv[:, :n, n:],
        g_ee=g_vv[:, n:, n:],
        g_ss=g_ss,
    )


def _convergence_table(
    self: Any,
    ts: Sequence[float] = (1.6, 0.8, 0.4, 0.2, 0.1),
    seed: int = 0,
    verbose: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """max |E f| along a ray w = t*d (sigma = t), for each truncation order."""
    nx, m, K = self.nx, self.m, self.K
    rng = np.random.default_rng(seed)
    d = np.zeros(self.Nw, dtype=float)
    active = np.flatnonzero(np.abs(self.C[:, 1 : 1 + nx]).max(axis=0) > 0)
    scale = np.maximum(np.abs(self.ybar[self.states[active]]), 1.0) * 0.05
    d[active] = rng.normal(size=len(active)) * scale
    if not self.deterministic:
        d[nx : nx + m] = rng.normal(size=m) * np.sqrt(np.diag(self.Sigma))
        d[self.i_sigma] = 1.0
    table = np.array(
        [
            [
                np.abs(self.euler_residual(t * d, order=k)).max()
                for k in range(1, K + 1)
            ]
            for t in ts
        ]
    )
    rates = np.log2(table[:-1] / table[1:])
    if verbose:
        print("max |E f| at w = t*d  (sigma = t), by truncation order:")
        print("   t     " + "  ".join(f"order {k:<5d}" for k in range(1, K + 1)))
        for t, row in zip(ts, table):
            print(f"  {t:5.3f}  " + "  ".join(f"{r:.3e}  " for r in row))
        print("observed rates log2(r(t)/r(t/2)):")
        for k in range(K):
            print(f"    order {k + 1}: {np.round(rates[:, k], 2)}  (expected {k + 2})")
    return np.array(ts), table, rates


def attach_perturbation_methods(tp_cls: type) -> None:
    """Attach dyno.experimental.tpsa-compatible simulation & analysis helpers."""
    tp_cls.draw_shocks = _draw_shocks
    tp_cls.pruned_simulator = _pruned_simulator
    tp_cls.simulate = _simulate
    tp_cls.euler_residual = _euler_residual
    tp_cls.second_order = _second_order
    tp_cls.convergence_table = _convergence_table
