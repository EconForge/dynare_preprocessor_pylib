"""Arbitrary-order perturbation with truncated power series (TaylorPerturbation)."""

import itertools
import os
import sys

import numpy as np
import pytest

build_src = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "build", "src"))
if build_src not in sys.path:
    sys.path.insert(0, build_src)

from dynare_preprocessor import (
    DynareModel,
    EvaluationException,
    ModelSemanticException,
    TapeFun,
    TaylorPerturbation,
    solve_quadratic,
    solve_quadratic_cyclic_reduction,
)

MODFILES = os.path.join(os.path.dirname(__file__), "modfiles")


def load(name):
    return DynareModel(os.path.join(MODFILES, name), stochastic=True)


@pytest.fixture(scope="module")
def rbc():
    return load("RBC.mod")


@pytest.fixture(scope="module")
def tp3(rbc):
    return TaylorPerturbation(rbc, 3).solve()


def params(model):
    return [model.context[p] for p in model.parameters]


def euler_residual(model, tp, w, order, nq=8):
    """E f at w = (xhat, u, sigma), by Gauss-Hermite quadrature over eps'."""
    nx, m = tp.nx, tp.m
    x, wq = np.polynomial.hermite_e.hermegauss(nq)
    wq = wq / wq.sum()
    L = np.linalg.cholesky(tp.Sigma)
    sigma = w[nx + m]
    y0 = tp.g(w, order)
    y_lag = tp.ybar.copy()
    y_lag[tp.states] += w[:nx]
    p = params(model)
    res = np.zeros(tp.n)
    for nodes in itertools.product(range(nq), repeat=m):
        eps = L @ x[list(nodes)]
        weight = np.prod(wq[list(nodes)])
        w1 = np.concatenate([(y0 - tp.ybar)[tp.states], sigma * eps, [sigma]])
        y1 = tp.g(w1, order)
        res += weight * model.residuals(y1, y0, y_lag, w[nx : nx + m], [], p)
    return res


def test_dimensions(rbc, tp3):
    assert tp3.first_order_solver == "cyclic_reduction"
    assert tp3.condense_states is True
    assert tp3.n == len(rbc.endogenous)
    assert tp3.m == len(rbc.exogenous)
    assert [rbc.endogenous[s] for s in tp3.states] == ["k", "a"]
    assert tp3.n_w == tp3.nx + tp3.m + 1
    # monomials of degree <= 3 in n_w = 4 variables
    assert tp3.exponents.shape == (35, 4)
    assert tp3.coefficients.shape == (tp3.n, 35)
    assert tp3.exponents.sum(axis=1).max() == 3
    assert np.allclose(tp3.Sigma, [[0.009**2]])


def test_order_k_residuals_vanish(tp3):
    assert tp3.solved
    assert tp3.max_residual < 1e-12
    for k in range(1, 4):
        assert np.abs(tp3.residual(k)).max() < 1e-12


def test_first_order(rbc, tp3):
    # g_x solves the quadratic matrix equation, g_u = -(f_0 + f_p g_x)^{-1} f_e
    X = np.zeros((tp3.n, tp3.n))
    X[:, tp3.states] = tp3.coefficients[:, 1 : 1 + tp3.nx]
    assert np.abs(tp3.f_m + tp3.f_0 @ X + tp3.f_p @ X @ X).max() < 1e-12
    g_u = -np.linalg.solve(tp3.f_0 + tp3.f_p @ X, tp3.f_e)
    assert np.allclose(tp3.coef(u=[0]), g_u[:, 0], atol=1e-12)
    # technology: log(a) = rho log(a(-1)) + epsilon
    a = rbc.endogenous.index("a")
    assert np.isclose(tp3.coef(u=[0])[a], 1.0)
    assert np.isclose(tp3.coef(u=[0, 0])[a], 0.5)  # exp(u) = 1 + u + u^2/2 + ...


def test_steady_state_and_decision_rule(rbc, tp3):
    assert np.abs(rbc.residuals(tp3.ybar, tp3.ybar, tp3.ybar, [0.0], [], params(rbc))).max() < 1e-12
    assert np.allclose(tp3.g(np.zeros(tp3.n_w)), tp3.ybar)
    # coefficients and exponents describe the same polynomial as g
    rng = np.random.default_rng(0)
    w = rng.normal(size=(5, tp3.n_w)) * 0.1
    mon = np.prod(w[:, None, :] ** tp3.exponents[None, :, :], axis=2)
    assert np.allclose(tp3.g(w), tp3.ybar + mon @ tp3.coefficients.T, atol=1e-14)


@pytest.mark.parametrize("states_only", [False, True])
@pytest.mark.parametrize("sylvester", ["implicit", "block", "block-schur", "schur"])
def test_solver_variants_agree(rbc, tp3, states_only, sylvester):
    tp = TaylorPerturbation(rbc, 3, states_only=states_only, sylvester=sylvester).solve(check="full")
    assert tp.sylvester == sylvester
    assert tp.max_residual < 1e-12
    pos = {s: p for p, s in enumerate(tp.states)}
    rng = np.random.default_rng(0)
    for _ in range(5):
        x = rng.normal(size=tp3.nx) * 0.05
        u = rng.normal(size=tp3.m) * 0.01
        x_full = np.zeros(tp.nx)
        for p, s in enumerate(tp3.states):
            x_full[pos[s]] = x[p]
        w_ref = np.concatenate([x, u, [0.7]])
        w = np.concatenate([x_full, u, [0.7]])
        assert np.allclose(tp.g(w), tp3.g(w_ref), atol=1e-13)


def test_convergence_rates(rbc, tp3):
    """The Euler residual of the order-k truncation along a ray w = t d is O(t^(k+1))."""
    rng = np.random.default_rng(0)
    d = np.zeros(tp3.n_w)
    scale = np.maximum(np.abs(tp3.ybar[tp3.states]), 1.0) * 0.05
    d[: tp3.nx] = rng.normal(size=tp3.nx) * scale
    d[tp3.nx : tp3.nx + tp3.m] = rng.normal(size=tp3.m) * np.sqrt(np.diag(tp3.Sigma))
    d[-1] = 1.0
    ts = [0.8, 0.4, 0.2]
    table = np.array(
        [[np.abs(euler_residual(rbc, tp3, t * d, k)).max() for k in (1, 2, 3)] for t in ts]
    )
    rates = np.log2(table[:-1] / table[1:])
    for k in range(3):
        assert np.allclose(rates[:, k], k + 2, atol=0.1)


def test_steady_state_operator():
    # Occbin_example uses STEADY_STATE(Invest) inside the model block
    model = load("Occbin_example.mod")
    tp = TaylorPerturbation(model, 3).solve()
    assert tp.max_residual < 1e-12


def test_unit_root():
    # Gali (2015) has an eigenvalue exactly on the unit circle
    model = load("Gali_2015.mod")
    tp = TaylorPerturbation(model, 2).solve()
    assert tp.max_residual < 1e-12


def test_explicit_inputs(rbc, tp3):
    tp = TaylorPerturbation(rbc, 2, ybar=tp3.ybar, params=params(rbc), Sigma=4 * tp3.Sigma).solve()
    # the risk correction (sigma^2 term) scales with the variance
    assert np.allclose(tp.coef(s=2), 4 * tp3.coef(s=2), rtol=1e-10, atol=1e-16)
    assert np.abs(tp.coef(s=2)).max() > 0


def test_errors(rbc):
    with pytest.raises(ModelSemanticException):
        TaylorPerturbation(rbc, 0)
    with pytest.raises(ModelSemanticException):
        TaylorPerturbation(rbc, 2, sylvester="nope")
    with pytest.raises(ModelSemanticException):
        TaylorPerturbation(rbc, 2, first_order="nope")
    with pytest.raises(ModelSemanticException):
        TaylorPerturbation(rbc, 2, ybar=[1.0, 2.0])
    tp = TaylorPerturbation(rbc, 2)
    with pytest.raises(ValueError):
        tp.coef(x=[0, 0, 1])  # degree 3 > order 2
    deterministic = DynareModel(
        """
        var x;
        parameters rho;
        rho = 0.5;
        model;
        x = rho * x(-1);
        end;
        """
    )
    with pytest.raises(ModelSemanticException):
        TaylorPerturbation(deterministic, 2)
    explosive = DynareModel(
        """
        var x;
        varexo e;
        parameters rho;
        rho = 1.5;
        model;
        x = rho * x(-1) + e;
        end;
        shocks;
        var e; stderr 0.1;
        end;
        """,
        stochastic=True,
    )
    with pytest.raises(EvaluationException, match="Blanchard-Kahn"):
        TaylorPerturbation(explosive, 2).solve()


@pytest.mark.parametrize("model_name", ["RBC.mod", "fs2000.mod", "Gali_2015.mod"])
def test_solve_quadratic_direct(model_name):
    model = load(model_name)
    tp = TaylorPerturbation(model, 1).solve()
    A0, A1, A2 = tp.f_m, tp.f_0, tp.f_p
    n = A0.shape[0]

    # Reference X from TaylorPerturbation
    X_ref = np.zeros((n, n))
    X_ref[:, tp.states] = tp.coefficients[:, 1 : 1 + tp.nx]

    # Test standalone solve_quadratic_cyclic_reduction
    X_cr = solve_quadratic_cyclic_reduction(A0, A1, A2)
    assert np.allclose(X_cr, X_ref, atol=1e-11)
    res_cr = np.abs(A0 + A1 @ X_cr + A2 @ X_cr @ X_cr).max()
    assert res_cr < 1e-11

    # Test all method and condense combinations in solve_quadratic
    for method in ["cyclic_reduction", "schur"]:
        for condense in [True, False]:
            X = solve_quadratic(A0, A1, A2, method=method, condense=condense)
            assert np.allclose(X, X_ref, atol=1e-11)
            res = np.abs(A0 + A1 @ X + A2 @ X @ X).max()
            assert res < 1e-11


@pytest.mark.parametrize("first_order", ["cyclic_reduction", "schur"])
@pytest.mark.parametrize("condense", [True, False])
def test_first_order_solver_variants(first_order, condense):
    model = load("fs2000.mod")
    tp = TaylorPerturbation(model, 2, first_order=first_order, condense=condense).solve()
    assert tp.first_order_solver == ("schur" if first_order == "schur" else "cyclic_reduction")
    assert tp.condense_states == condense
    assert tp.max_residual < 1e-12


@pytest.mark.parametrize("order", [2, 3])
@pytest.mark.parametrize("sylvester", ["implicit", "block", "block-schur", "schur"])
def test_higher_order_condensation_agrees(order, sylvester):
    model = load("fs2000.mod")
    tp_cond = TaylorPerturbation(model, order, condense=True, sylvester=sylvester).solve(check="full")
    tp_uncond = TaylorPerturbation(model, order, condense=False, sylvester=sylvester).solve(check="full")

    assert tp_cond.max_residual < 1e-12
    assert tp_uncond.max_residual < 1e-12
    assert np.allclose(tp_cond.coefficients, tp_uncond.coefficients, atol=1e-13)


def test_auxiliary_lag_condensation():
    model = load("bkk.mod")
    tp_uncond = TaylorPerturbation(model, 1, condense=False)
    assert tp_uncond.nx == 20  # 10 core + 10 auxiliary lag shifts

    tp_cond = TaylorPerturbation(model, 1, condense=True).solve()
    assert tp_cond.nx == 10  # 10 auxiliary lag shifts condensed out
    assert all(not name.startswith("AUX_ENDO_LAG") for name in [model.endogenous[s] for s in tp_cond.states])

    # Check Order 2 memory-tractability
    tp2 = TaylorPerturbation(model, 2, condense=True).solve()
    assert tp2.nx == 10
    assert tp2.coefficients.shape[1] == 105


@pytest.mark.parametrize("model_name", ["RBC.mod", "fs2000.mod"])
@pytest.mark.parametrize("deterministic", [False, True])
def test_condense_static_agrees(model_name, deterministic):
    model = load(model_name)
    tp_auto = TaylorPerturbation(
        model, 3, sylvester="implicit", deterministic=deterministic, condense_static="auto"
    ).solve(check="full")
    tp_true = TaylorPerturbation(
        model, 3, sylvester="implicit", deterministic=deterministic, condense_static=True
    ).solve(check="full")
    tp_false = TaylorPerturbation(
        model, 3, sylvester="implicit", deterministic=deterministic, condense_static=False
    ).solve(check="full")

    assert tp_auto.condense_static == "auto"
    assert tp_true.condense_static is True
    assert tp_false.condense_static is False
    assert tp_auto.max_residual < 1e-12
    assert tp_true.max_residual < 1e-12
    assert tp_false.max_residual < 1e-12
    assert np.allclose(tp_true.coefficients, tp_false.coefficients, atol=1e-12)
    assert np.allclose(tp_auto.coefficients, tp_false.coefficients, atol=1e-12)


@pytest.mark.parametrize("sylvester", ["implicit", "block", "block-schur", "schur"])
def test_deterministic_mode(rbc, tp3, sylvester):
    tp_det = TaylorPerturbation(rbc, 3, deterministic=True, sylvester=sylvester).solve(check="full")
    assert tp_det.deterministic is True
    assert tp_det.n_w == tp_det.nx
    assert tp_det.Sigma.shape == (0, 0)
    assert tp_det.max_residual < 1e-12

    # Must match the stochastic decision rule evaluated at u = 0, sigma = 0
    rng = np.random.default_rng(42)
    x = rng.normal(size=(5, tp_det.nx)) * 0.05
    w_stoch = np.hstack([x, np.zeros((5, tp3.m + 1))])
    assert np.allclose(tp_det.g(x), tp3.g(w_stoch), atol=1e-13)
    assert np.allclose(tp_det.coef(x=[0, 1]), tp3.coef(x=[0, 1]), atol=1e-13)

    with pytest.raises(ValueError):
        tp_det.coef(u=[0])
    with pytest.raises(ValueError):
        tp_det.coef(s=1)


def test_deterministic_shockless_model():
    model = DynareModel(
        """
        var x;
        parameters rho;
        rho = 0.5;
        model;
        x = rho * x(-1) + 0.1 * x(-1)^2;
        end;
        initval;
        x = 0;
        end;
        """
    )
    tp = TaylorPerturbation(model, 3, deterministic=True).solve(check="full")
    assert tp.max_residual < 1e-14
    assert np.isclose(tp.coef(x=[0])[0], 0.5)
    assert np.isclose(tp.coef(x=[0, 0])[0], 0.1)
    assert np.isclose(tp.coef(x=[0, 0, 0])[0], 0.0)


@pytest.mark.parametrize("model_name", ["RBC.mod", "fs2000.mod"])
@pytest.mark.parametrize("deterministic", [False, True])
def test_gmres_state_powers_agrees_with_dense(model_name, deterministic):
    model = load(model_name)
    tp_dense = TaylorPerturbation(
        model, 3, sylvester="implicit", deterministic=deterministic
    ).solve(check="full")
    tp_gmres = TaylorPerturbation(
        model, 3, sylvester="implicit", deterministic=deterministic, state_powers_dense_max=0
    ).solve(check="full")

    assert len(tp_gmres.gmres_iterations) > 0
    assert tp_gmres.max_residual < 1e-11
    assert np.allclose(tp_gmres.coefficients, tp_dense.coefficients, rtol=1e-11, atol=1e-12)


def test_check_modes(rbc):
    tp_solve = TaylorPerturbation(rbc, 3).solve(check="solve")
    tp_full = TaylorPerturbation(rbc, 3).solve(check="full")
    tp_true = TaylorPerturbation(rbc, 3).solve(check=True)
    tp_none = TaylorPerturbation(rbc, 3).solve(check="none")
    tp_false = TaylorPerturbation(rbc, 3).solve(check=False)

    assert tp_solve.max_residual < 1e-12
    assert tp_full.max_residual < 1e-12
    assert tp_true.max_residual < 1e-12
    assert tp_none.max_residual == 0.0
    assert tp_false.max_residual == 0.0
    assert np.allclose(tp_solve.C, tp_full.C, atol=1e-14)
    assert np.allclose(tp_solve.C, tp_none.C, atol=1e-14)

    with pytest.raises(ValueError):
        TaylorPerturbation(rbc, 2).solve(check="bogus")
    with pytest.raises(ValueError):
        TaylorPerturbation(rbc, 2, condense_static="bogus")


@pytest.mark.parametrize("model_name", ["RBC.mod", "Occbin_example.mod"])
def test_from_tapefun_and_json_roundtrip(model_name):
    model = load(model_name)
    tp_model = TaylorPerturbation(model, 3).solve(check="full")

    tape = model.dynamic_tape(0)
    tape_rt = TapeFun.from_json(tape.to_json())
    tp_tape = TaylorPerturbation(
        tape_rt,
        3,
        ybar=tp_model.ybar,
        params=params(model),
        Sigma=tp_model.Sigma,
    ).solve(check="full")

    assert tp_tape.max_residual < 1e-12
    assert np.allclose(tp_tape.ybar, tp_model.ybar, atol=1e-14)
    assert np.allclose(tp_tape.C, tp_model.C, atol=1e-13)
    assert np.allclose(tp_tape.coefficients, tp_model.coefficients, atol=1e-13)


def test_higher_order_and_linear_operator(rbc):
    tp5 = TaylorPerturbation(rbc, 5).solve(check="full")
    assert tp5.max_residual < 1e-12
    assert np.abs(tp5.residual(5)).max() < 1e-12
    S2, cols2 = tp5.linear_operator(2)
    assert S2.shape == (len(cols2), len(cols2))
    assert tp5.C.shape[0] == tp5.n


def test_dyno_tpsa_api_alignment(rbc, tp3):
    # Aliases, metadata, and Basis view
    assert tp3.K == tp3.order == 3
    assert tp3.Nw == tp3.n_w
    assert tp3.mu == tp3.m
    assert tp3.i_sigma == tp3.nx + tp3.mu
    assert len(tp3.i_up) == tp3.mu
    assert tp3.endo == list(rbc.endogenous)
    assert tp3.exo == list(rbc.exogenous)
    assert tp3.t_basis >= 0.0
    assert isinstance(tp3.states, np.ndarray)
    assert tp3.is_w.dtype == np.bool_
    assert tp3.is_w.shape == (tp3.basis.M,)

    b = tp3.basis
    assert b.nvars == tp3.Nw + tp3.mu
    assert b.order == tp3.K
    assert b.exps.shape == (b.M, b.nvars)
    assert b.offsets.shape == (b.order + 2,)
    assert b.prefix(2).M == b.offsets[3]
    idx = b.lookup(b.exps[:5])
    assert np.array_equal(idx, np.arange(5))
    assert b.index[tuple(int(v) for v in b.exps[3])] == 3

    # Arbitrary leading dimensions for g(w)
    rng = np.random.default_rng(1)
    w3 = rng.normal(size=(2, 3, tp3.Nw)) * 0.05
    y3 = tp3.g(w3)
    assert y3.shape == (2, 3, tp3.n)
    assert np.allclose(y3.reshape(-1, tp3.n), tp3.g(w3.reshape(-1, tp3.Nw)), atol=1e-14)

    # residual(k, C=...) and compose_future(k, C)
    assert np.allclose(tp3.residual(2, C=tp3.C), tp3.residual(2), atol=1e-14)
    Y1 = tp3.compose_future(2, tp3.C[:, : b.offsets[3]])
    assert Y1.shape == (tp3.n, b.offsets[3])

    # eval_f, draw_shocks, unpruned simulate, euler_residual, convergence_table
    r0 = tp3.eval_f(tp3.ybar, tp3.ybar, tp3.ybar, np.zeros(tp3.m))
    assert np.abs(r0).max() < 1e-12

    sh = tp3.draw_shocks(10, seed=42, n_draws=2)
    assert sh.shape == (2, 10, tp3.mu)
    sim = tp3.simulate(shocks=sh, pruned=False)
    assert sim["y"].shape == (2, 10, tp3.n)
    assert np.allclose(sim["e"], sh)

    ts, tab, rates = tp3.convergence_table(ts=(0.8, 0.4, 0.2), seed=0, verbose=False)
    assert tab.shape == (3, 3)
    for k in range(3):
        assert np.allclose(rates[:, k], k + 2, atol=0.1)

    # second_order() matches order-2 decision rule to machine precision
    so = tp3.second_order()
    xhat = rng.normal(size=tp3.nx) * 0.05
    u = rng.normal(size=tp3.m) * 0.01
    y_prev = np.zeros(tp3.n)
    y_prev[tp3.states] = xhat
    y_so = (
        so.ybar
        + so.g_x @ y_prev
        + so.g_e @ u
        + 0.5 * np.einsum("ijk,j,k->i", so.g_xx, y_prev, y_prev)
        + np.einsum("ijk,j,k->i", so.g_xe, y_prev, u)
        + 0.5 * np.einsum("ijk,j,k->i", so.g_ee, u, u)
        + 0.5 * so.g_ss
    )
    assert np.allclose(y_so, tp3.g(np.concatenate([xhat, u, [1.0]]), order=2), atol=1e-14)





