# Higher-Order Perturbation (`TaylorPerturbation`)

`dynare_preprocessor.TaylorPerturbation` computes arbitrary-order perturbation solutions of DSGE models using Truncated Power Series Algebra (TPSA) in C++, aligned with [`dyno.experimental.tpsa.TaylorPerturbation`](https://github.com/EconForge/dyno.py).

Instead of symbolically differentiating the model equations, the equations are lowered to an optimized computation tape (`EquationTape`), evaluated on support-tracked multivariate power series, and solved order by order via matrix-free generalized Sylvester equations.

The decision rule takes the form

$$y_t = \bar y + g(w), \qquad w = (\hat x_{t-1}, u_t, \sigma)$$

where $\bar y \in \mathbb{R}^n$ is the deterministic steady state, $\hat x_{t-1} = (y_{t-1} - \bar y)_{\text{states}} \in \mathbb{R}^{n_x}$ are the state deviations, $u_t \in \mathbb{R}^{\mu}$ are the current shocks, and $\sigma$ scales future shock standard deviations. In deterministic mode (`deterministic=True`), $w = \hat x_{t-1}$ and $\mu = 0$.

---

## 1. Quick Start (`.mod` File)

```python
import numpy as np
import dynare_preprocessor as dp

model = dp.DynareModel("tests/modfiles/RBC.mod", stochastic=True)
tp = dp.TaylorPerturbation(model, order=3).solve(verbose=True)

# State variables and decision-rule representation
print("Endogenous:", tp.endo)
print("States:", [tp.endo[i] for i in tp.states])
print("w-monomials:", tp.coefficients.shape)  # (n, M_w)
print("Max residual:", tp.max_residual)

# Extract individual Taylor coefficients
g_x0_u0 = tp.coef(x=[0], u=[0])   # coefficient of xhat_0 * u_0
g_x0_sq = tp.coef(x=[0, 0])       # coefficient of xhat_0^2
risk_corr = tp.coef(s=2)          # uncertainty correction (sigma^2 term)

# Evaluate decision rule in levels for 1D, 2D, or N-D batches of w = (xhat, u, sigma)
w_single = np.zeros(tp.Nw)
w_single[-1] = 1.0                # sigma = 1, xhat = 0, u = 0
y_stoch_ss = tp.g(w_single)       # shape (n,)

w_batch = np.zeros((4, 10, tp.Nw))
w_batch[..., -1] = 1.0
y_batch = tp.g(w_batch)           # shape (4, 10, n)
```

---

## 2. Solving Directly from a Standalone `TapeFun` (e.g. from `dyno.py` JSON)

`TaylorPerturbation` accepts a `TapeFun` directly, allowing models built outside Dynare (or exported from Python `dyno.py` via JSON) to be solved with the C++ TPSA engine:

```python
import numpy as np
import dynare_preprocessor as dp

# Export a dynamic tape to JSON and reload it (or load a TapeFun exported by dyno.py)
model = dp.DynareModel("tests/modfiles/RBC.mod", stochastic=True)
tape_json = model.dynamic_tape(0).to_json()
tape = dp.TapeFun.from_json(tape_json)

ybar = np.array([model.context[v] for v in model.endogenous])
params = np.array([model.context[p] for p in model.parameters])
Sigma = np.array([[0.009**2]])

tp = dp.TaylorPerturbation(
    tape,
    order=4,
    ybar=ybar,
    params=params,
    Sigma=Sigma,
).solve()
```

When using `dyno.py`:

```python
from dyno import DynoModel
from dyno.dynspec.tape import build_dynamic_tape
import dynare_preprocessor as dp
import numpy as np

m = DynoModel("examples/medium_dsge.dyno")
cpp_tape = dp.TapeFun.from_json(build_dynamic_tape(m).to_json())
ybar = np.array([m.steady_state[s] for s in m.symbols["endogenous"]])
params = np.array([m.context["constants"][s] for s in m.symbols["parameters"]])
Sigma = np.asarray(m.processes.Σ, dtype=float)

tp = dp.TaylorPerturbation(cpp_tape, order=5, ybar=ybar, params=params, Sigma=Sigma).solve()
```

---

## 3. Deterministic Perturbation

Set `deterministic=True` to solve for $g(\hat x_{t-1})$ without shocks or $\sigma$ (works on both shockless models and stochastic models):

```python
import dynare_preprocessor as dp

model = dp.DynareModel(
    """
    var x;
    parameters rho;
    rho = 0.5;
    model;
    x = rho * x(-1) + 0.1 * x(-1)^2;
    end;
    initval; x = 0; end;
    """
)
tp = dp.TaylorPerturbation(model, order=3, deterministic=True).solve(check="full")

assert tp.Nw == tp.nx == 1
assert tp.Sigma.shape == (0, 0)
print(tp.coef(x=[0]), tp.coef(x=[0, 0]))  # [0.5], [0.1]
```

---

## 4. Simulation, Pruned Simulation, and Second-Order Tensors

The Python API matches `dyno.experimental.tpsa.TaylorPerturbation`:

```python
import dynare_preprocessor as dp

model = dp.DynareModel("tests/modfiles/RBC.mod", stochastic=True)
tp = dp.TaylorPerturbation(model, order=3).solve()

# Draw Gaussian shocks: shape (T, mu) or (n_draws, T, mu)
shocks = tp.draw_shocks(T=200, sigma=1.0, seed=0, n_draws=10)

# Unpruned sequential simulation (no external dependencies)
sim_unpruned = tp.simulate(shocks=shocks, pruned=False)
y_paths = sim_unpruned["y"]   # shape (10, 200, n)

# Exact arbitrary-order pruned simulation (delegates to dyno.experimental.pruning.PrunedSimulator
# when `dyno` is installed; `tp` is directly compatible with PrunedSimulator(tp))
# sim_pruned = tp.simulate(shocks=shocks, pruned=True)

# Extract full-space second-order derivative tensors (g_x, g_e, g_xx, g_xe, g_ee, g_ss)
so = tp.second_order()
print(so.g_x.shape, so.g_xx.shape, so.g_ss.shape)
```

---

## 5. Residual Checks & Convergence Diagnostics

```python
import numpy as np
import dynare_preprocessor as dp

model = dp.DynareModel("tests/modfiles/RBC.mod", stochastic=True)

# check="solve" (default): cheap linear-system residual |A C_k + B C_k S_k + R_k|
# check="full" / True: recompute full E f(...) at each order
# check="none" / False: skip residual checking
tp = dp.TaylorPerturbation(model, order=4).solve(check="full")

# Quadrature-based Euler equation residual along a ray w = t * d
ts, table, rates = tp.convergence_table(ts=(0.8, 0.4, 0.2), seed=0, verbose=True)
# Observed convergence rates for truncation order k are ~ k + 1

# Low-level inspection of the monomial basis and operators
b = tp.basis                  # Basis(nvars = Nw + mu, order = K)
b2 = b.prefix(2)              # prefix view truncated at degree 2
S2, cols2 = tp.linear_operator(2)
R2 = tp.residual(2)
```

---

## 6. Solver Options & Performance Tuning

| Parameter | Default | Options / Notes |
|---|---|---|
| `ybar` | `None` | Steady-state expansion point (defaults to model context; required for `TapeFun`) |
| `params` | `None` | Parameter vector (defaults to model context) |
| `Sigma` | `None` | Shock covariance matrix (defaults to `shocks` block or zeros) |
| `polish` | `True` | Newton-polish `ybar` using forward-mode `eval_dual` before solving |
| `states_only` | `True` | Restrict $\hat x$ to endogenous variables appearing with a lag |
| `sylvester` | `"implicit"` | `"implicit"` (matrix-free, never forms $S_k$), `"block"`, `"block-schur"`, or `"schur"` |
| `first_order` | `"cyclic_reduction"` | `"cyclic_reduction"` (Möbius-shifted SDA) or `"schur"` (companion complex Schur) |
| `condense` | `True` | Condense auxiliary lag shift-register states before solving |
| `deterministic` | `False` | Solve deterministic perturbation in $\hat x$ only (no shocks / $\sigma$) |
| `condense_static` | `"auto"` | `"auto"`, `True`, or `False`: Schur-complement static-variable elimination (QR + conditioning guard) |
| `state_powers_dense_max` | `5000` | Degree-$j$ monomial count $N_j$ above which `StatePowers` switches from Schur sweep to matrix-free restarted GMRES (`gmres_iterations` records iteration counts) |

> **Multiprocessing note**: The C++ extension is compiled with OpenMP. When running many models in parallel across Python worker processes, set `OMP_NUM_THREADS=1` (and `OPENBLAS_NUM_THREADS=1`) to avoid thread oversubscription.

---

## 7. API Reference Summary

### `TaylorPerturbation`

- **Attributes**:
  - Dimensions & indices: `K` (`order`), `n`, `m`, `mu`, `nx`, `Nw` (`n_w`), `i_sigma`, `i_up`, `states` (`int64` ndarray), `endo`, `exo`
  - Basis & coefficients: `basis` (`Basis`), `is_w` (`bool` ndarray), `C` (`(n, M)` full z-basis), `coefficients` (`(n, M_w)` w-basis), `exponents` (`(M_w, Nw)` `int64`), `ybar`, `Sigma`, `f_p`, `f_0`, `f_m`, `f_e`
  - Solver metadata & diagnostics: `solved`, `max_residual`, `timings`, `t_basis`, `unknowns`, `gmres_iterations`, `sylvester`, `first_order_solver`, `condense_states`, `deterministic`, `condense_static`
- **Methods**:
  - `solve(check="solve", verbose=False) -> self`
  - `g(w, order=None)` — evaluate levels at `w` of shape `(..., Nw)` → `(..., n)`
  - `coef(x=(), u=(), s=0)` — extract monomial coefficient vector `(n,)`
  - `residual(k, C=None)` — degree-$\le k$ Euler residual coefficients `(n, M_k)`
  - `compose_future(k, C)` — future state composition $g(E_s g(w), u', \sigma)$
  - `linear_operator(k)` — return `(S_k, w_indices)`
  - `eval_f(y_plus, y_curr, y_minus, exo)` — evaluate dynamic model equations at float vectors
  - `draw_shocks(T, sigma=1.0, seed=None, n_draws=None)`
  - `pruned_simulator(order=None, sigma=1.0, obs=None, ...)`
  - `simulate(T=None, shocks=None, y_lag=None, ..., pruned=True, ...)`
  - `euler_residual(w, order=None, nq=8)`
  - `second_order() -> SecondOrder`
  - `convergence_table(ts=(1.6, 0.8, 0.4, 0.2, 0.1), seed=0, verbose=True)`

### `Basis`

- **Attributes**: `nvars`, `order`, `M`, `offsets`, `exps`, `degree`, `parent`, `var`, `index`
- **Methods**: `prefix(k) -> Basis`, `lookup(rows) -> int | ndarray[int64]`

### `SecondOrder`

- Dataclass with attributes `ybar`, `g_x`, `g_e`, `g_xx`, `g_xe`, `g_ee`, `g_ss`.
