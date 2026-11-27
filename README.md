<a name="logo"/>
<div align="center">
<a href="https://www.dynare.org/" target="_blank">
<img src="https://www.dynare.org/assets/images/logo/dlogo.svg" alt="Dynare Logo"></img>
</a>
</div>

# Dynare Preprocessor

The **Dynare Preprocessor** defines and parses the Dynare model specification language. It parses `.mod` files, runs macroprocessing directives (`@#define`, `@#if`, `@#for`, etc.), constructs the symbolic model representation, computes analytical derivatives (Jacobian, Hessian, and higher-order tensors), and produces simulation/estimation drivers and evaluators for **MATLAB/Octave**, **Julia**, **Python**, or structured **JSON AST** dumps.

In addition to the standalone CLI binary, it provides a high-performance native Python library (`dynare_preprocessor`) powered by [nanobind](https://github.com/wjakob/nanobind). The Python library allows you to parse `.mod` files (from disk or in-memory strings), introspect model equations and symbols, and evaluate residuals, Jacobians, and higher-order derivatives directly via NumPy arrays without intermediate code generation.

> [!NOTE]
> **Project Status & Upstream Integration**
> This repository is **not** an independent fork of the Dynare Preprocessor. It is developed with the blessing and active collaboration of the Dynare team, and all enhancements and packaging features will be integrated directly into the official [Dynare project](https://git.dynare.org/Dynare/preprocessor).
>
> Please note that this is an **early preview**: the codebase is in active development, and the Python library API is subject to change as upstream integration proceeds.

---

## Table of Contents

1. [Quick Start with Pixi](#1-quick-start-with-pixi)
2. [Python Library Guide & API Reference](#2-python-library-guide--api-reference)
   - [Basic Example](#basic-example)
   - [DynareModel Class](#dynaremodel-class)
   - [JacobianBlocks & Derivatives](#jacobianblocks--derivatives)
   - [SSA Computation Tapes (`TapeFun`) & JAX Integration](#ssa-computation-tapes-tapefun--jax-integration)
   - [Higher-Order Perturbation (experimental)](#higher-order-perturbation-experimental)
   - [Exception Handling & Source Locations](#exception-handling--source-locations)
3. [Installation & Packaging](#3-installation--packaging)
   - [Conda / Prefix.dev](#conda--prefixdev)
   - [Pip / Distributable Wheels](#pip--distributable-wheels)
4. [Standalone C++ CLI & Meson Build](#4-standalone-c-cli--meson-build)
5. [WebAssembly / Emscripten Packaging](#5-webassembly--emscripten-packaging)
6. [License](#license)

---

## 1. Quick Start with Pixi

The repository uses [Pixi](https://pixi.sh) to manage reproducible cross-platform development environments across Linux, macOS (Apple Silicon and Intel), and Windows.

### 🚀 From Zero to the Python Demo

Starting from a bare machine — no compilers, no Python, no Dynare toolchain — the only
thing you need to install yourself is **Pixi**. It provisions every other dependency
(C++ compilers, Boost, Python, NumPy, …) on demand.

1. **Install Pixi** (once per machine):

   ```bash
   curl -fsSL https://pixi.sh/install.sh | bash
   ```

   On Windows: `winget install prefix-dev.pixi`. See [pixi.sh](https://pixi.sh) for all installation options.

2. **Get the code**:

   ```bash
   git clone https://github.com/EconForge/dynare_preprocessor_pylib.git
   cd dynare_preprocessor_pylib
   ```

3. **Build the Python extension** (first time only; takes a few minutes):

   ```bash
   pixi install      # create the development environment (`pixi run` does this automatically too)
   pixi run setup    # configure the build directory with meson
   pixi run compile  # compile the nanobind extension (and the C++ CLI)
   ```

4. **Run the demo**:

   ```bash
   pixi run python_demo
   ```

   The demo parses a small RBC model written in Dynare syntax, checks that the residuals
   vanish at the steady state, and validates every analytic Jacobian block (`lead`, `curr`,
   `lag`, `exo`, `params`) against finite differences — all green. The source is
   `scripts/python_demo.py` if you want to read or tweak it.

   The steps above work as-is on Linux and macOS. On Windows the build lands in
   `build-win`, so run the demo from the Pixi environment with
   `PYTHONPATH=build-win/src python scripts/python_demo.py` instead.

### Full Development Environment (CLI + Python Library)

```bash
# Install dependencies into the default development environment
pixi install

# Configure and compile the preprocessor CLI and nanobind Python extension
pixi run setup
pixi run compile

# Run Python pytest test suite
pixi run test

# Run an interactive demo (parse RBC model, residuals, Jacobian validation, TaylorPerturbation orders 1..6)
pixi run python_demo
# ...or up to a given perturbation order
pixi run python_demo 10

# Run all test suites via Meson (C++ CLI tests + Python tests)
pixi run test-all
```

### Standalone C++ CLI Only (`cli` environment)

To build and test the standalone `dynare-preprocessor` CLI without any Python or nanobind dependencies:

```bash
# Configure the minimal CLI build directory
pixi run -e cli setup-cli

# Compile the CLI binary
pixi run -e cli compile-cli

# Run CLI tests
pixi run -e cli test-cli
```

---

## 2. Python Library Guide & API Reference

The Python package `dynare_preprocessor` provides zero-copy C++ AST evaluation using [nanobind](https://github.com/wjakob/nanobind) and NumPy arrays.

### Basic Example

```python
import numpy as np
import dynare_preprocessor as dp

# Load model from a .mod file on disk or an in-memory string
mod_text = """
var c k y;
varexo e;
parameters alpha beta delta;

alpha = 0.33;
beta  = 0.99;
delta = 0.025;

model;
  c + k = y + (1 - delta) * k(-1);
  y = k(-1)^alpha;
  1/c = beta * (1/c(+1)) * (alpha * y(+1)/k + 1 - delta);
end;

initval;
  k = 10.0;
  c = 1.0;
  y = 1.2;
  e = 0.0;
end;
"""

model = dp.DynareModel(mod_text, derivs_order=1)

# Inspect model declarations
print("Endogenous:", model.endogenous)    # ['c', 'k', 'y']
print("Exogenous:", model.exogenous)      # ['e']
print("Parameters:", model.parameters)    # ['alpha', 'beta', 'delta']
print("Equations count:", len(model.equations))

# Extract initial values from the model context
y_ss = np.array([model.context[v] for v in model.endogenous])
e_ss = np.array([model.context[v] for v in model.exogenous])
ed_ss = np.array([model.context[v] for v in model.exogenous_det])
p_ss = np.array([model.context[v] for v in model.parameters])

# 1. Evaluate dynamic model residuals F(y_{t+1}, y_t, y_{t-1}, e_t, params)
res = model.residuals(y_ss, y_ss, y_ss, e_ss, ed_ss, p_ss)
print("Residuals shape:", res.shape)  # (3,)

# 2. Evaluate structured Jacobian blocks (lead, current, lag, exo, exo_det, params)
blocks = model.jacobian_blocks(y_ss, y_ss, y_ss, e_ss, ed_ss, p_ss)
print("dF/dy_{t+1} (lead):\n", blocks.lead)
print("dF/dy_t     (curr):\n", blocks.curr)
print("dF/dy_{t-1} (lag):\n",  blocks.lag)
print("dF/de_t     (exo):\n",  blocks.exo)

# Blocks can also be unpacked directly
lead, curr, lag, exo, exo_det, params = blocks

# 3. Evaluate static (steady-state) residuals and Jacobian
s_res = model.static_residuals(y_ss, e_ss, ed_ss, p_ss)
s_jac = model.static_jacobian(y_ss, e_ss, ed_ss, p_ss)
```

### DynareModel Class

#### Constructor

```python
model = dp.DynareModel(
    modfile_content_or_path: str,
    derivs_order: int = 1,
    params_derivs_order: int = 0,
    strict: bool = False,
    stochastic: bool | None = None
)
```

- `modfile_content_or_path`: Either a filesystem path to a `.mod` file or a raw string containing the model definition.
- `derivs_order`: Maximum derivation order with respect to variables (default `1`).
- `params_derivs_order`: Maximum derivation order with respect to parameters (default `0`).
- `strict`: If `True`, treat undeclared variables as immediate fatal parsing errors (default `False`).
- `stochastic`: Force stochastic (`True`) or deterministic (`False`) model context during checking and transformation passes. If `None` (default), the context is inferred from the statements in the `.mod` file (defaulting to deterministic if no stochastic commands are declared, matching the Dynare CLI).

#### Attributes

| Attribute | Type | Description |
|---|---|---|
| `endogenous` | `list[str]` | List of endogenous variable names $y$. |
| `exogenous` | `list[str]` | List of exogenous shock names $\epsilon$. |
| `exogenous_det` | `list[str]` | List of deterministic exogenous variable names. |
| `parameters` | `list[str]` | List of parameter names $\theta$. |
| `equations` | `list[str]` | Mathematical equations formatted as strings. |
| `context` | `dict[str, float]` | Numerical values populated from assignments, `initval`, or `steady_state_model` blocks. |
| `covariances` | `dict[tuple[str, str], float]` | Variances and covariances declared in `shocks` blocks. |
| `trajectories` | `dict[str, list[tuple[int, int, float]]]` | Deterministic shock paths from surprise/shocks blocks. |
| `lead_lag_incidence` | `list[list[int]]` | Dynare lead-lag incidence matrix across lags $(-1)$, current $(0)$, and leads $(+1)$. |
| `max_endo_lag` | `int` | Maximum lag depth across endogenous variables. |
| `max_endo_lead` | `int` | Maximum lead depth across endogenous variables. |
| `symbol_info` | `list[tuple[SymbolType, int, int]]` | Maps derivation IDs to `(SymbolType, symbol_id, lag)`. |
| `json_string` | `str` | Complete JSON AST representation of the parsed model. |

#### Methods

All evaluator methods accept inputs as either contiguous 1D NumPy arrays (`np.ndarray`) or standard Python sequences of floats:

- `residuals(endo_future, endo_present, endo_past, exo, exo_det, params) -> np.ndarray`
  Evaluates dynamic model residuals $F(y_{t+1}, y_t, y_{t-1}, \epsilon_t, \epsilon_{det,t}, \theta)$ as a 1D NumPy array of shape `(n_eq,)`.
- `jacobian_blocks(endo_future, endo_present, endo_past, exo, exo_det, params) -> JacobianBlocks`
  Returns structured analytical Jacobian blocks as 2D NumPy arrays:
  - `lead` ($n_{eq} \times n_{endo}$): $\partial F / \partial y_{t+1}$
  - `curr` ($n_{eq} \times n_{endo}$): $\partial F / \partial y_t$
  - `lag` ($n_{eq} \times n_{endo}$): $\partial F / \partial y_{t-1}$
  - `exo` ($n_{eq} \times n_{exo}$): $\partial F / \partial \epsilon_t$
  - `exo_det` ($n_{eq} \times n_{exo\_det}$): $\partial F / \partial \epsilon_{det,t}$
  - `params` ($n_{eq} \times n_{params}$): $\partial F / \partial \theta$
- `jacobian(endo_future, endo_present, endo_past, exo, exo_det, params) -> np.ndarray`
  Evaluates the combined dynamic Jacobian as a 2D NumPy array across dynamic incidence columns and shocks.
- `static_residuals(endo, exo, exo_det, params) -> np.ndarray`
  Evaluates static (steady-state) residuals $F(y, \epsilon, \epsilon_{det}, \theta)$ as a 1D NumPy array of shape `(n_eq,)`.
- `static_jacobian(endo, exo, exo_det, params) -> np.ndarray`
  Evaluates static (steady-state) Jacobian $\partial F / \partial y$ as a 2D NumPy array of shape `(n_eq, n_endo)`.
- `derivatives(endo_future, endo_present, endo_past, exo, exo_det, params) -> list[list[tuple[list[int], float]]]`
  Evaluates higher-order analytical derivatives in sparse coordinate (COO) format. The $k$-th element contains the list of non-zero entries for the $k$-th order tensor: `([eq, var_1, ..., var_k], value)`.

### SSA Computation Tapes (`TapeFun`) & JAX Integration

`TapeFun` lowers model equations and analytical derivative tensors into a domain-agnostic Single Static Assignment (SSA) instruction tape with Common Subexpression Elimination (CSE). A `TapeFun` can be evaluated directly in C++, iterated over in C++ or Python, optimized via constant folding and dead-code elimination, serialized to/from JSON, or compiled into a pure NumPy or JAX (`jax.jit`, `jax.jacrev`, `jax.vmap`) function:

```python
tf = dp.build_dynamic_tape(model, derivs_order=2)

# Evaluate directly in C++
out = tf(y_ss, y_ss, y_ss, e_ss, p_ss)

# Or compile to a JAX-traceable function
f_jax = tf.to_jax()
```

See [`doc/tape.md`](doc/tape.md) for the full guide, JSON format specification, and C++/Python API reference.

### Higher-Order Perturbation (experimental)

`TaylorPerturbation` computes a perturbation solution of arbitrary order with truncated power series (a C++ port of `dyno.experimental.tpsa`). The model equations are never differentiated symbolically: their expression trees are evaluated on truncated multivariate polynomials, and each order is obtained from a (block-triangular) generalized Sylvester equation. The decision rule is

$$y_t = \bar y + g(w), \qquad w = (\hat x_{t-1}, u_t, \sigma)$$

where $\hat x$ are the deviations of the state variables (endogenous variables appearing with a lag), $u_t$ the shocks and $\sigma$ the scale of future shocks.

```python
model = dp.DynareModel("RBC.mod", stochastic=True)
tp = dp.TaylorPerturbation(model, order=3).solve()

tp.states              # int64 ndarray of state variable indices
tp.exponents           # (n_monomials, Nw) exponents of the monomials in w
tp.coefficients        # (n_endo, n_monomials) coefficients of g on w-monomials
tp.coef(x=[0], u=[0])  # coefficient vector of xhat_0 * u_0
tp.coef(s=2)           # risk correction (sigma^2 term)
tp.g(w)                # decision rule (levels) at w, shape (..., Nw) -> (..., n)
tp.max_residual        # max residual after each order (check="solve" | "full" | "none")
tp.second_order()      # SecondOrder(ybar, g_x, g_e, g_xx, g_xe, g_ee, g_ss)
sim = tp.simulate(T=100, seed=0, pruned=False)  # or pruned=True with dyno installed
```

Constructor options: `ybar` (expansion point, default: values from the model context, refined by Newton steps unless `polish=False`), `params`, `Sigma` (default: from the `shocks` block), `states_only`, `sylvester` (`"implicit"` [default], `"block"`, `"block-schur"`, or `"schur"`), `first_order` (`"cyclic_reduction"` [default] or `"schur"`), `condense` (`True` [default]), `deterministic` (`False` [default]), `condense_static` (`"auto"` [default], `True`, or `False`), and `state_powers_dense_max` (`5000` [default]). `TaylorPerturbation` can also be constructed directly from a standalone `TapeFun` and exposes `dyno.experimental.tpsa`-compatible attributes (`K`, `Nw`, `mu`, `basis`, `is_w`, `C`, `endo`, `exo`) so it drops directly into `dyno.experimental.pruning.PrunedSimulator`.

See [`doc/perturbation.md`](doc/perturbation.md) for the full guide, examples (including `TapeFun` JSON interchange, deterministic mode, simulation, and diagnostics), and API reference.

For a quick timing check, `pixi run python_demo [max_order]` runs `scripts/python_demo.py`. The script has an RBC model built in, solves it at orders 1 to `max_order` (default 6), and prints a table. For each order, the table shows the number of monomials, the time to solve, and the largest residual. It uses the extension in `build/src`, so run `pixi run compile` first.

### Exception Handling & Source Locations

The library provides structured C++ exceptions translated natively into Python exceptions:

```python
import dynare_preprocessor as dp

try:
    model = dp.DynareModel("var x; model; x = ; end;")
except dp.ParserException as e:
    print(f"Parse error: {e.message}")
    if e.location:
        print(f"Location: {e.location.filename}:{e.location.line}:{e.location.column}")
```

#### Exception Hierarchy

- `DynareException`: Base class for all preprocessor exceptions.
  - `SourceFileException`: Base class for exceptions tied to source code positions.
    - `ParserException`: Syntax errors, grammar violations, or undeclared symbols.
      - Properties: `location` (`SourceLocation`), `line`, `column`, `filename`, `undeclared_variables`.
    - `MacroException`: Macroprocessor expansion errors (`@#error`, invalid directives).
      - Properties: `location` (`SourceLocation`), `line`, `column`, `backtrace`.
  - `ModelSemanticException`: Mathematical or semantic errors in the model definition (e.g. equation-variable count mismatch, invalid leads/lags).
    - Properties: `equation_number`, `equation_lineno`, `equation_tag`, `symbol_name`, `location`, `line`.
    - `EquationException`: Specific equation error.
  - `StatementException`: Incompatible statements or options (e.g. mixing perfect foresight with stochastic simulation).
    - Properties: `statement_name`, `option_name`.
  - `FileIOException`: File read/write failures.
    - Properties: `path`, `action`.
  - `EvaluationException`: Numerical evaluation errors during steady state evaluation (e.g. division by zero, domain errors).

---

## 3. Installation & Packaging

### Conda / Prefix.dev

Prebuilt packages for Linux (`linux-64`), macOS (`osx-arm64`, `osx-64`), Windows (`win-64`), and WebAssembly (`emscripten-wasm32`) are distributed via `conda-forge` and `prefix.dev/econforge`:

```bash
# Install via conda or mamba
conda install -c https://repo.prefix.dev/econforge -c conda-forge dynare-preprocessor-pylib

# Or add to an existing Pixi project
pixi add --channel https://repo.prefix.dev/econforge dynare-preprocessor-pylib
```

### Pip / Distributable Wheels

The Python package is PEP 517 compliant using [meson-python](https://meson-python.readthedocs.io/):

```bash
# Local editable installation
pip install --no-build-isolation -e .

# Or build standalone wheels (.whl) for distribution
pixi run wheel
# The wheel will be generated in dist/
pip install dist/dynare_preprocessor-*.whl
```

---

## 4. Standalone C++ CLI & Meson Build

If you are not using Pixi and have system dependencies installed (`meson >= 1.3.0`, `ninja`, modern C++20 compiler, `boost`, `flex`, `bison`):

### Building the Standalone CLI Only

```bash
meson setup build -Dbuild_cli=enabled -Dbuild_library=disabled -Dbuild_doc=false
meson compile -C build

# Run the preprocessor on a .mod file
./build/src/dynare-preprocessor example.mod

# Dump JSON AST to stdout
./build/src/dynare-preprocessor example.mod json=parse jsonstdout
```

### Building Both CLI and Python Extension

```bash
meson setup build -Dbuild_cli=enabled -Dbuild_library=enabled -Dbuild_doc=false
meson compile -C build
PYTHONPATH=build/src pytest tests
```

---

## 5. WebAssembly / Emscripten Packaging

The Python library can be compiled to WebAssembly for browser runtimes such as [Pyodide](https://pyodide.org), [JupyterLite](https://jupyterlite.readthedocs.io/), and [Stlite](https://github.com/whitphx/stlite).

### Building & Testing Packages

```bash
# WebAssembly: Build emscripten-wasm32 package locally via rattler-build
pixi run build-wasm

# WebAssembly: Run tests in a headless browser (Chromium via Playwright + pytester)
pixi run test-wasm

# WebAssembly: Upload package to prefix.dev/econforge
pixi run upload-wasm

# Linux: Build packages across Python 3.11, 3.12, 3.13 variants
pixi run build-linux

# Linux: Upload packages to prefix.dev/econforge
pixi run upload-linux
```

### Using in WebAssembly Runtimes (JupyterLite / Pyodide / Pixi)

Include `econforge` and `emscripten-forge-4x` channels in your `pixi.toml` or environment configuration:

```toml
[workspace]
channels = [
    "https://repo.prefix.dev/econforge",
    "https://repo.prefix.dev/emscripten-forge-4x",
    "conda-forge"
]
platforms = ["emscripten-wasm32"]

[dependencies]
dynare-preprocessor-pylib = ">=0.0.1"
```

Or create an environment using standard Conda:

```bash
conda create -n wasm-env \
    --platform=emscripten-wasm32 \
    -c https://repo.prefix.dev/econforge \
    -c https://repo.prefix.dev/emscripten-forge-4x \
    -c conda-forge \
    dynare-preprocessor-pylib
```

---

## License

Most of the source files are covered by the GNU General Public License version 3 or later. There are some exceptions; see the respective file headers.
