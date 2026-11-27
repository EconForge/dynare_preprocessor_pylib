# `TapeFun`: Single Static Assignment (SSA) Computation Tapes

`TapeFun` is a lightweight, domain-agnostic **Single Static Assignment (SSA)** instruction tape implemented in C++20 ([`src/Tape.hh`](../src/Tape.hh), [`src/Tape.cc`](../src/Tape.cc)) with Python, NumPy, and JAX bindings ([`python/dynare_preprocessor/tape.py`](../python/dynare_preprocessor/tape.py)).

---

## 1. Purpose and Design Goals

Symbolic expressions in macroeconomic models (and particularly their first-, second-, and higher-order analytical derivatives) share a massive number of common subexpressions. Evaluating equation trees naively or exporting unfactored expressions duplicates work exponentially as the derivative order grows.

`TapeFun` solves this by representing any multi-input, multi-output mathematical function as a flat, topologically sorted sequence of elementary instructions where **each intermediate node is assigned a unique integer ID (`0, 1, 2, ...`) and evaluated at most once**:

1. **Domain-Agnostic Core (`src/Tape.hh`, `src/Tape.cc`)**:
   `tape::TapeFun` has zero dependencies on Dynare's AST or symbol tables. It can be constructed programmatically in C++ or Python, optimized, evaluated, iterated over, or serialized to/from JSON.
2. **Dynare Model Lowering (`build_dynamic_tape`, `build_static_tape`)**:
   Separate bridge functions in [`src/DynLib.hh`](../src/DynLib.hh) / [`src/DynLib.cc`](../src/DynLib.cc) traverse a `DynareModel`'s pointer-uniqued expression DAG (`ExprNode*`) once across all requested outputs (residuals, Jacobian blocks, Hessian, higher-order tensors), automatically preserving full **Common Subexpression Elimination (CSE)** across all outputs.
3. **Structured Multi-Input & Sparse/Symmetric Multi-Output**:
   - **Inputs** are organized into named groups (e.g., `endo_future`, `endo_curr`, `endo_past`, `exo`, `params`), with optional `is_const` annotations.
   - **Outputs** are named tensors with explicit storage formats:
     - `TensorFormat.dense` (e.g., model `residual` vector),
     - `TensorFormat.sparse_coo` (e.g., Jacobian blocks `J_future`, `J_curr`, `J_past`, `J_exo`),
     - `TensorFormat.sparse_symmetric_coo` (e.g., higher-order derivative tensors `g2`, `g3`, ..., where only canonical upper-triangular entries $j_1 \le j_2 \le \dots \le j_k$ are computed on the tape and symmetric permutations are materialized automatically when requested).
4. **Multiple Execution Backends from One Object**:
   From a single `TapeFun` instance, you can:
   - **Evaluate directly in C++** (`tf(*args)`) at native speed,
   - **Iterate over the SSA nodes** (`for node in tf:`) to inspect the graph or generate target code (MATLAB, Julia, C, LLVM, etc.),
   - **Compile to a pure-Python scalar callable** (`tf.to_python()`),
   - **Compile to a vectorized NumPy callable** (`tf.to_numpy(batch_axis=...)`),
   - **Compile to a JAX function** (`tf.to_jax()`) compatible with `jax.jit`, `jax.vmap`, `jax.jacrev`, and `jax.jacfwd`,
   - **Optimize in place** (`fold_constants`, `eliminate_dead_code`, `compact`),
   - **Export/Import RFC 8259 JSON and dicts** (`tf.to_json()`, `TapeFun.from_json()`, `tf.to_dict()`, `TapeFun.from_dict()`).

---

## 2. Python Quick Start

### Building and Evaluating a Tape from a `DynareModel`

```python
import numpy as np
import dynare_preprocessor as dp

model = dp.DynareModel(open("tests/modfiles/RBC.mod").read(), derivs_order=2)

# Extract steady-state / initial values from model context
y = np.array([model.context[v] for v in model.endogenous])
e = np.zeros(len(model.exogenous))
p = np.array([model.context[v] for v in model.parameters])

# 1. Build a residuals-only dynamic tape (derivs_order=0)
tf_res = dp.build_dynamic_tape(model, derivs_order=0)
print(tf_res)
# <TapeFun inputs=[endo_future(6), endo_curr(6), endo_past(6), exo(1), params(6, const)]
#          outputs=[residual(dense)] nodes=62>

# Evaluate directly in C++ (single-output tapes unpack to a 1D NumPy array by default)
res = tf_res(y, y, y, e, p)

# 2. Build a multi-output tape with residuals + Jacobians + 2nd-order Hessian (derivs_order=2)
tf_d2 = dp.build_dynamic_tape(model, derivs_order=2)
print(tf_d2)
# <TapeFun inputs=[endo_future(6), endo_curr(6), endo_past(6), exo(1), params(6, const)]
#          outputs=[residual(dense), J_future(sparse_coo), J_curr(sparse_coo),
#                   J_past(sparse_coo), J_exo(sparse_coo), g2(sparse_symmetric_coo)] nodes=128>

# Evaluate in C++ -> dict of dense NumPy arrays by default
out = tf_d2(y, y, y, e, p)
print(out["residual"].shape)  # (6,)
print(out["J_curr"].shape)    # (6, 6)
print(out["g2"].shape)        # (6, 19, 19) — automatically symmetrized along axes (1, 2)
```

### Accessing Raw Sparse Coordinates (`dense=False`)

If you want the unmaterialized sparse COO entries (without allocating dense tensors), pass `dense=False`:

```python
out_sparse = tf_d2(y, y, y, e, p, dense=False)

g2_ev = out_sparse["g2"]          # dp.EvaluatedOutput
print(g2_ev.format)               # TensorFormat.sparse_symmetric_coo
print(g2_ev.shape)                # [6, 19, 19]
print(g2_ev.symmetric_axes)       # [1, 2]
print(g2_ev.coords[:3])           # [[0, 1, 1], [0, 1, 7], ...] (canonical upper-triangular)
print(g2_ev.values[:3])           # 1D NumPy array of non-zero values
dense_g2 = g2_ev.to_dense()       # Materialize full symmetric (6, 19, 19) NumPy array on demand
```

---

## 3. Compiling to JAX and NumPy

Any `TapeFun` (or parsed JSON tape dictionary) can be turned into a pure JAX or NumPy function via `tf.to_jax()` / `dp.tape_to_jax(tf)` and `tf.to_numpy()` / `dp.tape_to_numpy(tf)`.

```python
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

# Convert the residuals tape into a JAX-traceable function
f_jax = jax.jit(tf_res.to_jax())

# Evaluate with JAX arrays
res_jax = f_jax(y, y, y, e, p)

# Differentiate with respect to any input group (including parameters!) via JAX autodiff
J_fut, J_cur, J_pas, J_exo, J_params = jax.jacrev(
    tf_res.to_jax(), argnums=(0, 1, 2, 3, 4)
)(y, y, y, e, p)

# Or batch-evaluate across N particles/draws with jax.vmap
batch_eval = jax.jit(jax.vmap(tf_res.to_jax(), in_axes=(0, 0, 0, 0, None)))
```

Multi-output tapes (such as `derivs_order=2`) also work seamlessly with `to_jax()`, constructing dense JAX arrays via `jnp.zeros(...).at[...].add(...)` and expanding symmetric permutations for `sparse_symmetric_coo` tensors.

---

## 4. Tape Optimizations: Constant Folding, Dead-Code Elimination, and Compaction

By default, parameters are kept symbolic as an input group (`params`, marked with `is_const=True`) so the same tape can be evaluated across different parameter vectors (e.g. during Bayesian estimation or parameter sweeps).

When parameters are fixed, you can fold them into constants either at build time (`params=p`) or in-place on an existing `TapeFun`:

```python
tf = dp.build_dynamic_tape(model, derivs_order=1)
print("Nodes before folding:", len(tf))

# Fold input group 4 ('params') using parameter vector `p`:
# - Replaces `in` nodes from group 4 with `const` nodes
# - Evaluates any operation whose operands are all `const`
# - Applies algebraic identities (+0, -0, *0, *1, /1, ^0, ^1)
# - Runs backward liveness analysis (eliminate_dead_code) to prune unused nodes
tf.fold_constants({4: list(p)})
print("Nodes after folding:", len(tf))

# Optionally renumber surviving node IDs contiguously from 0 to len(tf) - 1
tf.compact()
```

> [!NOTE]
> Node IDs do not need to be contiguous after `eliminate_dead_code()` or `fold_constants()`: `tf.evaluate(...)`, `tf.to_jax()`, `tf.to_numpy()`, and `tf.to_json()` all handle sparse node IDs directly. Calling `tf.compact()` renumbers all nodes and operand references to `0 .. len(tf) - 1` for maximal cache locality.

---

## 5. Iterating Over Nodes & Custom Code Generation

`TapeFun` implements the standard sequence and iterator protocols in both Python and C++. Each element is a `TapeNode` (`tape::Node` in C++):

| Property | Type | Description |
|---|---|---|
| `node.id` | `int` | Unique SSA target register ID. |
| `node.op` | `Opcode` | Enum value (`Opcode.const_`, `Opcode.in_` / `Opcode["in"]`, `Opcode.add`, ..., `Opcode.out`). |
| `node.op_name` | `str` | Canonical opcode string (`"const"`, `"in"`, `"add"`, `"mul"`, `"exp"`, `"out"`, ...). |
| `node.value` | `float` | Literal value when `op == Opcode.const_`. |
| `node.group` | `int` | Input group index (`Opcode.in`) or output group index (`Opcode.out`). |
| `node.a` | `int` | First operand node ID (or input element index when `op == Opcode.in`, or source node ID when `op == Opcode.out`). |
| `node.b` | `int` | Second operand node ID (`-1` if unused). |
| `node.c` | `int` | Third operand node ID (`-1` if unused; used by `pow_deriv`). |
| `node.coords` | `list[int]` | Output tensor coordinate tuple $[i_0, i_1, \dots]$ when `op == Opcode.out`. |
| `node.label` | `str` | Optional human-readable symbol/equation label (e.g. `"c(+1)"`, `"eq[0]"`). |

### Example: 15-Line Custom Code Generator

```python
for node in tf:
    if node.op == dp.Opcode.const_:
        print(f"v[{node.id}] = {node.value!r};")
    elif node.op == dp.Opcode.in_:
        g = tf.inputs[node.group].name
        print(f"v[{node.id}] = {g}[{node.a}];  // {node.label}")
    elif node.op == dp.Opcode.out:
        out_name = tf.outputs[node.group].name
        print(f"{out_name}{node.coords} += v[{node.a}];  // {node.label}")
    elif node.b == -1:
        print(f"v[{node.id}] = {node.op_name}(v[{node.a}]);")
    else:
        print(f"v[{node.id}] = v[{node.a}] {node.op_name} v[{node.b}];")
```

---

## 6. Programmatic Tape Construction

Because `TapeFun` is completely independent of `DynareModel`, you can build custom tapes directly in Python or C++:

```python
import numpy as np
import dynare_preprocessor as dp

tf = dp.TapeFun()
g_x = tf.add_input("x", [2], ["x0", "x1"], is_const=False)
g_y = tf.add_output("y", [1], dp.TensorFormat.dense)

x0 = tf.emit_in(g_x, 0, "x0")
x1 = tf.emit_in(g_x, 1, "x1")
two = tf.emit_const(2.0)
x0_sq = tf.emit_op(dp.Opcode.pow, x0, two)
res = tf.emit_op(dp.Opcode.add, x0_sq, x1)
tf.emit_out(g_y, [0], res, "y[0]")

print(tf(np.array([3.0, 4.0])))  # array([13.])
```

---

## 7. JSON Serialization Format

`tf.to_json(pretty=True)` exports a compact, human-readable RFC 8259 JSON document where each instruction node is formatted on a single line for easy diffing and streaming. `TapeFun.from_json(json_str)` reconstructs the C++ `TapeFun` object (powered by `Boost.JSON`).

### Example JSON Output

```json
{
  "inputs": [
    {"name": "y_future", "shape": [6], "symbols": ["y", "c", "k", "a", "h", "b"]},
    {"name": "y_curr", "shape": [6], "symbols": ["y", "c", "k", "a", "h", "b"]},
    {"name": "y_past", "shape": [6], "symbols": ["y", "c", "k", "a", "h", "b"]},
    {"name": "exo", "shape": [1], "symbols": ["e"]},
    {"name": "params", "shape": [6], "const": true, "symbols": ["beta", "rho", "alpha", "delta", "theta", "psi"]}
  ],
  "outputs": [
    {"name": "residual", "shape": [6], "format": "dense"},
    {"name": "J_curr", "shape": [6, 6], "format": "sparse_coo"},
    {"name": "g2", "shape": [6, 19, 19], "format": "sparse_symmetric_coo", "symmetric_axes": [1, 2]}
  ],
  "nodes": [
    [0, "in", 1, 1, "c"],
    [1, "in", 4, 4, "theta"],
    [2, "pow", 0, 1],
    [3, "const", 1.0],
    [4, "out", 0, [0], 2, "eq[0]"]
  ]
}
```

### Node Array Tuple Schemas

Every element of `"nodes"` is a compact JSON array whose first two entries are `[id, op_string, ...]`:

| Category | JSON Tuple Schema | Notes |
|---|---|---|
| Constant literal | `[id, "const", value]` | IEEE-754 `double` (`"NaN"`, `"Infinity"`, `"-Infinity"` for non-finite values; `null` also accepted as `NaN` on import). |
| Input load | `[id, "in", group, elem_idx, "label"?]` | Loads `inputs[group][elem_idx]`. |
| Steady-state operator | `[id, "steady_state", a]` | Evaluates node `a` under steady-state inputs (`y_future = y_curr = y_past = ybar`, `exo = 0`). |
| Unary operation | `[id, op, a]` | `op` in `["neg", "exp", "log", "log10", "sqrt", "cbrt", "abs", "sign", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "erf", "erfc"]`. |
| Binary operation | `[id, op, a, b]` | `op` in `["add", "sub", "mul", "div", "pow", "max", "min", "lt", "gt", "le", "ge", "eq", "ne"]` (symbolic aliases `+`, `-`, `*`, `/`, `^`, `**`, `<`, `>`, `<=`, `>=`, `==`, `!=` are also accepted on import). |
| Power derivative | `[id, "pow_deriv", base_id, exp_id, order]` | Computes $\frac{\partial^k (x^p)}{\partial x^k}$ safely when $x \approx 0$. |
| Trinary operation | `[id, op, a, b, c]` | `op` in `["normcdf", "normpdf"]` (`a = x, b = mu, c = sigma`). |
| Output store | `[id, "out", group, [coords...], src_id, "label"?]` | Accumulates `v[src_id]` into `outputs[group]` at `[coords...]`. |

> [!NOTE]
> **Future binary representation:** JSON is the primary human-readable interchange format for `TapeFun`. In the future, we may also propose a companion binary representation if an easily mapped layout (for example, a small metadata header paired with flat columnar/struct-of-arrays `uint8`/`int32`/`float64` buffers that can be memory-mapped directly across C++ and Python) proves worthwhile for very large higher-order derivative tapes.

---

## 8. C++ API Overview

In C++, include [`src/Tape.hh`](../src/Tape.hh) for standalone tape usage, or [`src/DynLib.hh`](../src/DynLib.hh) to also build tapes from a `DynareModel`:

```cpp
#include "Tape.hh"
#include "DynLib.hh"

// 1. Build from a DynareModel
DynareModel model(mod_source, /*derivs_order=*/2);
tape::TapeFun tf = build_dynamic_tape(model, /*derivs_order=*/2);

// 2. Optimize in C++
tf.fold_constants({{4, params_vec}});
tf.compact();

// 3. Evaluate in C++
std::vector<std::span<const double>> args = {y_fut, y_cur, y_pas, exo, params_vec};
std::vector<tape::EvaluatedOutput> outs = tf.evaluate(args);
std::vector<double> dense_g2 = outs.back().to_dense();

// 4. Iterate over SSA instructions in C++
for (const tape::Node& n : tf)
  {
    // Inspect n.id, n.op, n.a, n.b, n.coords, ...
  }

// 5. Serialize / deserialize JSON
std::string json_str = tf.to_json(/*pretty=*/true);
tape::TapeFun tf2 = tape::TapeFun::from_json(json_str);
```
