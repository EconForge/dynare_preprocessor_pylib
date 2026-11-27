"""Tests for TapeFun (C++ evaluation, node iteration, JSON serialization, optimizations, and JAX)."""

import json
import os
import sys

import numpy as np
import pytest

build_src = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "build", "src"))
if build_src not in sys.path:
    sys.path.insert(0, build_src)

from dynare_preprocessor import (
    DynareModel,
    EvaluatedOutput,
    InputSpec,
    Opcode,
    OutputSpec,
    TapeFun,
    TapeNode,
    TensorFormat,
    build_dynamic_tape,
    build_static_tape,
    tape_to_jax,
    tape_to_numpy,
    tape_to_python,
)

MODFILES = os.path.join(os.path.dirname(__file__), "modfiles")
FILES = [
    "fs2000.mod",
    "model_KR2000_IRF.mod",
    "model_KR2000_STAT.mod",
    "RBC.mod",
    "fs2000_nonstationary.mod",
    "example2.mod",
]


def _load_model(filename: str, derivs_order: int = 1) -> DynareModel:
    path = os.path.join(MODFILES, filename)
    with open(path, encoding="utf-8") as f:
        return DynareModel(f.read(), derivs_order, 0)


def _perturbed_inputs(model: DynareModel, seed: int = 42):
    rng = np.random.default_rng(seed)
    y = np.array([model.context[x] for x in model.endogenous], dtype=np.float64)
    scale = np.maximum(np.abs(y) * 0.05, 0.02)
    y_fut = y + rng.normal(scale=scale)
    y_cur = y + rng.normal(scale=scale)
    y_pas = y + rng.normal(scale=scale)
    exo = rng.normal(scale=0.01, size=len(model.exogenous))
    exo_det = rng.normal(scale=0.01, size=len(model.exogenous_det))
    params = np.array([model.context[x] for x in model.parameters], dtype=np.float64)
    return y_fut, y_cur, y_pas, exo, exo_det, params


def _tape_args(y_fut, y_cur, y_pas, exo, exo_det, params):
    args = [y_fut, y_cur, y_pas, exo]
    if len(exo_det) > 0:
        args.append(exo_det)
    args.append(params)
    return args


@pytest.mark.parametrize("filename", FILES)
def test_dynamic_tape_residuals_and_jacobians(filename: str):
    model = _load_model(filename, derivs_order=1)
    y_fut, y_cur, y_pas, exo, exo_det, params = _perturbed_inputs(model)
    args = _tape_args(y_fut, y_cur, y_pas, exo, exo_det, params)

    # 1. Residuals-only tape (single output -> unpacked 1D array by default)
    tf0 = build_dynamic_tape(model, derivs_order=0)
    res_tape = tf0(*args)
    res_ref = model.residuals(y_fut, y_cur, y_pas, exo, exo_det, params)
    assert np.allclose(res_tape, res_ref, atol=1e-12, rtol=1e-12)

    # 2. Residuals + 1st-order Jacobian blocks tape
    tf1 = build_dynamic_tape(model, derivs_order=1)
    out = tf1(*args)
    jb = model.jacobian_blocks(y_fut, y_cur, y_pas, exo, exo_det, params)

    assert np.allclose(out["residual"], res_ref, atol=1e-12, rtol=1e-12)
    assert np.allclose(out["J_future"], jb.lead, atol=1e-12, rtol=1e-12)
    assert np.allclose(out["J_curr"], jb.curr, atol=1e-12, rtol=1e-12)
    assert np.allclose(out["J_past"], jb.lag, atol=1e-12, rtol=1e-12)
    assert np.allclose(out["J_exo"], jb.exo, atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize("filename", FILES)
def test_static_tape_residuals_and_jacobian(filename: str):
    model = _load_model(filename, derivs_order=1)
    _, y, _, exo, exo_det, params = _perturbed_inputs(model)
    args = [y, exo]
    if len(exo_det) > 0:
        args.append(exo_det)
    args.append(params)

    tf = build_static_tape(model, derivs_order=1)
    out = tf(*args)
    res_ref = model.static_residuals(y, exo, exo_det, params)
    jac_ref = model.static_jacobian(y, exo, exo_det, params)

    assert np.allclose(out["residual"], res_ref, atol=1e-12, rtol=1e-12)
    assert np.allclose(out["J"], jac_ref, atol=1e-12, rtol=1e-12)


def test_node_iterator_and_json_roundtrip():
    model = _load_model("RBC.mod", derivs_order=2)
    y_fut, y_cur, y_pas, exo, exo_det, params = _perturbed_inputs(model)
    args = _tape_args(y_fut, y_cur, y_pas, exo, exo_det, params)

    tf = model.dynamic_tape(derivs_order=2)
    assert len(tf) > 0
    assert tf[0].id == 0
    assert tf[-1].op == Opcode.out

    # Iterate over all nodes
    node_ids = [n.id for n in tf]
    assert node_ids == list(range(len(tf)))

    # Check output formats
    fmt_by_name = {o.name: o.format for o in tf.outputs}
    assert fmt_by_name["residual"] == TensorFormat.dense
    assert fmt_by_name["J_curr"] == TensorFormat.sparse_coo
    assert fmt_by_name["g2"] == TensorFormat.sparse_symmetric_coo

    # JSON round-trip via stdlib json and C++ TapeFun.from_json
    json_str = tf.to_json(pretty=True)
    parsed = json.loads(json_str)
    assert len(parsed["inputs"]) == 5
    assert len(parsed["nodes"]) == len(tf)

    tf_reloaded = TapeFun.from_json(json_str)
    out_orig = tf(*args)
    out_reload = tf_reloaded(*args)
    for k in out_orig:
        assert np.allclose(out_orig[k], out_reload[k], atol=1e-12, rtol=1e-12)
        if k == "g2":
            # Verify symmetry of materialized Hessian along axes (1, 2)
            g2 = out_orig["g2"]
            assert np.allclose(g2, np.swapaxes(g2, 1, 2), atol=1e-12)


def test_constant_folding_and_compaction():
    model = _load_model("RBC.mod", derivs_order=1)
    y_fut, y_cur, y_pas, exo, exo_det, params = _perturbed_inputs(model)
    args = _tape_args(y_fut, y_cur, y_pas, exo, exo_det, params)

    tf = model.dynamic_tape(derivs_order=0)
    n_before = len(tf)
    res_before = tf(*args)

    # Fold parameter input group (group 4) into constants
    tf.fold_constants({4: list(params)})
    assert len(tf) < n_before

    # Even before compact(), evaluation works with non-contiguous IDs
    res_folded = tf(*args)
    assert np.allclose(res_before, res_folded, atol=1e-12, rtol=1e-12)

    # After compact(), node IDs are 0 .. len(tf) - 1
    tf.compact()
    assert [n.id for n in tf] == list(range(len(tf)))
    assert np.allclose(res_before, tf(*args), atol=1e-12, rtol=1e-12)


def test_steady_state_operator_on_tape():
    mod = """
    var c k;
    varexo e;
    parameters alpha beta;
    alpha = 0.3;
    beta = 0.95;
    model;
      c = STEADY_STATE(c) + alpha * (k(-1) - STEADY_STATE(k(-1))) + e;
      k = beta * k(-1) + c(+1) - STEADY_STATE(c + k);
    end;
    initval;
      c = 1.2;
      k = 3.4;
    end;
    """
    model = DynareModel(mod)
    ybar = np.array([1.2, 3.4])
    y_fut = np.array([1.5, 3.8])
    y_cur = np.array([1.3, 3.5])
    y_pas = np.array([1.1, 3.2])
    exo = np.array([0.05])
    params = np.array([0.3, 0.95])

    tf = model.dynamic_tape()
    res = tf(y_fut, y_cur, y_pas, exo, params, steady_state=ybar)
    expected = np.array([
        y_cur[0] - (ybar[0] + 0.3 * (y_pas[1] - ybar[1]) + exo[0]),
        y_cur[1] - (0.95 * y_pas[1] + y_fut[0] - (ybar[0] + ybar[1])),
    ])
    assert np.allclose(res, expected, atol=1e-12)

    fn_np = tf.to_numpy(steady_state=ybar)
    assert np.allclose(fn_np(y_fut, y_cur, y_pas, exo, params), expected, atol=1e-12)


@pytest.mark.parametrize("filename", FILES)
def test_python_numpy_evaluator(filename: str):
    model = _load_model(filename, derivs_order=2)
    y_fut, y_cur, y_pas, exo, exo_det, params = _perturbed_inputs(model)
    args = _tape_args(y_fut, y_cur, y_pas, exo, exo_det, params)

    tf = model.dynamic_tape(derivs_order=2)
    out_cpp = tf(*args)

    # Evaluate via node iterator in Python
    fn_py = tf.to_numpy()
    out_py = fn_py(*args)
    for k in out_cpp:
        assert np.allclose(out_py[k], out_cpp[k], atol=1e-12, rtol=1e-12)

    # Evaluate via parsed JSON dict in Python
    fn_json = tape_to_numpy(json.loads(tf.to_json(pretty=False)))
    out_json = fn_json(*args)
    for k in out_cpp:
        assert np.allclose(out_json[k], out_cpp[k], atol=1e-12, rtol=1e-12)


def test_jax_evaluation_and_autodiff():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    model = _load_model("RBC.mod", derivs_order=2)
    y_fut, y_cur, y_pas, exo, exo_det, params = _perturbed_inputs(model)

    # 1. Residuals tape -> JAX function + jax.jit + jax.jacrev
    tf_res = model.dynamic_tape(derivs_order=0)
    f_jax = jax.jit(tf_res.to_jax())

    res_jax = np.asarray(f_jax(y_fut, y_cur, y_pas, exo, params))
    res_cpp = model.residuals(y_fut, y_cur, y_pas, exo, exo_det, params)
    assert np.allclose(res_jax, res_cpp, atol=1e-12, rtol=1e-12)

    # Compare JAX autodiff Jacobians with Dynare analytical Jacobians
    jb = model.jacobian_blocks(y_fut, y_cur, y_pas, exo, exo_det, params)
    J_fut_jax, J_cur_jax, J_pas_jax, J_exo_jax, J_par_jax = jax.jacrev(
        tf_res.to_jax(), argnums=(0, 1, 2, 3, 4)
    )(y_fut, y_cur, y_pas, exo, params)

    assert np.allclose(J_fut_jax, jb.lead, atol=1e-11, rtol=1e-11)
    assert np.allclose(J_cur_jax, jb.curr, atol=1e-11, rtol=1e-11)
    assert np.allclose(J_pas_jax, jb.lag, atol=1e-11, rtol=1e-11)
    assert np.allclose(J_exo_jax, jb.exo, atol=1e-11, rtol=1e-11)

    # 2. Multi-output tape (residuals + J + symmetric g2) in JAX
    tf_d2 = model.dynamic_tape(derivs_order=2)
    f_d2_jax = jax.jit(tf_d2.to_jax())
    out_jax = f_d2_jax(y_fut, y_cur, y_pas, exo, params)
    out_cpp = tf_d2(y_fut, y_cur, y_pas, exo, params)

    for k in out_cpp:
        assert np.allclose(out_jax[k], out_cpp[k], atol=1e-12, rtol=1e-12)

    # Compare materialized symmetric g2 from tape against JAX 2nd-order autodiff!
    def flat_res(z):
        n = len(model.endogenous)
        return tf_res.to_jax()(z[:n], z[n : 2 * n], z[2 * n : 3 * n], z[3 * n :], params)

    z_vec = jnp.concatenate([y_fut, y_cur, y_pas, exo])
    hess_jax = np.asarray(jax.jacfwd(jax.jacrev(flat_res))(z_vec))
    assert np.allclose(out_jax["g2"], hess_jax, atol=1e-10, rtol=1e-10)


def test_standalone_programmatic_tapefun():
    tf = TapeFun()
    g_x = tf.add_input("x", [2], ["x0", "x1"], False)
    g_y = tf.add_output("y", [1], TensorFormat.dense)

    n0 = tf.emit_in(g_x, 0, "x0")
    n1 = tf.emit_in(g_x, 1, "x1")
    n2 = tf.emit_const(2.0)
    n3 = tf.emit_op(Opcode.pow, n0, n2)
    n4 = tf.emit_op(Opcode.add, n3, n1)
    tf.emit_out(g_y, [0], n4, "y[0]")

    val = tf(np.array([3.0, 4.0]))
    assert np.allclose(val, np.array([13.0]))


def test_python_api_parity_constructors_and_dict_roundtrip():
    assert Opcode.in_ == Opcode["in"]
    inp = InputSpec("x", [2], ["x0", "x1"], is_const=False)
    out = OutputSpec("y", [1], "dense")
    n0 = TapeNode(id=0, op=Opcode.in_, group=0, a=0, label="x0")
    n1 = TapeNode(id=1, op=Opcode.const_, value=3.0)
    n2 = TapeNode(id=2, op=Opcode.add, a=0, b=1)
    n3 = TapeNode(id=3, op=Opcode.out, group=0, coords=[0], a=2, label="eq[0]")
    assert inp == InputSpec("x", [2], ["x0", "x1"], False)
    assert out == OutputSpec("y", [1], TensorFormat.dense)
    assert n0 == TapeNode(id=0, op=Opcode["in"], group=0, a=0, label="x0")

    tf = TapeFun([inp], [out], [n0, n1, n2, n3])
    assert tf.to_string() == str(tf)
    np.testing.assert_allclose(tf(np.array([4.0, 9.0])), [7.0])

    # to_dict / from_dict roundtrip + bytes input to from_json
    d = tf.to_dict()
    tf2 = TapeFun.from_dict(d)
    assert tf2.to_dict() == d
    tf3 = TapeFun.from_json(tf.to_json(pretty=False).encode("utf-8"))
    np.testing.assert_allclose(tf3(np.array([4.0, 9.0])), [7.0])

    # to_python and batched to_numpy
    f_py = tf.to_python()
    f_np = tf.to_numpy()
    f_np_tr = tf.to_numpy(batch_axis=-1)
    np.testing.assert_allclose(f_py(np.array([4.0, 9.0])), [7.0])
    X = np.array([[1.0, 0.0], [2.0, 0.0], [5.0, 0.0]])
    np.testing.assert_allclose(f_np(X), [[4.0], [5.0], [8.0]])
    np.testing.assert_allclose(f_np_tr(X.T.copy()), [[4.0, 5.0, 8.0]])


def test_json_nonfinite_precise_floats_aliases_and_validation():
    # Non-finite constants roundtrip losslessly in valid RFC 8259 JSON
    tf = TapeFun()
    go = tf.add_output("o", [6])
    vals = [float("nan"), float("inf"), float("-inf"), -1.2345678901234568e-15, 5e-324, 1e-308]
    for i, v in enumerate(vals):
        tf.emit_out(go, [i], tf.emit_const(v))

    for pretty in (True, False):
        j = tf.to_json(pretty=pretty)
        parsed = json.loads(j)
        const_nodes = [n for n in parsed["nodes"] if n[1] == "const"]
        assert const_nodes[0][2] == "NaN"
        assert const_nodes[1][2] == "Infinity"
        assert const_nodes[2][2] == "-Infinity"
        tf2 = TapeFun.from_json(j)
        out = tf2()
        assert np.isnan(out[0])
        assert out[1] == float("inf")
        assert out[2] == float("-inf")
        assert out[3] == vals[3]
        assert out[4] == vals[4]
        assert out[5] == vals[5]

    # Backward-compatible null -> NaN + JSONC comments + symbolic op aliases
    doc = """
    {
      // JSONC comment and trailing commas
      "inputs": [{"name": "x", "shape": [2],}],
      "outputs": [{"name": "r", "shape": [2], "format": "dense",}],
      "nodes": [
        [0, "in", 0, 0],
        [1, "in", 0, 1],
        [2, "+", 0, 1],
        [3, "const", null],
        [4, "out", 0, [0], 2],
        [5, "out", 0, [1], 3],
      ],
    }
    """
    tf_alias = TapeFun.from_json(doc)
    res = tf_alias(np.array([2.0, 3.0]))
    assert res[0] == 5.0
    assert np.isnan(res[1])

    # Malformed node arrays raise ValueError rather than crashing
    with pytest.raises(ValueError):
        TapeFun.from_json('{"inputs":[],"outputs":[],"nodes":[[0,"in",0]]}')
    with pytest.raises(ValueError):
        TapeFun.from_json('{"inputs":[],"outputs":[],"nodes":[[0,"add",0]]}')


def test_duplicate_out_accumulation_dense_false_and_cse():
    tf = TapeFun()
    gx = tf.add_input("x", [2])
    gd = tf.add_output("d", [1], TensorFormat.dense)
    gs = tf.add_output("s", [1, 2], TensorFormat.sparse_coo)
    gh = tf.add_output("h", [1, 2, 2], TensorFormat.sparse_symmetric_coo, [1, 2])
    x0 = tf.emit_in(gx, 0)
    x1 = tf.emit_in(gx, 1)
    assert tf.emit_const(0.0) == tf.emit_const(-0.0)
    assert tf.emit_op(Opcode.add, x0, x1) == tf.emit_op(Opcode.add, x1, x0)
    tf.emit_out(gd, [0], x0)
    tf.emit_out(gd, [0], x1)
    tf.emit_out(gs, [0, 1], x0)
    tf.emit_out(gs, [0, 1], x1)
    tf.emit_out(gh, [0, 0, 1], x0)
    tf.emit_out(gh, [0, 0, 1], x1)

    x = np.array([2.0, 5.0])
    for ev in (tf(x), tf.to_python()(x), tf.to_numpy()(x)):
        assert ev["d"][0] == 7.0
        assert ev["s"][0, 1] == 7.0
        assert ev["h"][0, 0, 1] == 7.0 and ev["h"][0, 1, 0] == 7.0

    out_sp = tf(x, dense=False)
    assert isinstance(out_sp["d"], EvaluatedOutput)
    assert isinstance(out_sp["s"], EvaluatedOutput)
    assert out_sp["d"].to_dense()[0] == 7.0
    assert out_sp["s"].to_dense()[0, 1] == 7.0

    coords, vals = tf.to_numpy(dense=False)(x)["s"]
    assert coords.shape == (2, 2)
    np.testing.assert_allclose(vals, [2.0, 5.0])


def test_sparse_ids_emit_fold_identities_and_endo_ss():
    # Emitting after loading sparse node IDs must not collide or index OOB
    j = json.dumps({
        "inputs": [{"name": "x", "shape": [1]}],
        "outputs": [{"name": "y", "shape": [1], "format": "dense"}],
        "nodes": [
            [10, "in", 0, 0],
            [20, "const", 2.0],
            [30, "mul", 10, 20],
            [40, "out", 0, [0], 30],
        ],
    })
    tf = TapeFun.from_json(j)
    c_new = tf.emit_const(3.0)
    assert c_new == 41
    assert tf.emit_op(Opcode.add, 20, c_new) == tf.emit_const(5.0)

    # Fold algebraic identity 0 * exp(x) -> 0
    tf2 = TapeFun()
    gx = tf2.add_input("x", [1])
    gp = tf2.add_input("p", [1], is_const=True)
    gy = tf2.add_output("y", [1])
    tf2.emit_out(gy, [0], tf2.emit_op(Opcode.mul, tf2.emit_in(gp, 0), tf2.emit_op(Opcode.exp, tf2.emit_in(gx, 0))))
    tf2.fold_constants({gp: [0.0]})
    assert len(tf2) == 2

    # steady_state recognizes endo_* group names
    tf3 = TapeFun()
    tf3.add_input("endo_future", [1])
    gc = tf3.add_input("endo_curr", [1])
    tf3.add_input("endo_past", [1])
    tf3.add_input("exo", [1])
    go = tf3.add_output("r", [1])
    c0 = tf3.emit_in(gc, 0)
    tf3.emit_out(go, [0], tf3.emit_op(Opcode.sub, c0, tf3.emit_op(Opcode.steady_state, c0)))
    y = np.array([1.5])
    e = np.array([0.0])
    np.testing.assert_allclose(tf3(y, y, y, e, steady_state=np.array([1.0])), [0.5])


