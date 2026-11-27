"""
Python / NumPy / JAX evaluation and compilation helpers for TapeFun.
"""

from __future__ import annotations

import itertools
import json
import math
from typing import Any, Callable, Sequence

import numpy as np

try:
    from scipy import special as _scipy_special
except ImportError:
    _scipy_special = None

_VEC_ERF = np.vectorize(math.erf, otypes=[np.float64])
_VEC_ERFC = np.vectorize(math.erfc, otypes=[np.float64])

_INV_SQRT_2 = 1.0 / math.sqrt(2.0)
_INV_SQRT_2PI = 1.0 / math.sqrt(2.0 * math.pi)
_POW_DERIV_NEAR_ZERO = 1e-12

_OP_ALIASES: dict[str, str] = {
    "const_": "const",
    "+": "add",
    "-": "sub",
    "*": "mul",
    "/": "div",
    "^": "pow",
    "**": "pow",
    "<": "lt",
    ">": "gt",
    "<=": "le",
    ">=": "ge",
    "==": "eq",
    "!=": "ne",
}

_SS_ENDO_NAMES: frozenset[str] = frozenset(
    {
        "y_future",
        "y_curr",
        "y_past",
        "y",
        "endo_future",
        "endo_curr",
        "endo_past",
        "endo",
    }
)


def _encode_json_float(v: Any) -> Any:
    if isinstance(v, float):
        if math.isnan(v):
            return "NaN"
        if math.isinf(v):
            return "Infinity" if v > 0.0 else "-Infinity"
    return v


def _decode_json_float(v: Any) -> float:
    if v is None:
        return math.nan
    if isinstance(v, str):
        if v in ("NaN", "nan"):
            return math.nan
        if v in ("Infinity", "+Infinity", "inf", "+inf"):
            return math.inf
        if v in ("-Infinity", "-inf"):
            return -math.inf
    return float(v)


def _dict_to_json_str(data: dict[str, Any]) -> str:
    """Serialize a TapeFun dict to RFC 8259 JSON, normalizing non-finite floats."""
    raw_nodes = data.get("nodes")
    if raw_nodes:
        norm_nodes = []
        changed = False
        for row in raw_nodes:
            if (
                isinstance(row, (list, tuple))
                and len(row) >= 3
                and row[1] in ("const", "const_")
                and isinstance(row[2], float)
                and not math.isfinite(row[2])
            ):
                new_row = list(row)
                new_row[2] = _encode_json_float(row[2])
                norm_nodes.append(new_row)
                changed = True
            else:
                norm_nodes.append(row)
        if changed:
            data = dict(data)
            data["nodes"] = norm_nodes
    return json.dumps(data, separators=(",", ":"), allow_nan=False)


def _expand_symmetric_coords(
    coords: Sequence[Sequence[int]], symmetric_axes: Sequence[int], ndim: int
) -> tuple[np.ndarray, np.ndarray]:
    """
    Precompute expanded coordinates and value gather indices for a
    `sparse_symmetric_coo` tensor so materialization in JAX/NumPy is a single
    vectorized scatter operation.
    """
    if not coords:
        return np.zeros((0, ndim), dtype=np.int64), np.zeros((0,), dtype=np.int64)

    sym_axes = list(symmetric_axes) if symmetric_axes else list(range(1, ndim))
    expanded_coords: list[list[int]] = []
    gather_indices: list[int] = []

    for val_idx, coord in enumerate(coords):
        sym_vals = tuple(sorted(coord[a] for a in sym_axes))
        seen: set[tuple[int, ...]] = set()
        for perm in itertools.permutations(sym_vals):
            if perm in seen:
                continue
            seen.add(perm)
            new_c = list(coord)
            for axis, v in zip(sym_axes, perm):
                new_c[axis] = v
            expanded_coords.append(new_c)
            gather_indices.append(val_idx)

    return (
        np.asarray(expanded_coords, dtype=np.int64),
        np.asarray(gather_indices, dtype=np.int64),
    )


def _compile_instructions(
    tf: Any,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[tuple], int, bool]:
    """
    Extract a normalized instruction table from either a C++ `TapeFun` object
    (via its node iterator) or a parsed JSON dictionary.
    """
    if isinstance(tf, dict):
        inputs = tf.get("inputs", [])
        outputs = tf.get("outputs", [])
        raw_nodes = tf.get("nodes", [])
        insns: list[tuple] = []
        max_id = -1
        has_ss = False
        for row in raw_nodes:
            nid = int(row[0])
            if nid > max_id:
                max_id = nid
            op = _OP_ALIASES.get(str(row[1]), str(row[1]))
            if op == "steady_state":
                has_ss = True
            if op == "const":
                insns.append((nid, "const", _decode_json_float(row[2])))
            else:
                insns.append((nid, op, *row[2:]))
        return inputs, outputs, insns, max_id, has_ss

    inputs = [
        {
            "name": inp.name,
            "shape": list(inp.shape),
            "symbols": list(inp.symbols),
            "const": bool(inp.is_const),
        }
        for inp in tf.inputs
    ]
    outputs = [
        {
            "name": out.name,
            "shape": list(out.shape),
            "format": out.format.name if hasattr(out.format, "name") else str(out.format),
            "symmetric_axes": list(out.symmetric_axes),
        }
        for out in tf.outputs
    ]

    insns = []
    max_id = -1
    has_ss = False
    for node in tf:
        nid = int(node.id)
        if nid > max_id:
            max_id = nid
        op_name = node.op.name if hasattr(node.op, "name") else str(node.op)
        op_name = _OP_ALIASES.get(op_name, op_name)
        if op_name == "steady_state":
            has_ss = True
        if op_name == "const":
            insns.append((nid, "const", float(node.value)))
        elif op_name == "in":
            insns.append((nid, "in", int(node.group), int(node.a)))
        elif op_name == "out":
            insns.append((nid, "out", int(node.group), list(node.coords), int(node.a)))
        elif op_name == "pow_deriv":
            insns.append((nid, "pow_deriv", int(node.a), int(node.b), int(node.c)))
        else:
            insns.append((nid, op_name, int(node.a), int(node.b), int(node.c)))

    return inputs, outputs, insns, max_id, has_ss


def _prepare_out_meta(
    outputs: list[dict[str, Any]], insns: list[tuple]
) -> list[dict[str, Any]]:
    out_meta: list[dict[str, Any]] = []
    for out_spec in outputs:
        out_meta.append(
            {
                "name": out_spec["name"],
                "shape": tuple(out_spec["shape"]),
                "format": out_spec.get("format", "dense"),
                "symmetric_axes": list(out_spec.get("symmetric_axes", [])),
                "coords": [],
                "src_ids": [],
            }
        )

    for insn in insns:
        if insn[1] == "out":
            _, _, group, coords, src_id = insn[:5]
            out_meta[group]["coords"].append(list(coords))
            out_meta[group]["src_ids"].append(int(src_id))

    for meta in out_meta:
        fmt = meta["format"]
        shape = meta["shape"]
        coords = meta["coords"]
        ndim = len(shape)
        if fmt == "dense":
            total = math.prod(shape) if shape else 0
            ordered_ids: list[list[int]] = [[] for _ in range(total)]
            for c, sid in zip(coords, meta["src_ids"]):
                flat_idx = int(np.ravel_multi_index(c, shape)) if shape else 0
                ordered_ids[flat_idx].append(sid)
            meta["ordered_ids"] = ordered_ids
        elif fmt == "sparse_coo":
            meta["coords_arr"] = (
                np.asarray(coords, dtype=np.int64)
                if coords
                else np.zeros((0, ndim), dtype=np.int64)
            )
        elif fmt == "sparse_symmetric_coo":
            meta["coords_arr"] = (
                np.asarray(coords, dtype=np.int64)
                if coords
                else np.zeros((0, ndim), dtype=np.int64)
            )
            exp_coords, gather_idx = _expand_symmetric_coords(
                coords, meta["symmetric_axes"], ndim
            )
            meta["expanded_coords"] = exp_coords
            meta["gather_idx"] = gather_idx

    return out_meta


def _build_ss_args(
    inputs: list[dict[str, Any]],
    args: Sequence[Any],
    steady_state: Any,
    xp: Any = None,
) -> list[Any]:
    ss_args = list(args)
    y_curr_arg = (
        args[1]
        if len(inputs) >= 2 and inputs[1]["name"] in ("y_curr", "endo_curr")
        else None
    )
    for g, inp in enumerate(inputs):
        nm = inp["name"]
        if nm in _SS_ENDO_NAMES:
            if steady_state is not None:
                ss_args[g] = steady_state
            elif y_curr_arg is not None:
                ss_args[g] = y_curr_arg
        elif nm in ("exo", "exo_det"):
            if xp is not None:
                ss_args[g] = xp.zeros_like(args[g])
            else:
                shape = inp["shape"]
                size = math.prod(shape) if shape else 0
                ss_args[g] = np.zeros(size, dtype=float)
    return ss_args


# ---------------------------------------------------------------------------
# Scalar IEEE-754 helpers for `tape_to_python`
# ---------------------------------------------------------------------------


def _ieee_div(a: float, b: float) -> float:
    if b != 0.0:
        return a / b
    if a == 0.0 or math.isnan(a):
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)


def _ieee_pow(a: float, b: float) -> float:
    try:
        r = a**b
    except (ZeroDivisionError, OverflowError, ValueError):
        if a == 0.0 and b < 0.0:
            return math.inf
        return math.nan
    if isinstance(r, complex):
        return math.nan
    return float(r)


def _ieee_exp(a: float) -> float:
    try:
        return math.exp(a)
    except OverflowError:
        return math.inf


def _ieee_log(a: float) -> float:
    if a > 0.0:
        return math.log(a)
    return -math.inf if a == 0.0 else math.nan


def _ieee_sqrt(a: float) -> float:
    return math.sqrt(a) if a >= 0.0 else math.nan


def _eval_pow_deriv_scalar(a: float, b: float, order: int) -> float:
    dxp = 1.0
    for i in range(order):
        dxp *= b - i
    if (
        abs(a) < _POW_DERIV_NEAR_ZERO
        and b > 0.0
        and order > b
        and abs(dxp) < _POW_DERIV_NEAR_ZERO
    ):
        return 0.0
    return dxp * _ieee_pow(a, b - order)


_UNARY_SCALAR_FUNCS: dict[str, Callable[[float], float]] = {
    "log10": math.log10,
    "cbrt": math.cbrt,
    "abs": abs,
    "sign": lambda a: 1.0 if a > 0.0 else (-1.0 if a < 0.0 else 0.0),
    "sin": math.sin,
    "cos": math.cos,
    "tan": math.tan,
    "asin": math.asin,
    "acos": math.acos,
    "atan": math.atan,
    "sinh": math.sinh,
    "cosh": math.cosh,
    "tanh": math.tanh,
    "asinh": math.asinh,
    "acosh": math.acosh,
    "atanh": math.atanh,
    "erf": math.erf,
    "erfc": math.erfc,
}


def _ieee_unary(op: str, a: float) -> float:
    try:
        return _UNARY_SCALAR_FUNCS[op](a)
    except (ValueError, OverflowError, ZeroDivisionError):
        return math.nan


def _ieee_trinary(op: str, a: float, b: float, c: float) -> float:
    try:
        z = (a - b) / c
        if op == "normcdf":
            return 0.5 * math.erfc(-z * _INV_SQRT_2)
        if op == "normpdf":
            return (_INV_SQRT_2PI / c) * math.exp(-0.5 * z * z)
        raise ValueError(f"Unsupported trinary opcode: {op}")
    except (ValueError, OverflowError, ZeroDivisionError):
        return math.nan


def tape_to_python(
    tf: Any,
    *,
    dense: bool = True,
    unpack_single: bool = True,
    steady_state: Any = None,
) -> Callable[..., Any]:
    """
    Compile a `TapeFun` (or its JSON dict) into a flat, zero-loop pure-Python
    scalar callable.
    """
    from . import EvaluatedOutput, TensorFormat

    inputs, outputs, insns, _max_id, has_ss = _compile_instructions(tf)
    n_in = len(inputs)
    out_meta = _prepare_out_meta(outputs, insns)
    const_map: dict[int, float] = {
        insn[0]: insn[2] for insn in insns if insn[1] == "const"
    }

    body_lines: list[str] = []
    append = body_lines.append
    for insn in insns:
        nid, op = insn[0], insn[1]
        if op == "const":
            v = insn[2]
            if math.isnan(v):
                lit = "_nan"
            elif math.isinf(v):
                lit = "_inf" if v > 0 else "-_inf"
            else:
                lit = repr(v)
            append(f"    r{nid} = {lit}")
        elif op == "in":
            append(f"    r{nid} = _float(_a{insn[2]}[{insn[3]}])")
        elif op == "out":
            continue
        elif op == "add":
            append(f"    r{nid} = r{insn[2]} + r{insn[3]}")
        elif op == "sub":
            append(f"    r{nid} = r{insn[2]} - r{insn[3]}")
        elif op == "mul":
            append(f"    r{nid} = r{insn[2]} * r{insn[3]}")
        elif op == "div":
            cv = const_map.get(insn[3])
            if cv is not None and cv != 0.0 and math.isfinite(cv):
                append(f"    r{nid} = r{insn[2]} / {repr(cv)}")
            else:
                append(f"    r{nid} = _div(r{insn[2]}, r{insn[3]})")
        elif op == "pow":
            cv = const_map.get(insn[3])
            if cv == 2.0:
                append(f"    r{nid} = r{insn[2]} * r{insn[2]}")
            elif cv == 0.5:
                append(f"    r{nid} = _sqrt(r{insn[2]})")
            else:
                append(f"    r{nid} = _pow(r{insn[2]}, r{insn[3]})")
        elif op == "neg":
            append(f"    r{nid} = -r{insn[2]}")
        elif op == "exp":
            append(f"    r{nid} = _exp(r{insn[2]})")
        elif op == "log":
            append(f"    r{nid} = _log(r{insn[2]})")
        elif op == "sqrt":
            append(f"    r{nid} = _sqrt(r{insn[2]})")
        elif op == "steady_state":
            append(f"    r{nid} = _ss[{insn[2]}] if _ss is not None else r{insn[2]}")
        elif op == "pow_deriv":
            append(f"    r{nid} = _pow_deriv(r{insn[2]}, r{insn[3]}, {insn[4]})")
        elif op == "max":
            append(f"    r{nid} = r{insn[2]} if r{insn[2]} >= r{insn[3]} else r{insn[3]}")
        elif op == "min":
            append(f"    r{nid} = r{insn[2]} if r{insn[2]} <= r{insn[3]} else r{insn[3]}")
        elif op == "lt":
            append(f"    r{nid} = 1.0 if r{insn[2]} < r{insn[3]} else 0.0")
        elif op == "gt":
            append(f"    r{nid} = 1.0 if r{insn[2]} > r{insn[3]} else 0.0")
        elif op == "le":
            append(f"    r{nid} = 1.0 if r{insn[2]} <= r{insn[3]} else 0.0")
        elif op == "ge":
            append(f"    r{nid} = 1.0 if r{insn[2]} >= r{insn[3]} else 0.0")
        elif op == "eq":
            append(f"    r{nid} = 1.0 if r{insn[2]} == r{insn[3]} else 0.0")
        elif op == "ne":
            append(f"    r{nid} = 1.0 if r{insn[2]} != r{insn[3]} else 0.0")
        elif op in _UNARY_SCALAR_FUNCS:
            append(f"    r{nid} = _unary({op!r}, r{insn[2]})")
        elif op in ("normcdf", "normpdf"):
            append(f"    r{nid} = _trinary({op!r}, r{insn[2]}, r{insn[3]}, r{insn[4]})")
        else:
            raise ValueError(f"Unsupported tape opcode: {op}")

    arg_names = ", ".join(f"_a{g}" for g in range(n_in))
    arg_sig = f"{arg_names}, _ss=None" if arg_names else "_ss=None"

    out_exprs: list[str] = []
    for meta in out_meta:
        if meta["format"] == "dense":
            items = []
            for sids in meta["ordered_ids"]:
                if not sids:
                    items.append("0.0")
                elif len(sids) == 1:
                    items.append(f"r{sids[0]}")
                else:
                    items.append(" + ".join(f"r{s}" for s in sids))
            out_exprs.append("[" + ", ".join(items) + "]")
        else:
            items = [f"r{sid}" for sid in meta["src_ids"]]
            out_exprs.append("[" + ", ".join(items) + "]")

    ss_ids = sorted({insn[2] for insn in insns if insn[1] == "steady_state"})
    src_lines: list[str] = []
    if has_ss:
        src_lines.append(f"def _eval_ss({arg_names}):")
        src_lines.append("    _ss = None")
        src_lines.extend(body_lines)
        ss_dict = "{" + ", ".join(f"{sid}: r{sid}" for sid in ss_ids) + "}"
        src_lines.append(f"    return {ss_dict}")

    src_lines.append(f"def _eval_core({arg_sig}):")
    if not body_lines:
        src_lines.append("    pass")
    else:
        src_lines.extend(body_lines)
    if len(out_exprs) == 1:
        src_lines.append(f"    return {out_exprs[0]}")
    else:
        src_lines.append("    return (" + ", ".join(out_exprs) + ",)")

    ns: dict[str, Any] = {
        "_float": float,
        "_nan": math.nan,
        "_inf": math.inf,
        "_div": _ieee_div,
        "_pow": _ieee_pow,
        "_exp": _ieee_exp,
        "_log": _ieee_log,
        "_sqrt": _ieee_sqrt,
        "_pow_deriv": _eval_pow_deriv_scalar,
        "_unary": _ieee_unary,
        "_trinary": _ieee_trinary,
    }
    exec("\n".join(src_lines), ns)
    eval_core = ns["_eval_core"]
    eval_ss = ns.get("_eval_ss")

    if len(out_meta) == 1 and out_meta[0]["format"] == "dense" and dense:
        meta0 = out_meta[0]
        shape0 = meta0["shape"]
        need_reshape = len(shape0) != 1
        out_name0 = meta0["name"]

        def fn_fast(*args: Any) -> Any:
            if len(args) != n_in:
                raise ValueError(f"Expected {n_in} input argument(s), got {len(args)}")
            ss_map = (
                eval_ss(*_build_ss_args(inputs, args, steady_state))
                if has_ss
                else None
            )
            arr = np.array(eval_core(*args, ss_map), dtype=float)
            if need_reshape:
                arr = arr.reshape(shape0)
            return arr if unpack_single else {out_name0: arr}

        return fn_fast

    fmt_enum = {
        "dense": TensorFormat.dense,
        "sparse_coo": TensorFormat.sparse_coo,
        "sparse_symmetric_coo": TensorFormat.sparse_symmetric_coo,
    }

    def fn(*args: Any) -> Any:
        if len(args) != n_in:
            raise ValueError(f"Expected {n_in} input argument(s), got {len(args)}")
        ss_map = (
            eval_ss(*_build_ss_args(inputs, args, steady_state)) if has_ss else None
        )
        raw = eval_core(*args, ss_map)
        raw_list = (raw,) if len(out_meta) == 1 else raw
        res: dict[str, Any] = {}
        for meta, vals_list in zip(out_meta, raw_list):
            fmt = meta["format"]
            shape = meta["shape"]
            vals = np.array(vals_list, dtype=float)
            if fmt == "dense":
                if dense:
                    res[meta["name"]] = vals.reshape(shape) if shape else vals
                else:
                    res[meta["name"]] = EvaluatedOutput(
                        meta["name"],
                        fmt_enum[fmt],
                        list(shape),
                        [],
                        [],
                        vals,
                    )
            elif not dense:
                res[meta["name"]] = EvaluatedOutput(
                    meta["name"],
                    fmt_enum[fmt],
                    list(shape),
                    meta["symmetric_axes"],
                    meta["coords"],
                    vals,
                )
            else:
                out = np.zeros(shape, dtype=float)
                if len(vals) > 0:
                    if fmt == "sparse_coo":
                        np.add.at(out, tuple(meta["coords_arr"].T), vals)
                    else:
                        np.add.at(
                            out,
                            tuple(meta["expanded_coords"].T),
                            vals[meta["gather_idx"]],
                        )
                res[meta["name"]] = out
        if unpack_single and len(out_meta) == 1:
            return res[out_meta[0]["name"]]
        return res

    return fn


def _build_evaluator(
    tf: Any,
    xp: Any,
    erf_fn: Callable[[Any], Any],
    erfc_fn: Callable[[Any], Any],
    *,
    is_jax: bool,
    dense: bool = True,
    unpack_single: bool = True,
    steady_state: Any = None,
    batch_axis: int | None = None,
) -> Callable[..., Any]:
    if batch_axis not in (None, 0, -1):
        raise ValueError(f"batch_axis must be None, 0, or -1; got {batch_axis!r}")

    inputs, outputs, insns, max_id, has_ss = _compile_instructions(tf)
    out_meta = _prepare_out_meta(outputs, insns)
    in_ndims = [len(inp["shape"]) for inp in inputs]
    in_shapes = [tuple(inp["shape"]) for inp in inputs]

    def _eval_pow_deriv(a: Any, b: Any, order: int) -> Any:
        dxp = 1.0
        for i in range(order):
            dxp = dxp * (b - i)
        near_zero = (xp.abs(a) < 1e-12) & (b > 0) & (order > b) & (xp.abs(dxp) < 1e-12)
        safe_a = xp.where(near_zero, 1.0, a)
        val = dxp * xp.power(safe_a, b - order)
        return xp.where(near_zero, 0.0, val)

    def _run_registers(
        args: tuple[Any, ...],
        ss_reg: list[Any] | None,
        leading_batched: tuple[bool, ...] | None = None,
    ) -> list[Any]:
        reg: list[Any] = [0.0] * (max_id + 1)
        for insn in insns:
            nid = insn[0]
            op = insn[1]
            if op == "const":
                reg[nid] = insn[2]
            elif op == "in":
                g = insn[2]
                if leading_batched is not None and leading_batched[g]:
                    reg[nid] = args[g][..., insn[3]]
                else:
                    reg[nid] = args[g][insn[3]]
            elif op == "out":
                reg[nid] = reg[insn[4]]
            elif op == "steady_state":
                reg[nid] = ss_reg[insn[2]] if ss_reg is not None else reg[insn[2]]
            elif op == "neg":
                reg[nid] = -reg[insn[2]]
            elif op == "exp":
                reg[nid] = xp.exp(reg[insn[2]])
            elif op == "log":
                reg[nid] = xp.log(reg[insn[2]])
            elif op == "log10":
                reg[nid] = xp.log10(reg[insn[2]])
            elif op == "sqrt":
                reg[nid] = xp.sqrt(reg[insn[2]])
            elif op == "cbrt":
                reg[nid] = xp.cbrt(reg[insn[2]])
            elif op == "abs":
                reg[nid] = xp.abs(reg[insn[2]])
            elif op == "sign":
                reg[nid] = xp.sign(reg[insn[2]])
            elif op == "sin":
                reg[nid] = xp.sin(reg[insn[2]])
            elif op == "cos":
                reg[nid] = xp.cos(reg[insn[2]])
            elif op == "tan":
                reg[nid] = xp.tan(reg[insn[2]])
            elif op == "asin":
                reg[nid] = xp.arcsin(reg[insn[2]])
            elif op == "acos":
                reg[nid] = xp.arccos(reg[insn[2]])
            elif op == "atan":
                reg[nid] = xp.arctan(reg[insn[2]])
            elif op == "sinh":
                reg[nid] = xp.sinh(reg[insn[2]])
            elif op == "cosh":
                reg[nid] = xp.cosh(reg[insn[2]])
            elif op == "tanh":
                reg[nid] = xp.tanh(reg[insn[2]])
            elif op == "asinh":
                reg[nid] = xp.arcsinh(reg[insn[2]])
            elif op == "acosh":
                reg[nid] = xp.arccosh(reg[insn[2]])
            elif op == "atanh":
                reg[nid] = xp.arctanh(reg[insn[2]])
            elif op == "erf":
                reg[nid] = erf_fn(reg[insn[2]])
            elif op == "erfc":
                reg[nid] = erfc_fn(reg[insn[2]])
            elif op == "add":
                reg[nid] = reg[insn[2]] + reg[insn[3]]
            elif op == "sub":
                reg[nid] = reg[insn[2]] - reg[insn[3]]
            elif op == "mul":
                reg[nid] = reg[insn[2]] * reg[insn[3]]
            elif op == "div":
                reg[nid] = reg[insn[2]] / reg[insn[3]]
            elif op == "pow":
                reg[nid] = xp.power(reg[insn[2]], reg[insn[3]])
            elif op == "pow_deriv":
                reg[nid] = _eval_pow_deriv(reg[insn[2]], reg[insn[3]], insn[4])
            elif op == "max":
                reg[nid] = xp.maximum(reg[insn[2]], reg[insn[3]])
            elif op == "min":
                reg[nid] = xp.minimum(reg[insn[2]], reg[insn[3]])
            elif op == "lt":
                reg[nid] = xp.where(reg[insn[2]] < reg[insn[3]], 1.0, 0.0)
            elif op == "gt":
                reg[nid] = xp.where(reg[insn[2]] > reg[insn[3]], 1.0, 0.0)
            elif op == "le":
                reg[nid] = xp.where(reg[insn[2]] <= reg[insn[3]], 1.0, 0.0)
            elif op == "ge":
                reg[nid] = xp.where(reg[insn[2]] >= reg[insn[3]], 1.0, 0.0)
            elif op == "eq":
                reg[nid] = xp.where(reg[insn[2]] == reg[insn[3]], 1.0, 0.0)
            elif op == "ne":
                reg[nid] = xp.where(reg[insn[2]] != reg[insn[3]], 1.0, 0.0)
            elif op == "normcdf":
                z = (reg[insn[2]] - reg[insn[3]]) / reg[insn[4]]
                reg[nid] = 0.5 * erfc_fn(-z * _INV_SQRT_2)
            elif op == "normpdf":
                z = (reg[insn[2]] - reg[insn[3]]) / reg[insn[4]]
                reg[nid] = (_INV_SQRT_2PI / reg[insn[4]]) * xp.exp(-0.5 * z * z)
            else:
                raise ValueError(f"Unsupported tape opcode: {op}")
        return reg

    def _detect_batch(
        arrs: tuple[Any, ...],
    ) -> tuple[tuple[int, ...], bool, tuple[bool, ...] | None]:
        if is_jax:
            return (), False, None
        batch_shape: tuple[int, ...] = ()
        is_trailing = batch_axis == -1
        batched_flags: list[bool] = []
        for g, arr in enumerate(arrs):
            nd = in_ndims[g]
            if arr.ndim > nd:
                if is_trailing:
                    if arr.shape[:nd] != in_shapes[g]:
                        raise ValueError(
                            f"Input {inputs[g]['name']!r}: expected leading shape "
                            f"{in_shapes[g]} for batch_axis=-1, got {arr.shape}"
                        )
                    bs = arr.shape[nd:]
                else:
                    if arr.shape[-nd:] != in_shapes[g]:
                        raise ValueError(
                            f"Input {inputs[g]['name']!r}: expected trailing shape "
                            f"{in_shapes[g]}, got {arr.shape}"
                        )
                    bs = arr.shape[:-nd]
                if batch_shape and bs != batch_shape:
                    raise ValueError(
                        f"Inconsistent batch shapes {batch_shape} vs {bs} "
                        f"on input {inputs[g]['name']!r}"
                    )
                batch_shape = bs
                batched_flags.append(True)
            else:
                batched_flags.append(False)
        if not batch_shape:
            return (), False, None
        return batch_shape, is_trailing, (None if is_trailing else tuple(batched_flags))

    ss_override = (
        xp.asarray(steady_state, dtype=xp.float64) if steady_state is not None else None
    )

    def evaluate_fn(*args: Any) -> Any:
        if len(args) != len(inputs):
            raise ValueError(
                f"Expected {len(inputs)} input argument(s), got {len(args)}"
            )
        arrs = args if is_jax else tuple(np.asarray(a, dtype=float) for a in args)
        batch_shape, is_trailing, leading_flags = _detect_batch(arrs)

        ss_reg = None
        if has_ss:
            ss_args = tuple(_build_ss_args(inputs, arrs, ss_override, xp=xp))
            ss_flags = (
                None
                if leading_flags is None
                else tuple(a.ndim > in_ndims[g] for g, a in enumerate(ss_args))
            )
            ss_reg = _run_registers(ss_args, None, ss_flags)

        reg = _run_registers(arrs, ss_reg, leading_flags)
        results: dict[str, Any] = {}

        if not batch_shape:
            for meta in out_meta:
                fmt = meta["format"]
                shape = meta["shape"]
                if fmt == "dense":
                    vals = []
                    for sids in meta["ordered_ids"]:
                        if not sids:
                            vals.append(xp.asarray(0.0, dtype=xp.float64))
                        elif len(sids) == 1:
                            vals.append(xp.asarray(reg[sids[0]], dtype=xp.float64))
                        else:
                            acc = xp.asarray(reg[sids[0]], dtype=xp.float64)
                            for s in sids[1:]:
                                acc = acc + xp.asarray(reg[s], dtype=xp.float64)
                            vals.append(acc)
                    arr = (
                        xp.stack(vals).reshape(shape)
                        if vals
                        else xp.zeros(shape, dtype=xp.float64)
                    )
                    results[meta["name"]] = arr
                elif not dense:
                    src_ids = meta["src_ids"]
                    vals = (
                        xp.stack(
                            [xp.asarray(reg[sid], dtype=xp.float64) for sid in src_ids]
                        )
                        if src_ids
                        else xp.zeros((0,), dtype=xp.float64)
                    )
                    results[meta["name"]] = (meta["coords_arr"], vals)
                else:
                    src_ids = meta["src_ids"]
                    vals = (
                        xp.stack(
                            [xp.asarray(reg[sid], dtype=xp.float64) for sid in src_ids]
                        )
                        if src_ids
                        else xp.zeros((0,), dtype=xp.float64)
                    )
                    out_arr = xp.zeros(shape, dtype=xp.float64)
                    if src_ids:
                        if fmt == "sparse_coo":
                            idx = tuple(meta["coords_arr"].T)
                            if is_jax:
                                out_arr = out_arr.at[idx].add(vals)
                            else:
                                np.add.at(out_arr, idx, vals)
                        else:
                            idx = tuple(meta["expanded_coords"].T)
                            gvals = vals[meta["gather_idx"]]
                            if is_jax:
                                out_arr = out_arr.at[idx].add(gvals)
                            else:
                                np.add.at(out_arr, idx, gvals)
                    results[meta["name"]] = out_arr
        else:
            for meta in out_meta:
                fmt = meta["format"]
                shape = meta["shape"]
                full_shape = (
                    shape + batch_shape if is_trailing else batch_shape + shape
                )
                if not dense and fmt != "dense":
                    if meta["src_ids"]:
                        bvals = [
                            np.broadcast_to(reg[sid], batch_shape)
                            for sid in meta["src_ids"]
                        ]
                        vals = np.stack(bvals, axis=0 if is_trailing else -1)
                    else:
                        vals = np.zeros(
                            (0,) + batch_shape if is_trailing else batch_shape + (0,),
                            dtype=float,
                        )
                    results[meta["name"]] = (meta["coords_arr"], vals)
                    continue
                out_arr = np.zeros(full_shape, dtype=float)
                if fmt == "sparse_symmetric_coo":
                    src_ids = meta["src_ids"]
                    for ec, gi in zip(meta["expanded_coords"], meta["gather_idx"]):
                        key = (
                            (tuple(ec) + (...,))
                            if is_trailing
                            else ((...,) + tuple(ec))
                        )
                        out_arr[key] += reg[src_ids[gi]]
                else:
                    for c, sid in zip(meta["coords"], meta["src_ids"]):
                        key = (
                            (tuple(c) + (...,))
                            if is_trailing
                            else ((...,) + tuple(c))
                        )
                        out_arr[key] += reg[sid]
                results[meta["name"]] = out_arr

        if unpack_single and len(out_meta) == 1:
            return results[out_meta[0]["name"]]
        return results

    return evaluate_fn


def tape_to_numpy(
    tf: Any,
    *,
    dense: bool = True,
    unpack_single: bool = True,
    steady_state: Any = None,
    batch_axis: int | None = None,
) -> Callable[..., Any]:
    """
    Construct a vectorized NumPy callable from a `TapeFun` (or its JSON dict).
    """
    erf_fn = _scipy_special.erf if _scipy_special is not None else _VEC_ERF
    erfc_fn = _scipy_special.erfc if _scipy_special is not None else _VEC_ERFC
    return _build_evaluator(
        tf,
        np,
        erf_fn,
        erfc_fn,
        is_jax=False,
        dense=dense,
        unpack_single=unpack_single,
        steady_state=steady_state,
        batch_axis=batch_axis,
    )


def tape_to_jax(
    tf: Any,
    *,
    dense: bool = True,
    unpack_single: bool = True,
    steady_state: Any = None,
) -> Callable[..., Any]:
    """
    Construct a JAX-traceable callable from a `TapeFun` (or its JSON dict).
    """
    import jax.numpy as jnp
    from jax.scipy import special as jsp

    return _build_evaluator(
        tf,
        jnp,
        jsp.erf,
        jsp.erfc,
        is_jax=True,
        dense=dense,
        unpack_single=unpack_single,
        steady_state=steady_state,
    )
