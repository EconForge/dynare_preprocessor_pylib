/*
 * Copyright © 2026 Dynare Team
 *
 * This file is part of Dynare.
 *
 * Dynare is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Dynare is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Dynare.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "Tape.hh"

#include <algorithm>
#include <bit>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numbers>
#include <numeric>
#include <sstream>
#include <stdexcept>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wold-style-cast"
#include <boost/json/src.hpp>
#pragma GCC diagnostic pop

namespace json = boost::json;

namespace tape
{

namespace
{

constexpr double kPowerDerivNearZero {1e-12};

constexpr std::pair<TensorFormat, std::string_view> kFormatNames[] = {
    {TensorFormat::dense, "dense"},
    {TensorFormat::sparse_coo, "sparse_coo"},
    {TensorFormat::sparse_symmetric_coo, "sparse_symmetric_coo"},
};

constexpr std::pair<Opcode, std::string_view> kOpcodeNames[] = {
    {Opcode::const_, "const"},
    {Opcode::in, "in"},
    {Opcode::out, "out"},
    {Opcode::steady_state, "steady_state"},
    {Opcode::neg, "neg"},
    {Opcode::exp, "exp"},
    {Opcode::log, "log"},
    {Opcode::log10, "log10"},
    {Opcode::sqrt, "sqrt"},
    {Opcode::cbrt, "cbrt"},
    {Opcode::abs, "abs"},
    {Opcode::sign, "sign"},
    {Opcode::sin, "sin"},
    {Opcode::cos, "cos"},
    {Opcode::tan, "tan"},
    {Opcode::asin, "asin"},
    {Opcode::acos, "acos"},
    {Opcode::atan, "atan"},
    {Opcode::sinh, "sinh"},
    {Opcode::cosh, "cosh"},
    {Opcode::tanh, "tanh"},
    {Opcode::asinh, "asinh"},
    {Opcode::acosh, "acosh"},
    {Opcode::atanh, "atanh"},
    {Opcode::erf, "erf"},
    {Opcode::erfc, "erfc"},
    {Opcode::add, "add"},
    {Opcode::sub, "sub"},
    {Opcode::mul, "mul"},
    {Opcode::div, "div"},
    {Opcode::pow, "pow"},
    {Opcode::pow_deriv, "pow_deriv"},
    {Opcode::max, "max"},
    {Opcode::min, "min"},
    {Opcode::lt, "lt"},
    {Opcode::gt, "gt"},
    {Opcode::le, "le"},
    {Opcode::ge, "ge"},
    {Opcode::eq, "eq"},
    {Opcode::ne, "ne"},
    {Opcode::normcdf, "normcdf"},
    {Opcode::normpdf, "normpdf"},
};

int
product_of_shape(const std::vector<int>& shape)
{
  if (shape.empty())
    return 0;
  int prod = 1;
  for (int d : shape)
    prod *= d;
  return prod;
}

size_t
ravel_multi_index(const std::vector<int>& coords, const std::vector<int>& shape)
{
  if (coords.size() != shape.size())
    throw std::invalid_argument("TapeFun: coordinate dimension mismatch with output shape");
  size_t flat = 0;
  for (size_t d = 0; d < shape.size(); d++)
    {
      if (coords[d] < 0 || coords[d] >= shape[d])
        throw std::out_of_range("TapeFun: output coordinate out of bounds");
      flat = flat * static_cast<size_t>(shape[d]) + static_cast<size_t>(coords[d]);
    }
  return flat;
}

std::string
format_double(double v)
{
  if (v == 0.0)
    return "0.0";
  std::ostringstream oss;
  oss << std::setprecision(17) << v;
  std::string s = oss.str();
  if (s.find('.') == std::string::npos && s.find('e') == std::string::npos
      && s.find('E') == std::string::npos && std::isfinite(v))
    s += ".0";
  return s;
}

std::string
format_json_double(double v)
{
  if (std::isnan(v))
    return "\"NaN\"";
  if (std::isinf(v))
    return (v > 0.0) ? "\"Infinity\"" : "\"-Infinity\"";
  return format_double(v);
}

double
canonicalize_double(double v)
{
  if (v == 0.0)
    return 0.0;
  if (std::isnan(v))
    return std::numeric_limits<double>::quiet_NaN();
  return v;
}

bool
is_commutative_op(Opcode op)
{
  return op == Opcode::add || op == Opcode::mul || op == Opcode::max || op == Opcode::min
         || op == Opcode::eq || op == Opcode::ne;
}

bool
is_steady_state_endo_group(std::string_view nm)
{
  return nm == "y_future" || nm == "y_curr" || nm == "y_past" || nm == "y"
         || nm == "endo_future" || nm == "endo_curr" || nm == "endo_past" || nm == "endo";
}

std::string
escape_json_string(std::string_view s)
{
  return json::serialize(json::value(s));
}

int
json_to_int(const json::value& v)
{
  if (v.is_int64())
    return static_cast<int>(v.as_int64());
  if (v.is_uint64())
    return static_cast<int>(v.as_uint64());
  throw std::invalid_argument("TapeFun::from_json: expected integer");
}

double
json_to_double(const json::value& v)
{
  if (v.is_double())
    return v.as_double();
  if (v.is_int64())
    return static_cast<double>(v.as_int64());
  if (v.is_uint64())
    return static_cast<double>(v.as_uint64());
  if (v.is_null())
    return std::numeric_limits<double>::quiet_NaN();
  if (v.is_string())
    {
      const std::string_view s = v.as_string();
      if (s == "NaN" || s == "nan")
        return std::numeric_limits<double>::quiet_NaN();
      if (s == "Infinity" || s == "+Infinity" || s == "inf" || s == "+inf")
        return std::numeric_limits<double>::infinity();
      if (s == "-Infinity" || s == "-inf")
        return -std::numeric_limits<double>::infinity();
    }
  throw std::invalid_argument("TapeFun::from_json: expected number");
}

} // namespace

std::string_view
to_string(TensorFormat fmt)
{
  for (const auto& [k, name] : kFormatNames)
    if (k == fmt)
      return name;
  throw std::invalid_argument("TapeFun: unknown TensorFormat");
}

TensorFormat
tensor_format_from_string(std::string_view s)
{
  for (const auto& [k, name] : kFormatNames)
    if (name == s)
      return k;
  throw std::invalid_argument("TapeFun: unknown tensor format '" + std::string(s) + "'");
}

std::string_view
to_string(Opcode op)
{
  for (const auto& [k, name] : kOpcodeNames)
    if (k == op)
      return name;
  throw std::invalid_argument("TapeFun: unknown Opcode");
}

Opcode
opcode_from_string(std::string_view s)
{
  for (const auto& [k, name] : kOpcodeNames)
    if (name == s)
      return k;
  if (s == "const_")
    return Opcode::const_;
  if (s == "+")
    return Opcode::add;
  if (s == "-")
    return Opcode::sub;
  if (s == "*")
    return Opcode::mul;
  if (s == "/")
    return Opcode::div;
  if (s == "^" || s == "**")
    return Opcode::pow;
  if (s == "<")
    return Opcode::lt;
  if (s == ">")
    return Opcode::gt;
  if (s == "<=")
    return Opcode::le;
  if (s == ">=")
    return Opcode::ge;
  if (s == "==")
    return Opcode::eq;
  if (s == "!=")
    return Opcode::ne;
  throw std::invalid_argument("TapeFun: unknown opcode '" + std::string(s) + "'");
}

int
opcode_arity(Opcode op)
{
  switch (op)
    {
    case Opcode::const_:
    case Opcode::in:
      return 0;
    case Opcode::out:
    case Opcode::steady_state:
    case Opcode::neg:
    case Opcode::exp:
    case Opcode::log:
    case Opcode::log10:
    case Opcode::sqrt:
    case Opcode::cbrt:
    case Opcode::abs:
    case Opcode::sign:
    case Opcode::sin:
    case Opcode::cos:
    case Opcode::tan:
    case Opcode::asin:
    case Opcode::acos:
    case Opcode::atan:
    case Opcode::sinh:
    case Opcode::cosh:
    case Opcode::tanh:
    case Opcode::asinh:
    case Opcode::acosh:
    case Opcode::atanh:
    case Opcode::erf:
    case Opcode::erfc:
      return 1;
    case Opcode::add:
    case Opcode::sub:
    case Opcode::mul:
    case Opcode::div:
    case Opcode::pow:
    case Opcode::pow_deriv:
    case Opcode::max:
    case Opcode::min:
    case Opcode::lt:
    case Opcode::gt:
    case Opcode::le:
    case Opcode::ge:
    case Opcode::eq:
    case Opcode::ne:
      return 2;
    case Opcode::normcdf:
    case Opcode::normpdf:
      return 3;
    }
  __builtin_unreachable();
}

double
eval_unary_op(Opcode op, double a)
{
  switch (op)
    {
    case Opcode::neg:
      return -a;
    case Opcode::exp:
      return std::exp(a);
    case Opcode::log:
      return std::log(a);
    case Opcode::log10:
      return std::log10(a);
    case Opcode::sqrt:
      return std::sqrt(a);
    case Opcode::cbrt:
      return std::cbrt(a);
    case Opcode::abs:
      return std::abs(a);
    case Opcode::sign:
      return (a > 0.0) ? 1.0 : ((a < 0.0) ? -1.0 : 0.0);
    case Opcode::sin:
      return std::sin(a);
    case Opcode::cos:
      return std::cos(a);
    case Opcode::tan:
      return std::tan(a);
    case Opcode::asin:
      return std::asin(a);
    case Opcode::acos:
      return std::acos(a);
    case Opcode::atan:
      return std::atan(a);
    case Opcode::sinh:
      return std::sinh(a);
    case Opcode::cosh:
      return std::cosh(a);
    case Opcode::tanh:
      return std::tanh(a);
    case Opcode::asinh:
      return std::asinh(a);
    case Opcode::acosh:
      return std::acosh(a);
    case Opcode::atanh:
      return std::atanh(a);
    case Opcode::erf:
      return std::erf(a);
    case Opcode::erfc:
      return std::erfc(a);
    default:
      throw std::invalid_argument("eval_unary_op: invalid unary opcode");
    }
}

double
eval_binary_op(Opcode op, double a, double b, int deriv_order)
{
  switch (op)
    {
    case Opcode::add:
      return a + b;
    case Opcode::sub:
      return a - b;
    case Opcode::mul:
      return a * b;
    case Opcode::div:
      return a / b;
    case Opcode::pow:
      return std::pow(a, b);
    case Opcode::pow_deriv:
      {
        if ( std::abs(a) < kPowerDerivNearZero && b > 0.0 && deriv_order > b
             && std::abs(b - std::nearbyint(b)) < kPowerDerivNearZero )
          return 0.0;
        double dxp = 1.0;
        for (int i = 0; i < deriv_order; i++)
          dxp *= (b - i);
        return dxp * std::pow(a, b - deriv_order);
      }
    case Opcode::max:
      return std::max(a, b);
    case Opcode::min:
      return std::min(a, b);
    case Opcode::lt:
      return static_cast<double>(a < b);
    case Opcode::gt:
      return static_cast<double>(a > b);
    case Opcode::le:
      return static_cast<double>(a <= b);
    case Opcode::ge:
      return static_cast<double>(a >= b);
    case Opcode::eq:
      return static_cast<double>(a == b);
    case Opcode::ne:
      return static_cast<double>(a != b);
    default:
      throw std::invalid_argument("eval_binary_op: invalid binary opcode");
    }
}

double
eval_trinary_op(Opcode op, double a, double b, double c)
{
  const double z = (a - b) / c;
  switch (op)
    {
    case Opcode::normcdf:
      return 0.5 * std::erfc(-z / std::numbers::sqrt2);
    case Opcode::normpdf:
      return 1.0 / (c * std::sqrt(2.0 * std::numbers::pi)) * std::exp(-0.5 * z * z);
    default:
      throw std::invalid_argument("eval_trinary_op: invalid trinary opcode");
    }
}

int
InputSpec::flat_size() const
{
  return product_of_shape(shape);
}

int
OutputSpec::flat_size() const
{
  return product_of_shape(shape);
}

std::vector<double>
EvaluatedOutput::to_dense() const
{
  const int total = product_of_shape(shape);
  if (format == TensorFormat::dense)
    {
      if (coords.empty() && static_cast<int>(values.size()) == total)
        return values;
      std::vector<double> dense(static_cast<size_t>(total), 0.0);
      for (size_t k = 0; k < values.size(); k++)
        dense[ravel_multi_index(coords[k], shape)] += values[k];
      return dense;
    }

  std::vector<double> dense(static_cast<size_t>(total), 0.0);
  if (format == TensorFormat::sparse_coo)
    {
      for (size_t k = 0; k < values.size(); k++)
        dense[ravel_multi_index(coords[k], shape)] += values[k];
      return dense;
    }

  // sparse_symmetric_coo: expand all unique permutations along symmetric_axes
  std::vector<int> sym_axes = symmetric_axes;
  if (sym_axes.empty() && shape.size() > 1)
    {
      sym_axes.resize(shape.size() - 1);
      std::iota(sym_axes.begin(), sym_axes.end(), 1);
    }

  for (size_t k = 0; k < values.size(); k++)
    {
      std::vector<int> c = coords[k];
      std::vector<int> sym_vals(sym_axes.size());
      for (size_t i = 0; i < sym_axes.size(); i++)
        sym_vals[i] = c[sym_axes[i]];
      std::ranges::sort(sym_vals);
      do
        {
          for (size_t i = 0; i < sym_axes.size(); i++)
            c[sym_axes[i]] = sym_vals[i];
          dense[ravel_multi_index(c, shape)] += values[k];
        }
      while (std::ranges::next_permutation(sym_vals).found);
    }
  return dense;
}

TapeFun::TapeFun(std::vector<InputSpec> inputs_arg, std::vector<OutputSpec> outputs_arg,
                 std::vector<Node> nodes_arg) :
    inputs {std::move(inputs_arg)},
    outputs {std::move(outputs_arg)},
    nodes_ {std::move(nodes_arg)},
    next_id_ {0},
    memos_dirty_ {true}
{
  next_id_ = max_id() + 1;
}

void
TapeFun::ensure_memos()
{
  if (!memos_dirty_)
    return;
  const_memo_.clear();
  const_vals_.clear();
  input_memo_.clear();
  op_memo_.clear();
  int max_seen = -1;
  for (const auto& n : nodes_)
    {
      if (n.id > max_seen)
        max_seen = n.id;
      if (n.op == Opcode::const_)
        {
          const double canonical = canonicalize_double(n.value);
          const_memo_.try_emplace(std::bit_cast<uint64_t>(canonical), n.id);
          const_vals_.try_emplace(n.id, canonical);
        }
      else if (n.op == Opcode::in)
        input_memo_.try_emplace({n.group, n.a}, n.id);
      else if (n.op != Opcode::out)
        {
          int a = n.a;
          int b = n.b;
          if (is_commutative_op(n.op) && a > b)
            std::swap(a, b);
          op_memo_.try_emplace({n.op, a, b, n.c}, n.id);
        }
    }
  if (max_seen + 1 > next_id_)
    next_id_ = max_seen + 1;
  memos_dirty_ = false;
}

int
TapeFun::add_input(InputSpec spec)
{
  const int g = static_cast<int>(inputs.size());
  inputs.push_back(std::move(spec));
  return g;
}

int
TapeFun::add_output(OutputSpec spec)
{
  const int g = static_cast<int>(outputs.size());
  outputs.push_back(std::move(spec));
  return g;
}

int
TapeFun::emit_const(double v)
{
  ensure_memos();
  const double canonical = canonicalize_double(v);
  const uint64_t bits = std::bit_cast<uint64_t>(canonical);
  if (auto it = const_memo_.find(bits); it != const_memo_.end())
    return it->second;
  const int id = next_id_++;
  Node n;
  n.id = id;
  n.op = Opcode::const_;
  n.value = canonical;
  nodes_.push_back(std::move(n));
  const_memo_[bits] = id;
  const_vals_[id] = canonical;
  return id;
}

int
TapeFun::emit_in(int group, int index, std::string label)
{
  ensure_memos();
  const std::pair<int, int> key {group, index};
  if (auto it = input_memo_.find(key); it != input_memo_.end())
    return it->second;
  const int id = next_id_++;
  Node n;
  n.id = id;
  n.op = Opcode::in;
  n.group = group;
  n.a = index;
  n.label = std::move(label);
  nodes_.push_back(std::move(n));
  input_memo_[key] = id;
  return id;
}

int
TapeFun::emit_op(Opcode op, int a, int b, int c)
{
  ensure_memos();
  const int arity = opcode_arity(op);
  auto it_a = const_vals_.find(a);
  if (arity == 1)
    {
      if (it_a != const_vals_.end())
        {
          if (op == Opcode::steady_state)
            return a;
          return emit_const(eval_unary_op(op, it_a->second));
        }
      const auto key = std::make_tuple(op, a, -1, -1);
      if (auto it = op_memo_.find(key); it != op_memo_.end())
        return it->second;
      const int id = next_id_++;
      Node n;
      n.id = id;
      n.op = op;
      n.a = a;
      nodes_.push_back(std::move(n));
      op_memo_[key] = id;
      return id;
    }
  if (arity == 2)
    {
      auto it_b = const_vals_.find(b);
      if (it_a != const_vals_.end() && it_b != const_vals_.end())
        return emit_const(eval_binary_op(op, it_a->second, it_b->second, c));
      if (is_commutative_op(op) && a > b)
        std::swap(a, b);
      const int c_slot = (op == Opcode::pow_deriv) ? c : -1;
      const auto key = std::make_tuple(op, a, b, c_slot);
      if (auto it = op_memo_.find(key); it != op_memo_.end())
        return it->second;
      const int id = next_id_++;
      Node n;
      n.id = id;
      n.op = op;
      n.a = a;
      n.b = b;
      n.c = c_slot;
      nodes_.push_back(std::move(n));
      op_memo_[key] = id;
      return id;
    }
  auto it_b = const_vals_.find(b);
  auto it_c = const_vals_.find(c);
  if (it_a != const_vals_.end() && it_b != const_vals_.end() && it_c != const_vals_.end())
    return emit_const(eval_trinary_op(op, it_a->second, it_b->second, it_c->second));

  const auto key = std::make_tuple(op, a, b, c);
  if (auto it = op_memo_.find(key); it != op_memo_.end())
    return it->second;
  const int id = next_id_++;
  Node n;
  n.id = id;
  n.op = op;
  n.a = a;
  n.b = b;
  n.c = c;
  nodes_.push_back(std::move(n));
  op_memo_[key] = id;
  return id;
}

int
TapeFun::emit_out(int group, std::vector<int> coords, int src_id, std::string label)
{
  const int id = next_id_++;
  Node n;
  n.id = id;
  n.op = Opcode::out;
  n.group = group;
  n.a = src_id;
  n.coords = std::move(coords);
  n.label = std::move(label);
  nodes_.push_back(std::move(n));
  return id;
}

int
TapeFun::max_id() const noexcept
{
  int m = -1;
  for (const auto& n : nodes_)
    if (n.id > m)
      m = n.id;
  return m;
}

/*
 * Native C++ Evaluation
 */

std::vector<double>
TapeFun::run_registers(std::span<const std::span<const double>> args,
                       const std::vector<double>* ss_registers) const
{
  const int m = max_id();
  std::vector<double> reg(static_cast<size_t>(m + 1), 0.0);

  for (const auto& n : nodes_)
    {
      switch (n.op)
        {
        case Opcode::const_:
          reg[n.id] = n.value;
          break;
        case Opcode::in:
          reg[n.id] = args[n.group][n.a];
          break;
        case Opcode::out:
          reg[n.id] = reg[n.a];
          break;
        case Opcode::steady_state:
          reg[n.id] = ss_registers ? (*ss_registers)[n.a] : reg[n.a];
          break;
        default:
          {
            const int arity = opcode_arity(n.op);
            if (arity == 1)
              reg[n.id] = eval_unary_op(n.op, reg[n.a]);
            else if (arity == 2)
              reg[n.id] = eval_binary_op(n.op, reg[n.a], reg[n.b], n.c);
            else if (arity == 3)
              reg[n.id] = eval_trinary_op(n.op, reg[n.a], reg[n.b], reg[n.c]);
            break;
          }
        }
    }
  return reg;
}

std::vector<EvaluatedOutput>
TapeFun::evaluate(std::span<const std::span<const double>> args,
                  std::span<const double> steady_state) const
{
  if (args.size() != inputs.size())
    throw std::invalid_argument("TapeFun::evaluate: expected " + std::to_string(inputs.size())
                                + " input groups, got " + std::to_string(args.size()));
  for (size_t g = 0; g < inputs.size(); g++)
    {
      const int expected = inputs[g].flat_size();
      if (static_cast<int>(args[g].size()) != expected)
        throw std::invalid_argument("TapeFun::evaluate: input group '" + inputs[g].name
                                    + "' expected size " + std::to_string(expected) + ", got "
                                    + std::to_string(args[g].size()));
    }

  bool has_ss_node = false;
  for (const auto& n : nodes_)
    if (n.op == Opcode::steady_state)
      {
        has_ss_node = true;
        break;
      }

  std::vector<double> ss_regs;
  const std::vector<double>* ss_ptr = nullptr;
  if (has_ss_node)
    {
      std::vector<std::vector<double>> zero_bufs(inputs.size());
      std::vector<std::span<const double>> ss_args(inputs.size());
      for (size_t g = 0; g < inputs.size(); g++)
        {
          const std::string& nm = inputs[g].name;
          if (is_steady_state_endo_group(nm))
            {
              if (!steady_state.empty())
                ss_args[g] = steady_state;
              else if (inputs.size() >= 2
                       && (inputs[1].name == "y_curr" || inputs[1].name == "endo_curr"))
                ss_args[g] = args[1];
              else
                ss_args[g] = args[g];
            }
          else if (nm == "exo" || nm == "exo_det")
            {
              zero_bufs[g].assign(static_cast<size_t>(inputs[g].flat_size()), 0.0);
              ss_args[g] = zero_bufs[g];
            }
          else
            ss_args[g] = args[g];
        }
      ss_regs = run_registers(ss_args, nullptr);
      ss_ptr = &ss_regs;
    }

  const std::vector<double> reg = run_registers(args, ss_ptr);

  std::vector<EvaluatedOutput> result(outputs.size());
  for (size_t o = 0; o < outputs.size(); o++)
    {
      result[o].name = outputs[o].name;
      result[o].format = outputs[o].format;
      result[o].shape = outputs[o].shape;
      result[o].symmetric_axes = outputs[o].symmetric_axes;
      if (outputs[o].format == TensorFormat::dense)
        result[o].values.assign(static_cast<size_t>(outputs[o].flat_size()), 0.0);
    }

  for (const auto& n : nodes_)
    {
      if (n.op != Opcode::out)
        continue;
      auto& out = result.at(static_cast<size_t>(n.group));
      const double val = reg[n.a];
      if (out.format == TensorFormat::dense)
        out.values[ravel_multi_index(n.coords, out.shape)] += val;
      else
        {
          out.coords.push_back(n.coords);
          out.values.push_back(val);
        }
    }

  return result;
}

/*
 * Tape Optimizations
 */

void
TapeFun::eliminate_dead_code()
{
  const int m = max_id();
  if (m < 0)
    return;

  std::vector<uint8_t> live(static_cast<size_t>(m + 1), 0);
  for (const auto& n : nodes_)
    if (n.op == Opcode::out)
      live[n.id] = 1;

  for (auto it = nodes_.rbegin(); it != nodes_.rend(); ++it)
    {
      if (!live[it->id])
        continue;
      const int arity = opcode_arity(it->op);
      if (arity >= 1 && it->a >= 0)
        live[it->a] = 1;
      if (arity >= 2 && it->b >= 0)
        live[it->b] = 1;
      if (arity >= 3 && it->c >= 0)
        live[it->c] = 1;
    }

  std::erase_if(nodes_, [&](const Node& n) { return !live[n.id]; });
  next_id_ = max_id() + 1;
  memos_dirty_ = true;
}

void
TapeFun::fold_constants(const std::map<int, std::vector<double>>& const_inputs)
{
  for (const auto& [g, vec] : const_inputs)
    {
      if (g < 0 || g >= static_cast<int>(inputs.size()))
        throw std::out_of_range("TapeFun::fold_constants: invalid input group index");
      if (static_cast<int>(vec.size()) != inputs[g].flat_size())
        throw std::invalid_argument("TapeFun::fold_constants: input vector size mismatch");
    }

  const int m = max_id();
  if (m < 0)
    return;

  std::vector<uint8_t> is_const(static_cast<size_t>(m + 1), 0);
  std::vector<double> const_val(static_cast<size_t>(m + 1), 0.0);
  std::vector<int> alias(static_cast<size_t>(m + 1), -1);
  for (int i = 0; i <= m; i++)
    alias[i] = i;
  std::unordered_map<uint64_t, int> const_canon;
  std::map<std::tuple<Opcode, int, int, int>, int> op_canon;

  auto register_const = [&](Node& n, double v) {
    const double canonical = canonicalize_double(v);
    n.op = Opcode::const_;
    n.value = canonical;
    n.group = 0;
    n.a = n.b = n.c = -1;
    n.label.clear();
    is_const[n.id] = 1;
    const_val[n.id] = canonical;
    const uint64_t bits = std::bit_cast<uint64_t>(canonical);
    if (auto it = const_canon.find(bits); it != const_canon.end())
      alias[n.id] = it->second;
    else
      const_canon[bits] = n.id;
  };

  auto register_op = [&](Node& n) {
    if (is_commutative_op(n.op) && n.a > n.b)
      std::swap(n.a, n.b);
    const int c_slot = (n.op == Opcode::pow_deriv || opcode_arity(n.op) == 3) ? n.c : -1;
    const auto key = std::make_tuple(n.op, n.a, n.b, c_slot);
    if (auto it = op_canon.find(key); it != op_canon.end())
      alias[n.id] = it->second;
    else
      op_canon[key] = n.id;
  };

  for (auto& n : nodes_)
    {
      const int arity = opcode_arity(n.op);
      if (arity >= 1 && n.a >= 0)
        n.a = alias[n.a];
      if (arity >= 2 && n.b >= 0)
        n.b = alias[n.b];
      if (arity >= 3 && n.c >= 0)
        n.c = alias[n.c];

      switch (n.op)
        {
        case Opcode::const_:
          register_const(n, n.value);
          break;
        case Opcode::in:
          if (auto it = const_inputs.find(n.group); it != const_inputs.end())
            register_const(n, it->second[n.a]);
          break;
        case Opcode::out:
          break;
        case Opcode::steady_state:
          if (is_const[n.a])
            register_const(n, const_val[n.a]);
          else
            register_op(n);
          break;
        default:
          {
            if (arity == 1)
              {
                if (is_const[n.a])
                  register_const(n, eval_unary_op(n.op, const_val[n.a]));
                else
                  register_op(n);
              }
            else if (arity == 2)
              {
                const bool ac = is_const[n.a] != 0;
                const bool bc = is_const[n.b] != 0;
                if (ac && bc)
                  register_const(n, eval_binary_op(n.op, const_val[n.a], const_val[n.b], n.c));
                else if (n.op == Opcode::add && ac && const_val[n.a] == 0.0)
                  alias[n.id] = n.b;
                else if ((n.op == Opcode::add || n.op == Opcode::sub) && bc
                         && const_val[n.b] == 0.0)
                  alias[n.id] = n.a;
                else if (n.op == Opcode::sub && n.a == n.b)
                  register_const(n, 0.0);
                else if (n.op == Opcode::mul
                         && ((ac && const_val[n.a] == 0.0) || (bc && const_val[n.b] == 0.0)))
                  register_const(n, 0.0);
                else if (n.op == Opcode::mul && ac && const_val[n.a] == 1.0)
                  alias[n.id] = n.b;
                else if ((n.op == Opcode::mul || n.op == Opcode::div || n.op == Opcode::pow) && bc
                         && const_val[n.b] == 1.0)
                  alias[n.id] = n.a;
                else if (n.op == Opcode::div && ac && const_val[n.a] == 0.0)
                  register_const(n, 0.0);
                else if (n.op == Opcode::pow && bc && const_val[n.b] == 0.0)
                  register_const(n, 1.0);
                else if (n.op == Opcode::pow && ac && const_val[n.a] == 1.0)
                  register_const(n, 1.0);
                else
                  register_op(n);
              }
            else if (arity == 3)
              {
                if (is_const[n.a] && is_const[n.b] && is_const[n.c])
                  register_const(
                      n, eval_trinary_op(n.op, const_val[n.a], const_val[n.b], const_val[n.c]));
                else
                  register_op(n);
              }
            break;
          }
        }
    }

  eliminate_dead_code();
}

void
TapeFun::compact()
{
  const int m = max_id();
  if (m < 0)
    {
      next_id_ = 0;
      memos_dirty_ = true;
      return;
    }

  std::vector<int> remap(static_cast<size_t>(m + 1), -1);
  for (size_t i = 0; i < nodes_.size(); i++)
    remap[nodes_[i].id] = static_cast<int>(i);

  for (auto& n : nodes_)
    {
      n.id = remap[n.id];
      const int arity = opcode_arity(n.op);
      if (arity >= 1 && n.a >= 0)
        n.a = remap[n.a];
      if (arity >= 2 && n.b >= 0)
        n.b = remap[n.b];
      if (arity >= 3 && n.c >= 0)
        n.c = remap[n.c];
    }
  next_id_ = static_cast<int>(nodes_.size());
  memos_dirty_ = true;
}

/*
 * JSON Serialization & Deserialization
 */

namespace
{

void
write_int_array(std::ostream& os, const std::vector<int>& v)
{
  os << '[';
  for (size_t i = 0; i < v.size(); i++)
    {
      if (i > 0)
        os << ", ";
      os << v[i];
    }
  os << ']';
}

void
write_string_array(std::ostream& os, const std::vector<std::string>& v)
{
  os << '[';
  for (size_t i = 0; i < v.size(); i++)
    {
      if (i > 0)
        os << ", ";
      os << escape_json_string(v[i]);
    }
  os << ']';
}

void
write_node_json(std::ostream& os, const Node& n)
{
  os << '[' << n.id << ", " << escape_json_string(to_string(n.op));
  switch (n.op)
    {
    case Opcode::const_:
      os << ", " << format_json_double(n.value);
      break;
    case Opcode::in:
      os << ", " << n.group << ", " << n.a;
      if (!n.label.empty())
        os << ", " << escape_json_string(n.label);
      break;
    case Opcode::out:
      os << ", " << n.group << ", ";
      write_int_array(os, n.coords);
      os << ", " << n.a;
      if (!n.label.empty())
        os << ", " << escape_json_string(n.label);
      break;
    case Opcode::pow_deriv:
      os << ", " << n.a << ", " << n.b << ", " << n.c;
      break;
    default:
      {
        const int arity = opcode_arity(n.op);
        if (arity >= 1)
          os << ", " << n.a;
        if (arity >= 2)
          os << ", " << n.b;
        if (arity >= 3)
          os << ", " << n.c;
        break;
      }
    }
  os << ']';
}

} // namespace

std::string
TapeFun::to_json(bool pretty) const
{
  std::ostringstream os;
  const char* nl = pretty ? "\n" : "";
  const char* ind1 = pretty ? "  " : "";
  const char* ind2 = pretty ? "    " : "";

  os << '{' << nl;

  // inputs
  if (inputs.empty())
    os << ind1 << "\"inputs\": []," << nl;
  else
    {
      os << ind1 << "\"inputs\": [" << nl;
      for (size_t i = 0; i < inputs.size(); i++)
        {
          const auto& in = inputs[i];
          os << ind2 << "{\"name\": " << escape_json_string(in.name) << ", \"shape\": ";
          write_int_array(os, in.shape);
          if (in.is_const)
            os << ", \"const\": true";
          if (!in.symbols.empty())
            {
              os << ", \"symbols\": ";
              write_string_array(os, in.symbols);
            }
          os << '}' << (i + 1 < inputs.size() ? "," : "") << nl;
        }
      os << ind1 << "]," << nl;
    }

  // outputs
  if (outputs.empty())
    os << ind1 << "\"outputs\": []," << nl;
  else
    {
      os << ind1 << "\"outputs\": [" << nl;
      for (size_t i = 0; i < outputs.size(); i++)
        {
          const auto& out = outputs[i];
          os << ind2 << "{\"name\": " << escape_json_string(out.name) << ", \"shape\": ";
          write_int_array(os, out.shape);
          os << ", \"format\": " << escape_json_string(tape::to_string(out.format));
          if (!out.symmetric_axes.empty())
            {
              os << ", \"symmetric_axes\": ";
              write_int_array(os, out.symmetric_axes);
            }
          os << '}' << (i + 1 < outputs.size() ? "," : "") << nl;
        }
      os << ind1 << "]," << nl;
    }

  // nodes
  if (nodes_.empty())
    os << ind1 << "\"nodes\": []" << nl << '}';
  else
    {
      os << ind1 << "\"nodes\": [" << nl;
      for (size_t i = 0; i < nodes_.size(); i++)
        {
          os << ind2;
          write_node_json(os, nodes_[i]);
          os << (i + 1 < nodes_.size() ? "," : "") << nl;
        }
      os << ind1 << ']' << nl << '}';
    }

  return os.str();
}

TapeFun
TapeFun::from_json(std::string_view json_str)
{
  json::parse_options opts;
  opts.allow_comments = true;
  opts.allow_trailing_commas = true;
  opts.numbers = json::number_precision::precise;

  boost::system::error_code ec;
  json::value root_val = json::parse(json_str, ec, {}, opts);
  if (ec || !root_val.is_object())
    throw std::invalid_argument("TapeFun::from_json: invalid JSON document");

  const json::object& root = root_val.as_object();

  std::vector<InputSpec> inputs;
  if (auto it = root.find("inputs"); it != root.end() && it->value().is_array())
    {
      for (const auto& item : it->value().as_array())
        {
          if (!item.is_object())
            throw std::invalid_argument("TapeFun::from_json: expected input object");
          const auto& obj = item.as_object();
          InputSpec spec;
          spec.name = std::string(obj.at("name").as_string());
          for (const auto& d : obj.at("shape").as_array())
            spec.shape.push_back(json_to_int(d));
          if (auto cit = obj.find("const"); cit != obj.end() && cit->value().is_bool())
            spec.is_const = cit->value().as_bool();
          if (auto sit = obj.find("symbols"); sit != obj.end() && sit->value().is_array())
            for (const auto& s : sit->value().as_array())
              spec.symbols.emplace_back(s.as_string());
          inputs.push_back(std::move(spec));
        }
    }

  std::vector<OutputSpec> outputs;
  if (auto it = root.find("outputs"); it != root.end() && it->value().is_array())
    {
      for (const auto& item : it->value().as_array())
        {
          if (!item.is_object())
            throw std::invalid_argument("TapeFun::from_json: expected output object");
          const auto& obj = item.as_object();
          OutputSpec spec;
          spec.name = std::string(obj.at("name").as_string());
          for (const auto& d : obj.at("shape").as_array())
            spec.shape.push_back(json_to_int(d));
          if (auto fit = obj.find("format"); fit != obj.end())
            spec.format = tensor_format_from_string(fit->value().as_string());
          if (auto ait = obj.find("symmetric_axes"); ait != obj.end() && ait->value().is_array())
            for (const auto& a : ait->value().as_array())
              spec.symmetric_axes.push_back(json_to_int(a));
          outputs.push_back(std::move(spec));
        }
    }

  std::vector<Node> nodes;
  if (auto it = root.find("nodes"); it != root.end() && it->value().is_array())
    {
      const auto& arr_nodes = it->value().as_array();
      nodes.reserve(arr_nodes.size());
      for (const auto& item : arr_nodes)
        {
          if (!item.is_array())
            throw std::invalid_argument("TapeFun::from_json: expected node array");
          const auto& arr = item.as_array();
          if (arr.size() < 3)
            throw std::invalid_argument("TapeFun::from_json: node array too short");
          if (!arr[1].is_string())
            throw std::invalid_argument("TapeFun::from_json: expected opcode string");
          Node n;
          n.id = json_to_int(arr[0]);
          n.op = opcode_from_string(arr[1].as_string());
          switch (n.op)
            {
            case Opcode::const_:
              n.value = json_to_double(arr[2]);
              break;
            case Opcode::in:
              if (arr.size() < 4)
                throw std::invalid_argument("TapeFun::from_json: 'in' node requires 4+ elements");
              n.group = json_to_int(arr[2]);
              n.a = json_to_int(arr[3]);
              if (arr.size() >= 5 && arr[4].is_string())
                n.label = std::string(arr[4].as_string());
              break;
            case Opcode::out:
              if (arr.size() < 5 || !arr[3].is_array())
                throw std::invalid_argument("TapeFun::from_json: 'out' node requires 5+ elements");
              n.group = json_to_int(arr[2]);
              for (const auto& c : arr[3].as_array())
                n.coords.push_back(json_to_int(c));
              n.a = json_to_int(arr[4]);
              if (arr.size() >= 6 && arr[5].is_string())
                n.label = std::string(arr[5].as_string());
              break;
            case Opcode::pow_deriv:
              if (arr.size() < 5)
                throw std::invalid_argument(
                    "TapeFun::from_json: 'pow_deriv' node requires 5 elements");
              n.a = json_to_int(arr[2]);
              n.b = json_to_int(arr[3]);
              n.c = json_to_int(arr[4]);
              break;
            default:
              {
                const int arity = opcode_arity(n.op);
                if (static_cast<int>(arr.size()) < 2 + arity)
                  throw std::invalid_argument("TapeFun::from_json: op node array too short");
                if (arity >= 1)
                  n.a = json_to_int(arr[2]);
                if (arity >= 2)
                  n.b = json_to_int(arr[3]);
                if (arity >= 3)
                  n.c = json_to_int(arr[4]);
                break;
              }
            }
          nodes.push_back(std::move(n));
        }
    }

  return TapeFun(std::move(inputs), std::move(outputs), std::move(nodes));
}

std::string
TapeFun::to_string() const
{
  std::ostringstream os;
  os << "TapeFun(inputs=[";
  for (size_t i = 0; i < inputs.size(); i++)
    {
      if (i > 0)
        os << ", ";
      os << inputs[i].name << ':';
      write_int_array(os, inputs[i].shape);
    }
  os << "], outputs=[";
  for (size_t i = 0; i < outputs.size(); i++)
    {
      if (i > 0)
        os << ", ";
      os << outputs[i].name << ':';
      write_int_array(os, outputs[i].shape);
      os << '(' << tape::to_string(outputs[i].format) << ')';
    }
  os << "], nodes=" << nodes_.size() << ")\n";
  for (const auto& n : nodes_)
    {
      os << "  %" << n.id << " = " << tape::to_string(n.op);
      switch (n.op)
        {
        case Opcode::const_:
          os << ' ' << format_double(n.value);
          break;
        case Opcode::in:
          os << ' ' << inputs[n.group].name << '[' << n.a << ']';
          if (!n.label.empty())
            os << "  # " << n.label;
          break;
        case Opcode::out:
          os << ' ' << outputs[n.group].name;
          write_int_array(os, n.coords);
          os << " <- %" << n.a;
          if (!n.label.empty())
            os << "  # " << n.label;
          break;
        case Opcode::pow_deriv:
          os << " %" << n.a << " %" << n.b << " order=" << n.c;
          break;
        default:
          {
            const int arity = opcode_arity(n.op);
            if (arity >= 1)
              os << " %" << n.a;
            if (arity >= 2)
              os << " %" << n.b;
            if (arity >= 3)
              os << " %" << n.c;
            break;
          }
        }
      os << '\n';
    }
  return os.str();
}

} // namespace tape
