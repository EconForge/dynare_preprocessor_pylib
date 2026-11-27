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

#ifndef TAPE_HH
#define TAPE_HH

/*
 * Domain-agnostic Single Static Assignment (SSA) operation tape (TapeFun).
 *
 * A TapeFun represents a multi-input, multi-output mathematical function:
 *   - `inputs`: ordered list of vector/tensor input groups (name, shape, symbols, is_const).
 *   - `outputs`: ordered list of output tensor descriptors (name, shape, format, symmetric_axes).
 *   - `nodes`: topologically sorted SSA instruction list where every node either loads an input
 *     (`in`), declares a constant (`const`), applies an elementary operation (`add`, `mul`, `exp`,
 *     ...), or writes a computed register into an output tensor at given coordinates (`out`).
 *
 * TapeFun has no dependency on Dynare AST/model classes. It can be constructed programmatically
 * via its `emit_*` methods or deserialized from JSON, evaluated in C++, iterated over node by
 * node, optimized (constant folding, dead-code elimination, ID compaction), or exported to JSON.
 */

#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tape
{

//! Storage layout of an output tensor
enum class TensorFormat
{
  dense,
  sparse_coo,
  sparse_symmetric_coo
};

[[nodiscard]] std::string_view to_string(TensorFormat fmt);
[[nodiscard]] TensorFormat tensor_format_from_string(std::string_view s);

//! Elementary instruction opcodes on the SSA tape
enum class Opcode
{
  // Structural instructions
  const_,
  in,
  out,
  steady_state,

  // Unary operations
  neg,
  exp,
  log,
  log10,
  sqrt,
  cbrt,
  abs,
  sign,
  sin,
  cos,
  tan,
  asin,
  acos,
  atan,
  sinh,
  cosh,
  tanh,
  asinh,
  acosh,
  atanh,
  erf,
  erfc,

  // Binary operations
  add,
  sub,
  mul,
  div,
  pow,
  pow_deriv,
  max,
  min,
  lt,
  gt,
  le,
  ge,
  eq,
  ne,

  // Trinary operations
  normcdf,
  normpdf
};

[[nodiscard]] std::string_view to_string(Opcode op);
[[nodiscard]] Opcode opcode_from_string(std::string_view s);
[[nodiscard]] int opcode_arity(Opcode op);

//! Evaluate elementary unary/binary/trinary opcodes on scalar doubles
[[nodiscard]] double eval_unary_op(Opcode op, double a);
[[nodiscard]] double eval_binary_op(Opcode op, double a, double b, int deriv_order = 0);
[[nodiscard]] double eval_trinary_op(Opcode op, double a, double b, double c);

//! Specification of an input group (vector/tensor argument)
struct InputSpec
{
  std::string name;
  std::vector<int> shape;
  std::vector<std::string> symbols;
  bool is_const {false};

  [[nodiscard]] int flat_size() const;
  bool operator==(const InputSpec&) const = default;
};

//! Specification of an output tensor
struct OutputSpec
{
  std::string name;
  std::vector<int> shape;
  TensorFormat format {TensorFormat::dense};
  std::vector<int> symmetric_axes;

  [[nodiscard]] int flat_size() const;
  bool operator==(const OutputSpec&) const = default;
};

//! A single instruction node on the SSA tape
struct Node
{
  int id {0};
  Opcode op {Opcode::const_};
  double value {0.0};
  int group {0};
  int a {-1}, b {-1}, c {-1};
  std::vector<int> coords;
  std::string label;

  bool operator==(const Node&) const = default;
};

//! Result of evaluating a single output tensor of a TapeFun
struct EvaluatedOutput
{
  std::string name;
  TensorFormat format {TensorFormat::dense};
  std::vector<int> shape;
  std::vector<int> symmetric_axes;
  std::vector<std::vector<int>> coords;
  std::vector<double> values;

  //! Materialize the output as a flat row-major dense vector of size prod(shape)
  [[nodiscard]] std::vector<double> to_dense() const;
};

//! Multi-input, multi-output SSA tape function
class TapeFun
{
public:
  TapeFun() = default;
  TapeFun(std::vector<InputSpec> inputs_arg, std::vector<OutputSpec> outputs_arg,
          std::vector<Node> nodes_arg = {});

  std::vector<InputSpec> inputs;
  std::vector<OutputSpec> outputs;

  // Programmatic construction API (deduplicates constants and inputs, folds constant ops)
  int add_input(InputSpec spec);
  int add_output(OutputSpec spec);
  int emit_const(double v);
  int emit_in(int group, int index, std::string label = {});
  int emit_op(Opcode op, int a, int b = -1, int c = -1);
  int emit_out(int group, std::vector<int> coords, int src_id, std::string label = {});

  // Iteration & element access over the SSA nodes
  [[nodiscard]] auto begin() const noexcept { return nodes_.begin(); }
  [[nodiscard]] auto end() const noexcept { return nodes_.end(); }
  [[nodiscard]] size_t size() const noexcept { return nodes_.size(); }
  [[nodiscard]] bool empty() const noexcept { return nodes_.empty(); }
  [[nodiscard]] const Node& operator[](size_t i) const { return nodes_.at(i); }
  [[nodiscard]] const std::vector<Node>& nodes() const noexcept { return nodes_; }

  //! Maximum node ID currently present on the tape (-1 if empty)
  [[nodiscard]] int max_id() const noexcept;

  //! Evaluate all output tensors on the provided input vectors
  [[nodiscard]] std::vector<EvaluatedOutput>
  evaluate(std::span<const std::span<const double>> args,
           std::span<const double> steady_state = {}) const;

  //! Remove all nodes that do not contribute to any `out` instruction
  void eliminate_dead_code();

  //! Substitute given input groups with constants, fold constant expressions, and prune dead code
  void fold_constants(const std::map<int, std::vector<double>>& const_inputs = {});

  //! Renumber node IDs contiguously to 0 .. size() - 1
  void compact();

  //! Serialize to RFC 8259 JSON (when pretty=true, formats one instruction per line)
  [[nodiscard]] std::string to_json(bool pretty = true) const;

  //! Parse a TapeFun from a JSON string (supports standard JSON and // or /* */ comments)
  [[nodiscard]] static TapeFun from_json(std::string_view json_str);

  //! Human-readable summary and instruction listing
  [[nodiscard]] std::string to_string() const;

private:
  std::vector<Node> nodes_;
  int next_id_ {0};
  bool memos_dirty_ {false};
  std::unordered_map<uint64_t, int> const_memo_;
  std::unordered_map<int, double> const_vals_;
  std::map<std::pair<int, int>, int> input_memo_;
  std::map<std::tuple<Opcode, int, int, int>, int> op_memo_;

  void ensure_memos();

  [[nodiscard]] std::vector<double>
  run_registers(std::span<const std::span<const double>> args,
                const std::vector<double>* ss_registers) const;
};

} // namespace tape

#endif
