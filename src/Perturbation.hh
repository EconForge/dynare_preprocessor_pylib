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

#ifndef PERTURBATION_HH
#define PERTURBATION_HH

/*
 * Arbitrary-order perturbation with truncated power series (TPSA).
 *
 * C++ port of dyno.experimental.tpsa. We solve E_t f(y_{t+1}, y_t, y_{t-1}, e_t) = 0
 * for a decision rule
 *
 *     y_t = ybar + g(w),   w = (xhat_{t-1}, u_t, sigma)
 *
 * where xhat are the deviations of the state variables (endogenous variables that
 * appear with a lag), u_t = e_t and sigma scales future shocks. The residual is
 *
 *     E f(ybar + g(g_x(w), u', sigma), ybar + g(w), ybar + xhat, u),   u' = sigma eps'
 *
 * with eps' ~ N(0, Sigma). All computations happen on polynomials in
 * z = (xhat, u, sigma, u') truncated at total degree k; the expectation maps
 * u'^a -> E[eps^a] sigma^|a|. The model equations are never differentiated: they
 * are compiled into an optimized SSA EquationTape (from either DynareModel or a
 * standalone tape::TapeFun) and evaluated on support-tracked truncated power series.
 *
 * Key optimizations mirroring dyno.experimental.tpsa:
 *   - Support-tracked TPS with cached sub-bases (Basis::sub_basis / mul_support)
 *   - Euler-operator differential recurrences for exp, log, pow, sin/cos, sinh/cosh, div
 *   - Support-tier-aware product reassociation, scalar-immediate ops, CSE, and liveness
 *     freeing in EquationTape, plus single-pass forward-mode eval_dual
 *   - w-basis depth-first bounded-memory compose_future
 *   - Matrix-free LinearSubstitution (sparse CSC factors) and StatePowers (real/complex
 *     Schur sweep for small blocks, matrix-free GMRES for large blocks)
 *   - Implicit matrix-free order-k solver (_solve_implicit / _solve_implicit_condensed)
 *     that never forms the N_k x N_k operator S_k
 *   - Optional static-variable Schur condensation and deterministic mode
 */

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "Tape.hh"

class DynareModel;

namespace perturbation
{

using Matrix = Eigen::MatrixXd;
using CMatrix = Eigen::MatrixXcd;
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

//! Sub-basis policy constants (matching dyno.experimental.tpsa)
inline constexpr double kSubBasisMaxPairs {0.5};
inline constexpr size_t kSubBasisCacheMax {32};
inline constexpr int kStatePowersDenseMax {5000};
inline constexpr double kStatePowersRtol {1e-14};

//! Monomials in `nvars` variables up to total degree `order`, sorted by degree, so
//! that the coefficients of a series truncated at order k <= order are a prefix.
class Basis
{
public:
  //! Product table (pair_start, ic) is built lazily on first use unless products=true
  Basis(int nvars, int order, bool products = false);
  Basis(const Basis&) = delete;
  Basis& operator=(const Basis&) = delete;

  struct SubBasis
  {
    std::shared_ptr<Basis> basis;
    std::vector<int> emb; //!< Index in parent basis of each monomial of `basis`
  };

  int nvars, order;
  int M; //!< Number of monomials
  std::vector<int> exps; //!< M x nvars exponents (row-major)
  std::vector<int> degree; //!< M
  std::vector<int> offsets; //!< order + 2: first index of each degree, then M
  //! e_j = e_{parent[j]} + e_{var[j]} (j >= 1), var[j] being the last variable of j
  std::vector<int> parent, var;
  //! lin[j * nvars + i]: index of e_j + e_i, for deg j < order
  std::vector<int> lin;
  //! Bitmask of variables appearing in monomial j (non-empty iff nvars <= 62)
  std::vector<uint64_t> mono_mask;

  //! Product table (lazy): ic[pair_start[a] + b] is the index of e_a + e_b
  mutable std::vector<long> pair_start;
  mutable std::vector<int> ic;
  mutable bool has_products {false};

  void ensure_products() const;

  [[nodiscard]] int size(int k) const { return offsets[k + 1]; }
  [[nodiscard]] const int* exponents(int j) const
  {
    return exps.data() + static_cast<size_t>(j) * static_cast<size_t>(nvars);
  }
  //! Index of a monomial; throws if not in the basis
  [[nodiscard]] int index(const int* e) const;
  [[nodiscard]] int index(const std::vector<int>& e) const { return index(e.data()); }

  [[nodiscard]] uint64_t full_mask() const noexcept
  {
    return (nvars >= 63) ? ~uint64_t {0} : ((uint64_t {1} << nvars) - 1);
  }
  [[nodiscard]] uint64_t support_of(std::span<const double> c) const;

  //! Cached prefix basis of order k <= order
  [[nodiscard]] const Basis& prefix(int k) const;
  //! Cached sub-basis of variables in bitmask `support` and its embedding into this basis
  [[nodiscard]] const SubBasis& sub_basis(uint64_t support) const;
  //! Sub-basis to use for operations on `support` (nullptr if this basis should be used)
  [[nodiscard]] const SubBasis* sub_for(uint64_t support) const;

  //! Truncated product of coefficient vectors (factors zero below a_mindeg / b_mindeg)
  [[nodiscard]] std::vector<double> mul(std::span<const double> a, std::span<const double> b,
                                        int a_mindeg = 0, int b_mindeg = 0) const;
  //! Truncated product computed in a cached sub-basis when profitable
  [[nodiscard]] std::vector<double> mul_support(std::span<const double> a,
                                                std::span<const double> b,
                                                uint64_t support) const;
  //! Homogeneous product of degree-i and degree-j blocks -> degree-(i+j) block
  [[nodiscard]] std::vector<double> mul_hom(std::span<const double> a, int i,
                                            std::span<const double> b, int j) const;
  //! Product by the single variable z_i (index shift)
  [[nodiscard]] std::vector<double> shift(std::span<const double> a, int i) const;
  //! Product of a homogeneous polynomial of degree deg by the linear form sum lf[i] z_i
  [[nodiscard]] std::vector<double> mul_linear(std::span<const double> a, const double* lf,
                                               int deg) const;

private:
  // Private tag for prefix construction
  struct PrefixTag
  {
  };
  Basis(PrefixTag, const Basis& parent_basis, int k);

  bool use_int_keys {false};
  std::vector<int64_t> key_pow;
  std::vector<int64_t> sorted_keys;
  std::vector<int> key_perm;
  std::map<std::vector<int>, int> index_map;

  const Basis* root_ {nullptr};
  mutable std::map<int, std::unique_ptr<Basis>> prefixes_;
  mutable std::unordered_map<uint64_t, SubBasis> subs_;
};

//! A scalar or a support-tracked truncated power series
struct Value
{
  bool scalar {true};
  double s {0.0};
  uint64_t support {0};
  std::vector<double> c;
};

//! Truncated power series arithmetic over a basis, at truncation order k
class Algebra
{
public:
  Algebra(const Basis& basis, int k);

  const Basis& basis; //!< Prefix basis of order k
  const int k, M;

  [[nodiscard]] std::vector<double> constant(double v) const;
  [[nodiscard]] std::vector<double> variable(int i) const;
  [[nodiscard]] std::vector<double> mul(const std::vector<double>& a,
                                        const std::vector<double>& b,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> quotient(const std::vector<double>& x,
                                             const std::vector<double>& y,
                                             uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> shift(const std::vector<double>& a, int i) const;
  [[nodiscard]] std::vector<double> mul_linear(const std::vector<double>& a, const double* lin,
                                               int deg) const;

  // Euler-operator differential recurrences in the sub-basis of `support`
  [[nodiscard]] std::vector<double> exp(const std::vector<double>& x,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> log(const std::vector<double>& x,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> pow(const std::vector<double>& x, double a,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::pair<std::vector<double>, std::vector<double>>
  sincos(const std::vector<double>& x, uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::pair<std::vector<double>, std::vector<double>>
  sinhcosh(const std::vector<double>& x, uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> sin(const std::vector<double>& x,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> cos(const std::vector<double>& x,
                                        uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> sinh(const std::vector<double>& x,
                                         uint64_t support = ~uint64_t {0}) const;
  [[nodiscard]] std::vector<double> cosh(const std::vector<double>& x,
                                         uint64_t support = ~uint64_t {0}) const;
};

//! TPSA-optimized SSA equation tape for f(y+[n], y0[n], y-[n], e[m]).
//! Lowered from either DynareModel or a standalone tape::TapeFun, with:
//!   - parameter constant folding & algebraic simplification
//!   - support-tier-aware product reassociation (lag/shock before curr before lead)
//!   - squaring of repeated factors, global CSE, DCE, and liveness-based freeing
//!   - eval_float, single-pass forward-mode eval_dual, and support-tracked eval_tps
class EquationTape
{
public:
  EquationTape(const DynareModel& model, std::span<const double> params);
  EquationTape(const tape::TapeFun& tf, std::span<const double> params = {});

  //! Evaluate residuals on pure scalar floats (length 3*n_endo + n_exo)
  [[nodiscard]] std::vector<double> eval_float(std::span<const double> args) const;

  //! Single-pass forward-mode evaluation returning (residual, Jacobian) of shapes (n,) and (n, 3n+m)
  [[nodiscard]] std::pair<Eigen::VectorXd, Matrix> eval_dual(std::span<const double> point) const;

  //! Evaluate residuals on truncated power series (or mixed scalar/TPS Values)
  [[nodiscard]] std::vector<Value> eval_tps(const Algebra* alg,
                                            const std::vector<Value>& args) const;

  int n_endo {0};
  int n_exo {0};
  int n_inputs {0};
  int n_outputs {0};
  int n_slots {0};
  bool has_steady_state {false};
  //! Arguments (3*n_endo + n_exo) at which STEADY_STATE(...) operators are evaluated
  std::vector<double> steady_state;

private:
  enum class Op : uint8_t
  {
    add,
    sub,
    mul,
    div,
    pow,
    neg,
    sqr,
    add_c,
    rsub_c,
    mul_c,
    pow_c,
    rpow_c,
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
    sinh,
    cosh,
    tanh,
    max,
    min,
    lt,
    gt,
    le,
    ge,
    eq,
    ne,
    steady_state
  };

  struct Inst
  {
    Op op {Op::add};
    int a {-1};
    int b {-1};
    double c {0.0};
  };

  struct OutputRef
  {
    bool is_slot {false};
    int slot {-1};
    double value {0.0};
  };

  std::vector<Inst> ops_;
  std::vector<OutputRef> outputs_;
  std::vector<std::vector<int>> free_after_;

  static bool is_binary_slot_op(Op op) noexcept;
  void build_from_tapefun(const tape::TapeFun& tf, std::span<const double> params);
  void optimize(std::vector<Inst>& raw_ops, std::vector<int>& tiers,
                std::vector<OutputRef>& raw_outputs);
  [[nodiscard]] std::vector<double> run_float_slots(std::span<const double> args,
                                                    const std::vector<double>* ss_slots) const;
};

//! Expectation operator: E[u'^a w^b] = E[eps^a] sigma^|a| w^b, as (src, tgt, val)
struct ExpectationOp
{
  std::vector<int> src, tgt;
  std::vector<double> val;
  [[nodiscard]] RowMatrix apply(const RowMatrix& F) const;
};

//! Stable solvent of A0 + A1 X + A2 X^2 = 0 via Mobius-shifted Cyclic Reduction (SDA).
Matrix solve_quadratic_cyclic_reduction(const Matrix& A0, const Matrix& A1, const Matrix& A2);

//! Stable solvent of A0 + A1 X + A2 X^2 = 0 via 2n x 2n companion matrix and complex Schur decomposition.
Matrix solve_quadratic_schur(const Matrix& A0, const Matrix& A1, const Matrix& A2);

//! Stable solvent of A0 + A1 X + A2 X^2 = 0 with state-space condensation.
Matrix solve_quadratic_condensed(const Matrix& A0, const Matrix& A1, const Matrix& A2,
                                 const std::string& method = "cyclic_reduction");

//! Stable solvent of A0 + A1 X + A2 X^2 = 0 (defaults to cyclic reduction with condensation).
Matrix solve_quadratic(const Matrix& A0, const Matrix& A1, const Matrix& A2,
                       const std::string& method = "cyclic_reduction", bool condense = true);

//! Solve A D + B D S = -R for D, by complex Schur decomposition of S
Matrix solve_gen_sylvester(const Matrix& A, const Matrix& B, const Matrix& S, const Matrix& R);

//! Select independent static rows of A via column-pivoted QR on A[:, stat_vars].T
std::pair<std::vector<int>, std::vector<int>>
select_static_rows(const Matrix& A, const std::vector<int>& stat_vars, double cond_max = 1e12);

//! Matrix-free T_j(L): P -> P T_j, applying x -> L v one sparse CSC factor at a time
template<typename Scalar>
class LinearSubstitution
{
public:
  using DenseMat = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
  using SparseMat = Eigen::SparseMatrix<Scalar, Eigen::ColMajor, int>;

  LinearSubstitution(const Basis& basis_in, const Basis& basis_out, const DenseMat& L, int N);

  //! Compute P * T_j(L) for P of shape (n, N_j(in)); returns (n, N_j(out))
  [[nodiscard]] DenseMat apply(int j, const DenseMat& P) const;

private:
  const Basis& bi_;
  const Basis& bo_;
  DenseMat L_;
  int N_;
  mutable std::map<int, std::vector<SparseMat>> factors_;

  [[nodiscard]] const std::vector<SparseMat>& factors(int j) const;
  [[nodiscard]] SparseMat build_step(int j, int d) const;
};

extern template class LinearSubstitution<double>;
extern template class LinearSubstitution<std::complex<double>>;

//! Solver for the state-only blocks A D + B D T_j(G) = -R.
//! Uses real/complex Schur sweep with matrix-free Z_j / Z_j^{-1} when N_j <= dense_max,
//! and matrix-free restarted GMRES with T_j(G) above dense_max.
class StatePowers
{
public:
  StatePowers(const Matrix& G, int order, int dense_max = kStatePowersDenseMax);

  //! Solve A D + B D T_j(G) = -R; columns of R correspond to all degree-j monomials
  //! in `exps` (length N_j, each row of length nx).
  [[nodiscard]] Matrix solve(const Matrix& A, const Matrix& B, int j,
                             const std::vector<int>& exps_flat, const Matrix& R);

  //! Apply T_j(G) matrix-free to P (columns in basis order of degree j)
  [[nodiscard]] Matrix apply_TG(int j, const Matrix& P) const { return TG_.apply(j, P); }

  std::unique_ptr<Basis> basis;
  int jd {0};
  std::map<int, int> iterations; //!< GMRES iterations per degree (when iterative path used)

private:
  int nx {0};
  bool is_real {true};
  std::vector<Matrix> Tu_real_;
  std::vector<CMatrix> Tu_cplx_;
  std::unique_ptr<LinearSubstitution<double>> Z_real_, Zi_real_;
  std::unique_ptr<LinearSubstitution<std::complex<double>>> Z_cplx_, Zi_cplx_;
  LinearSubstitution<double> TG_;

  [[nodiscard]] Matrix solve_iterative(const Matrix& A, const Matrix& B, int j, const Matrix& R);
};

class TaylorPerturbation
{
public:
  TaylorPerturbation(const DynareModel& model, int order,
                     std::optional<std::vector<double>> ybar = std::nullopt,
                     std::optional<std::vector<double>> params = std::nullopt,
                     std::optional<Matrix> Sigma = std::nullopt, bool polish = true,
                     bool states_only = true, const std::string& sylvester = "implicit",
                     const std::string& first_order = "cyclic_reduction", bool condense = true,
                     bool deterministic = false, const std::string& condense_static = "auto",
                     int state_powers_dense_max = kStatePowersDenseMax);

  //! Construct directly from a standalone tape::TapeFun (e.g. built in Python or loaded from JSON)
  TaylorPerturbation(const tape::TapeFun& tape_fun, int order,
                     std::vector<double> ybar,
                     std::optional<std::vector<double>> params = std::nullopt,
                     std::optional<Matrix> Sigma = std::nullopt, bool polish = true,
                     bool states_only = true, const std::string& sylvester = "implicit",
                     const std::string& first_order = "cyclic_reduction", bool condense = true,
                     bool deterministic = false, const std::string& condense_static = "auto",
                     int state_powers_dense_max = kStatePowersDenseMax);

  //! Solve order by order.
  //! `check`: "solve" (default, cheap linear residual |A C_k + B C_k S_k + R_k|),
  //!          "full" (recompute full residual(k) after each solve), or "none".
  void solve(const std::string& check = "solve", bool verbose = false);
  void solve(bool check, bool verbose = false)
  {
    solve(check ? std::string("full") : std::string("none"), verbose);
  }

  //! Coefficients (n x Mk) of E f(...) truncated at order k (optional C override)
  [[nodiscard]] RowMatrix residual(int k, const RowMatrix* C_override = nullptr) const;
  //! Coefficients (n x Mk) of g(Es g(w), u', sigma) for g with coefficients Ck
  [[nodiscard]] RowMatrix compose_future(int k, const RowMatrix& Ck) const;
  //! Evaluate dynamic equations f(y_{t+1}, y_t, y_{t-1}, e_t) at float vectors
  [[nodiscard]] std::vector<double> eval_f(std::span<const double> y_plus,
                                           std::span<const double> y_curr,
                                           std::span<const double> y_minus,
                                           std::span<const double> exo) const;
  //! S_k on the degree-k w-monomials, and their indices in the basis
  [[nodiscard]] std::pair<Matrix, std::vector<int>> linear_operator(int k) const;
  //! Decision rule (levels) at the rows of w (N x Nw), truncated at `order`
  [[nodiscard]] RowMatrix g(const RowMatrix& w, std::optional<int> order = std::nullopt) const;
  //! Indices (in the basis) of the w-monomials of degree <= k
  [[nodiscard]] std::vector<int> w_monomials(int k) const;

  int K, n, m, mu, nx, Nw, i_sigma;
  std::string sylvester_method {"implicit"};
  std::string first_order_solver {"cyclic_reduction"};
  bool condense_states {true};
  bool deterministic {false};
  std::string condense_static {"auto"};
  int state_powers_dense_max {kStatePowersDenseMax};
  std::vector<std::string> endo, exo;
  std::vector<int> states, i_up;
  std::vector<double> ybar;
  Matrix Sigma, f_p, f_0, f_m, f_e;
  std::unique_ptr<Basis> basis;
  std::vector<char> is_w; //!< Monomials involving no u'
  RowMatrix C; //!< n x M coefficients of g (deviations from ybar)
  std::map<int, std::map<std::string, double>> timings;
  std::map<int, int> unknowns;
  std::map<int, int> gmres_iterations;
  double t_basis {0.0};
  double max_residual {0.0};
  bool solved {false};

private:
  EquationTape tape;
  ExpectationOp E;

  // Composition tables for compose_future (built lazily on first residual call)
  struct GammaEntry
  {
    int s {0};
    std::vector<int> cidx;
    std::vector<int> tidx;
  };
  mutable bool has_comp_tables_ {false};
  mutable std::unique_ptr<Basis> Bx_comp_;
  mutable const Basis::SubBasis* Bw_sub_ {nullptr};
  mutable std::vector<GammaEntry> gammas_;

  // Implicit solver tables (built at orders 1 and 2)
  struct ImplicitIndex
  {
    std::vector<int> a_exps; //!< len(cols) * nx
    std::vector<int> da;
    std::vector<int> nu;
    std::vector<int> jin;
    std::vector<double> mom;
    std::vector<int> px;
    std::vector<int> pv;
  };
  std::unique_ptr<Basis> Bx_imp_, Bv_imp_;
  std::unique_ptr<LinearSubstitution<double>> TM_;
  std::map<int, ImplicitIndex> implicit_cache_;

  struct Inner
  {
    int single {-1};
    const double* c {nullptr};
  };

  void init_common(bool polish, bool states_only);
  void set_steady_state();
  void ensure_composition_tables() const;
  [[nodiscard]] RowMatrix monomial_table(int k, const std::vector<Inner>& inner,
                                         const std::vector<int>& rows, bool linear) const;
  void build_substitution_tables(const Matrix& G, const Matrix& H, int max_deg);
  [[nodiscard]] const ImplicitIndex& implicit_index(int k, const std::vector<int>& cols);
  [[nodiscard]] Matrix apply_S_implicit(int k, const std::vector<int>& cols, const Matrix& D);
  [[nodiscard]] Matrix solve_implicit(int k, const Matrix& A, const Matrix& B,
                                      const Eigen::PartialPivLU<Matrix>& lu, StatePowers& powers,
                                      const std::vector<int>& cols, const Matrix& Rc,
                                      const std::vector<char>& known);
  [[nodiscard]] Matrix solve_implicit_condensed(
      int k, const Matrix& Atilde, const Matrix& Btilde,
      const Eigen::PartialPivLU<Matrix>& lu_tilde, const Eigen::PartialPivLU<Matrix>& lu_ss,
      const Matrix& Asd, const Matrix& Ads, const Matrix& Bsd, const std::vector<int>& dyn_vars,
      const std::vector<int>& stat_vars, const std::vector<int>& d_rows,
      const std::vector<int>& s_rows, StatePowers& powers, const std::vector<int>& cols,
      const Matrix& Rc, const std::vector<char>& known);
};

} // namespace perturbation

#endif
