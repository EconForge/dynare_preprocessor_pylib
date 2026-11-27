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

#include "Perturbation.hh"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <functional>
#include <limits>
#include <numbers>
#include <numeric>
#include <tuple>
#include <unordered_map>

#ifdef _OPENMP
# include <omp.h>
#endif

#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <Eigen/SVD>

#include "DynLib.hh"

namespace perturbation
{

namespace
{

double
seconds_since(std::chrono::steady_clock::time_point t0)
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

//! Number of pairs (a, b) of monomials in `nvars` variables with deg a + deg b <= order:
//! binom(2 * nvars + order, order). Computed in double to avoid overflow.
double
n_pairs_double(int nvars, int order)
{
  const int n = 2 * nvars + order;
  const int k = std::min(order, 2 * nvars);
  double r = 1.0;
  for (int i = 1; i <= k; i++)
    r *= static_cast<double>(n - k + i) / static_cast<double>(i);
  return r;
}

std::vector<int>
mask_vars(uint64_t mask)
{
  std::vector<int> out;
  int i = 0;
  while (mask != 0)
    {
      if (mask & 1ULL)
        out.push_back(i);
      mask >>= 1;
      i++;
    }
  return out;
}

} // namespace

/*
 * Basis
 */

Basis::Basis(int nvars_arg, int order_arg, bool products) :
    nvars {nvars_arg}, order {order_arg}, root_ {this}
{
  offsets.push_back(0);
  if (nvars == 0)
    {
      M = 1;
      for (int d = 0; d <= order; d++)
        offsets.push_back(1);
      degree.assign(1, 0);
      parent.assign(1, 0);
      var.assign(1, 0);
      mono_mask.assign(1, 0);
      if (products)
        ensure_products();
      return;
    }

  // Same graded combinations_with_replacement order as Python
  std::vector<int> e(static_cast<size_t>(nvars), 0);
  auto gen = [&](auto&& self, int start, int remaining) -> void {
    if (remaining == 0)
      {
        exps.insert(exps.end(), e.begin(), e.end());
        return;
      }
    for (int i = start; i < nvars; i++)
      {
        e[i]++;
        self(self, i, remaining - 1);
        e[i]--;
      }
  };
  for (int d = 0; d <= order; d++)
    {
      gen(gen, 0, d);
      offsets.push_back(static_cast<int>(exps.size() / static_cast<size_t>(nvars)));
    }
  M = offsets.back();
  degree.resize(static_cast<size_t>(M));
  for (int d = 0; d <= order; d++)
    for (int j = offsets[d]; j < offsets[d + 1]; j++)
      degree[j] = d;

  // Additive integer keys sum_i e_i (order + 1)^i when they fit in int64
  use_int_keys = (static_cast<double>(nvars) * std::log2(static_cast<double>(order + 1)) < 62.0);
  if (use_int_keys)
    {
      key_pow.resize(static_cast<size_t>(nvars));
      int64_t p = 1;
      for (int i = 0; i < nvars; i++)
        {
          key_pow[i] = p;
          if (i + 1 < nvars)
            p *= static_cast<int64_t>(order + 1);
        }
      std::vector<std::pair<int64_t, int>> kv(static_cast<size_t>(M));
      for (int j = 0; j < M; j++)
        {
          const int* ej = exponents(j);
          int64_t key = 0;
          for (int i = 0; i < nvars; i++)
            key += static_cast<int64_t>(ej[i]) * key_pow[i];
          kv[j] = {key, j};
        }
      std::ranges::sort(kv);
      sorted_keys.resize(static_cast<size_t>(M));
      key_perm.resize(static_cast<size_t>(M));
      for (int j = 0; j < M; j++)
        {
          sorted_keys[j] = kv[j].first;
          key_perm[j] = kv[j].second;
        }
    }
  else
    {
      for (int j = 0; j < M; j++)
        index_map.emplace(std::vector<int>(exponents(j), exponents(j) + nvars), j);
    }

  // Monomial parent tree (var[j] is last nonzero variable of j)
  parent.assign(static_cast<size_t>(M), 0);
  var.assign(static_cast<size_t>(M), 0);
  var[0] = std::max(nvars - 1, 0);
  std::vector<int> scratch(static_cast<size_t>(nvars));
  for (int j = 1; j < M; j++)
    {
      const int* ej = exponents(j);
      std::copy(ej, ej + nvars, scratch.begin());
      int v = nvars - 1;
      while (scratch[v] == 0)
        v--;
      scratch[v]--;
      var[j] = v;
      parent[j] = index(scratch.data());
    }

  // Product by a linear form: lin[j * nvars + i] = index(e_j + e_i)
  const int low = offsets[order];
  lin.resize(static_cast<size_t>(low) * static_cast<size_t>(nvars));
  if (use_int_keys)
    {
      for (int j = 0; j < low; j++)
        {
          const int* ej = exponents(j);
          int64_t base_key = 0;
          for (int i = 0; i < nvars; i++)
            base_key += static_cast<int64_t>(ej[i]) * key_pow[i];
          for (int i = 0; i < nvars; i++)
            {
              const int64_t k2 = base_key + key_pow[i];
              auto it = std::lower_bound(sorted_keys.begin(), sorted_keys.end(), k2);
              lin[static_cast<size_t>(j) * static_cast<size_t>(nvars) + i]
                  = key_perm[static_cast<size_t>(it - sorted_keys.begin())];
            }
        }
    }
  else
    {
      for (int j = 0; j < low; j++)
        {
          const int* ej = exponents(j);
          std::copy(ej, ej + nvars, scratch.begin());
          for (int i = 0; i < nvars; i++)
            {
              scratch[i]++;
              lin[static_cast<size_t>(j) * static_cast<size_t>(nvars) + i] = index(scratch.data());
              scratch[i]--;
            }
        }
    }

  if (nvars <= 62)
    {
      mono_mask.assign(static_cast<size_t>(M), 0ULL);
      for (int j = 0; j < M; j++)
        {
          const int* ej = exponents(j);
          uint64_t m = 0;
          for (int i = 0; i < nvars; i++)
            if (ej[i] > 0)
              m |= (uint64_t {1} << i);
          mono_mask[j] = m;
        }
    }

  if (products)
    ensure_products();
}

Basis::Basis(PrefixTag, const Basis& parent_basis, int k) :
    nvars {parent_basis.nvars}, order {k}, M {parent_basis.size(k)}, root_ {parent_basis.root_}
{
  const size_t n_exps = static_cast<size_t>(M) * static_cast<size_t>(nvars);
  exps.assign(parent_basis.exps.begin(), parent_basis.exps.begin() + static_cast<ptrdiff_t>(n_exps));
  degree.assign(parent_basis.degree.begin(), parent_basis.degree.begin() + M);
  offsets.assign(parent_basis.offsets.begin(), parent_basis.offsets.begin() + k + 2);
  parent.assign(parent_basis.parent.begin(), parent_basis.parent.begin() + M);
  var.assign(parent_basis.var.begin(), parent_basis.var.begin() + M);
  const size_t n_lin = static_cast<size_t>(offsets[k]) * static_cast<size_t>(nvars);
  lin.assign(parent_basis.lin.begin(), parent_basis.lin.begin() + static_cast<ptrdiff_t>(n_lin));
  if (!parent_basis.mono_mask.empty())
    mono_mask.assign(parent_basis.mono_mask.begin(), parent_basis.mono_mask.begin() + M);
}

void
Basis::ensure_products() const
{
  if (has_products)
    return;
  pair_start.assign(static_cast<size_t>(M + 1), 0);
  for (int a = 0; a < M; a++)
    pair_start[a + 1] = pair_start[a] + offsets[order - degree[a] + 1];
  ic.resize(static_cast<size_t>(pair_start[M]));
  if (nvars == 0)
    {
      if (!ic.empty())
        ic[0] = 0;
      has_products = true;
      return;
    }
  for (int a = 0; a < M; a++)
    {
      int* row = &ic[static_cast<size_t>(pair_start[a])];
      const int nb = offsets[order - degree[a] + 1];
      row[0] = a;
      for (int b = 1; b < nb; b++)
        row[b] = lin[static_cast<size_t>(row[parent[b]]) * static_cast<size_t>(nvars) + var[b]];
    }
  has_products = true;
}

int
Basis::index(const int* e) const
{
  if (nvars == 0)
    return 0;
  if (root_ != this)
    {
      const int idx = root_->index(e);
      if (idx >= M)
        throw std::out_of_range("Monomial not in prefix basis");
      return idx;
    }
  if (use_int_keys)
    {
      int64_t key = 0;
      int deg = 0;
      for (int i = 0; i < nvars; i++)
        {
          if (e[i] < 0)
            throw std::out_of_range("Monomial not in basis");
          deg += e[i];
          key += static_cast<int64_t>(e[i]) * key_pow[i];
        }
      if (deg > order)
        throw std::out_of_range("Monomial not in basis");
      auto it = std::lower_bound(sorted_keys.begin(), sorted_keys.end(), key);
      if (it == sorted_keys.end() || *it != key)
        throw std::out_of_range("Monomial not in basis");
      return key_perm[static_cast<size_t>(it - sorted_keys.begin())];
    }
  auto it = index_map.find(std::vector<int>(e, e + nvars));
  if (it == index_map.end())
    throw std::out_of_range("Monomial not in basis");
  return it->second;
}

uint64_t
Basis::support_of(std::span<const double> c) const
{
  if (nvars > 62)
    return full_mask();
  uint64_t mask = 0;
  const int lim = std::min(M, static_cast<int>(c.size()));
  for (int j = 0; j < lim; j++)
    if (c[j] != 0.0)
      mask |= mono_mask[j];
  return mask;
}

const Basis&
Basis::prefix(int k) const
{
  if (k == order)
    return *this;
  if (k < 0 || k > order)
    throw std::out_of_range("Basis::prefix: invalid prefix order");
  auto it = prefixes_.find(k);
  if (it == prefixes_.end())
    {
      auto ptr = std::unique_ptr<Basis>(new Basis(PrefixTag {}, *this, k));
      it = prefixes_.emplace(k, std::move(ptr)).first;
    }
  return *it->second;
}

const Basis::SubBasis&
Basis::sub_basis(uint64_t support) const
{
  if (auto it = subs_.find(support); it != subs_.end())
    return it->second;

  if (root_ != this)
    {
      const SubBasis& root_sub = root_->sub_basis(support);
      const Basis& bs_pref = root_sub.basis->prefix(order);
      // Create a non-owning aliasing shared_ptr pointing to the prefix cached on root_sub.basis
      std::shared_ptr<Basis> bs_ptr(root_sub.basis, const_cast<Basis*>(&bs_pref));
      std::vector<int> emb(root_sub.emb.begin(), root_sub.emb.begin() + bs_pref.M);
      return subs_.emplace(support, SubBasis {std::move(bs_ptr), std::move(emb)}).first->second;
    }

  const std::vector<int> vs = mask_vars(support);
  if (!vs.empty() && vs.back() >= nvars)
    throw std::out_of_range("Basis::sub_basis: support exceeds nvars");

  auto bs = std::make_shared<Basis>(static_cast<int>(vs.size()), order, false);
  std::vector<int> emb(static_cast<size_t>(bs->M));
  std::vector<int> e(static_cast<size_t>(nvars), 0);
  for (int j = 0; j < bs->M; j++)
    {
      std::ranges::fill(e, 0);
      const int* ej = bs->exponents(j);
      for (size_t p = 0; p < vs.size(); p++)
        e[vs[p]] = ej[p];
      emb[j] = index(e.data());
    }
  return subs_.emplace(support, SubBasis {std::move(bs), std::move(emb)}).first->second;
}

const Basis::SubBasis*
Basis::sub_for(uint64_t support) const
{
  if (nvars > 62 || support == full_mask())
    return nullptr;
  if (root_->subs_.contains(support))
    return &sub_basis(support);
  const double limit = kSubBasisMaxPairs * n_pairs_double(nvars, order);
  const int bc = std::popcount(support);
  if (root_->subs_.size() < kSubBasisCacheMax)
    {
      if (n_pairs_double(bc, order) <= limit)
        return &sub_basis(support);
      return nullptr;
    }
  uint64_t best = 0;
  int best_bc = nvars + 1;
  bool found = false;
  for (const auto& [s, _] : root_->subs_)
    {
      if ((s & support) == support)
        {
          const int sbc = std::popcount(s);
          if (sbc < best_bc && n_pairs_double(sbc, order) <= limit)
            {
              best = s;
              best_bc = sbc;
              found = true;
            }
        }
    }
  return found ? &sub_basis(best) : nullptr;
}

std::vector<double>
Basis::mul(std::span<const double> a, std::span<const double> b, int a_mindeg, int b_mindeg) const
{
  std::vector<double> out(static_cast<size_t>(M), 0.0);
  if (a_mindeg + b_mindeg > order)
    return out;
  ensure_products();

  const int a_lo = offsets[a_mindeg];
  const int b_lo = offsets[b_mindeg];
  int na = 0, nb = 0;
  for (int i = a_lo; i < M; i++)
    if (a[i] != 0.0)
      na++;
  for (int i = b_lo; i < M; i++)
    if (b[i] != 0.0)
      nb++;
  if (na == 0 || nb == 0)
    return out;

  const bool a_outer = (na <= nb);
  const std::span<const double> outer = a_outer ? a : b;
  const std::span<const double> inner = a_outer ? b : a;
  const int out_lo = a_outer ? a_lo : b_lo;
  const int in_lo = a_outer ? b_lo : a_lo;
  const int in_mindeg = a_outer ? b_mindeg : a_mindeg;

  for (int ja = out_lo; ja < M; ja++)
    {
      const double av = outer[ja];
      if (av == 0.0)
        continue;
      const int rem = order - degree[ja];
      if (rem < in_mindeg)
        continue;
      const int jb_hi = offsets[rem + 1];
      const int* row = &ic[static_cast<size_t>(pair_start[ja])];
      for (int jb = in_lo; jb < jb_hi; jb++)
        {
          const double bv = inner[jb];
          if (bv != 0.0)
            out[row[jb]] += av * bv;
        }
    }
  return out;
}

std::vector<double>
Basis::mul_support(std::span<const double> a, std::span<const double> b, uint64_t support) const
{
  if (support == 0)
    {
      std::vector<double> out(static_cast<size_t>(M), 0.0);
      out[0] = a[0] * b[0];
      return out;
    }
  const SubBasis* sub = sub_for(support);
  if (!sub)
    return mul(a, b);

  const Basis& bs = *sub->basis;
  const int ms = bs.M;
  std::vector<double> as(static_cast<size_t>(ms)), bs_v(static_cast<size_t>(ms));
  for (int i = 0; i < ms; i++)
    {
      const int idx = sub->emb[i];
      as[i] = a[idx];
      bs_v[i] = b[idx];
    }
  const std::vector<double> prod = bs.mul(as, bs_v);
  std::vector<double> out(static_cast<size_t>(M), 0.0);
  for (int i = 0; i < ms; i++)
    out[sub->emb[i]] = prod[i];
  return out;
}

std::vector<double>
Basis::mul_hom(std::span<const double> a, int i, std::span<const double> b, int j) const
{
  if (i + j > order)
    return {};
  ensure_products();
  const int off_ij = offsets[i + j];
  const int nd = offsets[i + j + 1] - off_ij;
  std::vector<double> out(static_cast<size_t>(nd), 0.0);

  int na = 0, nb = 0;
  for (double v : a)
    if (v != 0.0)
      na++;
  for (double v : b)
    if (v != 0.0)
      nb++;
  if (na == 0 || nb == 0)
    return out;

  const bool swap_ab = (nb < na);
  const std::span<const double> outer = swap_ab ? b : a;
  const std::span<const double> inner = swap_ab ? a : b;
  const int off_out = offsets[swap_ab ? j : i];
  const int off_in = offsets[swap_ab ? i : j];
  const int n_out = static_cast<int>(outer.size());
  const int n_in = static_cast<int>(inner.size());

  for (int p = 0; p < n_out; p++)
    {
      const double av = outer[p];
      if (av == 0.0)
        continue;
      const int* row = &ic[static_cast<size_t>(pair_start[off_out + p] + off_in)];
      for (int q = 0; q < n_in; q++)
        {
          const double bv = inner[q];
          if (bv != 0.0)
            out[row[q] - off_ij] += av * bv;
        }
    }
  return out;
}

std::vector<double>
Basis::shift(std::span<const double> a, int i) const
{
  std::vector<double> out(static_cast<size_t>(M), 0.0);
  const int lo = offsets[order];
  for (int j = 0; j < lo; j++)
    out[lin[static_cast<size_t>(j) * static_cast<size_t>(nvars) + i]] = a[j];
  return out;
}

std::vector<double>
Basis::mul_linear(std::span<const double> a, const double* lf, int deg) const
{
  std::vector<double> out(static_cast<size_t>(M), 0.0);
  if (deg >= order)
    return out;
  for (int j = offsets[deg]; j < offsets[deg + 1]; j++)
    {
      const double av = a[j];
      if (av == 0.0)
        continue;
      const int* row = &lin[static_cast<size_t>(j) * static_cast<size_t>(nvars)];
      for (int i = 0; i < nvars; i++)
        if (lf[i] != 0.0)
          out[row[i]] += av * lf[i];
    }
  return out;
}

/*
 * Algebra (Euler-operator differential recurrences in sub-bases)
 */

namespace
{

enum class RecurrenceKind
{
  exp,
  log,
  pow
};

std::vector<double>
recurrence_in_basis(const Basis& B, std::span<const double> x, RecurrenceKind kind, double a)
{
  const int K = B.order;
  const double x0 = x[0];
  std::vector<double> y(static_cast<size_t>(B.M), 0.0);
  if (kind == RecurrenceKind::exp)
    y[0] = std::exp(x0);
  else if (kind == RecurrenceKind::log)
    y[0] = std::log(x0);
  else
    y[0] = std::pow(x0, a);

  for (int d = 1; d <= K; d++)
    {
      const int lo_d = B.offsets[d];
      const int nd = B.offsets[d + 1] - lo_d;
      std::vector<double> acc(static_cast<size_t>(nd), 0.0);
      if (kind == RecurrenceKind::log)
        for (int p = 0; p < nd; p++)
          acc[p] = static_cast<double>(d) * x[lo_d + p];

      for (int i = 1; i <= d; i++)
        {
          double w = 0.0;
          if (kind == RecurrenceKind::log)
            {
              if (i == d)
                continue;
              w = -static_cast<double>(d - i);
            }
          else if (kind == RecurrenceKind::exp)
            w = static_cast<double>(i);
          else
            w = a * static_cast<double>(i) - static_cast<double>(d - i);

          if (w == 0.0)
            continue;
          const int lo_i = B.offsets[i], n_i = B.offsets[i + 1] - lo_i;
          const int lo_j = B.offsets[d - i], n_j = B.offsets[d - i + 1] - lo_j;
          const auto prod = B.mul_hom(x.subspan(lo_i, n_i), i,
                                      std::span<const double>(y.data() + lo_j, n_j), d - i);
          for (int p = 0; p < nd; p++)
            acc[p] += w * prod[p];
        }
      const double denom = (kind == RecurrenceKind::exp) ? static_cast<double>(d)
                                                         : (static_cast<double>(d) * x0);
      for (int p = 0; p < nd; p++)
        y[lo_d + p] = acc[p] / denom;
    }
  return y;
}

std::pair<std::vector<double>, std::vector<double>>
coupled_trig_in_basis(const Basis& B, std::span<const double> x, bool hyperbolic)
{
  const int K = B.order;
  const double x0 = x[0];
  std::vector<double> s(static_cast<size_t>(B.M), 0.0);
  std::vector<double> c(static_cast<size_t>(B.M), 0.0);
  s[0] = hyperbolic ? std::sinh(x0) : std::sin(x0);
  c[0] = hyperbolic ? std::cosh(x0) : std::cos(x0);
  const double c_sign = hyperbolic ? 1.0 : -1.0;

  for (int d = 1; d <= K; d++)
    {
      const int lo_d = B.offsets[d];
      const int nd = B.offsets[d + 1] - lo_d;
      std::vector<double> s_acc(static_cast<size_t>(nd), 0.0);
      std::vector<double> c_acc(static_cast<size_t>(nd), 0.0);
      for (int i = 1; i <= d; i++)
        {
          const int lo_i = B.offsets[i], n_i = B.offsets[i + 1] - lo_i;
          const int lo_j = B.offsets[d - i], n_j = B.offsets[d - i + 1] - lo_j;
          const auto xi = x.subspan(lo_i, n_i);
          const auto ps = B.mul_hom(xi, i, std::span<const double>(c.data() + lo_j, n_j), d - i);
          const auto pc = B.mul_hom(xi, i, std::span<const double>(s.data() + lo_j, n_j), d - i);
          const double wi = static_cast<double>(i);
          for (int p = 0; p < nd; p++)
            {
              s_acc[p] += wi * ps[p];
              c_acc[p] += c_sign * wi * pc[p];
            }
        }
      const double inv_d = 1.0 / static_cast<double>(d);
      for (int p = 0; p < nd; p++)
        {
          s[lo_d + p] = s_acc[p] * inv_d;
          c[lo_d + p] = c_acc[p] * inv_d;
        }
    }
  return {std::move(s), std::move(c)};
}

std::vector<double>
quotient_in_basis(const Basis& B, std::span<const double> x, std::span<const double> y)
{
  const int K = B.order;
  const double inv_y0 = 1.0 / y[0];
  std::vector<double> q(static_cast<size_t>(B.M), 0.0);
  q[0] = x[0] * inv_y0;
  for (int d = 1; d <= K; d++)
    {
      const int lo_d = B.offsets[d];
      const int nd = B.offsets[d + 1] - lo_d;
      std::vector<double> acc(x.begin() + lo_d, x.begin() + lo_d + nd);
      for (int i = 1; i <= d; i++)
        {
          const int lo_i = B.offsets[i], n_i = B.offsets[i + 1] - lo_i;
          const int lo_j = B.offsets[d - i], n_j = B.offsets[d - i + 1] - lo_j;
          const auto prod = B.mul_hom(y.subspan(lo_i, n_i), i,
                                      std::span<const double>(q.data() + lo_j, n_j), d - i);
          for (int p = 0; p < nd; p++)
            acc[p] -= prod[p];
        }
      for (int p = 0; p < nd; p++)
        q[lo_d + p] = acc[p] * inv_y0;
    }
  return q;
}

std::vector<double>
run_unary_in_sub(const Basis& basis, const std::vector<double>& x, uint64_t support,
                 const std::function<std::vector<double>(const Basis&, std::span<const double>)>& fn)
{
  const uint64_t sup = (support == ~uint64_t {0}) ? basis.full_mask() : support;
  const Basis::SubBasis* sub = basis.sub_for(sup);
  if (!sub)
    return fn(basis, x);
  const Basis& bs = *sub->basis;
  std::vector<double> xs(static_cast<size_t>(bs.M));
  for (int i = 0; i < bs.M; i++)
    xs[i] = x[sub->emb[i]];
  const auto ys = fn(bs, xs);
  std::vector<double> out(static_cast<size_t>(basis.M), 0.0);
  for (int i = 0; i < bs.M; i++)
    out[sub->emb[i]] = ys[i];
  return out;
}

} // namespace

Algebra::Algebra(const Basis& basis_arg, int k_arg) :
    basis {basis_arg.prefix(k_arg)}, k {k_arg}, M {basis_arg.size(k_arg)}
{
}

std::vector<double>
Algebra::constant(double v) const
{
  std::vector<double> c(static_cast<size_t>(M), 0.0);
  c[0] = v;
  return c;
}

std::vector<double>
Algebra::variable(int i) const
{
  std::vector<double> c(static_cast<size_t>(M), 0.0);
  if (k >= 1)
    c[1 + i] = 1.0;
  return c;
}

std::vector<double>
Algebra::mul(const std::vector<double>& a, const std::vector<double>& b, uint64_t support) const
{
  const uint64_t sup = (support == ~uint64_t {0}) ? basis.full_mask() : support;
  return basis.mul_support(a, b, sup);
}

std::vector<double>
Algebra::quotient(const std::vector<double>& x, const std::vector<double>& y,
                  uint64_t support) const
{
  const uint64_t sup = (support == ~uint64_t {0}) ? basis.full_mask() : support;
  if (sup == 0)
    return constant(x[0] / y[0]);
  const Basis::SubBasis* sub = basis.sub_for(sup);
  if (!sub)
    return quotient_in_basis(basis, x, y);
  const Basis& bs = *sub->basis;
  std::vector<double> xs(static_cast<size_t>(bs.M)), ys(static_cast<size_t>(bs.M));
  for (int i = 0; i < bs.M; i++)
    {
      const int idx = sub->emb[i];
      xs[i] = x[idx];
      ys[i] = y[idx];
    }
  const auto qs = quotient_in_basis(bs, xs, ys);
  std::vector<double> out(static_cast<size_t>(M), 0.0);
  for (int i = 0; i < bs.M; i++)
    out[sub->emb[i]] = qs[i];
  return out;
}

std::vector<double>
Algebra::shift(const std::vector<double>& a, int i) const
{
  return basis.shift(a, i);
}

std::vector<double>
Algebra::mul_linear(const std::vector<double>& a, const double* lf, int deg) const
{
  return basis.mul_linear(a, lf, deg);
}

std::vector<double>
Algebra::exp(const std::vector<double>& x, uint64_t support) const
{
  if (support == 0)
    return constant(std::exp(x[0]));
  return run_unary_in_sub(basis, x, support, [](const Basis& B, std::span<const double> xs) {
    return recurrence_in_basis(B, xs, RecurrenceKind::exp, 0.0);
  });
}

std::vector<double>
Algebra::log(const std::vector<double>& x, uint64_t support) const
{
  if (support == 0)
    return constant(std::log(x[0]));
  return run_unary_in_sub(basis, x, support, [](const Basis& B, std::span<const double> xs) {
    return recurrence_in_basis(B, xs, RecurrenceKind::log, 0.0);
  });
}

std::vector<double>
Algebra::pow(const std::vector<double>& x, double a, uint64_t support) const
{
  if (support == 0)
    return constant(std::pow(x[0], a));
  if (a == std::floor(a) && a >= 0.0 && a <= 1e9)
    {
      int n = static_cast<int>(a);
      if (n == 0)
        return constant(1.0);
      if (n == 1)
        return x;
      // Binary exponentiation
      std::vector<double> base = x;
      std::vector<double> r;
      bool has_r = false;
      while (n > 0)
        {
          if (n & 1)
            {
              r = has_r ? mul(r, base, support) : base;
              has_r = true;
            }
          n >>= 1;
          if (n > 0)
            base = mul(base, base, support);
        }
      return r;
    }
  return run_unary_in_sub(basis, x, support, [a](const Basis& B, std::span<const double> xs) {
    return recurrence_in_basis(B, xs, RecurrenceKind::pow, a);
  });
}

std::pair<std::vector<double>, std::vector<double>>
Algebra::sincos(const std::vector<double>& x, uint64_t support) const
{
  if (support == 0)
    return {constant(std::sin(x[0])), constant(std::cos(x[0]))};
  const uint64_t sup = (support == ~uint64_t {0}) ? basis.full_mask() : support;
  const Basis::SubBasis* sub = basis.sub_for(sup);
  if (!sub)
    return coupled_trig_in_basis(basis, x, false);
  const Basis& bs = *sub->basis;
  std::vector<double> xs(static_cast<size_t>(bs.M));
  for (int i = 0; i < bs.M; i++)
    xs[i] = x[sub->emb[i]];
  auto [ss, cs] = coupled_trig_in_basis(bs, xs, false);
  std::vector<double> s_out(static_cast<size_t>(M), 0.0), c_out(static_cast<size_t>(M), 0.0);
  for (int i = 0; i < bs.M; i++)
    {
      s_out[sub->emb[i]] = ss[i];
      c_out[sub->emb[i]] = cs[i];
    }
  return {std::move(s_out), std::move(c_out)};
}

std::pair<std::vector<double>, std::vector<double>>
Algebra::sinhcosh(const std::vector<double>& x, uint64_t support) const
{
  if (support == 0)
    return {constant(std::sinh(x[0])), constant(std::cosh(x[0]))};
  const uint64_t sup = (support == ~uint64_t {0}) ? basis.full_mask() : support;
  const Basis::SubBasis* sub = basis.sub_for(sup);
  if (!sub)
    return coupled_trig_in_basis(basis, x, true);
  const Basis& bs = *sub->basis;
  std::vector<double> xs(static_cast<size_t>(bs.M));
  for (int i = 0; i < bs.M; i++)
    xs[i] = x[sub->emb[i]];
  auto [ss, cs] = coupled_trig_in_basis(bs, xs, true);
  std::vector<double> s_out(static_cast<size_t>(M), 0.0), c_out(static_cast<size_t>(M), 0.0);
  for (int i = 0; i < bs.M; i++)
    {
      s_out[sub->emb[i]] = ss[i];
      c_out[sub->emb[i]] = cs[i];
    }
  return {std::move(s_out), std::move(c_out)};
}

std::vector<double>
Algebra::sin(const std::vector<double>& x, uint64_t support) const
{
  return sincos(x, support).first;
}

std::vector<double>
Algebra::cos(const std::vector<double>& x, uint64_t support) const
{
  return sincos(x, support).second;
}

std::vector<double>
Algebra::sinh(const std::vector<double>& x, uint64_t support) const
{
  return sinhcosh(x, support).first;
}

std::vector<double>
Algebra::cosh(const std::vector<double>& x, uint64_t support) const
{
  return sinhcosh(x, support).second;
}

/*
 * EquationTape (TPSA-optimized SSA tape lowered from TapeFun or DynareModel)
 */

bool
EquationTape::is_binary_slot_op(Op op) noexcept
{
  switch (op)
    {
    case Op::add:
    case Op::sub:
    case Op::mul:
    case Op::div:
    case Op::pow:
    case Op::max:
    case Op::min:
    case Op::lt:
    case Op::gt:
    case Op::le:
    case Op::ge:
    case Op::eq:
    case Op::ne:
      return true;
    default:
      return false;
    }
}

EquationTape::EquationTape(const DynareModel& model, std::span<const double> params)
{
  const tape::TapeFun tf = build_dynamic_tape(model, /*derivs_order=*/0, params,
                                              /*include_labels=*/false);
  build_from_tapefun(tf, params);
}

EquationTape::EquationTape(const tape::TapeFun& tf, std::span<const double> params)
{
  build_from_tapefun(tf, params);
}

void
EquationTape::build_from_tapefun(const tape::TapeFun& tf, std::span<const double> params)
{
  if (tf.inputs.size() < 4)
    throw ModelSemanticException(
        "Perturbation: TapeFun must have at least 4 input groups (y_future, y_curr, y_past, exo)");
  n_endo = tf.inputs[0].flat_size();
  n_exo = tf.inputs[3].flat_size();
  if (tf.inputs[1].flat_size() != n_endo || tf.inputs[2].flat_size() != n_endo)
    throw ModelSemanticException(
        "Perturbation: y_future, y_curr, y_past must have identical sizes");
  int group_params = -1;
  for (size_t g = 4; g < tf.inputs.size(); g++)
    {
      if (tf.inputs[g].name == "params")
        group_params = static_cast<int>(g);
      else if (tf.inputs[g].flat_size() > 0)
        throw ModelSemanticException("Perturbation: unsupported input group '" + tf.inputs[g].name
                                     + "'");
    }

  n_inputs = 3 * n_endo + n_exo;
  n_outputs = tf.outputs.empty() ? n_endo : tf.outputs[0].flat_size();

  // Support tiers: y+ (lead) = 3, y0 (curr) = 2, y- (lag) = 1, e (shock) = 1
  std::vector<int> tiers(static_cast<size_t>(n_inputs), 1);
  for (int i = 0; i < n_endo; i++)
    tiers[i] = 3;
  for (int i = 0; i < n_endo; i++)
    tiers[n_endo + i] = 2;

  std::vector<Inst> raw_ops;
  using InstKey = std::tuple<uint8_t, int, int, uint64_t>;
  std::map<InstKey, int> cse;

  auto canon_bits = [](double v) -> uint64_t {
    if (v == 0.0)
      v = 0.0;
    return std::bit_cast<uint64_t>(v);
  };

  auto emit = [&](Op op, int a, int b, double c, int tier) -> int {
    const InstKey key {static_cast<uint8_t>(op), a, b, canon_bits(c)};
    if (auto it = cse.find(key); it != cse.end())
      return it->second;
    const int slot = n_inputs + static_cast<int>(raw_ops.size());
    raw_ops.push_back({op, a, b, c});
    tiers.push_back(tier);
    cse.emplace(key, slot);
    return slot;
  };

  struct SymVal
  {
    bool is_slot {false};
    int slot {-1};
    double val {0.0};
  };

  auto mk_const = [](double v) -> SymVal { return {false, -1, v}; };
  auto mk_slot = [](int s) -> SymVal { return {true, s, 0.0}; };

  auto sym_neg = [&](SymVal a) -> SymVal {
    if (!a.is_slot)
      return mk_const(-a.val);
    return mk_slot(emit(Op::neg, a.slot, -1, 0.0, tiers[a.slot]));
  };

  auto sym_add = [&](SymVal a, SymVal b) -> SymVal {
    if (!a.is_slot && !b.is_slot)
      return mk_const(a.val + b.val);
    if (!a.is_slot)
      {
        if (a.val == 0.0)
          return b;
        return mk_slot(emit(Op::add_c, b.slot, -1, a.val, tiers[b.slot]));
      }
    if (!b.is_slot)
      {
        if (b.val == 0.0)
          return a;
        return mk_slot(emit(Op::add_c, a.slot, -1, b.val, tiers[a.slot]));
      }
    int sa = a.slot, sb = b.slot;
    if (sa > sb)
      std::swap(sa, sb);
    return mk_slot(emit(Op::add, sa, sb, 0.0, std::max(tiers[sa], tiers[sb])));
  };

  auto sym_sub = [&](SymVal a, SymVal b) -> SymVal {
    if (!a.is_slot && !b.is_slot)
      return mk_const(a.val - b.val);
    if (!b.is_slot)
      {
        if (b.val == 0.0)
          return a;
        return mk_slot(emit(Op::add_c, a.slot, -1, -b.val, tiers[a.slot]));
      }
    if (!a.is_slot)
      {
        if (a.val == 0.0)
          return sym_neg(b);
        return mk_slot(emit(Op::rsub_c, b.slot, -1, a.val, tiers[b.slot]));
      }
    if (a.slot == b.slot)
      return mk_const(0.0);
    return mk_slot(emit(Op::sub, a.slot, b.slot, 0.0, std::max(tiers[a.slot], tiers[b.slot])));
  };

  auto sym_mul = [&](SymVal a, SymVal b) -> SymVal {
    if (!a.is_slot && !b.is_slot)
      return mk_const(a.val * b.val);
    if (!a.is_slot)
      {
        if (a.val == 0.0)
          return mk_const(0.0);
        if (a.val == 1.0)
          return b;
        if (a.val == -1.0)
          return sym_neg(b);
        return mk_slot(emit(Op::mul_c, b.slot, -1, a.val, tiers[b.slot]));
      }
    if (!b.is_slot)
      {
        if (b.val == 0.0)
          return mk_const(0.0);
        if (b.val == 1.0)
          return a;
        if (b.val == -1.0)
          return sym_neg(a);
        return mk_slot(emit(Op::mul_c, a.slot, -1, b.val, tiers[a.slot]));
      }
    if (a.slot == b.slot)
      return mk_slot(emit(Op::sqr, a.slot, -1, 0.0, tiers[a.slot]));
    int sa = a.slot, sb = b.slot;
    if (sa > sb)
      std::swap(sa, sb);
    return mk_slot(emit(Op::mul, sa, sb, 0.0, std::max(tiers[sa], tiers[sb])));
  };

  auto sym_div = [&](SymVal a, SymVal b) -> SymVal {
    if (!a.is_slot && !b.is_slot)
      return mk_const(a.val / b.val);
    if (!b.is_slot)
      {
        if (b.val == 1.0)
          return a;
        if (b.val == -1.0)
          return sym_neg(a);
        return mk_slot(emit(Op::mul_c, a.slot, -1, 1.0 / b.val, tiers[a.slot]));
      }
    if (!a.is_slot)
      {
        if (a.val == 0.0)
          return mk_const(0.0);
        int inv = emit(Op::pow_c, b.slot, -1, -1.0, tiers[b.slot]);
        if (a.val == 1.0)
          return mk_slot(inv);
        if (a.val == -1.0)
          return mk_slot(emit(Op::neg, inv, -1, 0.0, tiers[inv]));
        return mk_slot(emit(Op::mul_c, inv, -1, a.val, tiers[inv]));
      }
    return mk_slot(emit(Op::div, a.slot, b.slot, 0.0, std::max(tiers[a.slot], tiers[b.slot])));
  };

  auto sym_pow = [&](SymVal a, SymVal b) -> SymVal {
    if (!a.is_slot && !b.is_slot)
      return mk_const(std::pow(a.val, b.val));
    if (!b.is_slot)
      {
        const double p = b.val;
        if (p == 0.0)
          return mk_const(1.0);
        if (p == 1.0)
          return a;
        if (p == 2.0)
          return mk_slot(emit(Op::sqr, a.slot, -1, 0.0, tiers[a.slot]));
        if (p == std::floor(p) && p >= 3.0 && p <= 8.0)
          {
            // Small positive integer power via binary exponentiation
            int k = static_cast<int>(p);
            SymVal base = a;
            SymVal res = mk_const(1.0);
            bool has_r = false;
            while (k > 0)
              {
                if (k & 1)
                  {
                    res = has_r ? sym_mul(res, base) : base;
                    has_r = true;
                  }
                k >>= 1;
                if (k > 0)
                  base = sym_mul(base, base);
              }
            return res;
          }
        return mk_slot(emit(Op::pow_c, a.slot, -1, p, tiers[a.slot]));
      }
    if (!a.is_slot)
      return mk_slot(emit(Op::rpow_c, b.slot, -1, a.val, tiers[b.slot]));
    return mk_slot(emit(Op::pow, a.slot, b.slot, 0.0, std::max(tiers[a.slot], tiers[b.slot])));
  };

  const int m_id = tf.max_id();
  std::vector<SymVal> reg(static_cast<size_t>(std::max(m_id + 1, 0)));
  std::vector<SymVal> out_vals(static_cast<size_t>(n_outputs), mk_const(0.0));
  std::vector<bool> out_set(static_cast<size_t>(n_outputs), false);
  const int group_offsets[4] = {0, n_endo, 2 * n_endo, 3 * n_endo};

  for (const tape::Node& nd : tf)
    {
      using tape::Opcode;
      switch (nd.op)
        {
        case Opcode::const_:
          reg[nd.id] = mk_const(nd.value);
          break;
        case Opcode::in:
          if (nd.group >= 0 && nd.group < 4)
            reg[nd.id] = mk_slot(group_offsets[nd.group] + nd.a);
          else if (nd.group == group_params)
            {
              if (params.empty())
                throw ModelSemanticException(
                    "Perturbation: TapeFun references symbolic params; fold constants or pass "
                    "params");
              if (nd.a < 0 || static_cast<size_t>(nd.a) >= params.size())
                throw ModelSemanticException("Perturbation: parameter index out of range");
              reg[nd.id] = mk_const(params[nd.a]);
            }
          else
            throw ModelSemanticException("Perturbation: unsupported TapeFun input group");
          break;
        case Opcode::out:
          if (nd.group == 0)
            {
              if (nd.coords.empty())
                throw ModelSemanticException("Perturbation: empty output coordinates");
              const int eq = nd.coords[0];
              if (out_set[eq])
                out_vals[eq] = sym_add(out_vals[eq], reg[nd.a]);
              else
                {
                  out_vals[eq] = reg[nd.a];
                  out_set[eq] = true;
                }
            }
          break;
        case Opcode::steady_state:
          if (!reg[nd.a].is_slot)
            reg[nd.id] = reg[nd.a];
          else
            {
              has_steady_state = true;
              reg[nd.id] = mk_slot(emit(Op::steady_state, reg[nd.a].slot, -1, 0.0, 0));
            }
          break;
        case Opcode::neg:
          reg[nd.id] = sym_neg(reg[nd.a]);
          break;
        case Opcode::add:
          reg[nd.id] = sym_add(reg[nd.a], reg[nd.b]);
          break;
        case Opcode::sub:
          reg[nd.id] = sym_sub(reg[nd.a], reg[nd.b]);
          break;
        case Opcode::mul:
          reg[nd.id] = sym_mul(reg[nd.a], reg[nd.b]);
          break;
        case Opcode::div:
          reg[nd.id] = sym_div(reg[nd.a], reg[nd.b]);
          break;
        case Opcode::pow:
          reg[nd.id] = sym_pow(reg[nd.a], reg[nd.b]);
          break;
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
        case Opcode::sinh:
        case Opcode::cosh:
        case Opcode::tanh:
          {
            const SymVal va = reg[nd.a];
            if (!va.is_slot)
              reg[nd.id] = mk_const(tape::eval_unary_op(nd.op, va.val));
            else if (nd.op == Opcode::sqrt)
              reg[nd.id] = mk_slot(emit(Op::pow_c, va.slot, -1, 0.5, tiers[va.slot]));
            else if (nd.op == Opcode::cbrt)
              reg[nd.id] = mk_slot(emit(Op::pow_c, va.slot, -1, 1.0 / 3.0, tiers[va.slot]));
            else
              {
                Op eop = Op::exp;
                switch (nd.op)
                  {
                  case Opcode::exp: eop = Op::exp; break;
                  case Opcode::log: eop = Op::log; break;
                  case Opcode::log10: eop = Op::log10; break;
                  case Opcode::abs: eop = Op::abs; break;
                  case Opcode::sign: eop = Op::sign; break;
                  case Opcode::sin: eop = Op::sin; break;
                  case Opcode::cos: eop = Op::cos; break;
                  case Opcode::tan: eop = Op::tan; break;
                  case Opcode::sinh: eop = Op::sinh; break;
                  case Opcode::cosh: eop = Op::cosh; break;
                  case Opcode::tanh: eop = Op::tanh; break;
                  default: break;
                  }
                reg[nd.id] = mk_slot(emit(eop, va.slot, -1, 0.0, tiers[va.slot]));
              }
            break;
          }
        case Opcode::max:
        case Opcode::min:
        case Opcode::lt:
        case Opcode::gt:
        case Opcode::le:
        case Opcode::ge:
        case Opcode::eq:
        case Opcode::ne:
          {
            const SymVal va = reg[nd.a], vb = reg[nd.b];
            if (!va.is_slot && !vb.is_slot)
              reg[nd.id] = mk_const(tape::eval_binary_op(nd.op, va.val, vb.val));
            else
              {
                // Materialize constant operand if one side is scalar
                auto to_slot = [&](SymVal v) {
                  if (v.is_slot)
                    return v.slot;
                  // Constant expressed via add_c on dummy? Better: keep a constant via sub(0,0)+c?
                  // Simplest: store constant using add_c from slot 0? No, emit needs a slot.
                  // Just materialize via mul_c(0, 0.0) + v if n_inputs > 0.
                  const int z = emit(Op::mul_c, 0, -1, 0.0, 0);
                  return (v.val == 0.0) ? z : emit(Op::add_c, z, -1, v.val, 0);
                };
                const int sa = to_slot(va);
                const int sb = to_slot(vb);
                Op eop = Op::max;
                switch (nd.op)
                  {
                  case Opcode::max: eop = Op::max; break;
                  case Opcode::min: eop = Op::min; break;
                  case Opcode::lt: eop = Op::lt; break;
                  case Opcode::gt: eop = Op::gt; break;
                  case Opcode::le: eop = Op::le; break;
                  case Opcode::ge: eop = Op::ge; break;
                  case Opcode::eq: eop = Op::eq; break;
                  case Opcode::ne: eop = Op::ne; break;
                  default: break;
                  }
                reg[nd.id] = mk_slot(emit(eop, sa, sb, 0.0, std::max(tiers[sa], tiers[sb])));
              }
            break;
          }
        default:
          throw ModelSemanticException("Perturbation: unsupported opcode '"
                                       + std::string(tape::to_string(nd.op))
                                       + "' on power series");
        }
    }

  std::vector<OutputRef> raw_outputs(static_cast<size_t>(n_outputs));
  for (int i = 0; i < n_outputs; i++)
    raw_outputs[i] = {out_vals[i].is_slot, out_vals[i].slot, out_vals[i].val};

  optimize(raw_ops, tiers, raw_outputs);
}

void
EquationTape::optimize(std::vector<Inst>& raw_ops, std::vector<int>& tiers,
                       std::vector<OutputRef>& raw_outputs)
{
  auto prune_dead = [&](std::vector<Inst>& ops_in, std::vector<int>& tiers_in,
                        std::vector<OutputRef>& outs_in) {
    const int tot = n_inputs + static_cast<int>(ops_in.size());
    std::vector<uint8_t> live(static_cast<size_t>(tot), 0);
    for (const auto& o : outs_in)
      if (o.is_slot)
        live[o.slot] = 1;
    for (int idx = static_cast<int>(ops_in.size()) - 1; idx >= 0; idx--)
      {
        if (!live[n_inputs + idx])
          continue;
        const Inst& ins = ops_in[idx];
        live[ins.a] = 1;
        if (is_binary_slot_op(ins.op))
          live[ins.b] = 1;
      }
    std::vector<int> remap(static_cast<size_t>(tot), -1);
    for (int i = 0; i < n_inputs; i++)
      remap[i] = i;
    std::vector<Inst> out_ops;
    std::vector<int> out_tiers(tiers_in.begin(), tiers_in.begin() + n_inputs);
    out_ops.reserve(ops_in.size());
    for (size_t idx = 0; idx < ops_in.size(); idx++)
      {
        const int old_s = n_inputs + static_cast<int>(idx);
        if (!live[old_s])
          continue;
        remap[old_s] = n_inputs + static_cast<int>(out_ops.size());
        out_tiers.push_back(tiers_in[old_s]);
        Inst ins = ops_in[idx];
        ins.a = remap[ins.a];
        if (is_binary_slot_op(ins.op))
          ins.b = remap[ins.b];
        out_ops.push_back(ins);
      }
    for (auto& o : outs_in)
      if (o.is_slot)
        o.slot = remap[o.slot];
    ops_in = std::move(out_ops);
    tiers_in = std::move(out_tiers);
  };

  // Pass 1: initial DCE
  prune_dead(raw_ops, tiers, raw_outputs);

  // Pass 2: support-tier-aware product reassociation + repeated factor squaring + CSE
  {
    const int tot = n_inputs + static_cast<int>(raw_ops.size());
    std::vector<int> use_count(static_cast<size_t>(tot), 0);
    std::vector<uint8_t> non_mul_use(static_cast<size_t>(tot), 0);
    for (const auto& o : raw_outputs)
      if (o.is_slot)
        {
          use_count[o.slot]++;
          non_mul_use[o.slot] = 1;
        }
    for (const auto& ins : raw_ops)
      {
        use_count[ins.a]++;
        if (is_binary_slot_op(ins.op))
          {
            use_count[ins.b]++;
            if (ins.op != Op::mul)
              {
                non_mul_use[ins.a] = 1;
                non_mul_use[ins.b] = 1;
              }
          }
        else
          non_mul_use[ins.a] = 1;
      }

    std::vector<uint8_t> mul_child(static_cast<size_t>(tot), 0);
    bool any_mul_child = false;
    for (size_t idx = 0; idx < raw_ops.size(); idx++)
      {
        const int s = n_inputs + static_cast<int>(idx);
        if (raw_ops[idx].op == Op::mul && use_count[s] == 1 && !non_mul_use[s])
          {
            mul_child[s] = 1;
            any_mul_child = true;
          }
      }

    if (any_mul_child)
      {
        std::vector<int> remap(static_cast<size_t>(tot));
        std::iota(remap.begin(), remap.end(), 0);
        std::vector<Inst> new_ops;
        std::vector<int> new_tiers(tiers.begin(), tiers.begin() + n_inputs);
        using InstKey = std::tuple<uint8_t, int, int, uint64_t>;
        std::map<InstKey, int> new_cse;

        auto emit_new = [&](Op op, int a, int b, double c, int tier) -> int {
          const double cc = (c == 0.0) ? 0.0 : c;
          const InstKey key {static_cast<uint8_t>(op), a, b, std::bit_cast<uint64_t>(cc)};
          if (auto it = new_cse.find(key); it != new_cse.end())
            return it->second;
          const int dst = n_inputs + static_cast<int>(new_ops.size());
          new_ops.push_back({op, a, b, cc});
          new_tiers.push_back(tier);
          new_cse.emplace(key, dst);
          return dst;
        };

        auto collect = [&](auto&& self, int slot, std::vector<int>& out) -> void {
          if (mul_child[slot])
            {
              const Inst& ins = raw_ops[slot - n_inputs];
              self(self, ins.a, out);
              self(self, ins.b, out);
            }
          else
            out.push_back(remap[slot]);
        };

        for (size_t idx = 0; idx < raw_ops.size(); idx++)
          {
            const int old_s = n_inputs + static_cast<int>(idx);
            if (mul_child[old_s])
              continue;
            const Inst& ins = raw_ops[idx];
            if (ins.op == Op::mul)
              {
                std::vector<int> factors;
                collect(collect, ins.a, factors);
                collect(collect, ins.b, factors);
                while (true)
                  {
                    std::ranges::sort(factors, [&](int x, int y) {
                      return std::tie(new_tiers[x], x) < std::tie(new_tiers[y], y);
                    });
                    std::vector<int> merged;
                    bool changed = false;
                    size_t i = 0;
                    while (i < factors.size())
                      {
                        if (i + 1 < factors.size() && factors[i] == factors[i + 1])
                          {
                            const int f = factors[i];
                            merged.push_back(emit_new(Op::sqr, f, -1, 0.0, new_tiers[f]));
                            i += 2;
                            changed = true;
                          }
                        else
                          {
                            merged.push_back(factors[i]);
                            i++;
                          }
                      }
                    factors = std::move(merged);
                    if (!changed || factors.size() == 1)
                      break;
                  }
                int acc = factors[0];
                for (size_t i = 1; i < factors.size(); i++)
                  {
                    int x = acc, y = factors[i];
                    if (x > y)
                      std::swap(x, y);
                    acc = emit_new(Op::mul, x, y, 0.0, std::max(new_tiers[x], new_tiers[y]));
                  }
                remap[old_s] = acc;
              }
            else if (is_binary_slot_op(ins.op))
              {
                int ra = remap[ins.a], rb = remap[ins.b];
                if (ins.op == Op::add && ra > rb)
                  std::swap(ra, rb);
                remap[old_s] = emit_new(ins.op, ra, rb, ins.c, std::max(new_tiers[ra], new_tiers[rb]));
              }
            else
              {
                const int ra = remap[ins.a];
                const int t = (ins.op == Op::steady_state) ? 0 : new_tiers[ra];
                remap[old_s] = emit_new(ins.op, ra, -1, ins.c, t);
              }
          }
        for (auto& o : raw_outputs)
          if (o.is_slot)
            o.slot = remap[o.slot];
        raw_ops = std::move(new_ops);
        tiers = std::move(new_tiers);
      }
  }

  // Pass 3: final DCE + compaction + liveness-based free_after lists
  prune_dead(raw_ops, tiers, raw_outputs);
  ops_ = std::move(raw_ops);
  outputs_ = std::move(raw_outputs);
  n_slots = n_inputs + static_cast<int>(ops_.size());

  std::vector<int> last_use(static_cast<size_t>(n_slots), -1);
  for (int idx = 0; idx < static_cast<int>(ops_.size()); idx++)
    {
      const Inst& ins = ops_[idx];
      if (ins.a >= n_inputs)
        last_use[ins.a] = idx;
      if (is_binary_slot_op(ins.op) && ins.b >= n_inputs)
        last_use[ins.b] = idx;
    }
  const int n_ops = static_cast<int>(ops_.size());
  for (const auto& o : outputs_)
    if (o.is_slot && o.slot >= n_inputs)
      last_use[o.slot] = n_ops; // live until output extraction

  free_after_.assign(ops_.size(), {});
  for (int s = n_inputs; s < n_slots; s++)
    if (last_use[s] >= 0 && last_use[s] < n_ops)
      free_after_[last_use[s]].push_back(s);
}

std::vector<double>
EquationTape::run_float_slots(std::span<const double> args,
                              const std::vector<double>* ss_slots) const
{
  std::vector<double> vals(static_cast<size_t>(n_slots), 0.0);
  for (int i = 0; i < n_inputs; i++)
    vals[i] = args[i];

  int dst = n_inputs;
  for (const Inst& ins : ops_)
    {
      switch (ins.op)
        {
        case Op::add: vals[dst] = vals[ins.a] + vals[ins.b]; break;
        case Op::sub: vals[dst] = vals[ins.a] - vals[ins.b]; break;
        case Op::mul: vals[dst] = vals[ins.a] * vals[ins.b]; break;
        case Op::div: vals[dst] = vals[ins.a] / vals[ins.b]; break;
        case Op::pow: vals[dst] = std::pow(vals[ins.a], vals[ins.b]); break;
        case Op::neg: vals[dst] = -vals[ins.a]; break;
        case Op::sqr: vals[dst] = vals[ins.a] * vals[ins.a]; break;
        case Op::add_c: vals[dst] = vals[ins.a] + ins.c; break;
        case Op::rsub_c: vals[dst] = ins.c - vals[ins.a]; break;
        case Op::mul_c: vals[dst] = vals[ins.a] * ins.c; break;
        case Op::pow_c:
          if (ins.c == -1.0)
            vals[dst] = 1.0 / vals[ins.a];
          else if (ins.c == 0.5)
            vals[dst] = std::sqrt(vals[ins.a]);
          else
            vals[dst] = std::pow(vals[ins.a], ins.c);
          break;
        case Op::rpow_c: vals[dst] = std::pow(ins.c, vals[ins.a]); break;
        case Op::exp: vals[dst] = std::exp(vals[ins.a]); break;
        case Op::log: vals[dst] = std::log(vals[ins.a]); break;
        case Op::log10: vals[dst] = std::log10(vals[ins.a]); break;
        case Op::sqrt: vals[dst] = std::sqrt(vals[ins.a]); break;
        case Op::cbrt: vals[dst] = std::cbrt(vals[ins.a]); break;
        case Op::abs: vals[dst] = std::abs(vals[ins.a]); break;
        case Op::sign:
          vals[dst] = (vals[ins.a] > 0.0) ? 1.0 : ((vals[ins.a] < 0.0) ? -1.0 : 0.0);
          break;
        case Op::sin: vals[dst] = std::sin(vals[ins.a]); break;
        case Op::cos: vals[dst] = std::cos(vals[ins.a]); break;
        case Op::tan: vals[dst] = std::tan(vals[ins.a]); break;
        case Op::sinh: vals[dst] = std::sinh(vals[ins.a]); break;
        case Op::cosh: vals[dst] = std::cosh(vals[ins.a]); break;
        case Op::tanh: vals[dst] = std::tanh(vals[ins.a]); break;
        case Op::max: vals[dst] = std::max(vals[ins.a], vals[ins.b]); break;
        case Op::min: vals[dst] = std::min(vals[ins.a], vals[ins.b]); break;
        case Op::lt: vals[dst] = static_cast<double>(vals[ins.a] < vals[ins.b]); break;
        case Op::gt: vals[dst] = static_cast<double>(vals[ins.a] > vals[ins.b]); break;
        case Op::le: vals[dst] = static_cast<double>(vals[ins.a] <= vals[ins.b]); break;
        case Op::ge: vals[dst] = static_cast<double>(vals[ins.a] >= vals[ins.b]); break;
        case Op::eq: vals[dst] = static_cast<double>(vals[ins.a] == vals[ins.b]); break;
        case Op::ne: vals[dst] = static_cast<double>(vals[ins.a] != vals[ins.b]); break;
        case Op::steady_state:
          vals[dst] = ss_slots ? (*ss_slots)[ins.a] : vals[ins.a];
          break;
        }
      dst++;
    }
  return vals;
}

std::vector<double>
EquationTape::eval_float(std::span<const double> args) const
{
  std::vector<double> ss_slots;
  const std::vector<double>* ss_ptr = nullptr;
  if (has_steady_state)
    {
      if (static_cast<int>(steady_state.size()) != n_inputs)
        throw EvaluationException("Perturbation: steady state not set for STEADY_STATE operator");
      ss_slots = run_float_slots(steady_state, nullptr);
      ss_ptr = &ss_slots;
    }
  const auto vals = run_float_slots(args, ss_ptr);
  std::vector<double> out(static_cast<size_t>(n_outputs));
  for (int i = 0; i < n_outputs; i++)
    out[i] = outputs_[i].is_slot ? vals[outputs_[i].slot] : outputs_[i].value;
  return out;
}

std::pair<Eigen::VectorXd, Matrix>
EquationTape::eval_dual(std::span<const double> point) const
{
  std::vector<double> ss_slots;
  const std::vector<double>* ss_ptr = nullptr;
  if (has_steady_state)
    {
      if (static_cast<int>(steady_state.size()) != n_inputs)
        throw EvaluationException("Perturbation: steady state not set for STEADY_STATE operator");
      ss_slots = run_float_slots(steady_state, nullptr);
      ss_ptr = &ss_slots;
    }

  std::vector<double> vals(static_cast<size_t>(n_slots), 0.0);
  RowMatrix grads = RowMatrix::Zero(n_slots, n_inputs);
  for (int i = 0; i < n_inputs; i++)
    {
      vals[i] = point[i];
      grads(i, i) = 1.0;
    }

  int dst = n_inputs;
  for (const Inst& ins : ops_)
    {
      switch (ins.op)
        {
        case Op::add:
          vals[dst] = vals[ins.a] + vals[ins.b];
          grads.row(dst) = grads.row(ins.a) + grads.row(ins.b);
          break;
        case Op::sub:
          vals[dst] = vals[ins.a] - vals[ins.b];
          grads.row(dst) = grads.row(ins.a) - grads.row(ins.b);
          break;
        case Op::mul:
          {
            const double va = vals[ins.a], vb = vals[ins.b];
            vals[dst] = va * vb;
            grads.row(dst) = va * grads.row(ins.b) + vb * grads.row(ins.a);
            break;
          }
        case Op::div:
          {
            const double va = vals[ins.a], vb = vals[ins.b];
            const double v = va / vb;
            vals[dst] = v;
            grads.row(dst) = (grads.row(ins.a) - v * grads.row(ins.b)) / vb;
            break;
          }
        case Op::pow:
          {
            const double va = vals[ins.a], vb = vals[ins.b];
            const double v = std::pow(va, vb);
            vals[dst] = v;
            const double da = vb * std::pow(va, vb - 1.0);
            const double db = (va > 0.0)
                                  ? (v * std::log(va))
                                  : ((va == 0.0 && vb > 0.0)
                                         ? 0.0
                                         : std::numeric_limits<double>::quiet_NaN());
            grads.row(dst) = da * grads.row(ins.a) + db * grads.row(ins.b);
            break;
          }
        case Op::neg:
          vals[dst] = -vals[ins.a];
          grads.row(dst) = -grads.row(ins.a);
          break;
        case Op::sqr:
          {
            const double va = vals[ins.a];
            vals[dst] = va * va;
            grads.row(dst) = (2.0 * va) * grads.row(ins.a);
            break;
          }
        case Op::add_c:
          vals[dst] = vals[ins.a] + ins.c;
          grads.row(dst) = grads.row(ins.a);
          break;
        case Op::rsub_c:
          vals[dst] = ins.c - vals[ins.a];
          grads.row(dst) = -grads.row(ins.a);
          break;
        case Op::mul_c:
          vals[dst] = vals[ins.a] * ins.c;
          grads.row(dst) = ins.c * grads.row(ins.a);
          break;
        case Op::pow_c:
          {
            const double va = vals[ins.a];
            if (ins.c == -1.0)
              {
                const double v = 1.0 / va;
                vals[dst] = v;
                grads.row(dst) = (-v * v) * grads.row(ins.a);
              }
            else if (ins.c == 0.5)
              {
                const double v = std::sqrt(va);
                vals[dst] = v;
                grads.row(dst) = (0.5 / v) * grads.row(ins.a);
              }
            else
              {
                vals[dst] = std::pow(va, ins.c);
                grads.row(dst) = (ins.c * std::pow(va, ins.c - 1.0)) * grads.row(ins.a);
              }
            break;
          }
        case Op::rpow_c:
          {
            const double va = vals[ins.a];
            const double v = std::pow(ins.c, va);
            vals[dst] = v;
            grads.row(dst) = (v * std::log(ins.c)) * grads.row(ins.a);
            break;
          }
        case Op::exp:
          {
            const double v = std::exp(vals[ins.a]);
            vals[dst] = v;
            grads.row(dst) = v * grads.row(ins.a);
            break;
          }
        case Op::log:
          {
            const double va = vals[ins.a];
            vals[dst] = std::log(va);
            grads.row(dst) = grads.row(ins.a) / va;
            break;
          }
        case Op::log10:
          {
            const double va = vals[ins.a];
            vals[dst] = std::log10(va);
            grads.row(dst) = grads.row(ins.a) / (va * std::numbers::ln10);
            break;
          }
        case Op::sqrt:
          {
            const double v = std::sqrt(vals[ins.a]);
            vals[dst] = v;
            grads.row(dst) = (0.5 / v) * grads.row(ins.a);
            break;
          }
        case Op::cbrt:
          {
            const double v = std::cbrt(vals[ins.a]);
            vals[dst] = v;
            grads.row(dst) = (1.0 / (3.0 * v * v)) * grads.row(ins.a);
            break;
          }
        case Op::abs:
          {
            const double va = vals[ins.a];
            vals[dst] = std::abs(va);
            if (va < 0.0)
              grads.row(dst) = -grads.row(ins.a);
            else
              grads.row(dst) = grads.row(ins.a);
            break;
          }
        case Op::sign:
          vals[dst] = (vals[ins.a] > 0.0) ? 1.0 : ((vals[ins.a] < 0.0) ? -1.0 : 0.0);
          break;
        case Op::sin:
          vals[dst] = std::sin(vals[ins.a]);
          grads.row(dst) = std::cos(vals[ins.a]) * grads.row(ins.a);
          break;
        case Op::cos:
          vals[dst] = std::cos(vals[ins.a]);
          grads.row(dst) = (-std::sin(vals[ins.a])) * grads.row(ins.a);
          break;
        case Op::tan:
          {
            const double t = std::tan(vals[ins.a]);
            vals[dst] = t;
            grads.row(dst) = (1.0 + t * t) * grads.row(ins.a);
            break;
          }
        case Op::sinh:
          vals[dst] = std::sinh(vals[ins.a]);
          grads.row(dst) = std::cosh(vals[ins.a]) * grads.row(ins.a);
          break;
        case Op::cosh:
          vals[dst] = std::cosh(vals[ins.a]);
          grads.row(dst) = std::sinh(vals[ins.a]) * grads.row(ins.a);
          break;
        case Op::tanh:
          {
            const double t = std::tanh(vals[ins.a]);
            vals[dst] = t;
            grads.row(dst) = (1.0 - t * t) * grads.row(ins.a);
            break;
          }
        case Op::max:
          if (vals[ins.a] >= vals[ins.b])
            {
              vals[dst] = vals[ins.a];
              grads.row(dst) = grads.row(ins.a);
            }
          else
            {
              vals[dst] = vals[ins.b];
              grads.row(dst) = grads.row(ins.b);
            }
          break;
        case Op::min:
          if (vals[ins.a] <= vals[ins.b])
            {
              vals[dst] = vals[ins.a];
              grads.row(dst) = grads.row(ins.a);
            }
          else
            {
              vals[dst] = vals[ins.b];
              grads.row(dst) = grads.row(ins.b);
            }
          break;
        case Op::lt: vals[dst] = static_cast<double>(vals[ins.a] < vals[ins.b]); break;
        case Op::gt: vals[dst] = static_cast<double>(vals[ins.a] > vals[ins.b]); break;
        case Op::le: vals[dst] = static_cast<double>(vals[ins.a] <= vals[ins.b]); break;
        case Op::ge: vals[dst] = static_cast<double>(vals[ins.a] >= vals[ins.b]); break;
        case Op::eq: vals[dst] = static_cast<double>(vals[ins.a] == vals[ins.b]); break;
        case Op::ne: vals[dst] = static_cast<double>(vals[ins.a] != vals[ins.b]); break;
        case Op::steady_state:
          vals[dst] = ss_ptr ? (*ss_ptr)[ins.a] : vals[ins.a];
          break;
        }
      dst++;
    }

  Eigen::VectorXd r(n_outputs);
  Matrix J = Matrix::Zero(n_outputs, n_inputs);
  for (int i = 0; i < n_outputs; i++)
    {
      if (outputs_[i].is_slot)
        {
          r(i) = vals[outputs_[i].slot];
          J.row(i) = grads.row(outputs_[i].slot);
        }
      else
        r(i) = outputs_[i].value;
    }
  return {std::move(r), std::move(J)};
}

std::vector<Value>
EquationTape::eval_tps(const Algebra* alg, const std::vector<Value>& args) const
{
  std::vector<double> ss_slots;
  const std::vector<double>* ss_ptr = nullptr;
  if (has_steady_state)
    {
      if (static_cast<int>(steady_state.size()) != n_inputs)
        throw EvaluationException("Perturbation: steady state not set for STEADY_STATE operator");
      ss_slots = run_float_slots(steady_state, nullptr);
      ss_ptr = &ss_slots;
    }

  auto mk_scalar = [](double s) -> Value { return {true, s, 0ULL, {}}; };
  auto mk_series = [](std::vector<double> c, uint64_t sup) -> Value {
    return {false, 0.0, sup, std::move(c)};
  };
  auto head = [](const Value& v) -> double { return v.scalar ? v.s : v.c[0]; };
  auto scale = [&](const Value& a, double s) -> Value {
    if (a.scalar)
      return mk_scalar(a.s * s);
    if (s == 0.0)
      return mk_scalar(0.0);
    std::vector<double> c = a.c;
    for (double& x : c)
      x *= s;
    return mk_series(std::move(c), a.support);
  };
  auto add_val = [&](const Value& a, const Value& b, double sign) -> Value {
    if (a.scalar && b.scalar)
      return mk_scalar(a.s + sign * b.s);
    if (a.scalar)
      {
        std::vector<double> c = b.c;
        if (sign != 1.0)
          for (double& x : c)
            x *= sign;
        c[0] += a.s;
        return mk_series(std::move(c), b.support);
      }
    std::vector<double> c = a.c;
    if (b.scalar)
      {
        c[0] += sign * b.s;
        return mk_series(std::move(c), a.support);
      }
    for (size_t i = 0; i < c.size(); i++)
      c[i] += sign * b.c[i];
    return mk_series(std::move(c), a.support | b.support);
  };
  auto mul_val = [&](const Value& a, const Value& b) -> Value {
    if (a.scalar)
      return scale(b, a.s);
    if (b.scalar)
      return scale(a, b.s);
    if (a.support == 0)
      return scale(b, a.c[0]);
    if (b.support == 0)
      return scale(a, b.c[0]);
    const uint64_t sup = a.support | b.support;
    return mk_series(alg->mul(a.c, b.c, sup), sup);
  };
  auto div_val = [&](const Value& a, const Value& b) -> Value {
    if (b.scalar)
      return scale(a, 1.0 / b.s);
    if (b.support == 0)
      return scale(a, 1.0 / b.c[0]);
    if (a.scalar)
      return scale(mk_series(alg->pow(b.c, -1.0, b.support), b.support), a.s);
    const uint64_t sup = a.support | b.support;
    return mk_series(alg->quotient(a.c, b.c, sup), sup);
  };

  std::vector<Value> vals(static_cast<size_t>(n_slots));
  for (int i = 0; i < n_inputs; i++)
    vals[i] = args[i];

  const bool release = (alg != nullptr && alg->M >= 256);
  int dst = n_inputs;
  for (size_t idx = 0; idx < ops_.size(); idx++)
    {
      const Inst& ins = ops_[idx];
      switch (ins.op)
        {
        case Op::add:
          vals[dst] = add_val(vals[ins.a], vals[ins.b], 1.0);
          break;
        case Op::sub:
          vals[dst] = add_val(vals[ins.a], vals[ins.b], -1.0);
          break;
        case Op::mul:
          vals[dst] = mul_val(vals[ins.a], vals[ins.b]);
          break;
        case Op::div:
          vals[dst] = div_val(vals[ins.a], vals[ins.b]);
          break;
        case Op::pow:
          {
            const Value& a = vals[ins.a];
            const Value& b = vals[ins.b];
            if (a.scalar && b.scalar)
              vals[dst] = mk_scalar(std::pow(a.s, b.s));
            else if (b.scalar)
              vals[dst] = mk_series(alg->pow(a.c, b.s, a.support), a.support);
            else if (b.support == 0)
              vals[dst] = mk_series(alg->pow(a.c, b.c[0], a.support), a.support);
            else
              {
                const Value la = a.scalar ? mk_scalar(std::log(a.s))
                                          : mk_series(alg->log(a.c, a.support), a.support);
                const Value prod = mul_val(la, b);
                vals[dst] = prod.scalar ? mk_scalar(std::exp(prod.s))
                                        : mk_series(alg->exp(prod.c, prod.support), prod.support);
              }
            break;
          }
        case Op::neg:
          vals[dst] = scale(vals[ins.a], -1.0);
          break;
        case Op::sqr:
          vals[dst] = mul_val(vals[ins.a], vals[ins.a]);
          break;
        case Op::add_c:
          vals[dst] = add_val(vals[ins.a], mk_scalar(ins.c), 1.0);
          break;
        case Op::rsub_c:
          vals[dst] = add_val(mk_scalar(ins.c), vals[ins.a], -1.0);
          break;
        case Op::mul_c:
          vals[dst] = scale(vals[ins.a], ins.c);
          break;
        case Op::pow_c:
          {
            const Value& a = vals[ins.a];
            if (a.scalar)
              vals[dst] = mk_scalar(std::pow(a.s, ins.c));
            else
              vals[dst] = mk_series(alg->pow(a.c, ins.c, a.support), a.support);
            break;
          }
        case Op::rpow_c:
          {
            const Value& a = vals[ins.a];
            if (a.scalar)
              vals[dst] = mk_scalar(std::pow(ins.c, a.s));
            else
              {
                const Value scaled = scale(a, std::log(ins.c));
                vals[dst] = mk_series(alg->exp(scaled.c, scaled.support), scaled.support);
              }
            break;
          }
        case Op::exp:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::exp(a.s))
                                 : mk_series(alg->exp(a.c, a.support), a.support);
            break;
          }
        case Op::log:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::log(a.s))
                                 : mk_series(alg->log(a.c, a.support), a.support);
            break;
          }
        case Op::log10:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar
                            ? mk_scalar(std::log10(a.s))
                            : scale(mk_series(alg->log(a.c, a.support), a.support),
                                    1.0 / std::numbers::ln10);
            break;
          }
        case Op::sqrt:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::sqrt(a.s))
                                 : mk_series(alg->pow(a.c, 0.5, a.support), a.support);
            break;
          }
        case Op::cbrt:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::cbrt(a.s))
                                 : mk_series(alg->pow(a.c, 1.0 / 3.0, a.support), a.support);
            break;
          }
        case Op::abs:
          {
            const Value& a = vals[ins.a];
            vals[dst] = (head(a) < 0.0) ? scale(a, -1.0) : a;
            break;
          }
        case Op::sign:
          {
            const double h = head(vals[ins.a]);
            vals[dst] = mk_scalar((h > 0.0) ? 1.0 : ((h < 0.0) ? -1.0 : 0.0));
            break;
          }
        case Op::sin:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::sin(a.s))
                                 : mk_series(alg->sin(a.c, a.support), a.support);
            break;
          }
        case Op::cos:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::cos(a.s))
                                 : mk_series(alg->cos(a.c, a.support), a.support);
            break;
          }
        case Op::tan:
          {
            const Value& a = vals[ins.a];
            if (a.scalar)
              vals[dst] = mk_scalar(std::tan(a.s));
            else
              {
                auto [sv, cv] = alg->sincos(a.c, a.support);
                vals[dst] = mk_series(alg->quotient(sv, cv, a.support), a.support);
              }
            break;
          }
        case Op::sinh:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::sinh(a.s))
                                 : mk_series(alg->sinh(a.c, a.support), a.support);
            break;
          }
        case Op::cosh:
          {
            const Value& a = vals[ins.a];
            vals[dst] = a.scalar ? mk_scalar(std::cosh(a.s))
                                 : mk_series(alg->cosh(a.c, a.support), a.support);
            break;
          }
        case Op::tanh:
          {
            const Value& a = vals[ins.a];
            if (a.scalar)
              vals[dst] = mk_scalar(std::tanh(a.s));
            else
              {
                auto [sv, cv] = alg->sinhcosh(a.c, a.support);
                vals[dst] = mk_series(alg->quotient(sv, cv, a.support), a.support);
              }
            break;
          }
        case Op::max:
          vals[dst] = (head(vals[ins.a]) >= head(vals[ins.b])) ? vals[ins.a] : vals[ins.b];
          break;
        case Op::min:
          vals[dst] = (head(vals[ins.a]) <= head(vals[ins.b])) ? vals[ins.a] : vals[ins.b];
          break;
        case Op::lt:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) < head(vals[ins.b])));
          break;
        case Op::gt:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) > head(vals[ins.b])));
          break;
        case Op::le:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) <= head(vals[ins.b])));
          break;
        case Op::ge:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) >= head(vals[ins.b])));
          break;
        case Op::eq:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) == head(vals[ins.b])));
          break;
        case Op::ne:
          vals[dst] = mk_scalar(static_cast<double>(head(vals[ins.a]) != head(vals[ins.b])));
          break;
        case Op::steady_state:
          vals[dst] = mk_scalar(ss_ptr ? (*ss_ptr)[ins.a] : head(vals[ins.a]));
          break;
        }
      if (release)
        for (int dead : free_after_[idx])
          vals[dead] = Value {};
      dst++;
    }

  std::vector<Value> out(static_cast<size_t>(n_outputs));
  for (int i = 0; i < n_outputs; i++)
    out[i] = outputs_[i].is_slot ? std::move(vals[outputs_[i].slot]) : mk_scalar(outputs_[i].value);
  return out;
}

/*
 * Expectation
 */

namespace
{

double
gaussian_moment(const std::vector<int>& alpha, const Matrix& Sigma,
                std::map<std::vector<int>, double>& memo)
{
  const int total = std::accumulate(alpha.begin(), alpha.end(), 0);
  if (total == 0)
    return 1.0;
  if (total % 2 == 1)
    return 0.0;
  if (auto it = memo.find(alpha); it != memo.end())
    return it->second;
  const int i = static_cast<int>(
      std::distance(alpha.begin(), std::find_if(alpha.begin(), alpha.end(), [](int a) { return a > 0; })));
  std::vector<int> a1 = alpha;
  a1[i]--;
  double s = 0.0;
  for (size_t j = 0; j < a1.size(); j++)
    if (a1[j] > 0 && Sigma(i, j) != 0.0)
      {
        std::vector<int> a2 = a1;
        a2[j]--;
        s += Sigma(i, j) * a1[j] * gaussian_moment(a2, Sigma, memo);
      }
  memo.emplace(alpha, s);
  return s;
}

ExpectationOp
expectation_operator(const Basis& b, int i_sigma, const std::vector<int>& i_up, const Matrix& Sigma)
{
  ExpectationOp E;
  std::map<std::vector<int>, double> memo;
  std::vector<int> alpha(i_up.size());
  for (int j = 0; j < b.M; j++)
    {
      const int* e = b.exponents(j);
      int total = 0;
      for (size_t p = 0; p < i_up.size(); p++)
        total += (alpha[p] = e[i_up[p]]);
      const double mom = gaussian_moment(alpha, Sigma, memo);
      if (mom == 0.0)
        continue;
      std::vector<int> e2(e, e + b.nvars);
      for (int i : i_up)
        e2[i] = 0;
      e2[i_sigma] += total;
      E.src.push_back(j);
      E.tgt.push_back(b.index(e2));
      E.val.push_back(mom);
    }
  return E;
}

} // namespace

RowMatrix
ExpectationOp::apply(const RowMatrix& F) const
{
  const auto Mk = static_cast<int>(F.cols());
  RowMatrix out = RowMatrix::Zero(F.rows(), Mk);
  for (Eigen::Index r = 0; r < F.rows(); r++)
    for (size_t p = 0; p < src.size() && src[p] < Mk; p++)
      out(r, tgt[p]) += val[p] * F(r, src[p]);
  return out;
}

/*
 * First-order quadratic matrix equation solvers & static condensation
 */

namespace
{

template<typename Select>
Eigen::Index
reorder_schur(CMatrix& T, CMatrix& U, Select select)
{
  const Eigen::Index N = T.rows();
  Eigen::Index ks = 0;
  for (Eigen::Index i = 0; i < N; i++)
    {
      if (!select(T(i, i)))
        continue;
      for (Eigen::Index k = i - 1; k >= ks; k--)
        {
          const std::complex<double> t11 = T(k, k), t22 = T(k + 1, k + 1);
          const std::complex<double> v1 = T(k, k + 1), v2 = t22 - t11;
          const double nv = std::hypot(std::abs(v1), std::abs(v2));
          if (nv == 0.0)
            continue;
          Eigen::Matrix2cd Q;
          Q << v1 / nv, -std::conj(v2) / nv, v2 / nv, std::conj(v1) / nv;
          T.middleRows(k, 2) = (Q.adjoint() * T.middleRows(k, 2)).eval();
          T.middleCols(k, 2) = (T.middleCols(k, 2) * Q).eval();
          U.middleCols(k, 2) = (U.middleCols(k, 2) * Q).eval();
          T(k + 1, k) = 0.0;
          T(k, k) = t22;
          T(k + 1, k + 1) = t11;
        }
      ks++;
    }
  return ks;
}

struct ShiftRegisters
{
  std::vector<int> shift_vars;
  std::vector<int> shift_eqs;
  std::vector<int> shift_from;
  std::vector<bool> is_shift_var;
  std::vector<bool> is_shift_eq;
  std::vector<bool> is_shift_lag_only;
};

ShiftRegisters
detect_shift_registers(const Matrix& fp, const Matrix& f0, const Matrix& fm, const Matrix& fe)
{
  const Eigen::Index n = f0.rows();
  const Eigen::Index m = fe.cols();
  ShiftRegisters sr;
  sr.is_shift_var.assign(static_cast<size_t>(n), false);
  sr.is_shift_eq.assign(static_cast<size_t>(n), false);
  sr.is_shift_lag_only.assign(static_cast<size_t>(n), false);

  for (Eigen::Index e = 0; e < n; ++e)
    {
      if (fp.row(e).cwiseAbs().maxCoeff() > 1e-12)
        continue;
      if (m > 0 && fe.row(e).cwiseAbs().maxCoeff() > 1e-12)
        continue;

      int a = -1;
      int nz0_count = 0;
      for (Eigen::Index j = 0; j < n; ++j)
        if (std::abs(f0(e, j)) > 1e-12)
          {
            ++nz0_count;
            a = static_cast<int>(j);
          }
      if (nz0_count != 1 || std::abs(f0(e, a) - 1.0) > 1e-12)
        continue;

      int pi_a = -1;
      int nzm_count = 0;
      for (Eigen::Index j = 0; j < n; ++j)
        if (std::abs(fm(e, j)) > 1e-12)
          {
            ++nzm_count;
            pi_a = static_cast<int>(j);
          }
      if (nzm_count != 1 || std::abs(fm(e, pi_a) + 1.0) > 1e-12)
        continue;

      if (fp.col(a).cwiseAbs().maxCoeff() > 1e-12)
        continue;

      int nz_col_count = 0;
      for (Eigen::Index r = 0; r < n; ++r)
        if (std::abs(f0(r, a)) > 1e-12)
          ++nz_col_count;
      if (nz_col_count != 1)
        continue;

      sr.shift_vars.push_back(a);
      sr.shift_eqs.push_back(static_cast<int>(e));
      sr.shift_from.push_back(pi_a);
      sr.is_shift_var[a] = true;
      sr.is_shift_eq[e] = true;
    }

  for (Eigen::Index j = 0; j < n; ++j)
    {
      if (sr.is_shift_var[j])
        continue;
      if (fm.col(j).cwiseAbs().maxCoeff() == 0.0)
        continue;
      bool appears_in_core_fm = false;
      for (Eigen::Index r = 0; r < n; ++r)
        if (!sr.is_shift_eq[r] && std::abs(fm(r, j)) > 1e-12)
          {
            appears_in_core_fm = true;
            break;
          }
      if (!appears_in_core_fm)
        sr.is_shift_lag_only[j] = true;
    }
  return sr;
}

} // namespace

std::pair<std::vector<int>, std::vector<int>>
select_static_rows(const Matrix& A, const std::vector<int>& stat_vars, double cond_max)
{
  const int n = static_cast<int>(A.rows());
  const int ns = static_cast<int>(stat_vars.size());
  if (ns == 0)
    {
      std::vector<int> all_rows(static_cast<size_t>(n));
      std::iota(all_rows.begin(), all_rows.end(), 0);
      return {{}, std::move(all_rows)};
    }

  Matrix M(n, ns);
  for (int k = 0; k < ns; ++k)
    M.col(k) = A.col(stat_vars[k]);

  Eigen::ColPivHouseholderQR<Matrix> qr(M.transpose());
  if (qr.rank() < ns)
    {
      std::vector<int> all_rows(static_cast<size_t>(n));
      std::iota(all_rows.begin(), all_rows.end(), 0);
      return {{}, std::move(all_rows)};
    }

  const auto& perm = qr.colsPermutation().indices();
  std::vector<int> s_rows(static_cast<size_t>(ns));
  std::vector<uint8_t> in_s(static_cast<size_t>(n), 0);
  for (int k = 0; k < ns; ++k)
    {
      s_rows[k] = static_cast<int>(perm(k));
      in_s[s_rows[k]] = 1;
    }

  Matrix Ass(ns, ns);
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < ns; ++j)
      Ass(i, j) = A(s_rows[i], stat_vars[j]);

  Eigen::JacobiSVD<Matrix> svd(Ass);
  const auto& sv = svd.singularValues();
  const double smin = sv(ns - 1);
  const double smax = sv(0);
  if (!(smin > 0.0) || (smax / smin) > cond_max)
    {
      std::vector<int> all_rows(static_cast<size_t>(n));
      std::iota(all_rows.begin(), all_rows.end(), 0);
      return {{}, std::move(all_rows)};
    }

  std::vector<int> d_rows;
  d_rows.reserve(static_cast<size_t>(n - ns));
  for (int r = 0; r < n; ++r)
    if (!in_s[r])
      d_rows.push_back(r);
  return {std::move(s_rows), std::move(d_rows)};
}

Matrix
solve_quadratic_schur(const Matrix& A0, const Matrix& A1, const Matrix& A2)
{
  const Eigen::Index n = A0.rows();
  if (n == 0)
    return Matrix::Zero(0, 0);
  const Matrix I = Matrix::Identity(n, n);
  auto norm1 = [](const Matrix& A) { return A.cwiseAbs().colwise().sum().maxCoeff(); };
  const double scale = std::max({norm1(A0), norm1(A1), norm1(A2), 1.0});

  double tau = 0.0, best = -1.0;
  for (double t : {0.31, -0.37, 0.53, -0.59, 0.71, -0.77})
    {
      const Eigen::PartialPivLU<Matrix> lu(t * t * A0 - t * A1 + A2);
      const auto pivots = lu.matrixLU().diagonal().cwiseAbs();
      double pivot_ratio = (pivots.maxCoeff() > 0.0) ? (pivots.minCoeff() / pivots.maxCoeff()) : 0.0;
      double rc = std::min(lu.rcond(), pivot_ratio);
      if (!std::isfinite(rc))
        rc = 0.0;
      if (rc > best)
        {
          best = rc;
          tau = t;
        }
    }
  if (!(best > 1e-14))
    throw EvaluationException("First-order solution: singular matrix polynomial");
  const Matrix B0 = A0 - tau * A1 + tau * tau * A2;
  const Matrix B1 = -2 * tau * A0 + (1 + tau * tau) * A1 - 2 * tau * A2;
  const Matrix B2 = tau * tau * A0 - tau * A1 + A2;

  Eigen::PartialPivLU<Matrix> lu2(B2);
  Matrix L = Matrix::Zero(2 * n, 2 * n);
  L.topRightCorner(n, n) = I;
  L.bottomLeftCorner(n, n) = -lu2.solve(B0);
  L.bottomRightCorner(n, n) = -lu2.solve(B1);
  Eigen::ComplexSchur<CMatrix> schur(L.cast<std::complex<double>>());
  if (schur.info() != Eigen::Success)
    throw EvaluationException("First-order solution: Schur decomposition failed");
  CMatrix T = schur.matrixT(), U = schur.matrixU();
  const Eigen::Index nstable
      = reorder_schur(T, U, [](std::complex<double> w) { return std::abs(w) < 1.0 + 1e-6; });
  if (nstable != n)
    throw EvaluationException("Blanchard-Kahn conditions are not satisfied: "
                              + std::to_string(nstable) + " stable eigenvalues for "
                              + std::to_string(n) + " variables");
  const CMatrix U11 = U.topLeftCorner(n, n), U21 = U.bottomLeftCorner(n, n);
  const Matrix W = U11.transpose().partialPivLu().solve(U21.transpose()).transpose().real();
  Matrix X = Eigen::PartialPivLU<Matrix>(I - tau * W).solve(W - tau * I);

  double res = (A0 + A1 * X + A2 * X * X).cwiseAbs().maxCoeff();
  for (int it = 0; it < 3 && res > 0.0; it++)
    {
      const Matrix H = solve_gen_sylvester(A1 + A2 * X, A2, X, A0 + A1 * X + A2 * X * X);
      const Matrix Xn = X + H;
      const double rn = (A0 + A1 * Xn + A2 * Xn * Xn).cwiseAbs().maxCoeff();
      if (!(rn < res))
        break;
      X = Xn;
      res = rn;
    }
  if (!X.allFinite() || res > 1e-8 * scale)
    throw EvaluationException("First-order solution: inaccurate solution (residual "
                              + std::to_string(res) + ")");
  return X;
}

Matrix
solve_quadratic_cyclic_reduction(const Matrix& A0, const Matrix& A1, const Matrix& A2)
{
  const Eigen::Index n = A0.rows();
  if (n == 0)
    return Matrix::Zero(0, 0);

  auto norm1 = [](const Matrix& A) { return A.cwiseAbs().colwise().sum().maxCoeff(); };
  const double scale = std::max({norm1(A0), norm1(A1), norm1(A2), 1.0});

  double tau = 0.53;
  if (n <= 500)
    {
      double best = -1.0;
      for (double t : {0.31, -0.37, 0.53, -0.59, 0.71, -0.77})
        {
          const Eigen::PartialPivLU<Matrix> lu(t * t * A0 - t * A1 + A2);
          const auto pivots = lu.matrixLU().diagonal().cwiseAbs();
          double pivot_ratio
              = (pivots.maxCoeff() > 0.0) ? (pivots.minCoeff() / pivots.maxCoeff()) : 0.0;
          double rc = std::min(lu.rcond(), pivot_ratio);
          if (!std::isfinite(rc))
            rc = 0.0;
          if (rc > best)
            {
              best = rc;
              tau = t;
            }
        }
      if (!(best > 1e-14))
        throw EvaluationException("First-order solution: singular matrix polynomial");
    }

  const Matrix B0 = A0 - tau * A1 + tau * tau * A2;
  const Matrix B1 = -2 * tau * A0 + (1 + tau * tau) * A1 - 2 * tau * A2;
  const Matrix B2 = tau * tau * A0 - tau * A1 + A2;

  Matrix Ak = B1;
  Matrix Ahat = B1;
  Matrix Bk = B0;
  Matrix Ck = B2;

  const int max_iters = 50;
  const double tol = 1e-13 * std::max({B0.cwiseAbs().maxCoeff(), B1.cwiseAbs().maxCoeff(), 1.0});

  for (int it = 0; it < max_iters; ++it)
    {
      if (Ck.cwiseAbs().maxCoeff() < tol)
        break;
      Eigen::PartialPivLU<Matrix> lu(Ak);
      const Matrix Xk = lu.solve(Bk);
      const Matrix Yk = lu.solve(Ck);

      const Matrix XY = Bk * Yk + Ck * Xk;
      Ak.noalias() -= XY;
      Ahat.noalias() -= (Ck * Xk);
      Matrix next_Bk = -Bk * Xk;
      Matrix next_Ck = -Ck * Yk;
      Bk = std::move(next_Bk);
      Ck = std::move(next_Ck);
    }

  Eigen::PartialPivLU<Matrix> lu_Ahat(Ahat);
  const Matrix W = -lu_Ahat.solve(B0);
  const Matrix I = Matrix::Identity(n, n);
  Eigen::PartialPivLU<Matrix> lu_m(I - tau * W);
  Matrix X = lu_m.solve(W - tau * I);

  double res = (A0 + A1 * X + A2 * X * X).cwiseAbs().maxCoeff();
  if (n <= 500 && res > 1e-10)
    {
      for (int it = 0; it < 3 && res > 1e-12; it++)
        {
          const Matrix H = solve_gen_sylvester(A1 + A2 * X, A2, X, A0 + A1 * X + A2 * X * X);
          const Matrix Xn = X + H;
          const double rn = (A0 + A1 * Xn + A2 * Xn * Xn).cwiseAbs().maxCoeff();
          if (!(rn < res))
            break;
          X = Xn;
          res = rn;
        }
    }

  if (n <= 500)
    {
      Eigen::EigenSolver<Matrix> es(X, false);
      if (es.info() != Eigen::Success)
        throw EvaluationException("First-order solution: eigenvalue decomposition failed");
      const auto eigs = es.eigenvalues();
      Eigen::Index nstable = 0;
      for (Eigen::Index i = 0; i < eigs.size(); ++i)
        if (std::abs(eigs(i)) < 1.0 + 1e-6)
          ++nstable;
      if (nstable != eigs.size())
        throw EvaluationException("Blanchard-Kahn conditions are not satisfied: "
                                  + std::to_string(nstable) + " stable eigenvalues for "
                                  + std::to_string(eigs.size()) + " variables");
    }

  if (!X.allFinite() || res > 1e-8 * scale)
    throw EvaluationException("First-order solution: inaccurate solution (residual "
                              + std::to_string(res) + ")");

  return X;
}

Matrix
solve_quadratic_condensed(const Matrix& A0, const Matrix& A1, const Matrix& A2,
                          const std::string& method)
{
  const Eigen::Index n = A0.rows();
  if (n == 0)
    return Matrix::Zero(0, 0);

  auto norm1 = [](const Matrix& A) { return A.cwiseAbs().colwise().sum().maxCoeff(); };
  const double scale = std::max({norm1(A0), norm1(A1), norm1(A2), 1.0});

  std::vector<int> dyn_vars, stat_vars;
  for (Eigen::Index j = 0; j < n; ++j)
    {
      if (A0.col(j).cwiseAbs().maxCoeff() > 0.0 || A2.col(j).cwiseAbs().maxCoeff() > 0.0)
        dyn_vars.push_back(static_cast<int>(j));
      else
        stat_vars.push_back(static_cast<int>(j));
    }

  const int nd = static_cast<int>(dyn_vars.size());
  const int ns = static_cast<int>(stat_vars.size());

  if (ns == 0)
    return (method == "schur") ? solve_quadratic_schur(A0, A1, A2)
                               : solve_quadratic_cyclic_reduction(A0, A1, A2);
  if (nd == 0)
    return Matrix::Zero(n, n);

  auto [s_rows, d_rows] = select_static_rows(A1, stat_vars);
  if (s_rows.empty())
    return (method == "schur") ? solve_quadratic_schur(A0, A1, A2)
                               : solve_quadratic_cyclic_reduction(A0, A1, A2);

  Matrix A0_dd(nd, nd), A0_sd(ns, nd);
  Matrix A1_dd(nd, nd), A1_ds(nd, ns), A1_sd(ns, nd), A1_ss(ns, ns);
  Matrix A2_dd(nd, nd), A2_sd(ns, nd);

  for (int i = 0; i < nd; ++i)
    for (int j = 0; j < nd; ++j)
      {
        A0_dd(i, j) = A0(d_rows[i], dyn_vars[j]);
        A1_dd(i, j) = A1(d_rows[i], dyn_vars[j]);
        A2_dd(i, j) = A2(d_rows[i], dyn_vars[j]);
      }
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < nd; ++j)
      {
        A0_sd(i, j) = A0(s_rows[i], dyn_vars[j]);
        A1_sd(i, j) = A1(s_rows[i], dyn_vars[j]);
        A2_sd(i, j) = A2(s_rows[i], dyn_vars[j]);
      }
  for (int i = 0; i < nd; ++i)
    for (int j = 0; j < ns; ++j)
      A1_ds(i, j) = A1(d_rows[i], stat_vars[j]);
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < ns; ++j)
      A1_ss(i, j) = A1(s_rows[i], stat_vars[j]);

  Eigen::PartialPivLU<Matrix> lu_ss(A1_ss);
  const Matrix A0_tilde = A0_dd - A1_ds * lu_ss.solve(A0_sd);
  const Matrix A1_tilde = A1_dd - A1_ds * lu_ss.solve(A1_sd);
  const Matrix A2_tilde = A2_dd - A1_ds * lu_ss.solve(A2_sd);

  Matrix Xd;
  try
    {
      Xd = (method == "schur") ? solve_quadratic_schur(A0_tilde, A1_tilde, A2_tilde)
                               : solve_quadratic_cyclic_reduction(A0_tilde, A1_tilde, A2_tilde);
    }
  catch (const EvaluationException& e)
    {
      const std::string msg = e.what();
      const std::string bk_prefix = "Blanchard-Kahn conditions are not satisfied: ";
      if (msg.starts_with(bk_prefix))
        {
          size_t pos = bk_prefix.size();
          size_t space_pos = msg.find(" stable eigenvalues", pos);
          if (space_pos != std::string::npos)
            {
              int d_stable = std::stoi(msg.substr(pos, space_pos - pos));
              throw EvaluationException(bk_prefix + std::to_string(d_stable + ns)
                                        + " stable eigenvalues for " + std::to_string(n)
                                        + " variables");
            }
        }
      throw;
    }

  const Matrix Xs = -lu_ss.solve(A0_sd + (A1_sd + A2_sd * Xd) * Xd);
  Matrix X = Matrix::Zero(n, n);
  for (int i = 0; i < nd; ++i)
    for (int j = 0; j < nd; ++j)
      X(dyn_vars[i], dyn_vars[j]) = Xd(i, j);
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < nd; ++j)
      X(stat_vars[i], dyn_vars[j]) = Xs(i, j);

  const double res = (A0 + A1 * X + A2 * X * X).cwiseAbs().maxCoeff();
  if (!X.allFinite() || res > 1e-8 * scale)
    return (method == "schur") ? solve_quadratic_schur(A0, A1, A2)
                               : solve_quadratic_cyclic_reduction(A0, A1, A2);
  return X;
}

Matrix
solve_quadratic(const Matrix& A0, const Matrix& A1, const Matrix& A2, const std::string& method,
                bool condense)
{
  if (condense)
    return solve_quadratic_condensed(A0, A1, A2, method);
  if (method == "schur")
    return solve_quadratic_schur(A0, A1, A2);
  return solve_quadratic_cyclic_reduction(A0, A1, A2);
}

/*
 * Sylvester, LinearSubstitution, and StatePowers
 */

namespace
{

CMatrix
solve_triangular_sylvester_cplx(const Matrix& A, const Matrix& B, const CMatrix& T,
                                const CMatrix& R)
{
  const Eigen::Index n = R.rows(), N = R.cols();
  const CMatrix Ac = A.cast<std::complex<double>>(), Bc = B.cast<std::complex<double>>();
  std::map<std::pair<double, double>, Eigen::PartialPivLU<CMatrix>> lus;
  CMatrix D = CMatrix::Zero(n, N);
  for (Eigen::Index j = 0; j < N; j++)
    {
      Eigen::VectorXcd rhs = -R.col(j);
      if (j > 0)
        rhs -= Bc * (D.leftCols(j) * T.col(j).head(j));
      const std::complex<double> t = T(j, j);
      auto it = lus.find({t.real(), t.imag()});
      if (it == lus.end())
        it = lus.emplace(std::pair {t.real(), t.imag()}, (Ac + t * Bc).partialPivLu()).first;
      D.col(j) = it->second.solve(rhs);
    }
  return D;
}

Matrix
solve_triangular_sylvester_real(const Matrix& A, const Matrix& B, const Matrix& T, const Matrix& R)
{
  const Eigen::Index n = R.rows(), N = R.cols();
  std::map<double, Eigen::PartialPivLU<Matrix>> lus;
  Matrix D = Matrix::Zero(n, N);
  for (Eigen::Index j = 0; j < N; j++)
    {
      Eigen::VectorXd rhs = -R.col(j);
      if (j > 0)
        rhs -= B * (D.leftCols(j) * T.col(j).head(j));
      const double t = T(j, j);
      auto it = lus.find(t);
      if (it == lus.end())
        it = lus.emplace(t, (A + t * B).partialPivLu()).first;
      D.col(j) = it->second.solve(rhs);
    }
  return D;
}

template<typename Scalar>
std::vector<Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>>
substitution_matrices_impl(const Basis& b,
                           const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>& L, int N)
{
  using Mat = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
  std::vector<Mat> TT;
  TT.reserve(static_cast<size_t>(N + 1));
  TT.push_back(Mat::Ones(1, 1));
  const int nv = b.nvars;
  for (int k = 1; k <= N; k++)
    {
      const int lo_prev = b.offsets[k - 1], n_prev = b.offsets[k] - lo_prev;
      const int lo = b.offsets[k], n_k = b.offsets[k + 1] - lo;
      const Mat& prevT = TT[k - 1]; // n_prev x n_prev (stored transposed for contiguous cols)
      Mat TkT = Mat::Zero(n_k, n_k);
      for (int c = 0; c < n_k; c++)
        {
          const int a = lo + c;
          const int pa = b.parent[a] - lo_prev;
          const int v = b.var[a];
          for (int i = 0; i < nv; i++)
            {
              const Scalar lvi = L(v, i);
              if (lvi == Scalar {0})
                continue;
              for (int r = 0; r < n_prev; r++)
                {
                  const Scalar pv = prevT(r, pa);
                  if (pv != Scalar {0})
                    {
                      const int up = b.lin[static_cast<size_t>(lo_prev + r) * static_cast<size_t>(nv)
                                           + i]
                                     - lo;
                      TkT(up, c) += lvi * pv;
                    }
                }
            }
        }
      TT.push_back(std::move(TkT));
    }
  for (auto& t : TT)
    t.transposeInPlace();
  return TT;
}

} // namespace

Matrix
solve_gen_sylvester(const Matrix& A, const Matrix& B, const Matrix& S, const Matrix& R)
{
  Eigen::ComplexSchur<CMatrix> schur(S.cast<std::complex<double>>());
  const CMatrix& Q = schur.matrixU();
  const CMatrix D = solve_triangular_sylvester_cplx(A, B, schur.matrixT(),
                                                    R.cast<std::complex<double>>() * Q);
  return (D * Q.adjoint()).real();
}

template<typename Scalar>
LinearSubstitution<Scalar>::LinearSubstitution(const Basis& basis_in, const Basis& basis_out,
                                               const DenseMat& L, int N) :
    bi_ {basis_in}, bo_ {basis_out}, L_ {L}, N_ {N}
{
}

template<typename Scalar>
const std::vector<typename LinearSubstitution<Scalar>::SparseMat>&
LinearSubstitution<Scalar>::factors(int j) const
{
  auto it = factors_.find(j);
  if (it == factors_.end())
    {
      std::vector<SparseMat> facs;
      facs.reserve(static_cast<size_t>(j));
      for (int d = 0; d < j; d++)
        facs.push_back(build_step(j, d));
      it = factors_.emplace(j, std::move(facs)).first;
    }
  return it->second;
}

template<typename Scalar>
typename LinearSubstitution<Scalar>::SparseMat
LinearSubstitution<Scalar>::build_step(int j, int d) const
{
  const int dx = j - d;
  const int oi_dx = bi_.offsets[dx], oi_dx1 = bi_.offsets[dx + 1], oi_dxm1 = bi_.offsets[dx - 1];
  const int n_a = oi_dx1 - oi_dx;
  const int n_pa = oi_dx - oi_dxm1;
  const int oo_d = bo_.offsets[d], oo_d1 = bo_.offsets[d + 1], oo_d2 = bo_.offsets[d + 2];
  const int nv0 = oo_d1 - oo_d;
  const int nv1 = oo_d2 - oo_d1;
  const int n_rows = n_pa * nv1;
  const int n_cols = n_a * nv0;
  const int nvo = bo_.nvars;

  // Precompute nonzero (i, val) per row v of L
  std::vector<std::vector<std::pair<int, Scalar>>> L_nz(static_cast<size_t>(bi_.nvars));
  for (int v = 0; v < bi_.nvars; v++)
    for (int i = 0; i < nvo; i++)
      if (L_(v, i) != Scalar {0})
        L_nz[v].emplace_back(i, L_(v, i));

  std::vector<Eigen::Triplet<Scalar>> triplets;
  size_t est_nnz = 0;
  for (int a_rel = 0; a_rel < n_a; a_rel++)
    est_nnz += L_nz[bi_.var[oi_dx + a_rel]].size() * static_cast<size_t>(nv0);
  triplets.reserve(est_nnz);

  for (int a_rel = 0; a_rel < n_a; a_rel++)
    {
      const int a = oi_dx + a_rel;
      const int pa_rel = bi_.parent[a] - oi_dxm1;
      const auto& row_nz = L_nz[bi_.var[a]];
      if (row_nz.empty())
        continue;
      const int row_base = pa_rel * nv1;
      const int col_base = a_rel * nv0;
      for (int b_rel = 0; b_rel < nv0; b_rel++)
        {
          const int col = col_base + b_rel;
          const int* lin_row = &bo_.lin[static_cast<size_t>(oo_d + b_rel) * static_cast<size_t>(nvo)];
          for (const auto& [i, val] : row_nz)
            {
              const int up = lin_row[i] - oo_d1;
              triplets.emplace_back(row_base + up, col, val);
            }
        }
    }

  SparseMat S(n_rows, n_cols);
  S.setFromTriplets(triplets.begin(), triplets.end());
  S.makeCompressed();
  return S;
}

template<typename Scalar>
typename LinearSubstitution<Scalar>::DenseMat
LinearSubstitution<Scalar>::apply(int j, const DenseMat& P) const
{
  if (j == 0)
    return P;
  const auto& facs = factors(j);
  DenseMat S = P.transpose(); // N_j(in) x n
  const Eigen::Index n_cols = S.cols();
  size_t total_nnz = 0;
  for (const auto& f : facs)
    total_nnz += static_cast<size_t>(f.nonZeros());
  const size_t work = static_cast<size_t>(n_cols) * total_nnz;

#ifdef _OPENMP
  const int max_t = std::min<int>({4, omp_get_max_threads(), static_cast<int>(n_cols)});
  if (max_t > 1 && work >= 50'000'000ULL)
    {
      const Eigen::Index out_rows = facs.back().rows();
      DenseMat out_T(out_rows, n_cols);
# pragma omp parallel for schedule(static) num_threads(max_t)
      for (int t = 0; t < max_t; t++)
        {
          const Eigen::Index c0 = (n_cols * t) / max_t;
          const Eigen::Index c1 = (n_cols * (t + 1)) / max_t;
          if (c0 >= c1)
            continue;
          DenseMat X = S.middleCols(c0, c1 - c0);
          for (const auto& f : facs)
            X = (f * X).eval();
          out_T.middleCols(c0, c1 - c0) = X;
        }
      return out_T.transpose();
    }
#else
  (void) work;
#endif

  for (const auto& f : facs)
    S = (f * S).eval();
  return S.transpose();
}

template class LinearSubstitution<double>;
template class LinearSubstitution<std::complex<double>>;

/*
 * StatePowers
 */

StatePowers::StatePowers(const Matrix& G, int order, int dense_max) :
    basis {std::make_unique<Basis>(static_cast<int>(G.rows()), order, false)},
    nx {static_cast<int>(G.rows())},
    TG_ {*basis, *basis, G, order}
{
  jd = 0;
  for (int j = 0; j <= order; j++)
    if (basis->offsets[j + 1] - basis->offsets[j] <= dense_max)
      jd = j;

  if (nx == 0)
    {
      is_real = true;
      Tu_real_ = substitution_matrices_impl<double>(*basis, Matrix::Zero(0, 0), std::min(jd, order));
      Z_real_ = std::make_unique<LinearSubstitution<double>>(*basis, *basis, Matrix::Zero(0, 0), order);
      Zi_real_ = std::make_unique<LinearSubstitution<double>>(*basis, *basis, Matrix::Zero(0, 0), order);
      return;
    }

  Eigen::RealSchur<Matrix> rschur(G);
  if (rschur.info() == Eigen::Success
      && rschur.matrixT().triangularView<Eigen::StrictlyLower>().toDenseMatrix().cwiseAbs().maxCoeff()
             == 0.0)
    {
      is_real = true;
      const Matrix& U = rschur.matrixT();
      const Matrix& V = rschur.matrixU();
      Tu_real_ = substitution_matrices_impl<double>(*basis, U, std::min(jd, order));
      Z_real_ = std::make_unique<LinearSubstitution<double>>(*basis, *basis, V, order);
      Zi_real_ = std::make_unique<LinearSubstitution<double>>(*basis, *basis, V.transpose(), order);
    }
  else
    {
      is_real = false;
      Eigen::ComplexSchur<CMatrix> cschur(G.cast<std::complex<double>>());
      const CMatrix& U = cschur.matrixT();
      const CMatrix& V = cschur.matrixU();
      Tu_cplx_ = substitution_matrices_impl<std::complex<double>>(*basis, U, std::min(jd, order));
      Z_cplx_ = std::make_unique<LinearSubstitution<std::complex<double>>>(*basis, *basis, V, order);
      Zi_cplx_
          = std::make_unique<LinearSubstitution<std::complex<double>>>(*basis, *basis, V.adjoint(), order);
    }
}

Matrix
StatePowers::solve(const Matrix& A, const Matrix& B, int j, const std::vector<int>& exps_flat,
                   const Matrix& R)
{
  const int Nj = basis->offsets[j + 1] - basis->offsets[j];
  const int n = static_cast<int>(R.rows());
  if (static_cast<int>(R.cols()) != Nj)
    throw EvaluationException("StatePowers: unexpected block size");

  std::vector<int> pos(static_cast<size_t>(Nj));
  Matrix Rs(n, Nj);
  for (int q = 0; q < Nj; q++)
    {
      pos[q] = basis->index(&exps_flat[static_cast<size_t>(q) * static_cast<size_t>(nx)])
               - basis->offsets[j];
      Rs.col(pos[q]) = R.col(q);
    }

  Matrix D_basis;
  if (j > jd)
    D_basis = solve_iterative(A, B, j, Rs);
  else if (is_real)
    {
      const Matrix Rz = Z_real_->apply(j, Rs);
      const Matrix D = solve_triangular_sylvester_real(A, B, Tu_real_[j], Rz);
      D_basis = Zi_real_->apply(j, D);
    }
  else
    {
      const CMatrix Rz = Z_cplx_->apply(j, Rs.cast<std::complex<double>>());
      const CMatrix D = solve_triangular_sylvester_cplx(A, B, Tu_cplx_[j], Rz);
      D_basis = Zi_cplx_->apply(j, D).real();
    }

  Matrix out(n, Nj);
  for (int q = 0; q < Nj; q++)
    out.col(q) = D_basis.col(pos[q]);
  return out;
}

Matrix
StatePowers::solve_iterative(const Matrix& A, const Matrix& B, int j, const Matrix& R)
{
  const Eigen::Index n = R.rows(), N = R.cols();
  const Eigen::Index dim = n * N;
  Eigen::PartialPivLU<Matrix> lu(A);
  const Matrix M = lu.solve(B);
  const Matrix rhs_mat = -lu.solve(R);
  const double scale = rhs_mat.cwiseAbs().maxCoeff();
  if (scale == 0.0)
    return Matrix::Zero(n, N);

  auto matvec = [&](const Eigen::VectorXd& x) -> Eigen::VectorXd {
    Eigen::Map<const Matrix> D(x.data(), n, N);
    Matrix Y = D + M * TG_.apply(j, D);
    return Eigen::Map<const Eigen::VectorXd>(Y.data(), dim);
  };

  Eigen::Map<const Eigen::VectorXd> rhs(rhs_mat.data(), dim);
  Eigen::VectorXd x = rhs; // first fixed-point iterate

  constexpr int restart = 50;
  constexpr int max_restarts = 50;
  int total_iters = 0;

  for (int pass = 0; pass < 2; pass++)
    {
      Eigen::VectorXd r = rhs - matvec(x);
      if (r.cwiseAbs().maxCoeff() <= kStatePowersRtol * scale)
        break;

      const double r0_norm = r.norm();
      const double target = kStatePowersRtol * r0_norm;
      Eigen::VectorXd dx = Eigen::VectorXd::Zero(dim);

      for (int outer = 0; outer < max_restarts; outer++)
        {
          const Eigen::VectorXd res = r - matvec(dx);
          const double beta = res.norm();
          if (beta <= target)
            break;

          const int m_sub = static_cast<int>(std::min<Eigen::Index>(restart, dim));
          std::vector<Eigen::VectorXd> V(static_cast<size_t>(m_sub + 1));
          V[0] = res / beta;
          Matrix H = Matrix::Zero(m_sub + 1, m_sub);
          Eigen::VectorXd cs = Eigen::VectorXd::Zero(m_sub);
          Eigen::VectorXd sn = Eigen::VectorXd::Zero(m_sub);
          Eigen::VectorXd g = Eigen::VectorXd::Zero(m_sub + 1);
          g(0) = beta;

          int k_done = 0;
          for (int k = 0; k < m_sub; k++)
            {
              Eigen::VectorXd w = matvec(V[k]);
              total_iters++;
              // Modified Gram-Schmidt
              for (int i = 0; i <= k; i++)
                {
                  const double h = V[i].dot(w);
                  H(i, k) = h;
                  w.noalias() -= h * V[i];
                }
              const double h_next = w.norm();
              H(k + 1, k) = h_next;
              if (h_next > 0.0)
                V[k + 1] = w / h_next;
              else
                V[k + 1] = Eigen::VectorXd::Zero(dim);

              // Apply previous Givens rotations to column k of H
              for (int i = 0; i < k; i++)
                {
                  const double tmp = cs(i) * H(i, k) + sn(i) * H(i + 1, k);
                  H(i + 1, k) = -sn(i) * H(i, k) + cs(i) * H(i + 1, k);
                  H(i, k) = tmp;
                }
              // New Givens rotation eliminating H(k+1, k)
              const double denom = std::hypot(H(k, k), H(k + 1, k));
              if (denom > 0.0)
                {
                  cs(k) = H(k, k) / denom;
                  sn(k) = H(k + 1, k) / denom;
                  H(k, k) = denom;
                  H(k + 1, k) = 0.0;
                  g(k + 1) = -sn(k) * g(k);
                  g(k) = cs(k) * g(k);
                }
              k_done = k + 1;
              if (std::abs(g(k + 1)) <= target)
                break;
            }

          // Back-substitution on upper triangular H(0..k_done-1, 0..k_done-1)
          const Eigen::VectorXd y
              = H.topLeftCorner(k_done, k_done).triangularView<Eigen::Upper>().solve(g.head(k_done));
          for (int i = 0; i < k_done; i++)
            dx.noalias() += y(i) * V[i];

          if (std::abs(g(k_done)) <= target)
            break;
        }
      x += dx;
    }

  iterations[j] += total_iters;
  const double err = (matvec(x) - rhs).cwiseAbs().maxCoeff() / scale;
  if (err > 1e3 * kStatePowersRtol)
    throw EvaluationException("StatePowers: GMRES did not converge at degree " + std::to_string(j)
                              + " (relative residual " + std::to_string(err) + ")");

  return Eigen::Map<const Matrix>(x.data(), n, N);
}

namespace
{

Matrix
solve_order_block(
    const Matrix& A, const Matrix& B, const Matrix& S, const Matrix& R,
    const std::vector<int>& jdeg, const std::vector<char>& has_u, const std::vector<char>& skip,
    const std::function<Matrix(int j, const std::vector<int>& X, const Matrix& RX)>& solve_x)
{
  const Eigen::Index n = R.rows(), N = R.cols();
  Matrix D = Matrix::Zero(n, N);
  Eigen::PartialPivLU<Matrix> lu(A);
  const int jmax = jdeg.empty() ? -1 : *std::max_element(jdeg.begin(), jdeg.end());
  auto select = [&](const Matrix& Mat, const std::vector<int>& idx) {
    Matrix out(Mat.rows(), static_cast<Eigen::Index>(idx.size()));
    for (size_t q = 0; q < idx.size(); q++)
      out.col(static_cast<Eigen::Index>(q)) = Mat.col(idx[q]);
    return out;
  };
  for (int j = jmax; j >= 0; j--)
    {
      std::vector<int> X, Y;
      for (Eigen::Index q = 0; q < N; q++)
        if (jdeg[q] == j && !skip[q])
          (has_u[q] ? Y : X).push_back(static_cast<int>(q));
      if (!X.empty())
        {
          const Matrix RX = select(R, X) + B * (D * select(S, X));
          const Matrix DX = solve_x(j, X, RX);
          for (size_t q = 0; q < X.size(); q++)
            D.col(X[q]) = DX.col(static_cast<Eigen::Index>(q));
        }
      if (!Y.empty())
        {
          const Matrix RY = select(R, Y) + B * (D * select(S, Y));
          const Matrix DY = lu.solve(-RY);
          for (size_t q = 0; q < Y.size(); q++)
            D.col(Y[q]) = DY.col(static_cast<Eigen::Index>(q));
        }
    }
  return D;
}

std::vector<double>
default_params(const DynareModel& model, const std::optional<std::vector<double>>& params)
{
  if (params)
    {
      if (params->size() != model.parameters.size())
        throw ModelSemanticException("Perturbation: wrong number of parameters");
      return *params;
    }
  std::vector<double> p;
  for (const auto& name : model.parameters)
    p.push_back(model.context.contains(name) ? model.context.at(name) : 0.0);
  return p;
}

} // namespace

/*
 * TaylorPerturbation
 */

TaylorPerturbation::TaylorPerturbation(const DynareModel& model, int order,
                                       std::optional<std::vector<double>> ybar_arg,
                                       std::optional<std::vector<double>> params,
                                       std::optional<Matrix> Sigma_arg, bool polish,
                                       bool states_only, const std::string& sylvester,
                                       const std::string& first_order, bool condense,
                                       bool deterministic_arg,
                                       const std::string& condense_static_arg,
                                       int state_powers_dense_max_arg) :
    K {order},
    n {static_cast<int>(model.endogenous.size())},
    m {static_cast<int>(model.exogenous.size())},
    sylvester_method {sylvester},
    first_order_solver {first_order},
    condense_states {condense},
    deterministic {deterministic_arg},
    condense_static {condense_static_arg},
    state_powers_dense_max {state_powers_dense_max_arg},
    endo {model.endogenous},
    exo {model.exogenous},
    tape {model, default_params(model, params)}
{
  if (model.equations.size() != static_cast<size_t>(n))
    throw ModelSemanticException(
        "Perturbation: the number of equations must equal the number of endogenous variables");
  if (!deterministic && m == 0)
    throw ModelSemanticException("Perturbation requires a model with exogenous shocks");

  if (ybar_arg)
    {
      if (ybar_arg->size() != static_cast<size_t>(n))
        throw ModelSemanticException("Perturbation: ybar has the wrong size");
      ybar = std::move(*ybar_arg);
    }
  else
    for (const auto& name : model.endogenous)
      ybar.push_back(model.context.contains(name) ? model.context.at(name) : 0.0);

  if (deterministic)
    Sigma = Matrix::Zero(0, 0);
  else if (Sigma_arg)
    {
      if (Sigma_arg->rows() != m || Sigma_arg->cols() != m)
        throw ModelSemanticException("Perturbation: Sigma has the wrong shape");
      Sigma = std::move(*Sigma_arg);
    }
  else
    {
      Sigma = Matrix::Zero(m, m);
      std::map<std::string, int> pos;
      for (int i = 0; i < m; i++)
        pos[model.exogenous[i]] = i;
      for (const auto& [key, v] : model.covariances)
        if (pos.contains(key.first) && pos.contains(key.second))
          Sigma(pos[key.first], pos[key.second]) = Sigma(pos[key.second], pos[key.first]) = v;
    }

  init_common(polish, states_only);
}

TaylorPerturbation::TaylorPerturbation(const tape::TapeFun& tape_fun, int order,
                                       std::vector<double> ybar_arg,
                                       std::optional<std::vector<double>> params,
                                       std::optional<Matrix> Sigma_arg, bool polish,
                                       bool states_only, const std::string& sylvester,
                                       const std::string& first_order, bool condense,
                                       bool deterministic_arg,
                                       const std::string& condense_static_arg,
                                       int state_powers_dense_max_arg) :
    K {order},
    sylvester_method {sylvester},
    first_order_solver {first_order},
    condense_states {condense},
    deterministic {deterministic_arg},
    condense_static {condense_static_arg},
    state_powers_dense_max {state_powers_dense_max_arg},
    ybar {std::move(ybar_arg)},
    tape {tape_fun, params ? std::span<const double>(*params) : std::span<const double> {}}
{
  n = tape.n_endo;
  m = tape.n_exo;
  for (const auto& inp : tape_fun.inputs)
    {
      if ((inp.name == "y_curr" || inp.name == "y_future" || inp.name == "y_past"
           || inp.name == "endo" || inp.name == "endo_curr" || inp.name == "endo_lead"
           || inp.name == "endo_lag")
          && endo.empty() && static_cast<int>(inp.symbols.size()) == n)
        endo = inp.symbols;
      else if ((inp.name == "exo" || inp.name == "x" || inp.name == "exogenous"
                || inp.name == "shocks")
               && exo.empty() && static_cast<int>(inp.symbols.size()) == m)
        exo = inp.symbols;
    }
  if (static_cast<int>(endo.size()) != n)
    {
      endo.resize(static_cast<size_t>(n));
      for (int i = 0; i < n; i++)
        endo[i] = "y_" + std::to_string(i);
    }
  if (static_cast<int>(exo.size()) != m)
    {
      exo.resize(static_cast<size_t>(m));
      for (int i = 0; i < m; i++)
        exo[i] = "e_" + std::to_string(i);
    }
  if (tape.n_outputs != n)
    throw ModelSemanticException(
        "Perturbation: the number of equations must equal the number of endogenous variables");
  if (!deterministic && m == 0)
    throw ModelSemanticException("Perturbation requires a model with exogenous shocks");
  if (static_cast<int>(ybar.size()) != n)
    throw ModelSemanticException("Perturbation: ybar has the wrong size");

  if (deterministic)
    Sigma = Matrix::Zero(0, 0);
  else if (Sigma_arg)
    {
      if (Sigma_arg->rows() != m || Sigma_arg->cols() != m)
        throw ModelSemanticException("Perturbation: Sigma has the wrong shape");
      Sigma = std::move(*Sigma_arg);
    }
  else
    Sigma = Matrix::Zero(m, m);

  init_common(polish, states_only);
}

void
TaylorPerturbation::init_common(bool polish, bool states_only)
{
  if (K < 1)
    throw ModelSemanticException("Perturbation: order must be >= 1");
  if (sylvester_method != "implicit" && sylvester_method != "block"
      && sylvester_method != "block-schur" && sylvester_method != "schur")
    throw ModelSemanticException("Perturbation: unknown sylvester method '" + sylvester_method
                                 + "'");
  if (first_order_solver != "cyclic_reduction" && first_order_solver != "cr"
      && first_order_solver != "sda" && first_order_solver != "schur")
    throw ModelSemanticException("Perturbation: unknown first-order solver '" + first_order_solver
                                 + "'");
  first_order_solver = (first_order_solver == "schur" ? "schur" : "cyclic_reduction");
  if (condense_static != "auto" && condense_static != "true" && condense_static != "false")
    throw ModelSemanticException("Perturbation: unknown condense_static option '" + condense_static
                                 + "'");

  // Polish steady state using single-pass forward-mode eval_dual
  if (polish)
    {
      for (int it = 0; it < 50; it++)
        {
          set_steady_state();
          auto [r, J] = tape.eval_dual(tape.steady_state);
          if (!r.allFinite())
            throw EvaluationException(
                "Perturbation: non-finite steady-state residual (pass the steady state as ybar)");
          const Matrix Js = J.leftCols(n) + J.middleCols(n, n) + J.middleCols(2 * n, n);
          const Eigen::VectorXd dy = Js.partialPivLu().solve(r);
          bool small = true;
          for (int i = 0; i < n; i++)
            {
              ybar[i] -= dy(i);
              small = small && std::abs(dy(i)) <= 1e-15 * std::max(1.0, std::abs(ybar[i]));
            }
          if (small || r.cwiseAbs().maxCoeff() == 0.0)
            break;
        }
    }

  set_steady_state();
  const auto [r_ss, J] = tape.eval_dual(tape.steady_state);
  (void) r_ss;
  f_p = J.leftCols(n);
  f_0 = J.middleCols(n, n);
  f_m = J.middleCols(2 * n, n);
  f_e = J.rightCols(m);

  states.clear();
  if (condense_states)
    {
      const auto sr = detect_shift_registers(f_p, f_0, f_m, f_e);
      for (int i = 0; i < n; i++)
        {
          if (sr.is_shift_var[i] || sr.is_shift_lag_only[i])
            continue;
          if (!states_only || f_m.col(i).cwiseAbs().maxCoeff() > 0.0)
            states.push_back(i);
        }
    }
  else
    {
      for (int i = 0; i < n; i++)
        if (!states_only || f_m.col(i).cwiseAbs().maxCoeff() > 0.0)
          states.push_back(i);
    }
  nx = static_cast<int>(states.size());

  // z = (xhat[nx], u[mu], sigma, u'[mu]); deterministic: z = w = xhat
  mu = deterministic ? 0 : m;
  Nw = deterministic ? nx : (nx + mu + 1);
  i_sigma = nx + mu;
  i_up.clear();
  for (int i = 0; i < mu; i++)
    i_up.push_back(Nw + i);

  const auto t0 = std::chrono::steady_clock::now();
  basis = std::make_unique<Basis>(Nw + mu, K, /*products=*/false);
  for (int k = 1; k < K; k++)
    (void) basis->prefix(k);
  t_basis = seconds_since(t0);
  timings[0]["basis"] = t_basis;

  is_w.assign(static_cast<size_t>(basis->M), 1);
  if (!deterministic)
    for (int j = 0; j < basis->M; j++)
      for (int i : i_up)
        if (basis->exponents(j)[i] > 0)
          is_w[j] = 0;

  if (deterministic)
    {
      E.src.resize(static_cast<size_t>(basis->M));
      std::iota(E.src.begin(), E.src.end(), 0);
      E.tgt = E.src;
      E.val.assign(static_cast<size_t>(basis->M), 1.0);
    }
  else
    E = expectation_operator(*basis, i_sigma, i_up, Sigma);

  C = RowMatrix::Zero(n, basis->M);
}

void
TaylorPerturbation::set_steady_state()
{
  tape.steady_state.assign(static_cast<size_t>(3 * n + m), 0.0);
  for (int i = 0; i < 3 * n; i++)
    tape.steady_state[i] = ybar[i % n];
}

std::vector<int>
TaylorPerturbation::w_monomials(int k) const
{
  std::vector<int> rows;
  for (int j = 0; j < basis->size(k); j++)
    if (is_w[j])
      rows.push_back(j);
  return rows;
}

void
TaylorPerturbation::ensure_composition_tables() const
{
  if (has_comp_tables_)
    return;
  const Basis& b = *basis;
  const int nz = b.nvars;
  Bx_comp_ = std::make_unique<Basis>(nx, K, false);
  const uint64_t w_mask = (Nw >= 63) ? ~uint64_t {0} : ((uint64_t {1} << Nw) - 1);
  Bw_sub_ = &b.sub_basis(w_mask);
  const Basis& Bw = *Bw_sub_->basis;

  const int nv = Nw - nx;
  Basis Bg(nv, K, false);
  std::vector<int> vz;
  if (!deterministic)
    {
      vz = i_up;
      vz.push_back(i_sigma);
    }

  gammas_.clear();
  gammas_.reserve(static_cast<size_t>(Bg.M));
  std::vector<int> ce(static_cast<size_t>(nz), 0);
  std::vector<int> te(static_cast<size_t>(nz), 0);

  for (int gi = 0; gi < Bg.M; gi++)
    {
      const int s = Bg.degree[gi];
      const int* g = Bg.exponents(gi);
      const int r = Bx_comp_->offsets[K - s + 1];
      const int q = Bw.offsets[K - s + 1];
      GammaEntry ge;
      ge.s = s;
      ge.cidx.resize(static_cast<size_t>(r));
      ge.tidx.resize(static_cast<size_t>(q));
      for (int a = 0; a < r; a++)
        {
          std::ranges::fill(ce, 0);
          const int* ea = Bx_comp_->exponents(a);
          for (int p = 0; p < nx; p++)
            ce[p] = ea[p];
          for (int p = 0; p < nv; p++)
            ce[nx + p] = g[p];
          ge.cidx[a] = b.index(ce.data());
        }
      for (int wi = 0; wi < q; wi++)
        {
          std::ranges::fill(te, 0);
          const int* ew = Bw.exponents(wi);
          for (int p = 0; p < Nw; p++)
            te[p] = ew[p];
          for (int p = 0; p < nv; p++)
            te[vz[p]] += g[p];
          ge.tidx[wi] = b.index(te.data());
        }
      gammas_.push_back(std::move(ge));
    }
  has_comp_tables_ = true;
}

RowMatrix
TaylorPerturbation::compose_future(int k, const RowMatrix& Ck) const
{
  ensure_composition_tables();
  const Basis& Bx = *Bx_comp_;
  const Basis& bw = Bw_sub_->basis->prefix(k);
  const auto& emb = Bw_sub_->emb;

  // Extract state series in the w-basis (contiguous rows)
  std::vector<std::vector<double>> S(static_cast<size_t>(nx),
                                     std::vector<double>(static_cast<size_t>(bw.M), 0.0));
  for (int p = 0; p < nx; p++)
    {
      const int s_idx = states[p];
      for (int j = 0; j < bw.M; j++)
        S[p][j] = Ck(s_idx, emb[j]);
    }

  // Highest degree present in Ck on w-monomials
  int dmax = 0;
  for (int j = bw.M - 1; j >= 0; j--)
    {
      const int zj = emb[j];
      bool nz = false;
      for (int r = 0; r < n; r++)
        if (Ck(r, zj) != 0.0)
          {
            nz = true;
            break;
          }
      if (nz)
        {
          dmax = bw.degree[j];
          break;
        }
    }
  const int Nx = Bx.offsets[dmax + 1];

  // Group gammas by s = |gamma| <= k
  struct GroupAcc
  {
    int r {0};
    int q {0};
    std::vector<const GammaEntry*> entries;
    std::vector<RowMatrix> acc; // per gamma: n x q
  };
  std::map<int, GroupAcc> groups;
  for (const auto& ge : gammas_)
    if (ge.s <= k)
      groups[ge.s].entries.push_back(&ge);

  for (auto& [s, grp] : groups)
    {
      grp.r = std::min(Bx.offsets[k - s + 1], Nx);
      grp.q = bw.offsets[k - s + 1];
      grp.acc.assign(grp.entries.size(), RowMatrix::Zero(n, grp.q));
    }

  // Depth-first traversal along Bx parent tree with bounded-memory block contraction
  std::vector<std::vector<int>> children(static_cast<size_t>(Nx));
  for (int j = 1; j < Nx; j++)
    children[Bx.parent[j]].push_back(j);

  const int block = std::max(1, std::min(256, static_cast<int>(2e8 / (8.0 * std::max(bw.M, 1)))));
  RowMatrix buf(block, bw.M);
  std::vector<int> ids;
  ids.reserve(static_cast<size_t>(block));

  auto flush = [&]() {
    if (ids.empty())
      return;
    const int n_ids = static_cast<int>(ids.size());
    for (auto& [s, grp] : groups)
      {
        std::vector<int> sel;
        sel.reserve(static_cast<size_t>(n_ids));
        for (int pos = 0; pos < n_ids; pos++)
          if (ids[pos] < grp.r)
            sel.push_back(pos);
        if (sel.empty())
          continue;
        const int nsel = static_cast<int>(sel.size());
        const int ng = static_cast<int>(grp.entries.size());

        RowMatrix P_sel(nsel, grp.q);
        for (int a = 0; a < nsel; a++)
          P_sel.row(a) = buf.row(sel[a]).head(grp.q);

        RowMatrix Cs(static_cast<Eigen::Index>(ng) * n, nsel);
        for (int g = 0; g < ng; g++)
          {
            const auto& cidx = grp.entries[g]->cidx;
            for (int a = 0; a < nsel; a++)
              Cs.middleRows(static_cast<Eigen::Index>(g) * n, n).col(a) = Ck.col(cidx[ids[sel[a]]]);
          }

        const RowMatrix prod = Cs * P_sel; // (ng * n) x q
        for (int g = 0; g < ng; g++)
          grp.acc[g].noalias() += prod.middleRows(static_cast<Eigen::Index>(g) * n, n);
      }
    ids.clear();
  };

  auto visit = [&](auto&& self, int j, const std::vector<double>& P) -> void {
    buf.row(static_cast<Eigen::Index>(ids.size()))
        = Eigen::Map<const Eigen::RowVectorXd>(P.data(), bw.M);
    ids.push_back(j);
    if (static_cast<int>(ids.size()) == block)
      flush();
    for (int c : children[j])
      {
        const int d = Bx.degree[c];
        const auto next_P = bw.mul(P, S[Bx.var[c]], /*a_mindeg=*/d - 1, /*b_mindeg=*/1);
        self(self, c, next_P);
      }
  };

  std::vector<double> one(static_cast<size_t>(bw.M), 0.0);
  one[0] = 1.0;
  visit(visit, 0, one);
  flush();

  RowMatrix Y1 = RowMatrix::Zero(n, Ck.cols());
  for (const auto& [s, grp] : groups)
    {
      for (size_t g = 0; g < grp.entries.size(); g++)
        {
          const auto& tidx = grp.entries[g]->tidx;
          const RowMatrix& acc = grp.acc[g];
          for (int wi = 0; wi < grp.q; wi++)
            Y1.col(tidx[wi]) += acc.col(wi);
        }
    }
  return Y1;
}

RowMatrix
TaylorPerturbation::monomial_table(int k, const std::vector<Inner>& inner,
                                   const std::vector<int>& rows, bool linear) const
{
  const Basis& b = *basis;
  const Algebra alg(b, k);
  const int Mk = alg.M;
  std::vector<int> pos(static_cast<size_t>(Mk), -1);
  std::vector<std::vector<double>> full(inner.size());
  if (!linear)
    for (size_t v = 0; v < inner.size(); v++)
      if (inner[v].single < 0)
        full[v].assign(inner[v].c, inner[v].c + Mk);
  RowMatrix T(static_cast<Eigen::Index>(rows.size()), Mk);
  std::vector<double> prev(static_cast<size_t>(Mk));
  for (size_t r = 0; r < rows.size(); r++)
    {
      const int j = rows[r];
      pos[j] = static_cast<int>(r);
      if (j == 0)
        {
          T.row(static_cast<Eigen::Index>(r)).setZero();
          T(static_cast<Eigen::Index>(r), 0) = 1.0;
          continue;
        }
      const int p = b.parent[j], v = b.var[j], d = b.degree[j];
      Eigen::Map<Eigen::RowVectorXd>(prev.data(), Mk) = T.row(pos[p]);
      std::vector<double> out;
      if (inner[v].single >= 0)
        out = alg.shift(prev, inner[v].single);
      else if (linear)
        out = alg.mul_linear(prev, inner[v].c, d - 1);
      else
        out = alg.mul(prev, full[v]);
      T.row(static_cast<Eigen::Index>(r)) = Eigen::Map<const Eigen::RowVectorXd>(out.data(), Mk);
    }
  return T;
}

RowMatrix
TaylorPerturbation::residual(int k, const RowMatrix* C_override) const
{
  const Basis& b = *basis;
  const Algebra alg(b, k);
  const int Mk = alg.M;
  const RowMatrix& Csrc = C_override ? *C_override : C;
  if (Csrc.rows() != n || Csrc.cols() < Mk)
    throw ModelSemanticException("Perturbation: C override has wrong shape for residual(k)");
  const RowMatrix Ck = Csrc.leftCols(Mk);

  const RowMatrix Y1 = compose_future(k, Ck);

  std::vector<Value> args(static_cast<size_t>(3 * n + m));
  const uint64_t w_mask = (Nw >= 63) ? alg.basis.full_mask() : ((uint64_t {1} << Nw) - 1);
  const uint64_t full_mask = alg.basis.full_mask();

  for (int i = 0; i < n; i++)
    {
      std::vector<double> c1(Y1.row(i).data(), Y1.row(i).data() + Mk);
      c1[0] += ybar[i];
      args[i] = {false, 0.0, alg.basis.support_of(c1) & full_mask, std::move(c1)};

      std::vector<double> c0(Ck.row(i).data(), Ck.row(i).data() + Mk);
      c0[0] += ybar[i];
      args[n + i] = {false, 0.0, alg.basis.support_of(c0) & w_mask, std::move(c0)};

      args[2 * n + i] = {true, ybar[i], 0ULL, {}};
    }
  for (int p = 0; p < nx; p++)
    {
      std::vector<double> c = alg.variable(p);
      c[0] = ybar[states[p]];
      const uint64_t sup = (p < 63) ? (uint64_t {1} << p) : full_mask;
      args[2 * n + states[p]] = {false, 0.0, sup, std::move(c)};
    }
  for (int i = 0; i < m; i++)
    {
      if (i < mu)
        {
          const int vi = nx + i;
          const uint64_t sup = (vi < 63) ? (uint64_t {1} << vi) : full_mask;
          args[3 * n + i] = {false, 0.0, sup, alg.variable(vi)};
        }
      else
        args[3 * n + i] = {true, 0.0, 0ULL, {}};
    }

  const auto out = tape.eval_tps(&alg, args);
  RowMatrix F(n, Mk);
  for (int e = 0; e < n; e++)
    {
      if (out[e].scalar)
        {
          F.row(e).setZero();
          F(e, 0) = out[e].s;
        }
      else
        F.row(e) = Eigen::Map<const Eigen::RowVectorXd>(out[e].c.data(), Mk);
    }
  return E.apply(F);
}

std::vector<double>
TaylorPerturbation::eval_f(std::span<const double> y_plus, std::span<const double> y_curr,
                           std::span<const double> y_minus, std::span<const double> exo_in) const
{
  if (static_cast<int>(y_plus.size()) != n || static_cast<int>(y_curr.size()) != n
      || static_cast<int>(y_minus.size()) != n || static_cast<int>(exo_in.size()) != m)
    throw ModelSemanticException("Perturbation::eval_f: argument length mismatch");
  std::vector<double> args(static_cast<size_t>(3 * n + m));
  std::copy(y_plus.begin(), y_plus.end(), args.begin());
  std::copy(y_curr.begin(), y_curr.end(), args.begin() + n);
  std::copy(y_minus.begin(), y_minus.end(), args.begin() + 2 * n);
  std::copy(exo_in.begin(), exo_in.end(), args.begin() + 3 * n);
  return tape.eval_float(args);
}

std::pair<Matrix, std::vector<int>>
TaylorPerturbation::linear_operator(int k) const
{
  const Basis& b = *basis;
  const int Mk = b.size(k);
  std::vector<Inner> inner;
  for (int s : states)
    inner.push_back({-1, C.row(s).data() + 1});
  if (!deterministic)
    {
      for (int i : i_up)
        inner.push_back({i, nullptr});
      inner.push_back({i_sigma, nullptr});
    }
  const std::vector<int> rows = w_monomials(k);
  std::vector<int> cols;
  std::vector<int> colpos(static_cast<size_t>(Mk), -1);
  for (int j : rows)
    if (b.degree[j] == k)
      {
        colpos[j] = static_cast<int>(cols.size());
        cols.push_back(j);
      }
  const RowMatrix T = monomial_table(k, inner, rows, true);
  std::vector<int> rowpos(static_cast<size_t>(Mk), -1);
  for (size_t r = 0; r < rows.size(); r++)
    rowpos[rows[r]] = static_cast<int>(r);

  const auto N = static_cast<Eigen::Index>(cols.size());
  Matrix S = Matrix::Zero(N, N);
  for (Eigen::Index p = 0; p < N; p++)
    {
      const auto r = rowpos[cols[p]];
      for (size_t q = 0; q < E.src.size() && E.src[q] < Mk; q++)
        if (colpos[E.tgt[q]] >= 0)
          S(p, colpos[E.tgt[q]]) += E.val[q] * T(r, E.src[q]);
    }
  return {S, cols};
}

void
TaylorPerturbation::build_substitution_tables(const Matrix& G, const Matrix& H, int max_deg)
{
  if (!Bv_imp_)
    {
      Bx_imp_ = std::make_unique<Basis>(nx, K, false);
      Bv_imp_ = std::make_unique<Basis>(nx + mu, K, false);
    }
  Matrix GH(nx, nx + mu);
  if (nx > 0)
    {
      GH.leftCols(nx) = G;
      if (mu > 0)
        GH.rightCols(mu) = H;
    }
  TM_ = std::make_unique<LinearSubstitution<double>>(*Bx_imp_, *Bv_imp_, GH, max_deg);
}

const TaylorPerturbation::ImplicitIndex&
TaylorPerturbation::implicit_index(int k, const std::vector<int>& cols)
{
  if (auto it = implicit_cache_.find(k); it != implicit_cache_.end())
    return it->second;

  const Basis& b = *basis;
  const size_t nc = cols.size();
  ImplicitIndex idx;
  idx.a_exps.resize(nc * static_cast<size_t>(nx));
  idx.da.resize(nc);
  idx.nu.resize(nc);
  idx.jin.resize(nc);
  idx.mom.resize(nc);
  idx.px.resize(nc);
  idx.pv.resize(nc);

  std::map<std::vector<int>, double> mom_memo;
  std::vector<int> u_exp(static_cast<size_t>(mu), 0);

  for (size_t q = 0; q < nc; q++)
    {
      const int* e = b.exponents(cols[q]);
      int d_a = 0;
      for (int p = 0; p < nx; p++)
        {
          idx.a_exps[q * static_cast<size_t>(nx) + p] = e[p];
          d_a += e[p];
        }
      int n_u = 0;
      for (int p = 0; p < mu; p++)
        {
          u_exp[p] = e[nx + p];
          n_u += u_exp[p];
        }
      idx.da[q] = d_a;
      idx.nu[q] = n_u;
      idx.jin[q] = d_a + n_u;
      idx.mom[q] = (mu > 0) ? gaussian_moment(u_exp, Sigma, mom_memo) : 1.0;
      idx.px[q] = Bx_imp_->index(e) - Bx_imp_->offsets[d_a];
      idx.pv[q] = Bv_imp_->index(e) - Bv_imp_->offsets[d_a + n_u];
    }

  return implicit_cache_.emplace(k, std::move(idx)).first->second;
}

Matrix
TaylorPerturbation::apply_S_implicit(int k, const std::vector<int>& cols, const Matrix& D)
{
  const ImplicitIndex& idx = implicit_index(k, cols);
  const Basis& Bx = *Bx_imp_;
  std::vector<Matrix> P(static_cast<size_t>(k + 1));
  for (int j = 0; j <= k; j++)
    P[j] = Matrix::Zero(n, Bx.offsets[j + 1] - Bx.offsets[j]);

  for (size_t q = 0; q < cols.size(); q++)
    if (idx.mom[q] != 0.0)
      P[idx.da[q]].col(idx.px[q]).noalias() += idx.mom[q] * D.col(static_cast<Eigen::Index>(q));

  Matrix out = Matrix::Zero(n, static_cast<Eigen::Index>(cols.size()));
  for (int j = 0; j <= k; j++)
    {
      std::vector<int> g;
      for (size_t q = 0; q < cols.size(); q++)
        if (idx.jin[q] == j)
          g.push_back(static_cast<int>(q));
      if (g.empty())
        continue;
      const Matrix PT = TM_->apply(j, P[j]);
      for (int q : g)
        out.col(q) = PT.col(idx.pv[q]);
    }
  return out;
}

Matrix
TaylorPerturbation::solve_implicit(int k, const Matrix& A, const Matrix& B,
                                   const Eigen::PartialPivLU<Matrix>& lu, StatePowers& powers,
                                   const std::vector<int>& cols, const Matrix& Rc,
                                   const std::vector<char>& known)
{
  const ImplicitIndex& idx = implicit_index(k, cols);
  const Basis& Bx = *Bx_imp_;
  const size_t nc = cols.size();
  std::vector<Matrix> P(static_cast<size_t>(k + 1));
  for (int j = 0; j <= k; j++)
    P[j] = Matrix::Zero(n, Bx.offsets[j + 1] - Bx.offsets[j]);
  Matrix D = Matrix::Zero(n, static_cast<Eigen::Index>(nc));

  for (int j = k; j >= 0; j--)
    {
      std::vector<int> X, Y;
      for (size_t q = 0; q < nc; q++)
        if (idx.jin[q] == j && !known[q])
          (idx.nu[q] == 0 ? X : Y).push_back(static_cast<int>(q));

      if (!X.empty())
        {
          const Matrix PT = TM_->apply(j, P[j]);
          Matrix Wx(n, static_cast<Eigen::Index>(X.size()));
          Matrix RX(n, static_cast<Eigen::Index>(X.size()));
          std::vector<int> exps_x(X.size() * static_cast<size_t>(nx));
          for (size_t p = 0; p < X.size(); p++)
            {
              const int q = X[p];
              Wx.col(static_cast<Eigen::Index>(p)) = PT.col(idx.pv[q]);
              RX.col(static_cast<Eigen::Index>(p)) = Rc.col(q);
              for (int v = 0; v < nx; v++)
                exps_x[p * static_cast<size_t>(nx) + v] = idx.a_exps[q * static_cast<size_t>(nx) + v];
            }
          RX.noalias() += B * Wx;
          const Matrix DX = powers.solve(A, B, j, exps_x, RX);
          for (size_t p = 0; p < X.size(); p++)
            {
              const int q = X[p];
              D.col(q) = DX.col(static_cast<Eigen::Index>(p));
              P[j].col(idx.px[q]).noalias() += DX.col(static_cast<Eigen::Index>(p));
            }
        }
      if (!Y.empty())
        {
          const Matrix PT = TM_->apply(j, P[j]);
          Matrix Wy(n, static_cast<Eigen::Index>(Y.size()));
          Matrix RY(n, static_cast<Eigen::Index>(Y.size()));
          for (size_t p = 0; p < Y.size(); p++)
            {
              const int q = Y[p];
              Wy.col(static_cast<Eigen::Index>(p)) = PT.col(idx.pv[q]);
              RY.col(static_cast<Eigen::Index>(p)) = Rc.col(q);
            }
          RY.noalias() += B * Wy;
          const Matrix DY = lu.solve(-RY);
          for (size_t p = 0; p < Y.size(); p++)
            {
              const int q = Y[p];
              D.col(q) = DY.col(static_cast<Eigen::Index>(p));
              if (idx.mom[q] != 0.0)
                P[idx.da[q]].col(idx.px[q]).noalias()
                    += idx.mom[q] * DY.col(static_cast<Eigen::Index>(p));
            }
        }
    }
  return D;
}

Matrix
TaylorPerturbation::solve_implicit_condensed(
    int k, const Matrix& Atilde, const Matrix& Btilde, const Eigen::PartialPivLU<Matrix>& lu_tilde,
    const Eigen::PartialPivLU<Matrix>& lu_ss, const Matrix& Asd, const Matrix& Ads,
    const Matrix& Bsd, const std::vector<int>& dyn_vars, const std::vector<int>& stat_vars,
    const std::vector<int>& d_rows, const std::vector<int>& s_rows, StatePowers& powers,
    const std::vector<int>& cols, const Matrix& Rc, const std::vector<char>& known)
{
  const int nd = static_cast<int>(dyn_vars.size());
  const int ns = static_cast<int>(stat_vars.size());
  const size_t nc = cols.size();

  Matrix Rd(nd, static_cast<Eigen::Index>(nc));
  Matrix Rs(ns, static_cast<Eigen::Index>(nc));
  for (int i = 0; i < nd; i++)
    Rd.row(i) = Rc.row(d_rows[i]);
  for (int i = 0; i < ns; i++)
    Rs.row(i) = Rc.row(s_rows[i]);
  const Matrix Rtilde = Rd - Ads * lu_ss.solve(Rs);

  const ImplicitIndex& idx = implicit_index(k, cols);
  const Basis& Bx = *Bx_imp_;
  std::vector<Matrix> P_d(static_cast<size_t>(k + 1));
  for (int j = 0; j <= k; j++)
    P_d[j] = Matrix::Zero(nd, Bx.offsets[j + 1] - Bx.offsets[j]);

  Matrix Dd = Matrix::Zero(nd, static_cast<Eigen::Index>(nc));
  Matrix Wd = Matrix::Zero(nd, static_cast<Eigen::Index>(nc));

  for (int j = k; j >= 0; j--)
    {
      std::vector<int> X, Y;
      for (size_t q = 0; q < nc; q++)
        if (idx.jin[q] == j && !known[q])
          (idx.nu[q] == 0 ? X : Y).push_back(static_cast<int>(q));

      if (!X.empty())
        {
          const Matrix PTx = powers.apply_TG(j, P_d[j]);
          Matrix Wx(nd, static_cast<Eigen::Index>(X.size()));
          Matrix RX(nd, static_cast<Eigen::Index>(X.size()));
          std::vector<int> exps_x(X.size() * static_cast<size_t>(nx));
          for (size_t p = 0; p < X.size(); p++)
            {
              const int q = X[p];
              Wx.col(static_cast<Eigen::Index>(p)) = PTx.col(idx.px[q]);
              RX.col(static_cast<Eigen::Index>(p)) = Rtilde.col(q);
              for (int v = 0; v < nx; v++)
                exps_x[p * static_cast<size_t>(nx) + v] = idx.a_exps[q * static_cast<size_t>(nx) + v];
            }
          RX.noalias() += Btilde * Wx;
          const Matrix DX = powers.solve(Atilde, Btilde, j, exps_x, RX);
          for (size_t p = 0; p < X.size(); p++)
            {
              const int q = X[p];
              Dd.col(q) = DX.col(static_cast<Eigen::Index>(p));
              P_d[j].col(idx.px[q]).noalias() += DX.col(static_cast<Eigen::Index>(p));
            }
          if (Y.empty())
            {
              const Matrix PTx_after = powers.apply_TG(j, P_d[j]);
              for (int q : X)
                Wd.col(q) = PTx_after.col(idx.px[q]);
            }
        }
      if (!Y.empty())
        {
          const Matrix PT = TM_->apply(j, P_d[j]);
          for (int q : X)
            Wd.col(q) = PT.col(idx.pv[q]);
          Matrix Wy(nd, static_cast<Eigen::Index>(Y.size()));
          Matrix RY(nd, static_cast<Eigen::Index>(Y.size()));
          for (size_t p = 0; p < Y.size(); p++)
            {
              const int q = Y[p];
              Wy.col(static_cast<Eigen::Index>(p)) = PT.col(idx.pv[q]);
              Wd.col(q) = PT.col(idx.pv[q]);
              RY.col(static_cast<Eigen::Index>(p)) = Rtilde.col(q);
            }
          RY.noalias() += Btilde * Wy;
          const Matrix DY = lu_tilde.solve(-RY);
          for (size_t p = 0; p < Y.size(); p++)
            {
              const int q = Y[p];
              Dd.col(q) = DY.col(static_cast<Eigen::Index>(p));
              if (idx.mom[q] != 0.0)
                P_d[idx.da[q]].col(idx.px[q]).noalias()
                    += idx.mom[q] * DY.col(static_cast<Eigen::Index>(p));
            }
        }
    }

  const Matrix Ds = -lu_ss.solve(Rs + Asd * Dd + Bsd * Wd);
  Matrix D = Matrix::Zero(n, static_cast<Eigen::Index>(nc));
  for (int i = 0; i < nd; i++)
    D.row(dyn_vars[i]) = Dd.row(i);
  for (int i = 0; i < ns; i++)
    D.row(stat_vars[i]) = Ds.row(i);
  for (size_t q = 0; q < nc; q++)
    if (known[q])
      D.col(static_cast<Eigen::Index>(q)).setZero();
  return D;
}

void
TaylorPerturbation::solve(const std::string& check, bool verbose)
{
  if (check != "solve" && check != "full" && check != "none")
    throw ModelSemanticException("Perturbation: unknown check mode '" + check
                                 + "' (expected 'solve', 'full', or 'none')");

  const Basis& b = *basis;
  auto t0 = std::chrono::steady_clock::now();
  Matrix X = solve_quadratic(f_m, f_0, f_p, first_order_solver, condense_states);

  std::vector<char> is_state(static_cast<size_t>(n), 0);
  for (int s : states)
    is_state[s] = 1;
  const double xmax = X.cwiseAbs().maxCoeff();
  const auto sr = condense_states ? detect_shift_registers(f_p, f_0, f_m, f_e) : ShiftRegisters {};
  for (int i = 0; i < n; i++)
    if (!is_state[i])
      {
        if (condense_states && (sr.is_shift_var[i] || sr.is_shift_lag_only[i]))
          continue;
        if (X.col(i).cwiseAbs().maxCoeff() > 1e-10 * std::max(xmax, 1.0))
          throw EvaluationException("First-order solution depends on non-state variables");
        X.col(i).setZero();
      }

  C.setZero();
  for (int p = 0; p < nx; p++)
    for (int i = 0; i < n; i++)
      C(i, 1 + p) = X(i, states[p]);

  const Matrix A = f_0 + f_p * X;
  const Matrix& B = f_p;
  Matrix G(nx, nx);
  for (int p = 0; p < nx; p++)
    for (int q = 0; q < nx; q++)
      G(p, q) = X(states[p], states[q]);

  std::unique_ptr<StatePowers> powers;
  if (sylvester_method == "block" || sylvester_method == "implicit")
    powers = std::make_unique<StatePowers>(G, K, state_powers_dense_max);

  // Static variable condensation for higher-order solves
  std::vector<int> dyn_vars, stat_vars;
  for (int j = 0; j < n; j++)
    {
      if (f_m.col(j).cwiseAbs().maxCoeff() > 0.0 || f_p.col(j).cwiseAbs().maxCoeff() > 0.0)
        dyn_vars.push_back(j);
      else
        stat_vars.push_back(j);
    }
  const int nd = static_cast<int>(dyn_vars.size());
  const int ns = static_cast<int>(stat_vars.size());

  bool use_condense = false;
  if (condense_static == "true")
    use_condense = (ns > 0);
  else if (condense_static == "auto")
    use_condense = (n >= 30 && static_cast<double>(ns) >= 0.4 * static_cast<double>(n));

  std::vector<int> s_rows, d_rows;
  if (use_condense)
    {
      auto [sr_rows, dr_rows] = select_static_rows(A, stat_vars);
      s_rows = std::move(sr_rows);
      d_rows = std::move(dr_rows);
      use_condense = !s_rows.empty();
    }

  Matrix Atilde, Btilde, Ads, Asd, Bsd;
  std::unique_ptr<Eigen::PartialPivLU<Matrix>> lu_ss, lu_tilde, lu_A;
  if (use_condense)
    {
      Matrix Add(nd, nd), Ass(ns, ns), Bdd(nd, nd);
      Ads.resize(nd, ns);
      Asd.resize(ns, nd);
      Bsd.resize(ns, nd);
      for (int i = 0; i < nd; i++)
        for (int j = 0; j < nd; j++)
          {
            Add(i, j) = A(d_rows[i], dyn_vars[j]);
            Bdd(i, j) = B(d_rows[i], dyn_vars[j]);
          }
      for (int i = 0; i < ns; i++)
        for (int j = 0; j < nd; j++)
          {
            Asd(i, j) = A(s_rows[i], dyn_vars[j]);
            Bsd(i, j) = B(s_rows[i], dyn_vars[j]);
          }
      for (int i = 0; i < nd; i++)
        for (int j = 0; j < ns; j++)
          Ads(i, j) = A(d_rows[i], stat_vars[j]);
      for (int i = 0; i < ns; i++)
        for (int j = 0; j < ns; j++)
          Ass(i, j) = A(s_rows[i], stat_vars[j]);

      lu_ss = std::make_unique<Eigen::PartialPivLU<Matrix>>(Ass);
      Atilde = Add - Ads * lu_ss->solve(Asd);
      Btilde = Bdd - Ads * lu_ss->solve(Bsd);
      if (sylvester_method == "implicit")
        lu_tilde = std::make_unique<Eigen::PartialPivLU<Matrix>>(Atilde);
    }
  else if (sylvester_method == "implicit")
    lu_A = std::make_unique<Eigen::PartialPivLU<Matrix>>(A);

  const double basis_time = timings[0]["basis"];
  timings.clear();
  timings[0] = {{"basis", basis_time}, {"first_order", seconds_since(t0)}};
  unknowns.clear();
  gmres_iterations.clear();
  implicit_cache_.clear();
  max_residual = 0.0;

  const bool det_implicit = deterministic && sylvester_method == "implicit";

  for (int k = 1; k <= K; k++)
    {
      t0 = std::chrono::steady_clock::now();
      const RowMatrix R = residual(k);
      timings[k]["residual"] = seconds_since(t0);

      t0 = std::chrono::steady_clock::now();
      Matrix S;
      std::vector<int> cols;
      if (det_implicit || sylvester_method == "implicit")
        {
          if (!det_implicit && k <= 2)
            {
              Matrix H(nx, mu);
              for (int p = 0; p < nx; p++)
                for (int q = 0; q < mu; q++)
                  H(p, q) = C(states[p], 1 + nx + q);
              build_substitution_tables(G, H, k == 1 ? 1 : K);
            }
          const int Mk = b.size(k);
          for (int j = b.offsets[k]; j < Mk; j++)
            if (is_w[j])
              cols.push_back(j);
        }
      else
        {
          auto [S_k, cols_k] = linear_operator(k);
          S = std::move(S_k);
          cols = std::move(cols_k);
        }
      timings[k]["operator"] = seconds_since(t0);

      t0 = std::chrono::steady_clock::now();
      const auto N = static_cast<Eigen::Index>(cols.size());
      std::vector<char> known(static_cast<size_t>(N), 0);
      Matrix Rc(n, N);
      bool all_known = true;
      for (Eigen::Index q = 0; q < N; q++)
        {
          known[q] = (k == 1 && cols[q] < 1 + nx) ? 1 : 0;
          if (!known[q])
            all_known = false;
          Rc.col(q) = R.col(cols[q]);
        }

      Matrix D = Matrix::Zero(n, N);
      if (det_implicit)
        {
          if (!all_known)
            {
              std::vector<int> exps_x(static_cast<size_t>(N) * static_cast<size_t>(nx));
              for (Eigen::Index q = 0; q < N; q++)
                {
                  const int* e = b.exponents(cols[q]);
                  for (int p = 0; p < nx; p++)
                    exps_x[static_cast<size_t>(q) * static_cast<size_t>(nx) + p] = e[p];
                }
              if (use_condense)
                {
                  Matrix Rd(nd, N), Rs(ns, N);
                  for (int i = 0; i < nd; i++)
                    Rd.row(i) = Rc.row(d_rows[i]);
                  for (int i = 0; i < ns; i++)
                    Rs.row(i) = Rc.row(s_rows[i]);
                  const Matrix Rtilde = Rd - Ads * lu_ss->solve(Rs);
                  const Matrix Dd = powers->solve(Atilde, Btilde, k, exps_x, Rtilde);
                  // Permute Dd to basis order to apply TG, then back
                  const Basis& pb = *powers->basis;
                  std::vector<int> pos(static_cast<size_t>(N));
                  Matrix Dds(nd, N);
                  for (Eigen::Index q = 0; q < N; q++)
                    {
                      pos[q] = pb.index(&exps_x[static_cast<size_t>(q) * static_cast<size_t>(nx)])
                               - pb.offsets[k];
                      Dds.col(pos[q]) = Dd.col(q);
                    }
                  const Matrix Wds = powers->apply_TG(k, Dds);
                  Matrix Wd(nd, N);
                  for (Eigen::Index q = 0; q < N; q++)
                    Wd.col(q) = Wds.col(pos[q]);
                  const Matrix Ds = -lu_ss->solve(Rs + Asd * Dd + Bsd * Wd);
                  for (int i = 0; i < nd; i++)
                    D.row(dyn_vars[i]) = Dd.row(i);
                  for (int i = 0; i < ns; i++)
                    D.row(stat_vars[i]) = Ds.row(i);
                }
              else
                D = powers->solve(A, B, k, exps_x, Rc);
            }
        }
      else if (sylvester_method == "implicit")
        {
          if (use_condense)
            D = solve_implicit_condensed(k, Atilde, Btilde, *lu_tilde, *lu_ss, Asd, Ads, Bsd,
                                         dyn_vars, stat_vars, d_rows, s_rows, *powers, cols, Rc,
                                         known);
          else
            D = solve_implicit(k, A, B, *lu_A, *powers, cols, Rc, known);
        }
      else if (sylvester_method == "block" || sylvester_method == "block-schur")
        {
          std::vector<char> has_u(static_cast<size_t>(N), 0);
          std::vector<int> jdeg(static_cast<size_t>(N));
          for (Eigen::Index q = 0; q < N; q++)
            {
              const int* e = b.exponents(cols[q]);
              jdeg[q] = deterministic ? k : (k - e[i_sigma]);
              for (int i = 0; i < mu; i++)
                has_u[q] = has_u[q] || e[nx + i] > 0;
            }
          auto solve_x = [&](int j, const std::vector<int>& X_idx, const Matrix& RX) -> Matrix {
            if (powers)
              {
                std::vector<int> exps_x(X_idx.size() * static_cast<size_t>(nx));
                for (size_t p = 0; p < X_idx.size(); p++)
                  {
                    const int* e = b.exponents(cols[X_idx[p]]);
                    for (int v = 0; v < nx; v++)
                      exps_x[p * static_cast<size_t>(nx) + v] = e[v];
                  }
                return powers->solve(A, B, j, exps_x, RX);
              }
            // block-schur: full Schur of S[X, X]
            Matrix SX(static_cast<Eigen::Index>(X_idx.size()),
                      static_cast<Eigen::Index>(X_idx.size()));
            for (size_t p = 0; p < X_idx.size(); p++)
              for (size_t q = 0; q < X_idx.size(); q++)
                SX(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q))
                    = S(X_idx[p], X_idx[q]);
            return solve_gen_sylvester(A, B, SX, RX);
          };
          D = solve_order_block(A, B, S, Rc, jdeg, has_u, known, solve_x);
        }
      else
        {
          // sylvester_method == "schur"
          std::vector<int> u;
          for (Eigen::Index q = 0; q < N; q++)
            if (!known[q])
              u.push_back(static_cast<int>(q));
          if (!u.empty())
            {
              Matrix Su(static_cast<Eigen::Index>(u.size()), static_cast<Eigen::Index>(u.size()));
              Matrix Ru(n, static_cast<Eigen::Index>(u.size()));
              for (size_t p = 0; p < u.size(); p++)
                {
                  Ru.col(static_cast<Eigen::Index>(p)) = Rc.col(u[p]);
                  for (size_t q = 0; q < u.size(); q++)
                    Su(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q)) = S(u[p], u[q]);
                }
              const Matrix Du = solve_gen_sylvester(A, B, Su, Ru);
              for (size_t p = 0; p < u.size(); p++)
                D.col(u[p]) = Du.col(static_cast<Eigen::Index>(p));
            }
        }

      int nunknown = 0;
      for (Eigen::Index q = 0; q < N; q++)
        if (!known[q])
          {
            C.col(cols[q]) = D.col(q);
            nunknown++;
          }
      timings[k]["sylvester"] = seconds_since(t0);
      unknowns[k] = nunknown;

      double order_res = 0.0;
      if (check == "full")
        {
          const RowMatrix Rk = residual(k);
          order_res
              = Rk.middleCols(b.offsets[k], b.offsets[k + 1] - b.offsets[k]).cwiseAbs().maxCoeff();
          max_residual = std::max(max_residual, order_res);
        }
      else if (check == "solve")
        {
          Matrix Dk = Matrix::Zero(n, N);
          for (Eigen::Index q = 0; q < N; q++)
            if (!known[q])
              Dk.col(q) = C.col(cols[q]);
          Matrix DS;
          if (det_implicit)
            {
              const Basis& pb = *powers->basis;
              std::vector<int> pos(static_cast<size_t>(N));
              Matrix Ds(n, N);
              for (Eigen::Index q = 0; q < N; q++)
                {
                  pos[q] = pb.index(b.exponents(cols[q])) - pb.offsets[k];
                  Ds.col(pos[q]) = Dk.col(q);
                }
              const Matrix DSs = powers->apply_TG(k, Ds);
              DS.resize(n, N);
              for (Eigen::Index q = 0; q < N; q++)
                DS.col(q) = DSs.col(pos[q]);
            }
          else if (sylvester_method == "implicit")
            DS = apply_S_implicit(k, cols, Dk);
          else
            DS = Dk * S;
          const Matrix E_mat = A * Dk + B * DS + Rc;
          order_res = E_mat.size() > 0 ? E_mat.cwiseAbs().maxCoeff() : 0.0;
          max_residual = std::max(max_residual, order_res);
        }
      if (verbose)
        {
          const double tot = timings[k]["residual"] + timings[k]["operator"] + timings[k]["sylvester"];
          if (check != "none")
            std::printf("order %d: %d unknowns, max residual %.3e, total %.3fs\n", k, unknowns[k],
                        order_res, tot);
          else
            std::printf("order %d: %d unknowns, total %.3fs\n", k, unknowns[k], tot);
        }
    }

  if (powers)
    gmres_iterations = powers->iterations;
  solved = true;
}

RowMatrix
TaylorPerturbation::g(const RowMatrix& w, std::optional<int> order) const
{
  if (w.cols() != Nw)
    throw ModelSemanticException("Perturbation: w must have n_w = " + std::to_string(Nw)
                                 + " columns");
  const int k = order.value_or(K);
  if (k < 0 || k > K)
    throw ModelSemanticException("Perturbation: invalid truncation order");
  const std::vector<int> idx = w_monomials(k);
  RowMatrix out(w.rows(), n);
  for (Eigen::Index r = 0; r < w.rows(); r++)
    {
      for (int i = 0; i < n; i++)
        out(r, i) = ybar[i];
      for (int j : idx)
        {
          const int* e = basis->exponents(j);
          double mon = 1.0;
          for (int v = 0; v < Nw; v++)
            for (int p = 0; p < e[v]; p++)
              mon *= w(r, v);
          if (mon != 0.0)
            out.row(r) += mon * C.col(j).transpose();
        }
    }
  return out;
}

} // namespace perturbation
