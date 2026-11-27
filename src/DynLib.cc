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

#include "DynLib.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <typeinfo>
#include <unordered_map>

#include <boost/algorithm/string.hpp>

#include "Shocks.hh"

// Prototype for macro-expansion function from MacroExpandModFile.cc
stringstream macroExpandModFile(const filesystem::path& filename, const istream& modfile,
                                bool debug, bool save_macro, filesystem::path save_macro_file,
                                bool line_macro, const vector<pair<string, string>>& defines,
                                vector<filesystem::path> paths);

ExprNodeType
expression_type(expr_t expression)
{
  const std::type_info& type = typeid(*expression);
  if (type == typeid(NumConstNode))
    return ExprNodeType::NumConstNode;
  else if (type == typeid(VariableNode))
    return ExprNodeType::VariableNode;
  else if (type == typeid(UnaryOpNode))
    return ExprNodeType::UnaryOpNode;
  else if (type == typeid(BinaryOpNode))
    return ExprNodeType::BinaryOpNode;
  else if (type == typeid(TrinaryOpNode))
    return ExprNodeType::TrinaryOpNode;
  else
    throw EvaluationException("Unknown expression node type during evaluation");
  __builtin_unreachable();
}

DynareModel::DynareModel(const std::string& modfile_content_or_path,
                         int derivs_order,
                         int params_derivs_order,
                         bool strict,
                         std::optional<bool> stochastic)
{
  set_mod_file(modfile_content_or_path, derivs_order, params_derivs_order, strict, stochastic);
  set_json_string();
  set_symbols();
  set_equations();
  set_context();
  set_exogenous();
  set_lead_lag_incidence();
  set_symbolic_derivatives();
}

void
DynareModel::set_mod_file(const std::string& modfile_content_or_path,
                          int derivs_order,
                          int params_derivs_order,
                          bool strict,
                          std::optional<bool> stochastic)
{
  filesystem::path filepath;
  string content;
  vector<filesystem::path> paths;

  // Check if input is an existing file path
  std::error_code ec;
  if (filesystem::exists(modfile_content_or_path, ec))
    {
      filepath = filesystem::absolute(modfile_content_or_path);
      ifstream f(filepath);
      if (!f.is_open())
        throw SourceFileException("Cannot open file: " + modfile_content_or_path);
      stringstream ss;
      ss << f.rdbuf();
      content = ss.str();
      paths.push_back(filepath.parent_path());
    }
  else
    {
      filepath = "in_memory.mod";
      content = modfile_content_or_path;
    }

  // 1. Macro-expand MOD file
  istringstream modfile_stream(content);
  stringstream macro_output
      = macroExpandModFile(filepath, modfile_stream, false, false, "", false, {}, move(paths));

  // 2. Parse into AST
  const bool nostrict = !strict;
  const bool nowarn = true;
  warnings = make_unique<WarningConsolidation>(nowarn);
  driver = make_unique<ParsingDriver>(*warnings, nostrict);
  const bool debug = false;
  mod_file = driver->parse(macro_output, debug);

  // 3. Checking pass
  const bool stochastic_val = stochastic.value_or(false);
  mod_file->checkPass(nostrict, stochastic_val);

  // 4. Transformation pass
  const bool compute_xrefs = false;
  const bool transform_unary_ops = false;
  string exclude_eqs = "";
  string include_eqs = "";
  mod_file->transformPass(nostrict, stochastic_val, compute_xrefs,
                          transform_unary_ops, exclude_eqs, include_eqs);

  // 5. Evaluate parameters initialization, initval, and steady states
  const bool warn_uninit = false;
  mod_file->evalAllExpressions(warn_uninit);

  // 6. Computing pass for derivatives
  const bool no_tmp_terms = true;
  mod_file->mod_file_struct.order_option = derivs_order;

  mod_file->static_model = static_cast<StaticModel>(mod_file->dynamic_model);
  mod_file->static_model.computingPass(
      derivs_order,
      params_derivs_order,
      mod_file->global_eval_context,
      no_tmp_terms,
      false,
      false
  );
  mod_file->dynamic_model.computingPass(
      derivs_order,
      params_derivs_order,
      mod_file->global_eval_context,
      no_tmp_terms,
      false,
      false
  );
}

void
DynareModel::set_json_string()
{
  const string basename = "model";
  auto outputpoint = JsonOutputPointType::computingpass;
  auto json_output_mode = JsonFileOutputType::standardout;
  bool onlyjson = false;
  bool jsonderivsimple = true;

  // RAII stream buffer redirection
  stringstream buffer;
  streambuf* old_buf = cout.rdbuf(buffer.rdbuf());
  struct StreamGuard
  {
    streambuf* old;
    ~StreamGuard() { cout.rdbuf(old); }
  } guard {old_buf};

  mod_file->writeJsonOutput(basename, outputpoint, json_output_mode, onlyjson, jsonderivsimple);

  json_string = buffer.str();
  boost::replace_all(json_string, ", ,", ",");
  string prefix = "//-- BEGIN JSON --// \n";
  string suffix = "\n//-- END JSON --// \nJSON written after Computing step.\n";
  if (json_string.ends_with(suffix))
    json_string.erase(json_string.length() - suffix.length(), suffix.length());
  if (json_string.starts_with(prefix))
    json_string.erase(0, prefix.length());
}

void
DynareModel::set_symbols()
{
  const SymbolTable& table = mod_file->symbol_table;
  endogenous.clear();
  for (int id : table.endo_ids)
    endogenous.push_back(table.getName(id));

  exogenous.clear();
  for (int id : table.exo_ids)
    exogenous.push_back(table.getName(id));

  exogenous_det.clear();
  for (int id : table.exo_det_ids)
    exogenous_det.push_back(table.getName(id));

  parameters.clear();
  for (int id : table.param_ids)
    parameters.push_back(table.getName(id));

  symbol_info.clear();
  const DynamicModel& dm = mod_file->dynamic_model;
  for (const auto& [id, lag] : dm.inv_deriv_id_table)
    {
      SymbolType type = table.getType(id);
      int tsid = table.getTypeSpecificID(id);
      symbol_info.emplace_back(type, tsid, lag);
    }
}

void
DynareModel::set_equations()
{
  const DynamicModel& dm = mod_file->dynamic_model;
  equations.clear();
  for (expr_t eq : dm.equations)
    equations.push_back(eq->toString());
}

void
DynareModel::set_context()
{
  const SymbolTable& table = mod_file->symbol_table;
  eval_context_t new_context = mod_file->global_eval_context;

  // Add steady state to eval context for uninitialized variables
  for (const auto& [vect, expr] : mod_file->steady_state_model.def_table)
    {
      try
        {
          double val = expr->eval(new_context);
          for (int id : vect)
            if (new_context[id] == 0)
              new_context[id] = val;
        }
      catch (const ExprNode::EvalExternalFunctionException&)
        {
          throw ModelSemanticException("External functions are not supported yet in steady state evaluation.");
        }
      catch (const ExprNode::EvalException&)
        {
          throw EvaluationException("Evaluation error in steady state");
        }
    }

  context.clear();
  for (const auto& [id, val] : new_context)
    context[table.getName(id)] = val;
}

void
DynareModel::set_exogenous()
{
  const SymbolTable& table = mod_file->symbol_table;
  const eval_context_t& eval_ctx = mod_file->global_eval_context;
  covariances.clear();
  trajectories.clear();

  auto process_det_shocks = [&](const AbstractShocksStatement::det_shocks_t& det_shocks) {
    for (const auto& [id, shock_vec] : det_shocks)
      {
        string s = table.getName(id);
        auto& traj = trajectories[s];
        for (const auto& [period_range, expr] : shock_vec)
          {
            if (holds_alternative<pair<int, int>>(period_range))
              {
                auto [p1, p2] = get<pair<int, int>>(period_range);
                traj.emplace_back(p1, p2, expr->eval(eval_ctx));
              }
          }
      }
  };

  try
    {
      for (const auto& statement : mod_file->statements)
        {
          if (auto* shock = dynamic_cast<ShocksStatement*>(statement.get()))
            {
              if (shock->overwrite)
                {
                  covariances.clear();
                  trajectories.clear();
                }
              for (const auto& [id, expr] : shock->var_shocks)
                {
                  string s = table.getName(id);
                  covariances[{s, s}] = expr->eval(eval_ctx);
                }
              for (const auto& [id, expr] : shock->std_shocks)
                {
                  string s = table.getName(id);
                  covariances[{s, s}] = std::pow(expr->eval(eval_ctx), 2);
                }
              for (const auto& [key, expr] : shock->covar_shocks)
                {
                  const auto& [id1, id2] = key;
                  string s1 = table.getName(id1);
                  string s2 = table.getName(id2);
                  double covar = expr->eval(eval_ctx);
                  covariances[{s1, s2}] = covar;
                }
              for (const auto& [key, expr] : shock->corr_shocks)
                {
                  const auto& [id1, id2] = key;
                  string s1 = table.getName(id1);
                  string s2 = table.getName(id2);
                  double corr = expr->eval(eval_ctx);
                  double std_1 = std::sqrt(covariances[{s1, s1}]);
                  double std_2 = std::sqrt(covariances[{s2, s2}]);
                  covariances[{s1, s2}] = corr * std_1 * std_2;
                }
              process_det_shocks(shock->det_shocks);
            }
          else if (auto* shock = dynamic_cast<MShocksStatement*>(statement.get()))
            {
              if (shock->overwrite)
                trajectories.clear();
              process_det_shocks(shock->det_shocks);
            }
          else if (auto* shock = dynamic_cast<ShocksSurpriseStatement*>(statement.get()))
            {
              if (shock->overwrite)
                trajectories.clear();
              process_det_shocks(shock->surprise_shocks);
            }
        }
    }
  catch (const ExprNode::EvalException&)
    {
      throw EvaluationException("Evaluation error in shocks block");
    }
}

void
DynareModel::set_lead_lag_incidence()
{
  const DynamicModel& dm = mod_file->dynamic_model;
  const SymbolTable& table = mod_file->symbol_table;
  max_endo_lag = dm.max_endo_lag;
  max_endo_lead = dm.max_endo_lead;

  lead_lag_incidence.clear();
  int num_endo = table.endo_nbr();
  lead_lag_incidence.resize(num_endo);

  for (int endoID = 0; endoID < num_endo; endoID++)
    {
      lead_lag_incidence[endoID].resize(max_endo_lag + max_endo_lead + 1, 0);
      for (int lag = -max_endo_lag; lag <= max_endo_lead; lag++)
        {
          try
            {
              int varID = dm.getDerivID(table.getID(SymbolType::endogenous, endoID), lag);
              lead_lag_incidence[endoID][lag + max_endo_lag] = dm.getLegacyJacobianCol(varID) + 1;
            }
          catch (...)
            {
              lead_lag_incidence[endoID][lag + max_endo_lag] = 0;
            }
        }
    }
}

void
DynareModel::set_symbolic_derivatives()
{
  const DynamicModel& dm = mod_file->dynamic_model;
  symb_jacob_endo = vector<symb_jacobian_t>(3);
  symb_jacob_exo.clear();
  symb_jacob_exo_det.clear();

  if (dm.derivatives.size() > 1)
    {
      for (const auto& [vect, expr] : dm.derivatives[1])
        {
          int eq = vect[0];
          for (size_t i = 1; i < vect.size(); i++)
            {
              int derivID = vect[i];
              SymbolType st = dm.getTypeByDerivID(derivID);
              int tsid = dm.getTypeSpecificIDByDerivID(derivID);
              switch (st)
                {
                case SymbolType::endogenous:
                  {
                    int lag = dm.getLagByDerivID(derivID);
                    if (lag > 1 || lag < -1)
                      throw ModelSemanticException("Unsupported lag value: only -1, 0, and 1 are supported");
                    symb_jacob_endo[lag + 1][{eq, tsid}] = expr;
                    break;
                  }
                case SymbolType::exogenous:
                  symb_jacob_exo[{eq, tsid}] = expr;
                  break;
                case SymbolType::exogenousDet:
                  symb_jacob_exo_det[{eq, tsid}] = expr;
                  break;
                default:
                  break;
                }
            }
        }
    }

  symb_jacob_params.clear();
  if (dm.params_derivatives.contains({0, 1}))
    {
      for (const auto& [indices, expr] : dm.params_derivatives.at({0, 1}))
        {
          int eq = indices[0];
          int param = dm.getTypeSpecificIDByDerivID(indices[1]);
          symb_jacob_params[{eq, param}] = expr;
        }
    }

  symb_derivatives.clear();
  for (size_t i = 1; i < dm.derivatives.size(); i++)
    symb_derivatives.push_back(dm.derivatives[i]);
}

double
DynareModel::evaluate_with_lags(
    expr_t expression,
    const vector<span<const double>>& endo,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  try
    {
      switch (expression_type(expression))
        {
        case ExprNodeType::NumConstNode:
          {
            auto* expr = static_cast<NumConstNode*>(expression);
            return mod_file->num_constants.getDouble(expr->id);
          }
        case ExprNodeType::VariableNode:
          {
            auto* expr = static_cast<VariableNode*>(expression);
            int lag = expr->lag;
            if (lag > 1 || lag < -1)
              throw ModelSemanticException("Unsupported lag value: only -1, 0, and 1 are supported");
            int id = expr->symb_id;
            SymbolType type = mod_file->symbol_table.getType(id);
            int sid = mod_file->symbol_table.getTypeSpecificID(id);
            switch (type)
              {
              case SymbolType::endogenous:
                return endo[lag + 1][sid];
              case SymbolType::exogenous:
                return exo[sid];
              case SymbolType::exogenousDet:
                return exo_det[sid];
              case SymbolType::parameter:
                return params[sid];
              default:
                throw ModelSemanticException("Unsupported variable type in evaluation");
              }
          }
        case ExprNodeType::UnaryOpNode:
          {
            auto* expr = static_cast<UnaryOpNode*>(expression);
            double arg = evaluate_with_lags(expr->arg, endo, exo, exo_det, params);
            return expr->eval_opcode(expr->op_code, arg);
          }
        case ExprNodeType::BinaryOpNode:
          {
            auto* expr = static_cast<BinaryOpNode*>(expression);
            double arg1 = evaluate_with_lags(expr->arg1, endo, exo, exo_det, params);
            double arg2 = evaluate_with_lags(expr->arg2, endo, exo, exo_det, params);
            BinaryOpcode opcode = expr->op_code;
            if (opcode == BinaryOpcode::equal)
              opcode = BinaryOpcode::minus;
            return expr->eval_opcode(arg1, opcode, arg2, expr->powerDerivOrder);
          }
        case ExprNodeType::TrinaryOpNode:
          {
            auto* expr = static_cast<TrinaryOpNode*>(expression);
            double arg1 = evaluate_with_lags(expr->arg1, endo, exo, exo_det, params);
            double arg2 = evaluate_with_lags(expr->arg2, endo, exo, exo_det, params);
            double arg3 = evaluate_with_lags(expr->arg3, endo, exo, exo_det, params);
            return expr->eval_opcode(arg1, expr->op_code, arg2, arg3);
          }
        default:
          throw EvaluationException("Unknown expression node type");
        }
      __builtin_unreachable();
    }
  catch (const ExprNode::EvalExternalFunctionException&)
    {
      throw ModelSemanticException("External functions are not supported yet in evaluation.");
    }
  catch (const ExprNode::EvalException&)
    {
      throw EvaluationException("Evaluation error in equation");
    }
}

vector<double>
DynareModel::residuals(
    span<const double> endo_future,
    span<const double> endo_present,
    span<const double> endo_past,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  vector<span<const double>> endo {endo_past, endo_present, endo_future};
  vector<double> res;
  res.reserve(mod_file->dynamic_model.equations.size());
  for (expr_t eq : mod_file->dynamic_model.equations)
    res.push_back(evaluate_with_lags(eq, endo, exo, exo_det, params));
  return res;
}

void
DynareModel::eval_symb_jacob(
    const symb_jacobian_t& symb_jacob,
    jacobian_t& out,
    const vector<span<const double>>& endo,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  for (const auto& [key, expr] : symb_jacob)
    out[key] = evaluate_with_lags(expr, endo, exo, exo_det, params);
}

vector<jacobian_t>
DynareModel::jacobians(
    span<const double> endo_future,
    span<const double> endo_present,
    span<const double> endo_past,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  vector<span<const double>> endo {endo_past, endo_present, endo_future};
  vector<jacobian_t> res(6);
  eval_symb_jacob(symb_jacob_endo[2], res[0], endo, exo, exo_det, params);
  eval_symb_jacob(symb_jacob_endo[1], res[1], endo, exo, exo_det, params);
  eval_symb_jacob(symb_jacob_endo[0], res[2], endo, exo, exo_det, params);
  eval_symb_jacob(symb_jacob_exo, res[3], endo, exo, exo_det, params);
  eval_symb_jacob(symb_jacob_exo_det, res[4], endo, exo, exo_det, params);
  eval_symb_jacob(symb_jacob_params, res[5], endo, exo, exo_det, params);
  return res;
}

JacobianBlocks
DynareModel::jacobian_blocks(
    span<const double> endo_future,
    span<const double> endo_present,
    span<const double> endo_past,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  JacobianBlocks blocks;
  blocks.n_eq = static_cast<int>(mod_file->dynamic_model.equations.size());
  blocks.n_endo = static_cast<int>(endogenous.size());
  blocks.n_exo = static_cast<int>(exogenous.size());
  blocks.n_exo_det = static_cast<int>(exogenous_det.size());
  blocks.n_params = static_cast<int>(parameters.size());

  blocks.lead.assign(blocks.n_eq * blocks.n_endo, 0.0);
  blocks.curr.assign(blocks.n_eq * blocks.n_endo, 0.0);
  blocks.lag.assign(blocks.n_eq * blocks.n_endo, 0.0);
  blocks.exo.assign(blocks.n_eq * blocks.n_exo, 0.0);
  blocks.exo_det.assign(blocks.n_eq * blocks.n_exo_det, 0.0);
  blocks.params.assign(blocks.n_eq * blocks.n_params, 0.0);

  vector<span<const double>> endo {endo_past, endo_present, endo_future};

  // Future / Lead (symb_jacob_endo[2])
  for (const auto& [key, expr] : symb_jacob_endo[2])
    blocks.lead[key.first * blocks.n_endo + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  // Present / Current (symb_jacob_endo[1])
  for (const auto& [key, expr] : symb_jacob_endo[1])
    blocks.curr[key.first * blocks.n_endo + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  // Past / Lag (symb_jacob_endo[0])
  for (const auto& [key, expr] : symb_jacob_endo[0])
    blocks.lag[key.first * blocks.n_endo + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  // Exogenous
  for (const auto& [key, expr] : symb_jacob_exo)
    blocks.exo[key.first * blocks.n_exo + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  // Exogenous deterministic
  for (const auto& [key, expr] : symb_jacob_exo_det)
    blocks.exo_det[key.first * blocks.n_exo_det + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  // Parameters
  for (const auto& [key, expr] : symb_jacob_params)
    blocks.params[key.first * blocks.n_params + key.second]
        = evaluate_with_lags(expr, endo, exo, exo_det, params);

  return blocks;
}

tuple<vector<double>, int, int>
DynareModel::jacobian(
    span<const double> endo_future,
    span<const double> endo_present,
    span<const double> endo_past,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  const DynamicModel& dm = mod_file->dynamic_model;
  int n_eq = static_cast<int>(dm.equations.size());
  int n_cols = dm.getJacobianColsNbr();
  vector<double> mat(n_eq * n_cols, 0.0);

  vector<span<const double>> endo {endo_past, endo_present, endo_future};

  if (dm.derivatives.size() > 1)
    {
      for (const auto& [vect, expr] : dm.derivatives[1])
        {
          int eq = vect[0];
          int derivID = vect[1];
          try
            {
              int col = dm.getJacobianCol(derivID);
              mat[eq * n_cols + col] = evaluate_with_lags(expr, endo, exo, exo_det, params);
            }
          catch (const DataTree::UnknownDerivIDException&)
            {
              // Ignore derivatives not belonging to endogenous/exogenous
            }
        }
    }

  return {mat, n_eq, n_cols};
}

vector<double>
DynareModel::static_residuals(
    span<const double> endo,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  // In static model, lag is 0 for all endogenous variables
  vector<span<const double>> endo_static {endo, endo, endo};
  vector<double> res;
  res.reserve(mod_file->static_model.equations.size());
  for (expr_t eq : mod_file->static_model.equations)
    res.push_back(evaluate_with_lags(eq, endo_static, exo, exo_det, params));
  return res;
}

tuple<vector<double>, int, int>
DynareModel::static_jacobian(
    span<const double> endo,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  const StaticModel& sm = mod_file->static_model;
  int n_eq = static_cast<int>(sm.equations.size());
  int n_endo = static_cast<int>(endogenous.size());
  vector<double> mat(n_eq * n_endo, 0.0);
  vector<span<const double>> endo_static {endo, endo, endo};

  if (sm.derivatives.size() > 1)
    {
      for (const auto& [vect, expr] : sm.derivatives[1])
        {
          int eq = vect[0];
          int derivID = vect[1];
          if (sm.getTypeByDerivID(derivID) == SymbolType::endogenous)
            {
              int tsid = sm.getTypeSpecificIDByDerivID(derivID);
              mat[eq * n_endo + tsid] = evaluate_with_lags(expr, endo_static, exo, exo_det, params);
            }
        }
    }

  return {mat, n_eq, n_endo};
}

derivatives_t
DynareModel::derivatives(
    span<const double> endo_future,
    span<const double> endo_present,
    span<const double> endo_past,
    span<const double> exo,
    span<const double> exo_det,
    span<const double> params) const
{
  vector<span<const double>> endo {endo_past, endo_present, endo_future};
  derivatives_t res;
  for (const auto& fixed_order_derivs : symb_derivatives)
    {
      coo_matrix_t coords;
      for (const auto& [vect, expr] : fixed_order_derivs)
        coords.emplace_back(vect, evaluate_with_lags(expr, endo, exo, exo_det, params));
      res.push_back(coords);
    }
  return res;
}

namespace
{

tape::Opcode
to_tape_unary_opcode(UnaryOpcode op)
{
  using tape::Opcode;
  switch (op)
    {
    case UnaryOpcode::uminus:
      return Opcode::neg;
    case UnaryOpcode::exp:
      return Opcode::exp;
    case UnaryOpcode::log:
      return Opcode::log;
    case UnaryOpcode::log10:
      return Opcode::log10;
    case UnaryOpcode::cos:
      return Opcode::cos;
    case UnaryOpcode::sin:
      return Opcode::sin;
    case UnaryOpcode::tan:
      return Opcode::tan;
    case UnaryOpcode::acos:
      return Opcode::acos;
    case UnaryOpcode::asin:
      return Opcode::asin;
    case UnaryOpcode::atan:
      return Opcode::atan;
    case UnaryOpcode::cosh:
      return Opcode::cosh;
    case UnaryOpcode::sinh:
      return Opcode::sinh;
    case UnaryOpcode::tanh:
      return Opcode::tanh;
    case UnaryOpcode::acosh:
      return Opcode::acosh;
    case UnaryOpcode::asinh:
      return Opcode::asinh;
    case UnaryOpcode::atanh:
      return Opcode::atanh;
    case UnaryOpcode::sqrt:
      return Opcode::sqrt;
    case UnaryOpcode::cbrt:
      return Opcode::cbrt;
    case UnaryOpcode::abs:
      return Opcode::abs;
    case UnaryOpcode::sign:
      return Opcode::sign;
    case UnaryOpcode::steadyState:
      return Opcode::steady_state;
    case UnaryOpcode::erf:
      return Opcode::erf;
    case UnaryOpcode::erfc:
      return Opcode::erfc;
    default:
      throw ModelSemanticException("TapeFun: unsupported unary opcode in expression");
    }
}

tape::Opcode
to_tape_binary_opcode(BinaryOpcode op)
{
  using tape::Opcode;
  switch (op)
    {
    case BinaryOpcode::plus:
      return Opcode::add;
    case BinaryOpcode::minus:
    case BinaryOpcode::equal:
      return Opcode::sub;
    case BinaryOpcode::times:
      return Opcode::mul;
    case BinaryOpcode::divide:
      return Opcode::div;
    case BinaryOpcode::power:
      return Opcode::pow;
    case BinaryOpcode::powerDeriv:
      return Opcode::pow_deriv;
    case BinaryOpcode::max:
      return Opcode::max;
    case BinaryOpcode::min:
      return Opcode::min;
    case BinaryOpcode::less:
      return Opcode::lt;
    case BinaryOpcode::greater:
      return Opcode::gt;
    case BinaryOpcode::lessEqual:
      return Opcode::le;
    case BinaryOpcode::greaterEqual:
      return Opcode::ge;
    case BinaryOpcode::equalEqual:
      return Opcode::eq;
    case BinaryOpcode::different:
      return Opcode::ne;
    }
  __builtin_unreachable();
}

tape::Opcode
to_tape_trinary_opcode(TrinaryOpcode op)
{
  using tape::Opcode;
  switch (op)
    {
    case TrinaryOpcode::normcdf:
      return Opcode::normcdf;
    case TrinaryOpcode::normpdf:
      return Opcode::normpdf;
    }
  __builtin_unreachable();
}

class ModelTapeCompiler
{
public:
  ModelTapeCompiler(tape::TapeFun& tf, const ModFile& mod_file,
                    std::span<const double> folded_params, bool is_dynamic, bool include_labels,
                    int group_exo_det, int group_params) :
      tf_ {tf},
      mod_file_ {mod_file},
      table_ {mod_file.symbol_table},
      folded_params_ {folded_params},
      is_dynamic_ {is_dynamic},
      include_labels_ {include_labels},
      group_exo_det_ {group_exo_det},
      group_params_ {group_params}
  {
  }

  int
  compile(expr_t e)
  {
    if (auto it = expr_memo_.find(e); it != expr_memo_.end())
      return it->second;

    int id = -1;
    switch (expression_type(e))
      {
      case ExprNodeType::NumConstNode:
        {
          auto* nc = static_cast<NumConstNode*>(e);
          id = tf_.emit_const(mod_file_.num_constants.getDouble(nc->id));
          break;
        }
      case ExprNodeType::VariableNode:
        {
          auto* v = static_cast<VariableNode*>(e);
          const int sid = table_.getTypeSpecificID(v->symb_id);
          const std::string& sym_name = table_.getName(v->symb_id);
          switch (table_.getType(v->symb_id))
            {
            case SymbolType::endogenous:
              if (is_dynamic_)
                {
                  if (v->lag < -1 || v->lag > 1)
                    throw ModelSemanticException(
                        "TapeFun: only lags/leads -1, 0 and 1 are supported in dynamic model");
                  const int group = 1 - v->lag;
                  std::string lbl;
                  if (include_labels_)
                    {
                      lbl = sym_name;
                      if (v->lag == 1)
                        lbl += "(+1)";
                      else if (v->lag == -1)
                        lbl += "(-1)";
                    }
                  id = tf_.emit_in(group, sid, std::move(lbl));
                }
              else
                id = tf_.emit_in(0, sid, include_labels_ ? sym_name : std::string {});
              break;
            case SymbolType::exogenous:
              if (is_dynamic_ && v->lag != 0)
                throw ModelSemanticException(
                    "TapeFun: exogenous variables must have lag 0 in dynamic model");
              id = tf_.emit_in(is_dynamic_ ? 3 : 1, sid,
                               include_labels_ ? sym_name : std::string {});
              break;
            case SymbolType::exogenousDet:
              if (group_exo_det_ < 0)
                throw ModelSemanticException("TapeFun: unexpected deterministic exogenous symbol");
              id = tf_.emit_in(group_exo_det_, sid, include_labels_ ? sym_name : std::string {});
              break;
            case SymbolType::parameter:
              if (!folded_params_.empty())
                id = tf_.emit_const(folded_params_[sid]);
              else
                id = tf_.emit_in(group_params_, sid, include_labels_ ? sym_name : std::string {});
              break;
            default:
              throw ModelSemanticException("TapeFun: unsupported symbol type in equation ("
                                           + sym_name + ")");
            }
          break;
        }
      case ExprNodeType::UnaryOpNode:
        {
          auto* u = static_cast<UnaryOpNode*>(e);
          const int a = compile(u->arg);
          id = tf_.emit_op(to_tape_unary_opcode(u->op_code), a);
          break;
        }
      case ExprNodeType::BinaryOpNode:
        {
          auto* bn = static_cast<BinaryOpNode*>(e);
          const int a = compile(bn->arg1);
          const int b = compile(bn->arg2);
          const tape::Opcode op = to_tape_binary_opcode(bn->op_code);
          const int order = (op == tape::Opcode::pow_deriv) ? bn->powerDerivOrder : -1;
          id = tf_.emit_op(op, a, b, order);
          break;
        }
      case ExprNodeType::TrinaryOpNode:
        {
          auto* tn = static_cast<TrinaryOpNode*>(e);
          const int a = compile(tn->arg1);
          const int b = compile(tn->arg2);
          const int c = compile(tn->arg3);
          id = tf_.emit_op(to_tape_trinary_opcode(tn->op_code), a, b, c);
          break;
        }
      }

    expr_memo_[e] = id;
    return id;
  }

private:
  tape::TapeFun& tf_;
  const ModFile& mod_file_;
  const SymbolTable& table_;
  std::span<const double> folded_params_;
  bool is_dynamic_;
  bool include_labels_;
  int group_exo_det_;
  int group_params_;
  std::unordered_map<expr_t, int> expr_memo_;
};

} // namespace

tape::TapeFun
build_dynamic_tape(const DynareModel& model, int derivs_order,
                   std::span<const double> folded_params, bool include_labels)
{
  const ModFile& mod_file = model.get_mod_file();
  const auto& eqs = model.dynamic_equations();
  const auto& derivs = model.dynamic_derivatives();
  const int n_endo = static_cast<int>(model.endogenous.size());
  const int n_exo = static_cast<int>(model.exogenous.size());
  const int n_exo_det = static_cast<int>(model.exogenous_det.size());
  const int n_param = static_cast<int>(model.parameters.size());
  const int n_eq = static_cast<int>(eqs.size());

  if (!folded_params.empty() && static_cast<int>(folded_params.size()) != n_param)
    throw std::invalid_argument("build_dynamic_tape: folded_params size mismatch");

  const auto endo_syms = include_labels ? model.endogenous : std::vector<std::string> {};

  tape::TapeFun tf;
  tf.add_input({"y_future", {n_endo}, endo_syms, false});
  tf.add_input({"y_curr", {n_endo}, endo_syms, false});
  tf.add_input({"y_past", {n_endo}, endo_syms, false});
  tf.add_input(
      {"exo", {n_exo}, include_labels ? model.exogenous : std::vector<std::string> {}, false});

  int group_exo_det = -1;
  if (n_exo_det > 0)
    group_exo_det = tf.add_input({"exo_det",
                                  {n_exo_det},
                                  include_labels ? model.exogenous_det : std::vector<std::string> {},
                                  false});

  const int group_params = tf.add_input(
      {"params", {n_param}, include_labels ? model.parameters : std::vector<std::string> {}, true});

  ModelTapeCompiler compiler(tf, mod_file, folded_params, /*is_dynamic=*/true, include_labels,
                             group_exo_det, group_params);

  const int out_res = tf.add_output({"residual", {n_eq}, tape::TensorFormat::dense, {}});
  for (int eq = 0; eq < n_eq; eq++)
    {
      const int node_id = compiler.compile(eqs[eq]);
      tf.emit_out(out_res, {eq}, node_id,
                  include_labels ? ("eq[" + std::to_string(eq) + "]") : "");
    }

  if (derivs_order >= 1 && derivs.size() > 1)
    {
      const int out_j_fut
          = tf.add_output({"J_future", {n_eq, n_endo}, tape::TensorFormat::sparse_coo, {}});
      const int out_j_cur
          = tf.add_output({"J_curr", {n_eq, n_endo}, tape::TensorFormat::sparse_coo, {}});
      const int out_j_pas
          = tf.add_output({"J_past", {n_eq, n_endo}, tape::TensorFormat::sparse_coo, {}});
      const int out_j_exo
          = tf.add_output({"J_exo", {n_eq, n_exo}, tape::TensorFormat::sparse_coo, {}});
      int out_j_exd = -1;
      if (n_exo_det > 0)
        out_j_exd = tf.add_output(
            {"J_exo_det", {n_eq, n_exo_det}, tape::TensorFormat::sparse_coo, {}});

      for (const auto& [vect, expr] : derivs[1])
        {
          const int eq = vect[0];
          const int deriv_id = vect[1];
          const auto [st, tsid, lag] = model.dynamic_deriv_info(deriv_id);
          const int val_id = compiler.compile(expr);
          switch (st)
            {
            case SymbolType::endogenous:
              if (lag == 1)
                tf.emit_out(out_j_fut, {eq, tsid}, val_id);
              else if (lag == 0)
                tf.emit_out(out_j_cur, {eq, tsid}, val_id);
              else if (lag == -1)
                tf.emit_out(out_j_pas, {eq, tsid}, val_id);
              break;
            case SymbolType::exogenous:
              tf.emit_out(out_j_exo, {eq, tsid}, val_id);
              break;
            case SymbolType::exogenousDet:
              if (out_j_exd >= 0)
                tf.emit_out(out_j_exd, {eq, tsid}, val_id);
              break;
            default:
              break;
            }
        }

      const int n_dyn_vars = 3 * n_endo + n_exo + n_exo_det;
      auto map_deriv_id = [&](int deriv_id) -> int {
        const auto [st, tsid, lag] = model.dynamic_deriv_info(deriv_id);
        switch (st)
          {
          case SymbolType::endogenous:
            return (1 - lag) * n_endo + tsid;
          case SymbolType::exogenous:
            return 3 * n_endo + tsid;
          case SymbolType::exogenousDet:
            return 3 * n_endo + n_exo + tsid;
          default:
            return -1;
          }
      };

      const int max_o = std::min(derivs_order, static_cast<int>(derivs.size()) - 1);
      for (int o = 2; o <= max_o; o++)
        {
          std::vector<int> shape(static_cast<size_t>(o + 1), n_dyn_vars);
          shape[0] = n_eq;
          std::vector<int> sym_axes(static_cast<size_t>(o));
          std::iota(sym_axes.begin(), sym_axes.end(), 1);
          const int out_go = tf.add_output({"g" + std::to_string(o),
                                            std::move(shape),
                                            tape::TensorFormat::sparse_symmetric_coo,
                                            std::move(sym_axes)});

          for (const auto& [vect, expr] : derivs[o])
            {
              std::vector<int> coords(static_cast<size_t>(o + 1));
              coords[0] = vect[0];
              bool valid = true;
              for (int k = 1; k <= o; k++)
                {
                  const int mapped = map_deriv_id(vect[k]);
                  if (mapped < 0)
                    {
                      valid = false;
                      break;
                    }
                  coords[k] = mapped;
                }
              if (!valid)
                continue;
              std::ranges::sort(coords.begin() + 1, coords.end());
              const int val_id = compiler.compile(expr);
              tf.emit_out(out_go, std::move(coords), val_id);
            }
        }
    }

  return tf;
}

tape::TapeFun
build_static_tape(const DynareModel& model, int derivs_order,
                  std::span<const double> folded_params, bool include_labels)
{
  const ModFile& mod_file = model.get_mod_file();
  const auto& eqs = model.static_equations();
  const auto& derivs = model.static_derivatives();
  const int n_endo = static_cast<int>(model.endogenous.size());
  const int n_exo = static_cast<int>(model.exogenous.size());
  const int n_exo_det = static_cast<int>(model.exogenous_det.size());
  const int n_param = static_cast<int>(model.parameters.size());
  const int n_eq = static_cast<int>(eqs.size());

  if (!folded_params.empty() && static_cast<int>(folded_params.size()) != n_param)
    throw std::invalid_argument("build_static_tape: folded_params size mismatch");

  tape::TapeFun tf;
  tf.add_input(
      {"y", {n_endo}, include_labels ? model.endogenous : std::vector<std::string> {}, false});
  tf.add_input(
      {"exo", {n_exo}, include_labels ? model.exogenous : std::vector<std::string> {}, false});

  int group_exo_det = -1;
  if (n_exo_det > 0)
    group_exo_det = tf.add_input({"exo_det",
                                  {n_exo_det},
                                  include_labels ? model.exogenous_det : std::vector<std::string> {},
                                  false});

  const int group_params = tf.add_input(
      {"params", {n_param}, include_labels ? model.parameters : std::vector<std::string> {}, true});

  ModelTapeCompiler compiler(tf, mod_file, folded_params, /*is_dynamic=*/false, include_labels,
                             group_exo_det, group_params);

  const int out_res = tf.add_output({"residual", {n_eq}, tape::TensorFormat::dense, {}});
  for (int eq = 0; eq < n_eq; eq++)
    {
      const int node_id = compiler.compile(eqs[eq]);
      tf.emit_out(out_res, {eq}, node_id,
                  include_labels ? ("eq[" + std::to_string(eq) + "]") : "");
    }

  if (derivs_order >= 1 && derivs.size() > 1)
    {
      const int out_j = tf.add_output({"J", {n_eq, n_endo}, tape::TensorFormat::sparse_coo, {}});
      for (const auto& [vect, expr] : derivs[1])
        {
          const int eq = vect[0];
          const int deriv_id = vect[1];
          const auto [st, tsid] = model.static_deriv_info(deriv_id);
          if (st == SymbolType::endogenous)
            {
              const int val_id = compiler.compile(expr);
              tf.emit_out(out_j, {eq, tsid}, val_id);
            }
        }
    }

  return tf;
}

