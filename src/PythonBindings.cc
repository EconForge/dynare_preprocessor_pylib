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

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#ifdef COMPILER
# undef COMPILER
#endif

#include "DynLib.hh"
#include "Exceptions.hh"
#include "Perturbation.hh"
#include "Tape.hh"

namespace nb = nanobind;

namespace
{

struct InputSpan
{
  const double* data {nullptr};
  size_t size {0};
  std::vector<double> storage;

  InputSpan(nb::handle h)
  {
    if (nb::isinstance<nb::ndarray<>>(h))
      {
        nb::ndarray<const double, nb::c_contig, nb::device::cpu> arr
            = nb::cast<nb::ndarray<const double, nb::c_contig, nb::device::cpu>>(h);
        data = arr.data();
        size = arr.size();
      }
    else if (nb::isinstance<nb::sequence>(h))
      {
        nb::sequence seq = nb::cast<nb::sequence>(h);
        size_t n = nb::len(seq);
        storage.reserve(n);
        for (size_t i = 0; i < n; i++)
          storage.push_back(nb::cast<double>(seq[i]));
        data = storage.data();
        size = storage.size();
      }
    else
      throw nb::type_error("Expected a numpy array or a sequence of floats");
  }

  [[nodiscard]] std::span<const double>
  span() const
  {
    return {data, size};
  }
};

nb::object
to_numpy_1d(const std::vector<double>& vec)
{
  size_t n = vec.size();
  auto* ptr = new double[n];
  std::copy(vec.begin(), vec.end(), ptr);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  size_t shape[1] = {n};
  return nb::ndarray<nb::numpy, double, nb::ndim<1>>(ptr, 1, shape, owner).cast();
}

nb::object
to_numpy_2d(const std::vector<double>& vec, size_t rows, size_t cols)
{
  size_t total = rows * cols;
  auto* ptr = new double[total];
  std::copy(vec.begin(), vec.end(), ptr);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  size_t shape[2] = {rows, cols};
  return nb::ndarray<nb::numpy, double, nb::ndim<2>>(ptr, 2, shape, owner).cast();
}

nb::object
to_numpy_nd(const std::vector<double>& vec, const std::vector<int>& shape_in)
{
  size_t n = vec.size();
  auto* ptr = new double[n];
  std::copy(vec.begin(), vec.end(), ptr);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  std::vector<size_t> shape(shape_in.size());
  for (size_t i = 0; i < shape_in.size(); i++)
    shape[i] = static_cast<size_t>(shape_in[i]);
  return nb::ndarray<nb::numpy, double>(ptr, shape.size(), shape.data(), owner).cast();
}

nb::object
to_numpy_matrix(const Eigen::Ref<const perturbation::RowMatrix>& mat)
{
  return to_numpy_2d(std::vector<double>(mat.data(), mat.data() + mat.size()),
                     static_cast<size_t>(mat.rows()), static_cast<size_t>(mat.cols()));
}

nb::object
to_numpy_1d_int64(const std::vector<int>& data)
{
  auto* ptr = new int64_t[data.size()];
  for (size_t i = 0; i < data.size(); i++)
    ptr[i] = static_cast<int64_t>(data[i]);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<int64_t*>(p); });
  size_t shape[1] = {data.size()};
  return nb::ndarray<nb::numpy, int64_t, nb::ndim<1>>(ptr, 1, shape, owner).cast();
}

nb::object
to_numpy_2d_int64(const std::vector<int>& data, size_t rows, size_t cols)
{
  auto* ptr = new int64_t[rows * cols];
  for (size_t i = 0; i < rows * cols; i++)
    ptr[i] = static_cast<int64_t>(data[i]);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<int64_t*>(p); });
  size_t shape[2] = {rows, cols};
  return nb::ndarray<nb::numpy, int64_t, nb::ndim<2>>(ptr, 2, shape, owner).cast();
}

nb::object
to_numpy_1d_bool(const std::vector<char>& data)
{
  auto* ptr = new bool[data.size()];
  for (size_t i = 0; i < data.size(); i++)
    ptr[i] = (data[i] != 0);
  nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<bool*>(p); });
  size_t shape[1] = {data.size()};
  return nb::ndarray<nb::numpy, bool, nb::ndim<1>>(ptr, 1, shape, owner).cast();
}

// Contiguous float64 2D array from any array-like
perturbation::RowMatrix
from_array_like_2d(nb::handle h, const char* name)
{
  nb::object arr = nb::module_::import_("numpy").attr("ascontiguousarray")(h, "float64");
  if (nb::cast<int>(arr.attr("ndim")) != 2)
    throw nb::value_error((std::string(name) + " must be a 2D array").c_str());
  auto a = nb::cast<nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>>(arr);
  perturbation::RowMatrix out(a.shape(0), a.shape(1));
  std::copy(a.data(), a.data() + a.size(), out.data());
  return out;
}

struct ExceptionTypes
{
  PyObject* dynare {nullptr};
  PyObject* source {nullptr};
  PyObject* parser {nullptr};
  PyObject* macro {nullptr};
  PyObject* semantic {nullptr};
  PyObject* equation {nullptr};
  PyObject* statement {nullptr};
  PyObject* fileio {nullptr};
  PyObject* eval {nullptr};
  PyObject* internal {nullptr};
};

static ExceptionTypes g_exc_types;

void
set_source_location_attrs(nb::object& exc_obj,
                          const std::optional<SourceLocation>& loc,
                          const std::string& msg)
{
  if (loc)
    {
      nb::setattr(exc_obj, "location", nb::cast(*loc));
      nb::setattr(exc_obj, "filename", nb::cast(loc->filename));
      nb::setattr(exc_obj, "line", nb::cast(loc->begin_line));
      nb::setattr(exc_obj, "column", nb::cast(loc->begin_column));
      nb::setattr(exc_obj, "begin_line", nb::cast(loc->begin_line));
      nb::setattr(exc_obj, "begin_column", nb::cast(loc->begin_column));
      nb::setattr(exc_obj, "end_line", nb::cast(loc->end_line));
      nb::setattr(exc_obj, "end_column", nb::cast(loc->end_column));
    }
  else
    {
      nb::setattr(exc_obj, "location", nb::none());
      nb::setattr(exc_obj, "filename", nb::none());
      nb::setattr(exc_obj, "line", nb::none());
      nb::setattr(exc_obj, "column", nb::none());
      nb::setattr(exc_obj, "begin_line", nb::none());
      nb::setattr(exc_obj, "begin_column", nb::none());
      nb::setattr(exc_obj, "end_line", nb::none());
      nb::setattr(exc_obj, "end_column", nb::none());
    }
  nb::setattr(exc_obj, "message", nb::cast(msg));
}

void
set_semantic_attrs(nb::object& exc_obj, const ModelSemanticException& e)
{
  if (e.getEquationNumber())
    nb::setattr(exc_obj, "equation_number", nb::cast(*e.getEquationNumber()));
  else
    nb::setattr(exc_obj, "equation_number", nb::none());

  if (e.getEquationLineno())
    {
      int l = *e.getEquationLineno();
      nb::setattr(exc_obj, "equation_lineno", nb::cast(l));
      nb::setattr(exc_obj, "line", nb::cast(l));
      nb::setattr(exc_obj, "begin_line", nb::cast(l));
      nb::setattr(exc_obj, "end_line", nb::cast(l));
    }
  else
    {
      nb::setattr(exc_obj, "equation_lineno", nb::none());
      nb::setattr(exc_obj, "line", nb::none());
      nb::setattr(exc_obj, "begin_line", nb::none());
      nb::setattr(exc_obj, "end_line", nb::none());
    }

  if (e.getLocation())
    nb::setattr(exc_obj, "location", nb::cast(*e.getLocation()));
  else
    nb::setattr(exc_obj, "location", nb::none());

  nb::setattr(exc_obj, "column", nb::none());
  nb::setattr(exc_obj, "begin_column", nb::none());
  nb::setattr(exc_obj, "end_column", nb::none());
  nb::setattr(exc_obj, "filename", nb::none());

  if (e.getEquationTag())
    nb::setattr(exc_obj, "equation_tag", nb::cast(*e.getEquationTag()));
  else
    nb::setattr(exc_obj, "equation_tag", nb::none());

  if (e.getSymbolName())
    nb::setattr(exc_obj, "symbol_name", nb::cast(*e.getSymbolName()));
  else
    nb::setattr(exc_obj, "symbol_name", nb::none());

  nb::setattr(exc_obj, "message", nb::cast(e.getMessage()));
}

void
set_statement_attrs(nb::object& exc_obj, const StatementException& e)
{
  nb::setattr(exc_obj, "statement_name", nb::cast(e.getStatementName()));
  if (e.getOptionName())
    nb::setattr(exc_obj, "option_name", nb::cast(*e.getOptionName()));
  else
    nb::setattr(exc_obj, "option_name", nb::none());
  nb::setattr(exc_obj, "message", nb::cast(e.getMessage()));
  nb::setattr(exc_obj, "location", nb::none());
  nb::setattr(exc_obj, "line", nb::none());
  nb::setattr(exc_obj, "column", nb::none());
  nb::setattr(exc_obj, "filename", nb::none());
}

void
set_fileio_attrs(nb::object& exc_obj, const FileIOException& e)
{
  nb::setattr(exc_obj, "path", nb::cast(e.getPath().string()));
  nb::setattr(exc_obj, "action", nb::cast(e.getAction()));
  nb::setattr(exc_obj, "message", nb::cast(std::string(e.what())));
  nb::setattr(exc_obj, "location", nb::none());
  nb::setattr(exc_obj, "line", nb::none());
  nb::setattr(exc_obj, "column", nb::none());
  nb::setattr(exc_obj, "filename", nb::none());
}

void
set_dynare_attrs(nb::object& exc_obj, const DynareException& e)
{
  nb::setattr(exc_obj, "message", nb::cast(std::string(e.what())));
  nb::setattr(exc_obj, "location", nb::none());
  nb::setattr(exc_obj, "line", nb::none());
  nb::setattr(exc_obj, "column", nb::none());
  nb::setattr(exc_obj, "filename", nb::none());
}

template <typename ExcType, typename SetAttrsFunc>
void
raise_py_exception(PyObject* py_type, const ExcType& e, SetAttrsFunc set_attrs)
{
  nb::str msg = nb::str(e.what());
  PyObject* exc = PyObject_CallOneArg(py_type, msg.ptr());
  if (!exc)
    return;
  nb::object exc_obj = nb::steal(exc);
  set_attrs(exc_obj, e);
#if PY_VERSION_HEX >= 0x030C0000
  PyErr_SetRaisedException(exc_obj.release().ptr());
#else
  PyErr_SetObject(py_type, exc_obj.ptr());
#endif
}

} // namespace

NB_MODULE(_dynare_preprocessor, m)
{
  m.doc() = "Dynare Preprocessor Model API and Python Wrapper";

  // Exception hierarchy
  nb::exception<DynareException> ex_dynare(m, "DynareException");
  [[maybe_unused]] nb::exception<SourceFileException> ex_source(m, "SourceFileException", ex_dynare);
  [[maybe_unused]] nb::exception<ParserException> ex_parser(m, "ParserException", ex_source);
  [[maybe_unused]] nb::exception<MacroException> ex_macro(m, "MacroException", ex_source);
  nb::exception<ModelSemanticException> ex_semantic(m, "ModelSemanticException", ex_dynare);
  [[maybe_unused]] nb::exception<EquationException> ex_equation(m, "EquationException", ex_semantic);
  [[maybe_unused]] nb::exception<StatementException> ex_statement(m, "StatementException", ex_dynare);
  [[maybe_unused]] nb::exception<FileIOException> ex_fileio(m, "FileIOException", ex_dynare);
  nb::exception<EvaluationException> ex_eval(m, "EvaluationException", ex_dynare);
  [[maybe_unused]] nb::exception<InternalCompilerException> ex_internal(m, "InternalCompilerException", ex_dynare);

  // Aliases for compatibility with dynare_lite
  m.attr("PreprocessorException") = ex_dynare;
  m.attr("UnsupportedFeatureException") = ex_semantic;
  m.attr("EvalException") = ex_eval;

  // SourceLocation class
  nb::class_<SourceLocation>(m, "SourceLocation")
      .def(nb::init<>())
      .def(nb::init<string, int, int, int, int>(),
           nb::arg("filename") = "",
           nb::arg("begin_line") = 1,
           nb::arg("begin_column") = 1,
           nb::arg("end_line") = 1,
           nb::arg("end_column") = 1)
      .def_rw("filename", &SourceLocation::filename)
      .def_rw("begin_line", &SourceLocation::begin_line)
      .def_rw("begin_column", &SourceLocation::begin_column)
      .def_rw("end_line", &SourceLocation::end_line)
      .def_rw("end_column", &SourceLocation::end_column)
      .def_prop_ro("line", [](const SourceLocation& sl) { return sl.begin_line; })
      .def_prop_ro("column", [](const SourceLocation& sl) { return sl.begin_column; })
      .def_prop_ro("col", [](const SourceLocation& sl) { return sl.begin_column; })
      .def("__repr__",
           [](const SourceLocation& sl) {
             return "<SourceLocation " + sl.to_string() + ">";
           })
      .def("__str__", &SourceLocation::to_string)
      .def("__eq__",
           [](const SourceLocation& a, nb::handle other) {
             if (!other.is_valid() || other.is_none() || !nb::isinstance<SourceLocation>(other))
               return false;
             const auto& b = nb::cast<const SourceLocation&>(other);
             return a.filename == b.filename && a.begin_line == b.begin_line
                    && a.begin_column == b.begin_column && a.end_line == b.end_line
                    && a.end_column == b.end_column;
           },
           nb::arg("other").none());

  // Register custom translator for detailed exception attributes
  g_exc_types.dynare = ex_dynare.ptr();
  g_exc_types.source = ex_source.ptr();
  g_exc_types.parser = ex_parser.ptr();
  g_exc_types.macro = ex_macro.ptr();
  g_exc_types.semantic = ex_semantic.ptr();
  g_exc_types.equation = ex_equation.ptr();
  g_exc_types.statement = ex_statement.ptr();
  g_exc_types.fileio = ex_fileio.ptr();
  g_exc_types.eval = ex_eval.ptr();
  g_exc_types.internal = ex_internal.ptr();

  nb::register_exception_translator(
      [](const std::exception_ptr& p, void* payload) {
        auto* t = static_cast<ExceptionTypes*>(payload);
        try
          {
            std::rethrow_exception(p);
          }
        catch (const ParserException& e)
          {
            raise_py_exception(t->parser, e, [](nb::object& o, const ParserException& ex) {
              set_source_location_attrs(o, ex.getLocation(), ex.getMessage());
              nb::setattr(o, "undeclared_variables", nb::cast(ex.getUndeclaredVariables()));
            });
          }
        catch (const MacroException& e)
          {
            raise_py_exception(t->macro, e, [](nb::object& o, const MacroException& ex) {
              set_source_location_attrs(o, ex.getLocation(), ex.getMessage());
              nb::setattr(o, "backtrace", nb::cast(ex.getBacktrace()));
            });
          }
        catch (const SourceFileException& e)
          {
            raise_py_exception(t->source, e, [](nb::object& o, const SourceFileException& ex) {
              set_source_location_attrs(o, ex.getLocation(), ex.getMessage());
            });
          }
        catch (const EquationException& e)
          {
            raise_py_exception(t->equation, e, [](nb::object& o, const EquationException& ex) {
              set_semantic_attrs(o, ex);
            });
          }
        catch (const ModelSemanticException& e)
          {
            raise_py_exception(t->semantic, e, [](nb::object& o, const ModelSemanticException& ex) {
              set_semantic_attrs(o, ex);
            });
          }
        catch (const StatementException& e)
          {
            raise_py_exception(t->statement, e, [](nb::object& o, const StatementException& ex) {
              set_statement_attrs(o, ex);
            });
          }
        catch (const FileIOException& e)
          {
            raise_py_exception(t->fileio, e, [](nb::object& o, const FileIOException& ex) {
              set_fileio_attrs(o, ex);
            });
          }
        catch (const EvaluationException& e)
          {
            raise_py_exception(t->eval, e, [](nb::object& o, const EvaluationException& ex) {
              set_dynare_attrs(o, ex);
            });
          }
        catch (const InternalCompilerException& e)
          {
            raise_py_exception(t->internal, e, [](nb::object& o, const InternalCompilerException& ex) {
              set_dynare_attrs(o, ex);
            });
          }
        catch (const DynareException& e)
          {
            raise_py_exception(t->dynare, e, [](nb::object& o, const DynareException& ex) {
              set_dynare_attrs(o, ex);
            });
          }
      },
      &g_exc_types);

  // SymbolType enum
  nb::enum_<SymbolType>(m, "SymbolType")
      .value("endogenous", SymbolType::endogenous)
      .value("exogenous", SymbolType::exogenous)
      .value("exogenous_det", SymbolType::exogenousDet)
      .value("parameter", SymbolType::parameter)
      .export_values();

  // JacobianBlocks class
  nb::class_<JacobianBlocks>(m, "JacobianBlocks")
      .def_prop_ro("lead",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.lead, b.n_eq, b.n_endo);
                   })
      .def_prop_ro("curr",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.curr, b.n_eq, b.n_endo);
                   })
      .def_prop_ro("lag",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.lag, b.n_eq, b.n_endo);
                   })
      .def_prop_ro("exo",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.exo, b.n_eq, b.n_exo);
                   })
      .def_prop_ro("exo_det",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.exo_det, b.n_eq, b.n_exo_det);
                   })
      .def_prop_ro("params",
                   [](const JacobianBlocks& b) {
                     return to_numpy_2d(b.params, b.n_eq, b.n_params);
                   })
      .def("__len__", [](const JacobianBlocks&) { return 6; })
      .def("__getitem__",
           [](const JacobianBlocks& b, int idx) -> nb::object {
             if (idx < 0)
               idx += 6;
             switch (idx)
               {
               case 0:
                 return to_numpy_2d(b.lead, b.n_eq, b.n_endo);
               case 1:
                 return to_numpy_2d(b.curr, b.n_eq, b.n_endo);
               case 2:
                 return to_numpy_2d(b.lag, b.n_eq, b.n_endo);
               case 3:
                 return to_numpy_2d(b.exo, b.n_eq, b.n_exo);
               case 4:
                 return to_numpy_2d(b.exo_det, b.n_eq, b.n_exo_det);
               case 5:
                 return to_numpy_2d(b.params, b.n_eq, b.n_params);
               default:
                 throw nb::index_error("Index out of range for JacobianBlocks (must be 0-5)");
               }
           })
      .def("__iter__", [](const JacobianBlocks& b) {
        nb::list lst;
        lst.append(to_numpy_2d(b.lead, b.n_eq, b.n_endo));
        lst.append(to_numpy_2d(b.curr, b.n_eq, b.n_endo));
        lst.append(to_numpy_2d(b.lag, b.n_eq, b.n_endo));
        lst.append(to_numpy_2d(b.exo, b.n_eq, b.n_exo));
        lst.append(to_numpy_2d(b.exo_det, b.n_eq, b.n_exo_det));
        lst.append(to_numpy_2d(b.params, b.n_eq, b.n_params));
        return nb::iter(lst);
      });

  // DynareModel class
  nb::class_<DynareModel>(m, "DynareModel")
      .def(nb::init<const std::string&, int, int, bool, std::optional<bool>>(),
           nb::arg("modfile_content_or_path"),
           nb::arg("derivs_order") = 1,
           nb::arg("params_derivs_order") = 0,
           nb::arg("strict") = false,
           nb::arg("stochastic") = nb::none())
      .def_ro("endogenous", &DynareModel::endogenous)
      .def_ro("exogenous", &DynareModel::exogenous)
      .def_ro("exogenous_det", &DynareModel::exogenous_det)
      .def_ro("parameters", &DynareModel::parameters)
      .def_ro("equations", &DynareModel::equations)
      .def_ro("context", &DynareModel::context)
      .def_ro("covariances", &DynareModel::covariances)
      .def_ro("trajectories", &DynareModel::trajectories)
      .def_ro("symbol_info", &DynareModel::symbol_info)
      .def_ro("json_string", &DynareModel::json_string)
      .def_ro("lead_lag_incidence", &DynareModel::lead_lag_incidence)
      .def_ro("max_endo_lag", &DynareModel::max_endo_lag)
      .def_ro("max_endo_lead", &DynareModel::max_endo_lead)
      .def("residuals",
           [](const DynareModel& model,
              nb::handle endo_future,
              nb::handle endo_present,
              nb::handle endo_past,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_fut(endo_future);
             InputSpan s_pres(endo_present);
             InputSpan s_past(endo_past);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             return to_numpy_1d(model.residuals(
                 s_fut.span(), s_pres.span(), s_past.span(),
                 s_exo.span(), s_exo_det.span(), s_params.span()));
           },
           nb::arg("endo_future"), nb::arg("endo_present"), nb::arg("endo_past"),
           nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Evaluate dynamic residuals F(y_{t+1}, y_t, y_{t-1}, e_t, params) as a 1D NumPy array")
      .def("jacobians",
           [](const DynareModel& model,
              nb::handle endo_future,
              nb::handle endo_present,
              nb::handle endo_past,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_fut(endo_future);
             InputSpan s_pres(endo_present);
             InputSpan s_past(endo_past);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             return model.jacobians(
                 s_fut.span(), s_pres.span(), s_past.span(),
                 s_exo.span(), s_exo_det.span(), s_params.span());
           },
           nb::arg("endo_future"), nb::arg("endo_present"), nb::arg("endo_past"),
           nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Return sparse maps for jacobian blocks (compatibility with dynare_lite)")
      .def("jacobian_blocks",
           [](const DynareModel& model,
              nb::handle endo_future,
              nb::handle endo_present,
              nb::handle endo_past,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_fut(endo_future);
             InputSpan s_pres(endo_present);
             InputSpan s_past(endo_past);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             return model.jacobian_blocks(
                 s_fut.span(), s_pres.span(), s_past.span(),
                 s_exo.span(), s_exo_det.span(), s_params.span());
           },
           nb::arg("endo_future"), nb::arg("endo_present"), nb::arg("endo_past"),
           nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Return structured JacobianBlocks with 2D NumPy arrays: lead, curr, lag, exo, exo_det, params")
      .def("jacobian",
           [](const DynareModel& model,
              nb::handle endo_future,
              nb::handle endo_present,
              nb::handle endo_past,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_fut(endo_future);
             InputSpan s_pres(endo_present);
             InputSpan s_past(endo_past);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             auto [mat, n_eq, n_cols] = model.jacobian(
                 s_fut.span(), s_pres.span(), s_past.span(),
                 s_exo.span(), s_exo_det.span(), s_params.span());
             return to_numpy_2d(mat, n_eq, n_cols);
           },
           nb::arg("endo_future"), nb::arg("endo_present"), nb::arg("endo_past"),
           nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Evaluate the combined dynamic Jacobian as a 2D NumPy array")
      .def("static_residuals",
           [](const DynareModel& model,
              nb::handle endo,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_endo(endo);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             return to_numpy_1d(model.static_residuals(
                 s_endo.span(), s_exo.span(), s_exo_det.span(), s_params.span()));
           },
           nb::arg("endo"), nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Evaluate static (steady-state) residuals as a 1D NumPy array")
      .def("static_jacobian",
           [](const DynareModel& model,
              nb::handle endo,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_endo(endo);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             auto [mat, n_eq, n_endo] = model.static_jacobian(
                 s_endo.span(), s_exo.span(), s_exo_det.span(), s_params.span());
             return to_numpy_2d(mat, n_eq, n_endo);
           },
           nb::arg("endo"), nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Evaluate static (steady-state) Jacobian as a 2D NumPy array")
      .def("derivatives",
           [](const DynareModel& model,
              nb::handle endo_future,
              nb::handle endo_present,
              nb::handle endo_past,
              nb::handle exo,
              nb::handle exo_det,
              nb::handle params) {
             InputSpan s_fut(endo_future);
             InputSpan s_pres(endo_present);
             InputSpan s_past(endo_past);
             InputSpan s_exo(exo);
             InputSpan s_exo_det(exo_det);
             InputSpan s_params(params);
             return model.derivatives(
                 s_fut.span(), s_pres.span(), s_past.span(),
                 s_exo.span(), s_exo_det.span(), s_params.span());
           },
           nb::arg("endo_future"), nb::arg("endo_present"), nb::arg("endo_past"),
           nb::arg("exo"), nb::arg("exo_det"), nb::arg("params"),
           "Evaluate higher-order derivatives in COO format")
      .def("dynamic_tape",
           [](const DynareModel& model, int derivs_order, nb::handle params, bool include_labels) {
             if (params.is_none())
               return build_dynamic_tape(model, derivs_order, {}, include_labels);
             InputSpan s_params(params);
             return build_dynamic_tape(model, derivs_order, s_params.span(), include_labels);
           },
           nb::arg("derivs_order") = 0, nb::arg("params") = nb::none(),
           nb::arg("include_labels") = true,
           "Build a TapeFun for the dynamic model equations (and optional analytical derivatives)")
      .def("static_tape",
           [](const DynareModel& model, int derivs_order, nb::handle params, bool include_labels) {
             if (params.is_none())
               return build_static_tape(model, derivs_order, {}, include_labels);
             InputSpan s_params(params);
             return build_static_tape(model, derivs_order, s_params.span(), include_labels);
           },
           nb::arg("derivs_order") = 0, nb::arg("params") = nb::none(),
           nb::arg("include_labels") = true,
           "Build a TapeFun for the static model equations (and optional analytical Jacobian)");
  // Basis class (monomial basis for truncated power series)
  using perturbation::Basis;
  nb::class_<Basis>(
      m, "Basis",
      "Monomial basis in `nvars` variables up to total degree `order`, sorted by degree.")
      .def(nb::init<int, int, bool>(), nb::arg("nvars"), nb::arg("order"),
           nb::arg("products") = false)
      .def_ro("nvars", &Basis::nvars)
      .def_ro("order", &Basis::order)
      .def_ro("M", &Basis::M)
      .def_prop_ro("offsets", [](const Basis& b) { return to_numpy_1d_int64(b.offsets); })
      .def_prop_ro("exps",
                   [](const Basis& b) {
                     return to_numpy_2d_int64(b.exps, static_cast<size_t>(b.M),
                                              static_cast<size_t>(b.nvars));
                   })
      .def_prop_ro("degree", [](const Basis& b) { return to_numpy_1d_int64(b.degree); })
      .def_prop_ro("parent", [](const Basis& b) { return to_numpy_1d_int64(b.parent); })
      .def_prop_ro("var", [](const Basis& b) { return to_numpy_1d_int64(b.var); })
      .def("prefix", &Basis::prefix, nb::arg("k"), nb::rv_policy::reference_internal,
           "Prefix basis truncated at order k <= order")
      .def(
          "lookup",
          [](const Basis& b, nb::handle rows) -> nb::object {
            nb::object np = nb::module_::import_("numpy");
            nb::object arr = np.attr("ascontiguousarray")(rows, "int64");
            const int ndim = nb::cast<int>(arr.attr("ndim"));
            if (ndim == 1)
              {
                auto a = nb::cast<nb::ndarray<const int64_t, nb::ndim<1>, nb::c_contig,
                                              nb::device::cpu>>(arr);
                if (static_cast<int>(a.shape(0)) != b.nvars)
                  throw nb::value_error("exponent vector length does not match basis.nvars");
                std::vector<int> e(static_cast<size_t>(b.nvars));
                for (int i = 0; i < b.nvars; i++)
                  e[i] = static_cast<int>(a(i));
                return nb::cast(b.index(e));
              }
            if (ndim == 2)
              {
                auto a = nb::cast<nb::ndarray<const int64_t, nb::ndim<2>, nb::c_contig,
                                              nb::device::cpu>>(arr);
                const size_t n_rows = a.shape(0);
                if (static_cast<int>(a.shape(1)) != b.nvars)
                  throw nb::value_error("exponent row width does not match basis.nvars");
                std::vector<int> out(n_rows);
                std::vector<int> e(static_cast<size_t>(b.nvars));
                for (size_t r = 0; r < n_rows; r++)
                  {
                    for (int i = 0; i < b.nvars; i++)
                      e[i] = static_cast<int>(a(r, i));
                    out[r] = b.index(e);
                  }
                return to_numpy_1d_int64(out);
              }
            throw nb::value_error("lookup expects a 1D or 2D integer array");
          },
          nb::arg("rows"), "Look up monomial index (1D) or indices (2D) for exponent rows")
      .def_prop_ro(
          "index",
          [](const Basis& b) {
            nb::dict d;
            for (int j = 0; j < b.M; j++)
              {
                const int* ej = b.exponents(j);
                nb::list lst;
                for (int i = 0; i < b.nvars; i++)
                  lst.append(ej[i]);
                d[nb::tuple(lst)] = j;
              }
            return d;
          },
          "Dictionary mapping exponent tuples to monomial indices");

  // TaylorPerturbation class
  using perturbation::TaylorPerturbation;
  auto parse_condense_static = [](nb::handle h) -> std::string {
    if (nb::isinstance<nb::bool_>(h))
      return nb::cast<bool>(h) ? "true" : "false";
    if (nb::isinstance<nb::str>(h))
      {
        std::string s = nb::cast<std::string>(h);
        if (s == "auto" || s == "true" || s == "false")
          return s;
        throw nb::value_error("condense_static must be 'auto', True, or False");
      }
    throw nb::type_error("condense_static must be 'auto', True, or False");
  };
  auto parse_check = [](nb::handle h) -> std::string {
    if (nb::isinstance<nb::bool_>(h))
      return nb::cast<bool>(h) ? "full" : "none";
    if (nb::isinstance<nb::str>(h))
      {
        std::string s = nb::cast<std::string>(h);
        if (s == "solve" || s == "full" || s == "none")
          return s;
        throw nb::value_error("check must be 'solve', 'full', True, or False");
      }
    throw nb::type_error("check must be 'solve', 'full', True, or False");
  };
  nb::class_<TaylorPerturbation>(
      m, "TaylorPerturbation", nb::dynamic_attr(),
      "Perturbation solution of arbitrary order, computed with truncated power series.\n\n"
      "The decision rule is y_t = ybar + g(w), w = (xhat_{t-1}, u_t, sigma) (or w = xhat_{t-1}\n"
      "when deterministic=True), where xhat are the deviations of the state variables\n"
      "(endogenous variables appearing with a lag), u_t the shocks and sigma the scale of\n"
      "future shocks.")
      .def(
          "__init__",
          [parse_condense_static](TaylorPerturbation* self, const DynareModel& model, int order,
                                  nb::handle ybar, nb::handle params, nb::handle Sigma, bool polish,
                                  bool states_only, const std::string& sylvester,
                                  const std::string& first_order, bool condense, bool deterministic,
                                  nb::handle condense_static, int state_powers_dense_max) {
            std::optional<std::vector<double>> ybar_v, params_v;
            if (!ybar.is_none())
              {
                InputSpan s(ybar);
                ybar_v.emplace(s.data, s.data + s.size);
              }
            if (!params.is_none())
              {
                InputSpan s(params);
                params_v.emplace(s.data, s.data + s.size);
              }
            std::optional<perturbation::Matrix> Sigma_m;
            if (!Sigma.is_none())
              Sigma_m = from_array_like_2d(Sigma, "Sigma");
            new (self) TaylorPerturbation(model, order, std::move(ybar_v), std::move(params_v),
                                          std::move(Sigma_m), polish, states_only, sylvester,
                                          first_order, condense, deterministic,
                                          parse_condense_static(condense_static),
                                          state_powers_dense_max);
          },
          nb::arg("model"), nb::arg("order"), nb::arg("ybar") = nb::none(),
          nb::arg("params") = nb::none(), nb::arg("Sigma") = nb::none(),
          nb::arg("polish") = true, nb::arg("states_only") = true,
          nb::arg("sylvester") = "implicit",
          nb::arg("first_order") = "cyclic_reduction",
          nb::arg("condense") = true,
          nb::arg("deterministic") = false,
          nb::arg("condense_static") = "auto",
          nb::arg("state_powers_dense_max") = perturbation::kStatePowersDenseMax,
          "Set up the problem from a DynareModel.\n"
          "ybar: expansion point (default: values from the model context);\n"
          "params: parameter values (default: from the context); Sigma: shock covariance\n"
          "(default: from the shocks block); polish: Newton steps on ybar first;\n"
          "states_only: g depends only on the endogenous variables that appear with a lag;\n"
          "sylvester: 'implicit' (default, matrix-free), 'block', 'block-schur', or 'schur';\n"
          "first_order: 'cyclic_reduction' (SDA) or 'schur' (companion Schur);\n"
          "condense: whether to condense auxiliary lag states before solving;\n"
          "deterministic: solve the deterministic perturbation in xhat only (no shocks/sigma);\n"
          "condense_static: 'auto', True, or False (Schur-complement static variable elimination);\n"
          "state_powers_dense_max: degree-j monomial threshold above which StatePowers uses GMRES.")
      .def(
          "__init__",
          [parse_condense_static](TaylorPerturbation* self, const tape::TapeFun& tape_fun,
                                  int order, nb::handle ybar, nb::handle params, nb::handle Sigma,
                                  bool polish, bool states_only, const std::string& sylvester,
                                  const std::string& first_order, bool condense, bool deterministic,
                                  nb::handle condense_static, int state_powers_dense_max) {
            InputSpan ys(ybar);
            std::vector<double> ybar_v(ys.data, ys.data + ys.size);
            std::optional<std::vector<double>> params_v;
            if (!params.is_none())
              {
                InputSpan ps(params);
                params_v.emplace(ps.data, ps.data + ps.size);
              }
            std::optional<perturbation::Matrix> Sigma_m;
            if (!Sigma.is_none())
              Sigma_m = from_array_like_2d(Sigma, "Sigma");
            new (self) TaylorPerturbation(tape_fun, order, std::move(ybar_v), std::move(params_v),
                                          std::move(Sigma_m), polish, states_only, sylvester,
                                          first_order, condense, deterministic,
                                          parse_condense_static(condense_static),
                                          state_powers_dense_max);
          },
          nb::arg("tape"), nb::arg("order"), nb::arg("ybar"),
          nb::arg("params") = nb::none(), nb::arg("Sigma") = nb::none(),
          nb::arg("polish") = true, nb::arg("states_only") = true,
          nb::arg("sylvester") = "implicit",
          nb::arg("first_order") = "cyclic_reduction",
          nb::arg("condense") = true,
          nb::arg("deterministic") = false,
          nb::arg("condense_static") = "auto",
          nb::arg("state_powers_dense_max") = perturbation::kStatePowersDenseMax,
          "Set up the problem directly from a standalone TapeFun (e.g. built in Python or\n"
          "imported from JSON) whose inputs follow the standard dynamic model layout.")
      .def(
          "solve",
          [parse_check](nb::handle self, nb::handle check, bool verbose) {
            nb::cast<TaylorPerturbation&>(self).solve(parse_check(check), verbose);
            return nb::borrow(self);
          },
          nb::arg("check") = "solve", nb::arg("verbose") = false,
          "Solve order by order and return self. `check` controls residual verification:\n"
          "  'solve' (default): cheap check on the linear system |A C_k + B C_k S_k + R_k|;\n"
          "  'full' / True: recompute the full degree-k residual(k) after each solve;\n"
          "  'none' / False: skip residual checking.\n"
          "With `verbose=True`, prints per-order unknowns, residual, and timing.")
      .def_ro("order", &TaylorPerturbation::K)
      .def_ro("K", &TaylorPerturbation::K)
      .def_ro("n", &TaylorPerturbation::n)
      .def_ro("m", &TaylorPerturbation::m)
      .def_ro("mu", &TaylorPerturbation::mu)
      .def_ro("nx", &TaylorPerturbation::nx)
      .def_ro("n_w", &TaylorPerturbation::Nw)
      .def_ro("Nw", &TaylorPerturbation::Nw)
      .def_ro("i_sigma", &TaylorPerturbation::i_sigma)
      .def_ro("i_up", &TaylorPerturbation::i_up)
      .def_ro("endo", &TaylorPerturbation::endo)
      .def_ro("exo", &TaylorPerturbation::exo)
      .def_ro("t_basis", &TaylorPerturbation::t_basis)
      .def_prop_ro("states",
                   [](const TaylorPerturbation& tp) { return to_numpy_1d_int64(tp.states); },
                   "Indices of the state variables (int64 ndarray)")
      .def_prop_ro("is_w",
                   [](const TaylorPerturbation& tp) { return to_numpy_1d_bool(tp.is_w); },
                   "Boolean mask of basis monomials involving no future shocks u'")
      .def_prop_ro("basis",
                   [](const TaylorPerturbation& tp) -> const Basis& { return *tp.basis; },
                   nb::rv_policy::reference_internal, "Monomial basis in z = (w, u')")
      .def_ro("max_residual", &TaylorPerturbation::max_residual)
      .def_ro("timings", &TaylorPerturbation::timings)
      .def_ro("unknowns", &TaylorPerturbation::unknowns)
      .def_ro("gmres_iterations", &TaylorPerturbation::gmres_iterations)
      .def_ro("solved", &TaylorPerturbation::solved)
      .def_ro("sylvester", &TaylorPerturbation::sylvester_method)
      .def_ro("first_order_solver", &TaylorPerturbation::first_order_solver)
      .def_ro("condense_states", &TaylorPerturbation::condense_states)
      .def_ro("deterministic", &TaylorPerturbation::deterministic)
      .def_prop_ro("condense_static",
                   [](const TaylorPerturbation& tp) -> nb::object {
                     if (tp.condense_static == "true")
                       return nb::bool_(true);
                     if (tp.condense_static == "false")
                       return nb::bool_(false);
                     return nb::str(tp.condense_static.c_str());
                   })
      .def_prop_ro("ybar", [](const TaylorPerturbation& tp) { return to_numpy_1d(tp.ybar); })
      .def_prop_ro("Sigma", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.Sigma); })
      .def_prop_ro("f_p", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.f_p); })
      .def_prop_ro("f_0", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.f_0); })
      .def_prop_ro("f_m", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.f_m); })
      .def_prop_ro("f_e", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.f_e); })
      .def_prop_ro("C", [](const TaylorPerturbation& tp) { return to_numpy_matrix(tp.C); },
                   "Full coefficient matrix (n, M) on the complete z-basis")
      .def_prop_ro(
          "exponents",
          [](const TaylorPerturbation& tp) {
            const auto idx = tp.w_monomials(tp.K);
            auto* ptr = new int64_t[idx.size() * tp.Nw];
            for (size_t r = 0; r < idx.size(); r++)
              for (int v = 0; v < tp.Nw; v++)
                ptr[r * tp.Nw + v] = tp.basis->exponents(idx[r])[v];
            nb::capsule owner(ptr, [](void* p) noexcept { delete[] static_cast<int64_t*>(p); });
            size_t shape[2] = {idx.size(), static_cast<size_t>(tp.Nw)};
            return nb::ndarray<nb::numpy, int64_t, nb::ndim<2>>(ptr, 2, shape, owner).cast();
          },
          "Exponents (n_monomials, n_w) of the monomials of g in w = (xhat, u, sigma)")
      .def_prop_ro(
          "coefficients",
          [](const TaylorPerturbation& tp) {
            const auto idx = tp.w_monomials(tp.K);
            perturbation::RowMatrix out(tp.n, idx.size());
            for (size_t r = 0; r < idx.size(); r++)
              out.col(r) = tp.C.col(idx[r]);
            return to_numpy_matrix(out);
          },
          "Coefficients (n, n_monomials) of g on the monomials listed in `exponents`")
      .def(
          "coef",
          [](const TaylorPerturbation& tp, const std::vector<int>& x, const std::vector<int>& u,
             int s) {
            if (s < 0)
              throw nb::value_error("sigma power must be non-negative");
            if (tp.deterministic)
              {
                if (!u.empty())
                  throw nb::value_error("deterministic solution has no shock variables");
                if (s != 0)
                  throw nb::value_error("deterministic solution has no sigma variable");
              }
            std::vector<int> e(tp.basis->nvars, 0);
            for (int i : x)
              {
                if (i < 0 || i >= tp.nx)
                  throw nb::index_error("state index out of range");
                e[i]++;
              }
            for (int i : u)
              {
                if (i < 0 || i >= tp.m)
                  throw nb::index_error("shock index out of range");
                e[tp.nx + i]++;
              }
            if (!tp.deterministic)
              e[tp.i_sigma] += s;
            int deg = s + static_cast<int>(x.size() + u.size());
            if (deg > tp.K)
              throw nb::value_error("monomial degree exceeds the order of the solution");
            const int j = tp.basis->index(e);
            std::vector<double> c(tp.n);
            for (int i = 0; i < tp.n; i++)
              c[i] = tp.C(i, j);
            return to_numpy_1d(c);
          },
          nb::arg("x") = std::vector<int>(), nb::arg("u") = std::vector<int>(), nb::arg("s") = 0,
          "Coefficient vector (n,) of a w-monomial, e.g. coef(x=[0, 0], u=[1]) for\n"
          "xhat_0^2 u_1; indices are repeated for powers, s is the power of sigma.")
      .def(
          "g",
          [](const TaylorPerturbation& tp, nb::handle w, std::optional<int> order) -> nb::object {
            nb::object arr = nb::module_::import_("numpy").attr("asarray")(w, "float64");
            const int ndim = nb::cast<int>(arr.attr("ndim"));
            if (ndim == 0)
              throw nb::value_error("w must have at least 1 dimension");
            if (ndim == 1)
              {
                auto out = tp.g(from_array_like_2d(arr.attr("reshape")(1, -1), "w"), order);
                return to_numpy_1d(std::vector<double>(out.data(), out.data() + out.size()));
              }
            if (ndim == 2)
              return to_numpy_matrix(tp.g(from_array_like_2d(arr, "w"), order));
            nb::tuple orig_shape = nb::cast<nb::tuple>(arr.attr("shape"));
            nb::object flat_in = arr.attr("reshape")(-1, tp.Nw);
            nb::object flat_out = to_numpy_matrix(tp.g(from_array_like_2d(flat_in, "w"), order));
            nb::list out_shape;
            for (int i = 0; i < ndim - 1; i++)
              out_shape.append(orig_shape[i]);
            out_shape.append(tp.n);
            return flat_out.attr("reshape")(nb::tuple(out_shape));
          },
          nb::arg("w"), nb::arg("order") = nb::none(),
          "Decision rule (levels) at w = (xhat, u, sigma), shape (..., Nw),\n"
          "optionally truncated at a lower order.")
      .def(
          "residual",
          [](const TaylorPerturbation& tp, int k, nb::handle C_override) {
            if (k < 0 || k > tp.K)
              throw nb::value_error("invalid order");
            if (C_override.is_none())
              return to_numpy_matrix(tp.residual(k));
            perturbation::RowMatrix C_mat = from_array_like_2d(C_override, "C");
            return to_numpy_matrix(tp.residual(k, &C_mat));
          },
          nb::arg("k"), nb::arg("C") = nb::none(),
          "Coefficients (n, M_k) of E f(...) on the basis truncated at order k")
      .def(
          "compose_future",
          [](const TaylorPerturbation& tp, int k, nb::handle C_in) {
            if (k < 0 || k > tp.K)
              throw nb::value_error("invalid order");
            perturbation::RowMatrix C_mat = from_array_like_2d(C_in, "C");
            return to_numpy_matrix(tp.compose_future(k, C_mat));
          },
          nb::arg("k"), nb::arg("C"),
          "Coefficients (n, M_k) of g(Es g(w), u', sigma) for g with coefficients C")
      .def(
          "eval_f",
          [](const TaylorPerturbation& tp, nb::handle y_plus, nb::handle y_curr, nb::handle y_minus,
             nb::handle exo_in) {
            InputSpan yp(y_plus), y0(y_curr), ym(y_minus), e(exo_in);
            return to_numpy_1d(tp.eval_f(yp.span(), y0.span(), ym.span(), e.span()));
          },
          nb::arg("y_plus"), nb::arg("y_curr"), nb::arg("y_minus"), nb::arg("exo"),
          "Evaluate dynamic equations f(y_{t+1}, y_t, y_{t-1}, e_t) at float vectors")
      .def(
          "linear_operator",
          [](const TaylorPerturbation& tp, int k) {
            if (k < 1 || k > tp.K)
              throw nb::value_error("invalid order");
            auto [S, idx] = tp.linear_operator(k);
            return nb::make_tuple(to_numpy_matrix(perturbation::RowMatrix(S)),
                                  to_numpy_1d_int64(idx));
          },
          nb::arg("k"),
          "Return (S_k, w_indices) for the degree-k linear operator on w-monomials");

  m.def(
      "solve_quadratic",
      [](nb::handle A0, nb::handle A1, nb::handle A2, const std::string& method, bool condense) {
        perturbation::Matrix m0 = from_array_like_2d(A0, "A0");
        perturbation::Matrix m1 = from_array_like_2d(A1, "A1");
        perturbation::Matrix m2 = from_array_like_2d(A2, "A2");
        perturbation::Matrix X = perturbation::solve_quadratic(m0, m1, m2, method, condense);
        return to_numpy_matrix(perturbation::RowMatrix(X));
      },
      nb::arg("A0"), nb::arg("A1"), nb::arg("A2"),
      nb::arg("method") = "cyclic_reduction", nb::arg("condense") = true,
      "Solve the matrix quadratic equation A2 X^2 + A1 X + A0 = 0");

  m.def(
      "solve_quadratic_cyclic_reduction",
      [](nb::handle A0, nb::handle A1, nb::handle A2) {
        perturbation::Matrix m0 = from_array_like_2d(A0, "A0");
        perturbation::Matrix m1 = from_array_like_2d(A1, "A1");
        perturbation::Matrix m2 = from_array_like_2d(A2, "A2");
        perturbation::Matrix X = perturbation::solve_quadratic_cyclic_reduction(m0, m1, m2);
        return to_numpy_matrix(perturbation::RowMatrix(X));
      },
      nb::arg("A0"), nb::arg("A1"), nb::arg("A2"),
      "Solve A2 X^2 + A1 X + A0 = 0 via Mobius-shifted Cyclic Reduction (SDA)");

  // TapeFun and supporting types
  using tape::EvaluatedOutput;
  using tape::InputSpec;
  using tape::Node;
  using tape::Opcode;
  using tape::OutputSpec;
  using tape::TapeFun;
  using tape::TensorFormat;

  nb::enum_<TensorFormat>(m, "TensorFormat")
      .value("dense", TensorFormat::dense)
      .value("sparse_coo", TensorFormat::sparse_coo)
      .value("sparse_symmetric_coo", TensorFormat::sparse_symmetric_coo);

  nb::enum_<Opcode>(m, "Opcode", nb::is_arithmetic())
      .value("const_", Opcode::const_)
      .value("in", Opcode::in)
      .value("in_", Opcode::in)
      .value("out", Opcode::out)
      .value("steady_state", Opcode::steady_state)
      .value("neg", Opcode::neg)
      .value("exp", Opcode::exp)
      .value("log", Opcode::log)
      .value("log10", Opcode::log10)
      .value("sqrt", Opcode::sqrt)
      .value("cbrt", Opcode::cbrt)
      .value("abs", Opcode::abs)
      .value("sign", Opcode::sign)
      .value("sin", Opcode::sin)
      .value("cos", Opcode::cos)
      .value("tan", Opcode::tan)
      .value("asin", Opcode::asin)
      .value("acos", Opcode::acos)
      .value("atan", Opcode::atan)
      .value("sinh", Opcode::sinh)
      .value("cosh", Opcode::cosh)
      .value("tanh", Opcode::tanh)
      .value("asinh", Opcode::asinh)
      .value("acosh", Opcode::acosh)
      .value("atanh", Opcode::atanh)
      .value("erf", Opcode::erf)
      .value("erfc", Opcode::erfc)
      .value("add", Opcode::add)
      .value("sub", Opcode::sub)
      .value("mul", Opcode::mul)
      .value("div", Opcode::div)
      .value("pow", Opcode::pow)
      .value("pow_deriv", Opcode::pow_deriv)
      .value("max", Opcode::max)
      .value("min", Opcode::min)
      .value("lt", Opcode::lt)
      .value("gt", Opcode::gt)
      .value("le", Opcode::le)
      .value("ge", Opcode::ge)
      .value("eq", Opcode::eq)
      .value("ne", Opcode::ne)
      .value("normcdf", Opcode::normcdf)
      .value("normpdf", Opcode::normpdf);

  auto cast_tensor_format = [](nb::handle h) -> TensorFormat {
    if (nb::isinstance<TensorFormat>(h))
      return nb::cast<TensorFormat>(h);
    if (nb::isinstance<nb::str>(h))
      return tape::tensor_format_from_string(nb::cast<std::string>(h));
    throw nb::type_error("Expected TensorFormat or str");
  };

  auto cast_opcode = [](nb::handle h) -> Opcode {
    if (nb::isinstance<Opcode>(h))
      return nb::cast<Opcode>(h);
    if (nb::isinstance<nb::int_>(h))
      {
        const int v = nb::cast<int>(h);
        if (v < 0 || v > static_cast<int>(Opcode::normpdf))
          throw nb::value_error("Invalid Opcode integer value");
        return static_cast<Opcode>(v);
      }
    throw nb::type_error("Expected Opcode or int");
  };

  nb::class_<InputSpec>(m, "InputSpec")
      .def(nb::init<std::string, std::vector<int>, std::vector<std::string>, bool>(),
           nb::arg("name"), nb::arg("shape"),
           nb::arg("symbols") = std::vector<std::string> {}, nb::arg("is_const") = false)
      .def_rw("name", &InputSpec::name)
      .def_rw("shape", &InputSpec::shape)
      .def_rw("symbols", &InputSpec::symbols)
      .def_rw("is_const", &InputSpec::is_const)
      .def("flat_size", &InputSpec::flat_size)
      .def("__eq__",
           [](const InputSpec& a, nb::handle other) {
             if (!other.is_valid() || other.is_none() || !nb::isinstance<InputSpec>(other))
               return false;
             return a == nb::cast<const InputSpec&>(other);
           },
           nb::arg("other").none())
      .def("__repr__", [](const InputSpec& s) {
        return "InputSpec(name='" + s.name + "', size=" + std::to_string(s.flat_size()) + ")";
      });

  nb::class_<OutputSpec>(m, "OutputSpec")
      .def(
          "__init__",
          [cast_tensor_format](OutputSpec* self, std::string name, std::vector<int> shape,
                               nb::handle format, std::vector<int> symmetric_axes) {
            new (self) OutputSpec {std::move(name), std::move(shape), cast_tensor_format(format),
                                   std::move(symmetric_axes)};
          },
          nb::arg("name"), nb::arg("shape"), nb::arg("format") = TensorFormat::dense,
          nb::arg("symmetric_axes") = std::vector<int> {})
      .def_rw("name", &OutputSpec::name)
      .def_rw("shape", &OutputSpec::shape)
      .def_rw("format", &OutputSpec::format)
      .def_rw("symmetric_axes", &OutputSpec::symmetric_axes)
      .def("flat_size", &OutputSpec::flat_size)
      .def("__eq__",
           [](const OutputSpec& a, nb::handle other) {
             if (!other.is_valid() || other.is_none() || !nb::isinstance<OutputSpec>(other))
               return false;
             return a == nb::cast<const OutputSpec&>(other);
           },
           nb::arg("other").none())
      .def("__repr__", [](const OutputSpec& s) {
        return "OutputSpec(name='" + s.name + "', format='" + std::string(tape::to_string(s.format))
               + "')";
      });

  nb::class_<Node>(m, "TapeNode")
      .def(
          "__init__",
          [cast_opcode](Node* self, int id, nb::handle op, double value, int group, int a, int b,
                        int c, std::optional<std::vector<int>> coords, std::string label) {
            new (self) Node {id,
                             cast_opcode(op),
                             value,
                             group,
                             a,
                             b,
                             c,
                             coords ? std::move(*coords) : std::vector<int> {},
                             std::move(label)};
          },
          nb::arg("id") = 0, nb::arg("op") = Opcode::const_, nb::arg("value") = 0.0,
          nb::arg("group") = 0, nb::arg("a") = -1, nb::arg("b") = -1, nb::arg("c") = -1,
          nb::arg("coords") = nb::none(), nb::arg("label") = "")
      .def_rw("id", &Node::id)
      .def_rw("op", &Node::op)
      .def_rw("value", &Node::value)
      .def_rw("group", &Node::group)
      .def_rw("a", &Node::a)
      .def_rw("b", &Node::b)
      .def_rw("c", &Node::c)
      .def_rw("coords", &Node::coords)
      .def_rw("label", &Node::label)
      .def_prop_ro("op_name",
                   [](const Node& n) { return std::string(tape::to_string(n.op)); })
      .def("__eq__",
           [](const Node& a, nb::handle other) {
             if (!other.is_valid() || other.is_none() || !nb::isinstance<Node>(other))
               return false;
             return a == nb::cast<const Node&>(other);
           },
           nb::arg("other").none())
      .def("__repr__", [](const Node& n) {
        return "TapeNode(id=" + std::to_string(n.id) + ", op='"
               + std::string(tape::to_string(n.op)) + "')";
      });

  nb::class_<EvaluatedOutput>(m, "EvaluatedOutput")
      .def(
          "__init__",
          [cast_tensor_format](EvaluatedOutput* self, std::string name, nb::handle format,
                               std::vector<int> shape, std::vector<int> symmetric_axes,
                               std::vector<std::vector<int>> coords, nb::handle values) {
            InputSpan s_vals(values);
            std::vector<double> vals(s_vals.data, s_vals.data + s_vals.size);
            new (self) EvaluatedOutput {std::move(name),           cast_tensor_format(format),
                                        std::move(shape),          std::move(symmetric_axes),
                                        std::move(coords),         std::move(vals)};
          },
          nb::arg("name"), nb::arg("format"), nb::arg("shape"), nb::arg("symmetric_axes"),
          nb::arg("coords"), nb::arg("values"))
      .def_rw("name", &EvaluatedOutput::name)
      .def_rw("format", &EvaluatedOutput::format)
      .def_rw("shape", &EvaluatedOutput::shape)
      .def_rw("symmetric_axes", &EvaluatedOutput::symmetric_axes)
      .def_rw("coords", &EvaluatedOutput::coords)
      .def_prop_rw(
          "values", [](const EvaluatedOutput& o) { return to_numpy_1d(o.values); },
          [](EvaluatedOutput& o, nb::handle values) {
            InputSpan s(values);
            o.values.assign(s.data, s.data + s.size);
          })
      .def("to_dense",
           [](const EvaluatedOutput& o) { return to_numpy_nd(o.to_dense(), o.shape); })
      .def("__repr__", [](const EvaluatedOutput& o) {
        return "EvaluatedOutput(name='" + o.name + "', format='"
               + std::string(tape::to_string(o.format)) + "', nnz=" + std::to_string(o.values.size())
               + ")";
      });

  auto evaluate_tapefun = [](const TapeFun& tf, nb::args args, bool dense, bool unpack_single,
                             nb::handle steady_state) -> nb::object {
    std::vector<InputSpan> spans;
    spans.reserve(args.size());
    for (nb::handle h : args)
      spans.emplace_back(h);
    std::vector<std::span<const double>> span_views;
    span_views.reserve(spans.size());
    for (const auto& s : spans)
      span_views.push_back(s.span());

    std::optional<InputSpan> ss_span;
    std::span<const double> ss_view;
    if (!steady_state.is_none())
      {
        ss_span.emplace(steady_state);
        ss_view = ss_span->span();
      }

    auto outs = tf.evaluate(span_views, ss_view);
    nb::dict result;
    for (const auto& o : outs)
      {
        if (dense)
          result[o.name.c_str()] = to_numpy_nd(o.to_dense(), o.shape);
        else
          result[o.name.c_str()] = nb::cast(o);
      }
    if (unpack_single && outs.size() == 1)
      return result[outs[0].name.c_str()];
    return result;
  };

  nb::class_<TapeFun>(m, "TapeFun")
      .def(
          "__init__",
          [](TapeFun* self, std::optional<std::vector<InputSpec>> inputs,
             std::optional<std::vector<OutputSpec>> outputs,
             std::optional<std::vector<Node>> nodes) {
            if (!inputs && !outputs && !nodes)
              new (self) TapeFun();
            else
              new (self) TapeFun(inputs ? std::move(*inputs) : std::vector<InputSpec> {},
                                 outputs ? std::move(*outputs) : std::vector<OutputSpec> {},
                                 nodes ? std::move(*nodes) : std::vector<Node> {});
          },
          nb::arg("inputs") = nb::none(), nb::arg("outputs") = nb::none(),
          nb::arg("nodes") = nb::none())
      .def_rw("inputs", &TapeFun::inputs)
      .def_rw("outputs", &TapeFun::outputs)
      .def_prop_ro("nodes", &TapeFun::nodes)
      .def(
          "add_input",
          [](TapeFun& tf, std::string name, std::vector<int> shape,
             std::vector<std::string> symbols, bool is_const) {
            return tf.add_input(
                {std::move(name), std::move(shape), std::move(symbols), is_const});
          },
          nb::arg("name"), nb::arg("shape"), nb::arg("symbols") = std::vector<std::string> {},
          nb::arg("is_const") = false, "Register an input group and return its group index")
      .def(
          "add_output",
          [cast_tensor_format](TapeFun& tf, std::string name, std::vector<int> shape,
                               nb::handle format, std::vector<int> symmetric_axes) {
            return tf.add_output({std::move(name), std::move(shape), cast_tensor_format(format),
                                  std::move(symmetric_axes)});
          },
          nb::arg("name"), nb::arg("shape"), nb::arg("format") = TensorFormat::dense,
          nb::arg("symmetric_axes") = std::vector<int> {},
          "Register an output tensor and return its group index")
      .def("emit_const", &TapeFun::emit_const, nb::arg("value"),
           "Append a constant literal node and return its node ID")
      .def("emit_in", &TapeFun::emit_in, nb::arg("group"), nb::arg("elem_idx"),
           nb::arg("label") = "", "Append an input load node and return its node ID")
      .def(
          "emit_op",
          [cast_opcode](TapeFun& tf, nb::handle op, int a, int b, int c) {
            return tf.emit_op(cast_opcode(op), a, b, c);
          },
          nb::arg("op"), nb::arg("a"), nb::arg("b") = -1, nb::arg("c") = -1,
          "Append an unary/binary/trinary operation node and return its node ID")
      .def("emit_out", &TapeFun::emit_out, nb::arg("group"), nb::arg("coords"), nb::arg("src_id"),
           nb::arg("label") = "", "Append an output store node and return its node ID")
      .def("__len__", &TapeFun::size)
      .def("__getitem__",
           [](const TapeFun& tf, ptrdiff_t i) {
             const ptrdiff_t n = static_cast<ptrdiff_t>(tf.size());
             if (i < 0)
               i += n;
             if (i < 0 || i >= n)
               throw nb::index_error("TapeFun index out of range");
             return tf[static_cast<size_t>(i)];
           })
      .def("__iter__",
           [](const TapeFun& tf) {
             nb::list lst;
             for (const auto& node : tf)
               lst.append(nb::cast(node));
             return nb::iter(lst);
           })
      .def("max_id", &TapeFun::max_id)
      .def("evaluate", evaluate_tapefun, nb::arg("args"), nb::arg("dense") = true,
           nb::arg("unpack_single") = true, nb::arg("steady_state") = nb::none(),
           "Evaluate the TapeFun in C++ and return output array(s)")
      .def("__call__", evaluate_tapefun, nb::arg("args"), nb::arg("dense") = true,
           nb::arg("unpack_single") = true, nb::arg("steady_state") = nb::none())
      .def("eliminate_dead_code", &TapeFun::eliminate_dead_code,
           "Remove nodes that do not contribute to any output")
      .def(
          "fold_constants",
          [](TapeFun& tf, std::optional<std::map<int, std::vector<double>>> const_inputs) {
            if (const_inputs)
              tf.fold_constants(*const_inputs);
            else
              tf.fold_constants({});
          },
          nb::arg("const_inputs") = nb::none(),
          "Substitute constant input groups, fold constant expressions, and prune dead code")
      .def("compact", &TapeFun::compact, "Renumber node IDs contiguously from 0 to len(self) - 1")
      .def("to_dict",
           [](const TapeFun& tf) {
             nb::object json_mod = nb::module_::import_("json");
             return json_mod.attr("loads")(tf.to_json(false));
           },
           "Convert the TapeFun to a plain JSON-compatible Python dict")
      .def_static(
          "from_dict",
          [](nb::handle data) {
            if (!nb::isinstance<nb::dict>(data))
              throw nb::value_error("TapeFun.from_dict: expected a JSON object");
            nb::object json_mod = nb::module_::import_("json");
            // Normalize any Python float NaN/Inf values into RFC 8259 string tokens before parsing
            nb::object tape_mod = nb::module_::import_("dynare_preprocessor.tape");
            nb::str s = nb::cast<nb::str>(tape_mod.attr("_dict_to_json_str")(data));
            return TapeFun::from_json(s.c_str());
          },
          nb::arg("data"), "Construct a TapeFun from a JSON-compatible Python dict")
      .def("to_json", &TapeFun::to_json, nb::arg("pretty") = true,
           "Serialize the TapeFun to RFC 8259 JSON")
      .def_static(
          "from_json",
          [](nb::handle json_obj) {
            if (nb::isinstance<nb::str>(json_obj))
              {
                std::string s = nb::cast<std::string>(json_obj);
                return TapeFun::from_json(s);
              }
            if (nb::isinstance<nb::bytes>(json_obj))
              {
                nb::bytes b = nb::cast<nb::bytes>(json_obj);
                return TapeFun::from_json(std::string_view(b.c_str(), b.size()));
              }
            throw nb::type_error("TapeFun.from_json: expected str or bytes");
          },
          nb::arg("json_str"), "Parse a TapeFun from a JSON string or UTF-8 bytes")
      .def("to_python",
           [](nb::handle self, bool dense, bool unpack_single, nb::handle steady_state) {
             nb::object tape_mod = nb::module_::import_("dynare_preprocessor.tape");
             return tape_mod.attr("tape_to_python")(
                 self, nb::arg("dense") = dense, nb::arg("unpack_single") = unpack_single,
                 nb::arg("steady_state") = steady_state);
           },
           nb::arg("dense") = true, nb::arg("unpack_single") = true,
           nb::arg("steady_state") = nb::none(),
           "Compile this TapeFun into a flat pure-Python scalar callable")
      .def("to_jax",
           [](nb::handle self, bool dense, bool unpack_single, nb::handle steady_state) {
             nb::object tape_mod = nb::module_::import_("dynare_preprocessor.tape");
             return tape_mod.attr("tape_to_jax")(
                 self, nb::arg("dense") = dense, nb::arg("unpack_single") = unpack_single,
                 nb::arg("steady_state") = steady_state);
           },
           nb::arg("dense") = true, nb::arg("unpack_single") = true,
           nb::arg("steady_state") = nb::none(),
           "Construct a JAX-traceable callable from this TapeFun")
      .def("to_numpy",
           [](nb::handle self, bool dense, bool unpack_single, nb::handle steady_state,
              nb::handle batch_axis) {
             nb::object tape_mod = nb::module_::import_("dynare_preprocessor.tape");
             return tape_mod.attr("tape_to_numpy")(
                 self, nb::arg("dense") = dense, nb::arg("unpack_single") = unpack_single,
                 nb::arg("steady_state") = steady_state, nb::arg("batch_axis") = batch_axis);
           },
           nb::arg("dense") = true, nb::arg("unpack_single") = true,
           nb::arg("steady_state") = nb::none(), nb::arg("batch_axis") = nb::none(),
           "Construct a vectorized NumPy callable from this TapeFun")
      .def("to_string", &TapeFun::to_string, "Human-readable summary and instruction listing")
      .def("__str__", &TapeFun::to_string)
      .def("__repr__", &TapeFun::to_string);

  m.def(
      "build_dynamic_tape",
      [](const DynareModel& model, int derivs_order, nb::handle params, bool include_labels) {
        if (params.is_none())
          return build_dynamic_tape(model, derivs_order, {}, include_labels);
        InputSpan s_params(params);
        return build_dynamic_tape(model, derivs_order, s_params.span(), include_labels);
      },
      nb::arg("model"), nb::arg("derivs_order") = 0, nb::arg("params") = nb::none(),
      nb::arg("include_labels") = true,
      "Build a TapeFun for the dynamic model equations (and optional analytical derivatives)");

  m.def(
      "build_static_tape",
      [](const DynareModel& model, int derivs_order, nb::handle params, bool include_labels) {
        if (params.is_none())
          return build_static_tape(model, derivs_order, {}, include_labels);
        InputSpan s_params(params);
        return build_static_tape(model, derivs_order, s_params.span(), include_labels);
      },
      nb::arg("model"), nb::arg("derivs_order") = 0, nb::arg("params") = nb::none(),
      nb::arg("include_labels") = true,
      "Build a TapeFun for the static model equations (and optional analytical Jacobian)");
}
