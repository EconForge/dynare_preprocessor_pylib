"""
Dynare Preprocessor Python Library.

This package provides Python bindings to the Dynare Preprocessor, allowing
programmatic parsing of Dynare .mod files, evaluation of dynamic and static
model residuals, Jacobians, and higher-order analytical derivatives.
"""

try:
    from ._dynare_preprocessor import (
        DynareException,
        DynareModel,
        EquationException,
        EvalException,
        EvaluatedOutput,
        EvaluationException,
        FileIOException,
        InputSpec,
        InternalCompilerException,
        JacobianBlocks,
        MacroException,
        ModelSemanticException,
        Opcode,
        OutputSpec,
        ParserException,
        PreprocessorException,
        SourceFileException,
        SourceLocation,
        StatementException,
        SymbolType,
        TapeFun,
        TapeNode,
        TaylorPerturbation,
        TensorFormat,
        UnsupportedFeatureException,
        build_dynamic_tape,
        build_static_tape,
        solve_quadratic,
        solve_quadratic_cyclic_reduction,
    )
except ModuleNotFoundError:
    # Fallback for uninstalled in-tree builds where the shared object resides in build/src
    from _dynare_preprocessor import (  # type: ignore[no-redef]
        DynareException,
        DynareModel,
        EquationException,
        EvalException,
        EvaluatedOutput,
        EvaluationException,
        FileIOException,
        InputSpec,
        InternalCompilerException,
        JacobianBlocks,
        MacroException,
        ModelSemanticException,
        Opcode,
        OutputSpec,
        ParserException,
        PreprocessorException,
        SourceFileException,
        SourceLocation,
        StatementException,
        SymbolType,
        TapeFun,
        TapeNode,
        TaylorPerturbation,
        TensorFormat,
        UnsupportedFeatureException,
        build_dynamic_tape,
        build_static_tape,
        solve_quadratic,
        solve_quadratic_cyclic_reduction,
    )

from .tape import tape_to_jax, tape_to_numpy, tape_to_python

__version__ = "0.0.1"

__all__ = [
    "DynareModel",
    "EvaluatedOutput",
    "InputSpec",
    "JacobianBlocks",
    "Opcode",
    "OutputSpec",
    "SourceLocation",
    "SymbolType",
    "TapeFun",
    "TapeNode",
    "TaylorPerturbation",
    "TensorFormat",
    "build_dynamic_tape",
    "build_static_tape",
    "solve_quadratic",
    "solve_quadratic_cyclic_reduction",
    "tape_to_jax",
    "tape_to_numpy",
    "tape_to_python",
    "DynareException",
    "SourceFileException",
    "ParserException",
    "MacroException",
    "ModelSemanticException",
    "EquationException",
    "StatementException",
    "FileIOException",
    "EvaluationException",
    "InternalCompilerException",
    "PreprocessorException",
    "UnsupportedFeatureException",
    "EvalException",
    "__version__",
]
