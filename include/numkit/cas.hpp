/// @file cas.hpp
/// @defgroup group_cas Symbolic Math Toolbox
/// @brief Symbolic expressions, algebraic manipulation, calculus, series, transforms, ODE/PDE solvers, and tensor geometry.
#pragma once

#include <keel/core.h>
#include <keel/memory.h>
#include <keel/ref.h>

#include <numkit/value/value.hpp>
#include <numkit/value/value_out.hpp>

#ifndef NUMKIT_CAS_API
#  if defined(_WIN32) || defined(__CYGWIN__)
#    if defined(NUMKIT_PLUGIN_BUILD)
#      define NUMKIT_CAS_API __declspec(dllexport)
#    elif defined(NUMKIT_CAS_STATIC)
#      define NUMKIT_CAS_API
#    else
#      define NUMKIT_CAS_API __declspec(dllimport)
#    endif
#  else
#    if defined(__GNUC__) && __GNUC__ >= 4
#      define NUMKIT_CAS_API __attribute__((visibility("default")))
#    else
#      define NUMKIT_CAS_API
#    endif
#  endif
#endif

namespace numkit {
class PluginContext;
} // namespace numkit

namespace numkit::cas {

/// @addtogroup group_cas
/// @{

/// @brief Register all `cas` builtins and symbolic classes into a plugin context.
/// @param ctx  Target plugin context receiving the `cas` namespace entries.
NUMKIT_CAS_API void install(PluginContext &ctx);

// ── Creation, Introspection, Assumptions, Precision & Formatting ──

/// @brief Construct a symbolic number, variable, expression, or matrix.
/// @param x     Source number, matrix, expression string, variable prefix, or symbolic value.
/// @param flag  Optional assumption name (`'real'`, `'positive'`, ...) or matrix dimensions.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic scalar or array @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value sym(const Value &x = Value(), const Value &flag = Value(), keel::Allocator *mr = nullptr);

/// @brief Construct a symbolic function `symfun` bound to explicit input variables.
/// @param formulaVal  Body expression defining the symbolic function.
/// @param var1        First symbolic independent variable or variable vector.
/// @param opts        Optional additional symbolic independent variables.
/// @param mr          Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic function object @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value symfun(const Value &formulaVal, const Value &var1, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Declare symbolic variables and functions in the caller workspace.
/// @param arg1  First variable/function declaration token or `'clear'` flag.
/// @param opts  Optional additional declaration tokens and trailing domain flag.
/// @param ctx   Host plugin context receiving variable bindings (`nullptr` in standalone C++).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void syms(const Value &arg1, keel::ArrayRef<Value> opts = {}, PluginContext *ctx = nullptr, keel::Allocator *mr = nullptr);

/// @brief Extract the underlying expression formula from a symbolic function or expression.
/// @param f   Symbolic function or symbolic expression.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Underlying symbolic formula @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value formula(const Value &f, keel::Allocator *mr = nullptr);

/// @brief Query the formal input variable list of a symbolic function.
/// @param f   Symbolic function object.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic row vector of formal argument variables.
[[nodiscard]] NUMKIT_CAS_API Value argnames(const Value &f, keel::Allocator *mr = nullptr);

/// @brief Extract the left-hand side of a symbolic equation or inequality.
/// @param eq  Symbolic relational expression.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Left-hand side symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value lhs(const Value &eq, keel::Allocator *mr = nullptr);

/// @brief Extract the right-hand side of a symbolic equation or inequality.
/// @param eq  Symbolic relational expression.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Right-hand side symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value rhs(const Value &eq, keel::Allocator *mr = nullptr);

/// @brief Test whether symbolic relational conditions hold identically under current assumptions.
/// @param cond  Symbolic relational condition or array of conditions.
/// @param opts  Optional Name-Value options such as `'Unknown'` (`'false'`, `'true'`, `'error'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Logical scalar or logical array @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value isAlways(const Value &cond, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Convert a symbolic expression or matrix into an executable function handle.
/// @param f     Symbolic expression, matrix, or `symfun`.
/// @param opts  Optional Name-Value pairs such as `'Vars'`.
/// @param ctx   Host plugin context for `str2func` binding (`nullptr` returns function source string).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Function handle (or source string when @p ctx is `nullptr`).
[[nodiscard]] NUMKIT_CAS_API Value matlabFunction(const Value &f, keel::ArrayRef<Value> opts = {}, PluginContext *ctx = nullptr, keel::Allocator *mr = nullptr);

/// @brief Attach domain assumptions to symbolic variables or relational conditions.
/// @param x       Symbolic variable, expression, or relational condition.
/// @param domain  Optional domain string (`'real'`, `'positive'`, `'negative'`, `'nonnegative'`, `'integer'`, `'clear'`).
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Updated symbolic variable or condition @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value assume(const Value &x, const Value &domain = Value(), keel::Allocator *mr = nullptr);

/// @brief Query the active domain assumption for a symbolic variable.
/// @param x   Symbolic variable or variable name.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return String @ref Value naming the current assumption (`'any'`, `'real'`, `'positive'`, ...).
[[nodiscard]] NUMKIT_CAS_API Value assumptions(const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate constant symbolic subexpressions to variable-precision numbers.
/// @param x   Symbolic or numeric expression/matrix.
/// @param d   Optional decimal digit precision override.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic @ref Value with constant subexpressions evaluated.
[[nodiscard]] NUMKIT_CAS_API Value vpa(const Value &x, const Value &d = Value(), keel::Allocator *mr = nullptr);

/// @brief Query or set variable-precision decimal digit precision (`digits(d)`).
/// @param d     Optional new decimal digit precision (`>= 2`), or unset to query.
/// @param outs  Output array slice receiving the previous digit count when non-empty.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void digits(const Value &d, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param d   Optional new decimal digit precision (`>= 2`), or unset to query.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Previous decimal digit precision scalar @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value digits(const Value &d = Value(), keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1`).
/// @param d   Optional new decimal digit precision (`>= 2`), or unset to query.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Previous decimal digit precision scalar @ref Value.
template <keel::usize N> requires (N == 1u)
[[nodiscard]] inline ValueOut<N> digits(const Value &d = Value(), keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; digits(d, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Format a symbolic expression as LaTeX markup.
/// @param x   Symbolic expression.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return String @ref Value containing LaTeX source.
[[nodiscard]] NUMKIT_CAS_API Value latex(const Value &x, keel::Allocator *mr = nullptr);

/// @brief Format a symbolic expression or matrix as C source code.
/// @param x     Symbolic expression or matrix.
/// @param opts  Optional Name-Value options (`'File'`, `'Comments'`, `'Optimize'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return String @ref Value containing C source statement(s).
[[nodiscard]] NUMKIT_CAS_API Value ccode(const Value &x, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Format or display a symbolic expression or matrix cleanly.
/// @param x     Symbolic expression, matrix, or string.
/// @param ctx   Host plugin context used to display when @p outs is empty (`nullptr` allowed).
/// @param outs  Output array slice; if empty displays via @p ctx, otherwise stores formatted string.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void pretty(const Value &x, PluginContext *ctx, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param x    Symbolic expression, matrix, or string.
/// @param ctx  Optional host plugin context (`nullptr` in standalone C++).
/// @param mr   Memory resource for output allocations (`nullptr` for process default).
/// @return Formatted string @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value pretty(const Value &x, PluginContext *ctx = nullptr, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1`).
/// @param x    Symbolic expression, matrix, or string.
/// @param ctx  Optional host plugin context (`nullptr` in standalone C++).
/// @param mr   Memory resource for output allocations (`nullptr` for process default).
/// @return Formatted string @ref Value.
template <keel::usize N> requires (N == 1u)
[[nodiscard]] inline ValueOut<N> pretty(const Value &x, PluginContext *ctx = nullptr, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; pretty(x, ctx, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

// ── Algebraic Manipulation & Polynomials ──

/// @brief Convert a coefficient vector into a symbolic polynomial.
/// @param c   Numeric or symbolic polynomial coefficient vector (descending powers).
/// @param v   Optional polynomial variable symbol (defaults to `x`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic polynomial expression @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value poly2sym(const Value &c, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Extract numeric polynomial coefficients in descending powers.
/// @param p   Symbolic polynomial expression.
/// @param v   Optional polynomial variable symbol.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Double row vector of polynomial coefficients.
[[nodiscard]] NUMKIT_CAS_API Value sym2poly(const Value &p, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Find symbolic free variables in an expression or string.
/// @param s   Symbolic expression, matrix, or string.
/// @param n   Optional maximum number of variables to return ordered by proximity to `x`.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic row vector of free variable symbols.
[[nodiscard]] NUMKIT_CAS_API Value symvar(const Value &s, const Value &n = Value(), keel::Allocator *mr = nullptr);

/// @brief Simplify symbolic expressions or matrices.
/// @param x     Symbolic scalar or array.
/// @param opts  Optional Name-Value options (`'Steps'`, `'IgnoreAnalyticConstraints'`, etc.).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Simplified symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value simplify(const Value &x, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Expand products and integer powers in symbolic expressions.
/// @param x     Symbolic scalar or array.
/// @param opts  Optional Name-Value options (`'ArithmeticOnly'`, `'IgnoreAnalyticConstraints'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Expanded symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value expand(const Value &x, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Factor symbolic polynomials or integers (`[F, M] = factor(x, ...)`).
/// @param x     Symbolic expression.
/// @param opts  Optional variables argument and/or Name-Value options (`'FactorMode'`).
/// @param outs  Output slice (`1` for repeated factors, `2` for unique factors and multiplicities).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void factor(const Value &x, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param x     Symbolic expression.
/// @param opts  Optional variables argument and/or Name-Value options (`'FactorMode'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Row vector of symbolic factors @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value factor(const Value &x, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param x     Symbolic expression.
/// @param opts  Optional variables argument and/or Name-Value options (`'FactorMode'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> factor(const Value &x, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; factor(x, opts, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Collect like powers of a specified symbolic variable.
/// @param p   Symbolic expression or matrix.
/// @param v   Optional variable to collect by.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Collected symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value collect(const Value &p, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Extract polynomial coefficients and corresponding monomials (`[C, T] = coeffs(p, ...)`).
/// @param p     Symbolic polynomial expression.
/// @param opts  Optional variable argument and/or `'All'` flag.
/// @param outs  Output slice receiving coefficients and optional monomial vector.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void coeffs(const Value &p, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param p     Symbolic polynomial expression.
/// @param opts  Optional variable argument and/or `'All'` flag.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Row vector of polynomial coefficients @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value coeffs(const Value &p, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param p     Symbolic polynomial expression.
/// @param opts  Optional variable argument and/or `'All'` flag.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> coeffs(const Value &p, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; coeffs(p, opts, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Split symbolic rational expressions into numerator and denominator (`[N, D] = numden(x)`).
/// @param x     Symbolic expression or matrix.
/// @param outs  Output slice receiving numerator and optional denominator.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void numden(const Value &x, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param x   Symbolic expression or matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic numerator @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value numden(const Value &x, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param x   Symbolic expression or matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> numden(const Value &x, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; numden(x, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute partial fraction decomposition of a symbolic rational expression.
/// @param f     Symbolic expression or matrix.
/// @param opts  Optional expansion variable and/or Name-Value options (`'FactorMode'`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Partial fraction form @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value partfrac(const Value &f, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Substitute variables or subexpressions in symbolic expressions.
/// @param s       Target symbolic expression or matrix.
/// @param oldVal  Variable(s) to replace, or replacement value(s) in 2-argument form.
/// @param newVal  Optional replacement expression(s) when @p oldVal specifies source symbols.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Substituted symbolic @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value subs(const Value &s, const Value &oldVal, const Value &newVal = Value(), keel::Allocator *mr = nullptr);

// ── Calculus, Series, Sums & Special Functions ──

/// @brief Symbolic differentiation with optional order/variable sequence.
/// @param f     Symbolic expression, matrix, or `symfun`.
/// @param opts  Optional variable(s) and differentiation order(s).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic derivative @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value diff(const Value &f, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic indefinite or definite integral (`int(f, ...)`).
/// @param f   Integrand symbolic expression or matrix.
/// @param a   Optional integration variable, lower bound, or 2-element bound vector.
/// @param b   Optional lower bound, upper bound, or 2-element bound vector.
/// @param c   Optional upper bound when @p a is the integration variable.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic integral @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value symint(const Value &f, const Value &a = Value(), const Value &b = Value(), const Value &c = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic two-sided or one-sided limit.
/// @param f    Symbolic expression.
/// @param a    Limit point (in 2-arg form) or limit variable (in 3/4-arg form).
/// @param b    Optional limit point when @p a is the limit variable.
/// @param dir  Optional side (`'left'`/`'-'` or `'right'`/`'+'`).
/// @param mr   Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic limit @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value limit(const Value &f, const Value &a = Value(), const Value &b = Value(), const Value &dir = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute univariate Taylor polynomial expansion.
/// @param f     Symbolic expression.
/// @param opts  Optional positional `(var, x0, order)` or Name-Value `'ExpansionPoint'`/`'Order'` pairs.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Taylor polynomial @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value taylor(const Value &f, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Compute univariate Laurent series expansion.
/// @param f      Symbolic expression.
/// @param v      Optional expansion variable.
/// @param a      Optional expansion point (defaults to `0`).
/// @param order  Optional maximum degree (defaults to `5`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Laurent series @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value laurent(const Value &f, const Value &v = Value(), const Value &a = Value(), const Value &order = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute multivariate Taylor polynomial expansion.
/// @param f      Symbolic expression.
/// @param vars   Vector of expansion variables.
/// @param a      Optional expansion point vector or total order.
/// @param order  Optional total truncation order (defaults to `4`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Multivariate Taylor polynomial @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value mtaylor(const Value &f, const Value &vars, const Value &a = Value(), const Value &order = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute rational Pade approximant (`[R, P, Q] = pade(f, ...)`).
/// @param f     Symbolic expression.
/// @param opts  Optional positional `(var, x0, m, n)` and/or Name-Value `'Order'`, `'ExpansionPoint'`, `'OrderMode'`.
/// @param outs  Output slice (`1` for `P/Q`, `2` for `[P, Q]`, `3` for `[P/Q, P, Q]`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void pade(const Value &f, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param f     Symbolic expression.
/// @param opts  Optional positional `(var, x0, m, n)` and/or Name-Value `'Order'`, `'ExpansionPoint'`, `'OrderMode'`.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Pade rational approximant @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value pade(const Value &f, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..3`).
/// @param f     Symbolic expression.
/// @param opts  Optional positional `(var, x0, m, n)` and/or Name-Value `'Order'`, `'ExpansionPoint'`, `'OrderMode'`.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 3u)
[[nodiscard]] inline ValueOut<N> pade(const Value &f, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; pade(f, opts, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute symbolic Cauchy residue at a point.
/// @param f    Symbolic expression.
/// @param var  Optional variable symbol.
/// @param z0   Optional evaluation point (defaults to `0`).
/// @param mr   Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic residue @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value residue(const Value &f, const Value &var = Value(), const Value &z0 = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic definite or indefinite series sum.
/// @param f   Summand expression.
/// @param k   Lower bound (in 3-arg form) or summation index variable (in 4-arg form).
/// @param a   Upper bound (in 3-arg form) or lower bound (in 4-arg form).
/// @param b   Optional upper bound in 4-arg form.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic sum @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value symsum(const Value &f, const Value &k, const Value &a, const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic forward finite difference quotient.
/// @param f      Symbolic expression.
/// @param v      Optional differentiation variable.
/// @param order  Optional difference order (defaults to `1`).
/// @param step   Optional step size expression (defaults to `1`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic finite difference @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value finitediff(const Value &f, const Value &v = Value(), const Value &order = Value(), const Value &step = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Euler-Maclaurin summation formula expansion.
/// @param f      Summand expression.
/// @param v      Summation variable.
/// @param a      Lower summation bound.
/// @param b      Upper summation bound.
/// @param order  Optional correction order (defaults to `4`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Euler-Maclaurin symbolic approximation @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value eulermaclaurin(const Value &f, const Value &v, const Value &a, const Value &b, const Value &order = Value(), keel::Allocator *mr = nullptr);

/// @brief Evaluate Airy function of the first kind symbolically.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `airyAi(x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value airyAi(const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Airy function of the second kind symbolically.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `airyBi(x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value airyBi(const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Legendre polynomial of degree `n` symbolically.
/// @param n   Degree expression.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `legendreP(n, x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value legendreP(const Value &n, const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Chebyshev polynomial of the first kind symbolically.
/// @param n   Degree expression.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `chebyshevT(n, x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value chebyshevT(const Value &n, const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Chebyshev polynomial of the second kind symbolically.
/// @param n   Degree expression.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `chebyshevU(n, x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value chebyshevU(const Value &n, const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Hermite polynomial of degree `n` symbolically.
/// @param n   Degree expression.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `hermiteH(n, x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value hermiteH(const Value &n, const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Laguerre or generalized Laguerre polynomial of degree `n`.
/// @param n   Degree expression.
/// @param a   Evaluation point (2-arg form) or parameter `a` (3-arg form).
/// @param x   Optional evaluation point in 3-arg associated form `laguerreL(n, a, x)`.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `laguerreL` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value laguerreL(const Value &n, const Value &a, const Value &x = Value(), keel::Allocator *mr = nullptr);

/// @brief Evaluate Heaviside step function symbolically.
/// @param x   Symbolic or numeric argument.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic `heaviside(x)` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value heaviside(const Value &x, keel::Allocator *mr = nullptr);

/// @brief Evaluate Dirac delta generalized function or its `k`-th derivative.
/// @param a   Point argument `x` (1-arg form) or derivative order `k` (2-arg form).
/// @param b   Optional point argument `x` when @p a is the derivative order.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Numeric double or symbolic `dirac` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value dirac(const Value &a, const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Evaluate Riemann zeta function or its `n`-th derivative.
/// @param a   Point argument `s` (1-arg form) or derivative order `n` (2-arg form).
/// @param b   Optional point argument `s` when @p a is the derivative order.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Numeric double or symbolic `zeta` @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value zeta(const Value &a, const Value &b = Value(), keel::Allocator *mr = nullptr);

// ── Equations, Polynomial Ideals, ODE/PDE & Integral Transforms ──

/// @brief Solve symbolic equations or algebraic systems (`[s1, ...] = solve(...)`).
/// @param eq1   First equation, expression, or vector of equations.
/// @param opts  Optional additional equations, target variables, and Name-Value options (`'Real'`).
/// @param outs  Output slice receiving scalar solutions, struct, or per-variable vectors.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void solve(const Value &eq1, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param eq1   First equation, expression, or vector of equations.
/// @param opts  Optional additional equations, target variables, and Name-Value options.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Solution vector or structure @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value solve(const Value &eq1, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..8`).
/// @param eq1   First equation, expression, or vector of equations.
/// @param opts  Optional additional equations, target variables, and Name-Value options.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 8u)
[[nodiscard]] inline ValueOut<N> solve(const Value &eq1, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; solve(eq1, opts, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute a reduced Groebner basis for a polynomial ideal.
/// @param polys  Vector of polynomial expressions.
/// @param vars   Optional variable ordering vector.
/// @param order  Optional monomial order (`'lex'` or `'grevlex'`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic row vector of basis polynomials @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value groebner(const Value &polys, const Value &vars = Value(), const Value &order = Value(), keel::Allocator *mr = nullptr);

/// @brief Reduce a polynomial modulo a polynomial ideal basis.
/// @param f      Target polynomial expression.
/// @param basis  Basis polynomials vector.
/// @param vars   Optional variable ordering vector.
/// @param order  Optional monomial order (`'lex'` or `'grevlex'`).
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Remainder symbolic expression @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value polyreduce(const Value &f, const Value &basis, const Value &vars = Value(), const Value &order = Value(), keel::Allocator *mr = nullptr);

/// @brief Solve symbolic ordinary differential equations or ODE systems (`[y1, ...] = dsolve(...)`).
/// @param eq1   First differential equation, coefficient matrix/vector, or RHS expression.
/// @param opts  Optional additional equations, initial conditions, or variable arguments.
/// @param outs  Output slice receiving scalar solution, struct, or unpacked component solutions.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void dsolve(const Value &eq1, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param eq1   First differential equation, coefficient matrix/vector, or RHS expression.
/// @param opts  Optional additional equations, initial conditions, or variable arguments.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Solution symbolic expression, vector, or structure @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value dsolve(const Value &eq1, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..8`).
/// @param eq1   First differential equation, coefficient matrix/vector, or RHS expression.
/// @param opts  Optional additional equations, initial conditions, or variable arguments.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 8u)
[[nodiscard]] inline ValueOut<N> dsolve(const Value &eq1, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; dsolve(eq1, opts, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Solve symbolic 1D wave/heat or quasilinear first-order PDEs.
/// @param pde   PDE kind (`'wave'`/`'heat'`) or leading coefficient `a`.
/// @param u     Wave speed/diffusivity or `b` coefficient.
/// @param x     Spatial domain parameter, length `L`, or RHS.
/// @param t     Spatial variable, initial profile, or independent coordinate.
/// @param opts  Additional boundary/initial conditions and PDE arguments.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic PDE solution @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value pdsolve(const Value &pde, const Value &u, const Value &x, const Value &t, keel::ArrayRef<Value> opts = {}, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Laplace transform.
/// @param f   Time-domain expression.
/// @param a   Optional independent variable (defaults to `t`).
/// @param b   Optional transform variable (defaults to `s`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Laplace transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value laplace(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic inverse Laplace transform.
/// @param f   Frequency-domain expression.
/// @param a   Optional transform variable (defaults to `s`).
/// @param b   Optional time variable (defaults to `t`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Inverse Laplace transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value ilaplace(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Fourier transform.
/// @param f   Time/space-domain expression.
/// @param a   Optional domain variable (defaults to `t`).
/// @param b   Optional frequency variable (defaults to `w`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Fourier transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value fourier(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic inverse Fourier transform.
/// @param f   Frequency-domain expression.
/// @param a   Optional frequency variable (defaults to `w`).
/// @param b   Optional time/space variable.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Inverse Fourier transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value ifourier(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic one-sided Z-transform.
/// @param f   Discrete-time sequence expression.
/// @param a   Optional index variable (defaults to `n`).
/// @param b   Optional Z-domain variable (defaults to `z`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Z-transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value ztrans(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic inverse Z-transform.
/// @param f   Z-domain rational expression.
/// @param a   Optional Z-domain variable (defaults to `z`).
/// @param b   Optional discrete-time variable (defaults to `n`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Inverse Z-transform @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value iztrans(const Value &f, const Value &a = Value(), const Value &b = Value(), keel::Allocator *mr = nullptr);

/// @brief Solve constant-coefficient linear recurrence relations symbolically.
/// @param eq   Recurrence characteristic coefficient vector.
/// @param y    Forcing RHS expression (scalar or sequence).
/// @param n    Optional discrete index variable (defaults to `n`).
/// @param ics  Optional initial condition values vector.
/// @param mr   Memory resource for output allocations (`nullptr` for process default).
/// @return Closed-form recurrence solution @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value rsolve(const Value &eq, const Value &y, const Value &n = Value(), const Value &ics = Value(), keel::Allocator *mr = nullptr);

// ── Symbolic Linear Algebra ──

/// @brief Compute symbolic determinant of a square matrix.
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic scalar determinant @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value det(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Compute exact symbolic inverse of a square nonsingular matrix.
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic inverse matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value inv(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic matrix trace.
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic scalar trace @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value trace(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Compute characteristic polynomial or coefficient vector of a square matrix.
/// @param a   Square symbolic or numeric matrix.
/// @param v   Optional eigenvalue variable (if omitted returns descending coefficient vector).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic polynomial expression or coefficient row vector.
[[nodiscard]] NUMKIT_CAS_API Value charpoly(const Value &a, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute classical symbolic adjugate (adjoint) matrix.
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic adjugate matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value adjugate(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic matrix rank over the rational/symbolic field.
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar rank @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value rank(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Compute exact symbolic reduced row echelon form (`[R, jb] = rref(A)`).
/// @param a     Symbolic or numeric matrix.
/// @param outs  Output slice receiving reduced row echelon matrix and optional pivot column indices.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void rref(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Reduced row echelon matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value rref(const Value &a, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> rref(const Value &a, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; rref(a, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute exact basis for the null space of a symbolic matrix.
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic matrix whose columns span `ker(A)`.
[[nodiscard]] NUMKIT_CAS_API Value nullspace(const Value &a, keel::Allocator *mr = nullptr);

/// @brief Solve a symbolic linear system `A*X = B`.
/// @param a   Coefficient matrix `A`.
/// @param b   Right-hand side matrix/vector `B`.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic solution matrix `X`.
[[nodiscard]] NUMKIT_CAS_API Value linsolve(const Value &a, const Value &b, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic LU decomposition (`[L, U, P] = lu(A)`).
/// @param a     Symbolic or numeric matrix.
/// @param outs  Output slice receiving `[L, U]` or `[L, U, P]`.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void lu(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Permuted lower factor `P'*L`.
[[nodiscard]] NUMKIT_CAS_API Value lu(const Value &a, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..3`).
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 3u)
[[nodiscard]] inline ValueOut<N> lu(const Value &a, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; lu(a, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute symbolic QR decomposition (`[Q, R] = qr(A)`).
/// @param a     Symbolic or numeric matrix.
/// @param outs  Output slice receiving `Q` and optional `R`.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void qr(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Orthogonal matrix factor `Q`.
[[nodiscard]] NUMKIT_CAS_API Value qr(const Value &a, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param a   Symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> qr(const Value &a, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; qr(a, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute symbolic eigenvalues and eigenvectors (`[V, D] = eig(A)`).
/// @param a     Square symbolic or numeric matrix.
/// @param outs  Output slice (`1` for eigenvalue column, `2` for `[V, D]`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void eig(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Column vector of eigenvalues.
[[nodiscard]] NUMKIT_CAS_API Value eig(const Value &a, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..2`).
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 2u)
[[nodiscard]] inline ValueOut<N> eig(const Value &a, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; eig(a, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute symbolic Jordan canonical form (`[V, J, Vinv] = jordan(A)`).
/// @param a     Square symbolic or numeric matrix.
/// @param outs  Output slice (`1` for `J`, `2` for `[V, J]`, `3` for `[V, J, V^-1]`).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
NUMKIT_CAS_API void jordan(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr = nullptr);
/// @overload
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Jordan matrix `J`.
[[nodiscard]] NUMKIT_CAS_API Value jordan(const Value &a, keel::Allocator *mr = nullptr);
/// @overload
/// @tparam N Number of requested outputs (`1..3`).
/// @param a   Square symbolic or numeric matrix.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Structured-binding tuple of @p N @ref Value results.
template <keel::usize N> requires (N >= 1u && N <= 3u)
[[nodiscard]] inline ValueOut<N> jordan(const Value &a, keel::Allocator *mr = nullptr)
{ Value outBuf_[N]; jordan(a, keel::MutArrayRef<Value>(outBuf_, N), mr); return moveValueOut<N>(outBuf_); }

/// @brief Compute symbolic matrix exponential `exp(A*t)`.
/// @param a   Square symbolic or numeric matrix.
/// @param t   Optional scalar time parameter (defaults to `1`).
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic matrix exponential @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value expm(const Value &a, const Value &t = Value(), keel::Allocator *mr = nullptr);

// ── Vector Calculus, Variational Mechanics & Differential Geometry ──

/// @brief Compute symbolic Jacobian matrix of a vector function.
/// @param f   Scalar or vector symbolic expression.
/// @param v   Optional variable vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Jacobian matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value jacobian(const Value &f, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic gradient vector of a scalar expression.
/// @param f   Scalar symbolic expression.
/// @param v   Optional coordinate vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Column gradient vector @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value gradient(const Value &f, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Hessian matrix of a scalar expression.
/// @param f   Scalar symbolic expression.
/// @param v   Optional coordinate vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Symmetric Hessian matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value hessian(const Value &f, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute divergence of a vector field with respect to coordinates.
/// @param f   Vector field components.
/// @param v   Coordinate variable vector matching @p f in length.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar symbolic divergence @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value divergence(const Value &f, const Value &v, keel::Allocator *mr = nullptr);

/// @brief Compute 3D curl of a vector field with respect to 3D coordinates.
/// @param f   Three-component vector field.
/// @param v   Three-component coordinate variable vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Three-component symbolic curl column vector @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value curl(const Value &f, const Value &v, keel::Allocator *mr = nullptr);

/// @brief Compute scalar Laplacian of a symbolic expression.
/// @param f   Scalar symbolic expression.
/// @param v   Optional coordinate variable vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar Laplacian expression @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value laplacian(const Value &f, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Wronskian determinant of a set of functions.
/// @param f   Vector of functions.
/// @param v   Optional differentiation variable.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar Wronskian expression @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value wronskian(const Value &f, const Value &v = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute scalar potential of a conservative vector field.
/// @param f   Vector field components.
/// @param v   Coordinate variable vector.
/// @param y   Optional base point vector where the potential vanishes.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar potential expression @ref Value (or `sym(NaN)` when non-conservative).
[[nodiscard]] NUMKIT_CAS_API Value potential(const Value &f, const Value &v, const Value &y = Value(), keel::Allocator *mr = nullptr);

/// @brief Derive Euler-Lagrange equations for a Lagrangian functional.
/// @param l     Lagrangian expression `L(t, q, dq)`.
/// @param t     Independent time variable.
/// @param q     Generalized coordinate symbol(s).
/// @param qdot  Generalized velocity symbol(s).
/// @param ddq   Optional generalized acceleration symbol(s).
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Column vector of Euler-Lagrange equations @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value eulerlagrange(const Value &l, const Value &t, const Value &q, const Value &qdot, const Value &ddq = Value(), keel::Allocator *mr = nullptr);

/// @brief Derive Hamilton's canonical equations from a Hamiltonian.
/// @param h   Hamiltonian expression `H(q, p)`.
/// @param q   Generalized coordinates vector.
/// @param p   Conjugate momenta vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `H`, `dqdt`, and `dpdt` fields.
[[nodiscard]] NUMKIT_CAS_API Value hamiltonian(const Value &h, const Value &q, const Value &p, keel::Allocator *mr = nullptr);

/// @brief Perform Legendre transform from a Lagrangian to a Hamiltonian.
/// @param l     Lagrangian expression.
/// @param q     Generalized coordinates vector.
/// @param dq    Generalized velocities vector.
/// @param p     Conjugate momenta vector.
/// @param mr    Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `H`, `dqdt`, and `dpdt` fields.
[[nodiscard]] NUMKIT_CAS_API Value legendretransform(const Value &l, const Value &q, const Value &dq, const Value &p, keel::Allocator *mr = nullptr);

/// @brief Compute canonical Poisson bracket `{f, g}` over coordinates `(q, p)`.
/// @param f   First observable expression.
/// @param g   Second observable expression.
/// @param q   Generalized coordinates vector.
/// @param p   Conjugate momenta vector.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Scalar Poisson bracket expression @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value poissonbracket(const Value &f, const Value &g, const Value &q, const Value &p, keel::Allocator *mr = nullptr);

/// @brief Solve constrained or unconstrained extrema via Lagrange multipliers.
/// @param f            Objective expression.
/// @param vars         Decision variables vector.
/// @param constraints  Optional equality constraints vector.
/// @param mr           Memory resource for output allocations (`nullptr` for process default).
/// @return Column vector of candidate objective extremum values.
[[nodiscard]] NUMKIT_CAS_API Value lagrangeextrema(const Value &f, const Value &vars, const Value &constraints = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute Frenet-Serret moving frame, curvature, and torsion of a curve.
/// @param r   Parametric curve vector.
/// @param t   Optional curve parameter variable.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `T`, `N`, `B`, `speed`, `curvature`, and `torsion`.
[[nodiscard]] NUMKIT_CAS_API Value frenetserret(const Value &r, const Value &t = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute fundamental forms, normal, Gaussian, and mean curvature of a surface.
/// @param r   Three-component parametric surface vector.
/// @param u   First surface parameter.
/// @param v   Second surface parameter.
/// @param mr  Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `firstForm`, `secondForm`, `shapeOperator`, `normal`, `gaussianCurvature`, and `meanCurvature`.
[[nodiscard]] NUMKIT_CAS_API Value surfacecurvature(const Value &r, const Value &u, const Value &v, keel::Allocator *mr = nullptr);

/// @brief Compute Christoffel symbols of the second kind for a metric tensor.
/// @param g       Square symmetric metric tensor.
/// @param coords  Coordinate vector.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `inverseMetric` and `secondKind` cell array.
[[nodiscard]] NUMKIT_CAS_API Value christoffel(const Value &g, const Value &coords, keel::Allocator *mr = nullptr);

/// @brief Compute Ricci tensor, scalar curvature, and Einstein tensor of a metric.
/// @param g       Square symmetric metric tensor.
/// @param coords  Coordinate vector.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Struct with `ricci`, `scalarCurvature`, and `einstein`.
[[nodiscard]] NUMKIT_CAS_API Value riemann(const Value &g, const Value &coords, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic Ricci curvature tensor of a metric.
/// @param g       Square symmetric metric tensor.
/// @param coords  Coordinate vector.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic Ricci tensor matrix @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value ricci(const Value &g, const Value &coords, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic scalar (Ricci) curvature invariant of a metric.
/// @param g       Square symmetric metric tensor.
/// @param coords  Coordinate vector.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic scalar curvature @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value scalarcurvature(const Value &g, const Value &coords, keel::Allocator *mr = nullptr);

/// @brief Derive geodesic differential equations from a Riemannian metric tensor.
/// @param g       Square symmetric metric tensor.
/// @param coords  Coordinate vector.
/// @param vel     Optional first-derivative velocity symbols.
/// @param acc     Optional second-derivative acceleration symbols.
/// @param mr      Memory resource for output allocations (`nullptr` for process default).
/// @return Column vector of geodesic equations @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value geodesic(const Value &g, const Value &coords, const Value &vel = Value(), const Value &acc = Value(), keel::Allocator *mr = nullptr);

/// @brief Compute symbolic scalar or vector line integral along a parameterized curve.
/// @param f      Scalar integrand or vector field.
/// @param vars   Coordinate variables vector.
/// @param curve  Parametric curve expressions.
/// @param t      Curve parameter symbol.
/// @param a      Lower parameter bound.
/// @param b      Upper parameter bound.
/// @param mr     Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic definite line integral @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value lineintegral(const Value &f, const Value &vars, const Value &curve, const Value &t, const Value &a, const Value &b, keel::Allocator *mr = nullptr);

/// @brief Compute symbolic scalar or flux surface integral over a parametric patch.
/// @param f        Scalar integrand or 3D vector field.
/// @param vars     Coordinate variables vector.
/// @param surface  Parametric surface expressions.
/// @param u        First surface parameter symbol.
/// @param u0       Lower bound for @p u.
/// @param u1       Upper bound for @p u.
/// @param v        Second surface parameter symbol.
/// @param v0       Lower bound for @p v.
/// @param v1       Upper bound for @p v.
/// @param mr       Memory resource for output allocations (`nullptr` for process default).
/// @return Symbolic definite surface integral @ref Value.
[[nodiscard]] NUMKIT_CAS_API Value surfaceintegral(const Value &f, const Value &vars, const Value &surface, const Value &u, const Value &u0, const Value &u1, const Value &v, const Value &v0, const Value &v1, keel::Allocator *mr = nullptr);

/// @}

} // namespace numkit::cas
