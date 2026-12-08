// src/sym_calculus_series.cpp — Symbolic calculus, series expansions, sums, and special functions.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <stem/cas/core/series.h>
#include <stem/cas/core/simplify.h>
#include <stem/cas/integrate/ratint.h>
#include <stem/cas/toolbox/algebra_calc.h>

namespace numkit::cas {

Value diff(const Value &f, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    argcheck::checkNargin(1u + opts.size(), 1u, 64u, "diff");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;

    auto resolveDefaultVar = [&]() -> detail::Expr {
        detail::Expr dv;
        if (detail::isSymfunValue(f)) {
            const ObjectState *st = f.objectStateConst();
            if (st && st->native) {
                const auto *sp = static_cast<const detail::SymPayload *>(st->native.get());
                if (!sp->funParams.empty())
                    dv = sp->funParams[0];
            }
        }
        return dv.is_null() ? detail::defaultSymVar(c, f) : dv;
    };

    keel::Array<detail::Expr> vars;
    keel::Array<keel::i32> orders;
    if (opts.empty()) {
        vars.push_back(resolveDefaultVar());
        orders.push_back(1);
    } else if (opts.size() == 1u && opts[0].isNumeric() && opts[0].isScalar()) {
        vars.push_back(resolveDefaultVar());
        orders.push_back(keel::as<keel::i32>(opts[0].toScalar()));
    } else if (opts.size() == 2u && opts[0].isNumeric() && opts[0].isScalar()) {
        vars.push_back(detail::toSymExpr(opts[1], c, "diff"));
        orders.push_back(keel::as<keel::i32>(opts[0].toScalar()));
    } else {
        bool skipNext = false;
        detail::eachIdx(opts.size(), [&](keel::usize i) {
            if (skipNext) {
                skipNext = false;
                return;
            }
            const detail::Expr v = detail::toSymExpr(opts[i], c, "diff");
            keel::i32 ord = 1;
            if (i + 1u < opts.size() && opts[i + 1u].isNumeric() && opts[i + 1u].isScalar()) {
                ord = keel::as<keel::i32>(opts[i + 1u].toScalar());
                skipNext = true;
            }
            vars.push_back(v);
            orders.push_back(ord);
        });
    }

    detail::eachIdx(vars.size(), [&](keel::usize k) {
        if (orders[k] < 0)
            detail::casFail("nk:diff:negativeOrder", "diff: differentiation order must be >= 0");
        if (c.kind(vars[k]) != detail::NodeKind::Symbol)
            detail::casFail("nk:diff:invalidVar", "diff: differentiation variable must be a symbol");
    });

    auto applyOps = [&](detail::Expr start) -> detail::Expr {
        detail::Expr cur;
        if (!stem::cas::toolbox::apply_diff_ops(c, start, vars.as_ref(), orders.as_ref(), cur))
            detail::casFail("nk:diff:unsupported", "diff: cannot differentiate expression");
        return cur;
    };

    if (detail::isSymfunValue(f)) {
        const ObjectState *st = f.objectStateConst();
        if (st && st->native) {
            const auto *sp = static_cast<const detail::SymPayload *>(st->native.get());
            return detail::fromSymfunExpr(ctxPtr, applyOps(sp->expr), sp->funParams.as_ref(), mr);
        }
    }
    return detail::mapSymUnary(f, c, applyOps, mr, "diff");
}

Value symint(const Value &f, const Value &a, const Value &b, const Value &c, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    detail::Expr var = detail::defaultSymVar(ctx, f);
    bool isDefinite = false;
    detail::Expr aBound, bBound;

    if (!c.isUnset()) {
        var = detail::toSymExpr(a, ctx, "int");
        aBound = detail::toSymExpr(b, ctx, "int");
        bBound = detail::toSymExpr(c, ctx, "int");
        isDefinite = true;
    } else if (!b.isUnset()) {
        if ((b.isNumeric() || detail::isSymValue(b)) && b.numel() == 2u) {
            var = detail::toSymExpr(a, ctx, "int");
            const keel::Array<detail::Expr> bnds = detail::toSymVector(b, ctx, "int");
            aBound = bnds[0];
            bBound = bnds[1];
        } else {
            aBound = detail::toSymExpr(a, ctx, "int");
            bBound = detail::toSymExpr(b, ctx, "int");
        }
        isDefinite = true;
    } else if (!a.isUnset()) {
        if ((a.isNumeric() || detail::isSymValue(a)) && a.numel() == 2u) {
            const keel::Array<detail::Expr> bnds = detail::toSymVector(a, ctx, "int");
            aBound = bnds[0];
            bBound = bnds[1];
            isDefinite = true;
        } else {
            var = detail::toSymExpr(a, ctx, "int");
        }
    }

    if (ctx.kind(var) != detail::NodeKind::Symbol)
        detail::casFail("nk:int:invalidVar", "int: integration variable must be a symbol");

    if (!isDefinite) {
        return detail::mapSymUnary(f, ctx, [&](detail::Expr e) {
            const stem::cas::RationalIntegral ri = stem::cas::integrate(ctx, e, var);
            if (ri.is_proved())
                return ri.antideriv;
            detail::Expr expAntideriv;
            if (stem::cas::toolbox::exp_product_integrate(ctx, e, var, expAntideriv))
                return ctx.simplify(expAntideriv);
            detail::casFail("nk:int:unevaluated",
                            keel::format("int: could not find closed-form antiderivative for '{}' ({})",
                                         ctx.to_string(e), ri.reason));
        }, mr, "int");
    }

    return detail::mapSymUnary(f, ctx, [&](detail::Expr e) {
        const stem::cas::DefiniteIntegral di = stem::cas::definite_integrate(ctx, e, var, aBound, bBound);
        if (di.is_divergent())
            return ctx.symbol("oo");
        if (di.is_proved())
            return di.value;
        detail::Expr expDef;
        if (stem::cas::toolbox::exp_product_integrate_def(ctx, e, var, aBound, bBound, expDef))
            return expDef;
        detail::casFail("nk:int:unevaluated",
                        keel::format("int: could not evaluate definite integral ({})", di.reason));
    }, mr, "int");
}

Value limit(const Value &f, const Value &a, const Value &b, const Value &dirVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "limit");
    detail::Expr var = detail::defaultSymVar(ctx, f);
    detail::Expr x0 = ctx.zero();
    keel::i32 dir = 0;

    if (!a.isUnset() && b.isUnset()) {
        x0 = detail::toSymExpr(a, ctx, "limit");
    } else if (!b.isUnset()) {
        var = detail::toSymExpr(a, ctx, "limit");
        x0 = detail::toSymExpr(b, ctx, "limit");
        if (!dirVal.isUnset()) {
            if (!dirVal.isText())
                detail::casFail("nk:limit:invalidDir", "limit: direction must be 'left' or 'right'");
            const keel::String dStr = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(dirVal.toString()));
            if (dStr.as_ref() == "right" || dStr.as_ref() == "+")
                dir = +1;
            else if (dStr.as_ref() == "left" || dStr.as_ref() == "-")
                dir = -1;
            else
                detail::casFail("nk:limit:invalidDir",
                                keel::format("limit: direction must be 'left' or 'right', got '{}'", dStr));
        }
    }

    const stem::cas::LimitResult res = (dir == 0) ? stem::cas::limit(ctx, expr, var, x0)
                                                  : stem::cas::limit_one_sided(ctx, expr, var, x0, dir);
    if (res.is_divergent())
        return detail::fromSymExpr(ctxPtr, ctx.symbol("inf"), mr);
    if (!res.is_proved())
        detail::casFail("nk:limit:unevaluated",
                        keel::format("limit: could not determine symbolic limit ({})", res.reason));
    return detail::fromSymExpr(ctxPtr, res.value, mr);
}

Value taylor(const Value &f, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    argcheck::checkNargin(1u + opts.size(), 1u, 7u, "taylor");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "taylor");
    detail::Expr var = detail::defaultSymVar(ctx, f);
    detail::Expr x0 = ctx.zero();
    keel::i32 order = 5;

    keel::usize nvStart = opts.size();
    detail::eachIdx(opts.size(), [&](keel::usize i) {
        if (nvStart != opts.size() || i + 1u >= opts.size() || !opts[i].isText())
            return;
        const keel::String key = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(opts[i].toString()));
        if (key.as_ref() == "expansionpoint" || key.as_ref() == "order")
            nvStart = i;
    });

    if (nvStart == 1u) {
        if (opts[0].isNumeric() && opts[0].isScalar())
            order = keel::as<keel::i32>(opts[0].toScalar());
        else
            var = detail::toSymExpr(opts[0], ctx, "taylor");
    } else if (nvStart == 2u) {
        var = detail::toSymExpr(opts[0], ctx, "taylor");
        if (opts[1].isNumeric() && opts[1].isScalar())
            order = keel::as<keel::i32>(opts[1].toScalar());
        else
            x0 = detail::toSymExpr(opts[1], ctx, "taylor");
    } else if (nvStart >= 3u) {
        var = detail::toSymExpr(opts[0], ctx, "taylor");
        x0 = detail::toSymExpr(opts[1], ctx, "taylor");
        order = keel::as<keel::i32>(opts[2].toScalar());
    }

    static constexpr keel::StringRef kTaylorOpts[] = {"expansionpoint", "order"};
    argcheck::forEachNvPair(opts, nvStart, keel::ArrayRef<keel::StringRef>(kTaylorOpts),
                            "taylor", "numkit:taylor:unknownOption",
                            [&](keel::usize hit, const Value &val) {
        if (hit == 0u) {
            x0 = detail::toSymExpr(val, ctx, "taylor");
        } else {
            const keel::i32 ordArg = keel::as<keel::i32>(val.toScalar());
            if (ordArg <= 0)
                detail::casFail("nk:taylor:invalidOrder", "taylor: 'Order' must be a positive integer");
            order = ordArg - 1;
        }
    });

    const auto out = stem::cas::taylor(ctx, expr, var, x0, order);
    if (!out.is_ok())
        detail::casFail("nk:taylor:failed", "taylor: series expansion failed (pole or branch point at expansion point)");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

Value laurent(const Value &f, const Value &v, const Value &a, const Value &orderVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "laurent");
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, f) : detail::toSymExpr(v, ctx, "laurent");
    const detail::Expr x0 = a.isUnset() ? ctx.zero() : detail::toSymExpr(a, ctx, "laurent");
    const keel::i32 order = orderVal.isUnset() ? 5 : keel::as<keel::i32>(orderVal.toScalar());
    const auto out = stem::cas::laurent(ctx, expr, var, x0, order);
    if (!out.is_ok())
        detail::casFail("nk:laurent:failed", "laurent: series expansion failed");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

Value mtaylor(const Value &f, const Value &varsVal, const Value &a, const Value &orderVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "mtaylor");
    const keel::Array<detail::Expr> vars = detail::toSymVector(varsVal, ctx, "mtaylor");
    keel::Array<detail::Expr> x0s(vars.size(), ctx.zero());
    keel::i32 order = 4;
    if (!orderVal.isUnset()) {
        x0s = detail::toSymVector(a, ctx, "mtaylor");
        order = keel::as<keel::i32>(orderVal.toScalar());
    } else if (!a.isUnset()) {
        if (a.isNumeric() && a.isScalar() && vars.size() > 1u)
            order = keel::as<keel::i32>(a.toScalar());
        else
            x0s = detail::toSymVector(a, ctx, "mtaylor");
    }
    const auto out = stem::cas::mtaylor(ctx, expr, vars, x0s, order);
    if (!out.is_ok())
        detail::casFail("nk:mtaylor:failed", "mtaylor: multivariate Taylor expansion failed");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

void pade(const Value &fVal, const Value &varVal, const Value &x0Val,
          const Value &orderM, const Value &orderN, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr f = detail::toSymExpr(fVal, ctx, "pade");
    const detail::Expr var = varVal.isUnset() ? detail::defaultSymVar(ctx, fVal) : detail::toSymExpr(varVal, ctx, "pade");
    const detail::Expr x0 = x0Val.isUnset() ? ctx.zero() : detail::toSymExpr(x0Val, ctx, "pade");
    keel::i32 m = 3, n = 3;
    if (!orderN.isUnset()) {
        m = keel::as<keel::i32>(orderM.toScalar());
        n = keel::as<keel::i32>(orderN.toScalar());
    } else if (!orderM.isUnset()) {
        const keel::Array<detail::Expr> ord = detail::toSymVector(orderM, ctx, "pade");
        if (ord.size() == 2u) {
            keel::f64 md = 3.0, nd = 3.0;
            if (auto r0 = ctx.eval_f64(ord[0]); r0.is_ok()) md = *r0;
            if (auto r1 = ctx.eval_f64(ord[1]); r1.is_ok()) nd = *r1;
            m = keel::as<keel::i32>(md);
            n = keel::as<keel::i32>(nd);
        } else {
            m = keel::as<keel::i32>(orderM.toScalar());
            n = m;
        }
    }
    const stem::cas::PadeResult res = stem::cas::pade(ctx, f, var, x0, m, n);
    if (!res.is_proved())
        detail::casFail("nk:pade:failed", keel::format("pade: could not construct Pade approximant ({})", res.reason));
    if (outs.empty())
        return;
    if (outs.size() == 2u) {
        outs[0] = detail::fromSymExpr(ctxPtr, res.numerator, mr);
        outs[1] = detail::fromSymExpr(ctxPtr, res.denominator, mr);
    } else {
        outs[0] = detail::fromSymExpr(ctxPtr, res.value, mr);
        if (outs.size() >= 3u) {
            outs[1] = detail::fromSymExpr(ctxPtr, res.numerator, mr);
            outs[2] = detail::fromSymExpr(ctxPtr, res.denominator, mr);
        }
    }
}

Value pade(const Value &f, const Value &var, const Value &x0, const Value &orderM, const Value &orderN, keel::Allocator *mr)
{
    Value out;
    pade(f, var, x0, orderM, orderN, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value residue(const Value &f, const Value &varVal, const Value &z0Val, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "residue");
    const detail::Expr var = varVal.isUnset() ? detail::defaultSymVar(ctx, f) : detail::toSymExpr(varVal, ctx, "residue");
    const detail::Expr z0 = z0Val.isUnset() ? ctx.zero() : detail::toSymExpr(z0Val, ctx, "residue");
    const auto out = stem::cas::residue(ctx, expr, var, z0);
    if (!out.is_ok())
        detail::casFail("nk:residue:failed", "residue: could not compute symbolic residue");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

Value symsum(const Value &f, const Value &k, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "symsum");
    detail::Expr var, lo, hi;
    if (b.isUnset()) {
        var = detail::defaultSymVar(ctx, f, "k");
        lo = detail::toSymExpr(k, ctx, "symsum");
        hi = detail::toSymExpr(a, ctx, "symsum");
    } else {
        var = detail::toSymExpr(k, ctx, "symsum");
        lo = detail::toSymExpr(a, ctx, "symsum");
        hi = detail::toSymExpr(b, ctx, "symsum");
    }
    const stem::cas::SymSumResult res = stem::cas::symsum(ctx, expr, var, lo, hi);
    if (res.is_divergent())
        return detail::fromSymExpr(ctxPtr, ctx.symbol("inf"), mr);
    if (!res.is_proved())
        detail::casFail("nk:symsum:unevaluated", keel::format("symsum: could not evaluate symbolic sum ({})", res.reason));
    return detail::fromSymExpr(ctxPtr, res.value, mr);
}

Value finitediff(const Value &f, const Value &v, const Value &orderVal, const Value &stepVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "finitediff");
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, f) : detail::toSymExpr(v, ctx, "finitediff");
    const keel::i32 order = orderVal.isUnset() ? 1 : keel::as<keel::i32>(orderVal.toScalar());
    const detail::Expr step = stepVal.isUnset() ? ctx.one() : detail::toSymExpr(stepVal, ctx, "finitediff");
    const auto out = stem::cas::finite_diff(ctx, expr, var, order, step);
    if (!out.is_ok())
        detail::casFail("nk:finitediff:failed", "finitediff: invalid order or variable");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

Value eulermaclaurin(const Value &f, const Value &v, const Value &a, const Value &b, const Value &orderVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr expr = detail::toSymExpr(f, ctx, "eulermaclaurin");
    const detail::Expr var = detail::toSymExpr(v, ctx, "eulermaclaurin");
    const detail::Expr lo = detail::toSymExpr(a, ctx, "eulermaclaurin");
    const detail::Expr hi = detail::toSymExpr(b, ctx, "eulermaclaurin");
    const keel::i32 order = orderVal.isUnset() ? 4 : keel::as<keel::i32>(orderVal.toScalar());
    const auto res = stem::cas::euler_maclaurin(ctx, expr, var, lo, hi, order);
    if (!res.is_ok() || res->approximation.is_null())
        detail::casFail("nk:eulermaclaurin:failed", "eulermaclaurin: could not construct Euler-Maclaurin expansion");
    return detail::fromSymExpr(ctxPtr, res->approximation, mr);
}

Value airyAi(const Value &x, keel::Allocator *mr) { return detail::symElemFunc1("airyAi", x, mr); }
Value airyBi(const Value &x, keel::Allocator *mr) { return detail::symElemFunc1("airyBi", x, mr); }
Value legendreP(const Value &n, const Value &x, keel::Allocator *mr) { return detail::symElemFunc2("legendreP", n, x, mr); }
Value chebyshevT(const Value &n, const Value &x, keel::Allocator *mr) { return detail::symElemFunc2("chebyshevT", n, x, mr); }
Value chebyshevU(const Value &n, const Value &x, keel::Allocator *mr) { return detail::symElemFunc2("chebyshevU", n, x, mr); }
Value hermiteH(const Value &n, const Value &x, keel::Allocator *mr) { return detail::symElemFunc2("hermiteH", n, x, mr); }
Value laguerreL(const Value &n, const Value &x, keel::Allocator *mr) { return detail::symElemFunc2("laguerreL", n, x, mr); }
Value heaviside(const Value &x, keel::Allocator *mr) { return detail::symElemFunc1("heaviside", x, mr); }
Value dirac(const Value &x, keel::Allocator *mr) { return detail::symElemFunc1("dirac", x, mr); }
Value zeta(const Value &x, keel::Allocator *mr) { return detail::symElemFunc1("zeta", x, mr); }

} // namespace numkit::cas
