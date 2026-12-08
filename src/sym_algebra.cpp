// src/sym_algebra.cpp — Algebraic manipulation, polynomial helpers, and substitution APIs.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <stem/cas/core/simplify.h>
#include <stem/cas/poly/zassenhaus.h>
#include <stem/cas/toolbox/algebra_calc.h>

namespace numkit::cas {

Value poly2sym(const Value &c, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const keel::Array<detail::Expr> cf = detail::toSymVector(c, ctx, "poly2sym");
    const detail::Expr var = v.isUnset() ? ctx.symbol("x") : detail::toSymExpr(v, ctx, "poly2sym");
    return detail::fromSymExpr(ctxPtr, stem::cas::toolbox::poly_from_coeffs(ctx, cf.as_ref(), var), mr);
}

Value sym2poly(const Value &p, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr poly = detail::toSymExpr(p, ctx, "sym2poly");
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, p) : detail::toSymExpr(v, ctx, "sym2poly");
    keel::Array<keel::f64> desc;
    stem::cas::toolbox::ToolboxStatus st;
    if (!stem::cas::toolbox::sym2poly_doubles(ctx, poly, var, desc, st))
        detail::casFailStatus("sym2poly", st);
    if (desc.empty())
        return Value::scalar(0.0, mr);
    return Value::fromBuffer(Dims(1u, desc.size()), keel::ArrayRef<keel::f64>(desc.data(), desc.size()), ValueType::DOUBLE, mr);
}

Value symvar(const Value &s, const Value &n, keel::Allocator *mr)
{
    if (!n.isUnset())
        argcheck::expectedPositiveInteger(argcheck::expectedReal(n, 2u, "n", "symvar"), 2u, "n", "symvar");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    keel::Array<keel::String> names;
    detail::collectSymbolsFromValue(s, ctx, names);
    if (!n.isUnset())
        stem::cas::toolbox::sort_and_truncate_symvars(names, keel::as<keel::usize>(n.toScalar()));
    keel::Array<detail::Expr> exprs;
    exprs.reserve(names.size());
    detail::eachIdx(names.size(), [&](keel::usize i) { exprs.push_back(ctx.symbol(names[i].as_ref())); });
    return detail::fromSymVector(ctxPtr, exprs.as_ref(), /*column=*/false, mr);
}

Value simplify(const Value &x, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    return detail::mapSymUnary(x, ctx, [&](detail::Expr e) {
        if (ctx.leaf_count(e) > 256u)
            return e;
        keel::Array<keel::String> symsFound;
        stem::cas::toolbox::collect_symbols_rec(ctx, e, symsFound);
        if (symsFound.size() > 6u && ctx.leaf_count(e) > 64u)
            return e;
        stem::cas::Budget b(4096u);
        return stem::cas::simplify(ctx, e, &b);
    }, mr, "simplify");
}

Value expand(const Value &x, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    return detail::mapSymUnary(x, ctx, [&](detail::Expr e) { return ctx.expand(e); }, mr, "expand");
}

void factor(const Value &x, const Value &vars, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr f = detail::toSymExpr(x, ctx, "factor");
    keel::Array<detail::Expr> varVec;
    if (!vars.isUnset())
        varVec = detail::toSymVector(vars, ctx, "factor");
    keel::Array<detail::Expr> facList;
    keel::Array<keel::f64> mults;
    stem::cas::toolbox::factor_unpack(ctx, f, varVec.as_ref(), facList, (outs.size() >= 2u) ? &mults : nullptr);
    outs[0] = detail::fromSymVector(ctxPtr, facList.as_ref(), /*column=*/false, mr);
    if (outs.size() >= 2u)
        outs[1] = Value::fromBuffer(Dims(1u, mults.size()), keel::ArrayRef<keel::f64>(mults.data(), mults.size()), ValueType::DOUBLE, mr);
}

Value factor(const Value &x, const Value &vars, keel::Allocator *mr)
{
    Value out;
    factor(x, vars, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value collect(const Value &p, const Value &v, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, p) : detail::toSymExpr(v, ctx, "collect");
    return detail::mapSymUnary(p, ctx, [&](detail::Expr e) { return stem::cas::collect(ctx, e, var); }, mr, "collect");
}

void coeffs(const Value &p, const Value &v, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr e = detail::toSymExpr(p, ctx, "coeffs");
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, p) : detail::toSymExpr(v, ctx, "coeffs");
    const stem::cas::PolyCoeffsResult res = stem::cas::coeffs(ctx, e, var);
    outs[0] = detail::fromSymVector(ctxPtr, res.coefficients.as_ref(), /*column=*/false, mr);
    if (outs.size() >= 2u)
        outs[1] = detail::fromSymVector(ctxPtr, res.terms.as_ref(), /*column=*/false, mr);
}

Value coeffs(const Value &p, const Value &v, keel::Allocator *mr)
{
    Value out;
    coeffs(p, v, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

void numden(const Value &x, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    if (!detail::isSymValue(x) && !x.isNumeric() && !x.isText())
        detail::casFail("nk:numden:invalidType", "numden: expected symbolic expression");
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(x, ctx, "numden");
    detail::SymMatrix numOut, denOut;
    stem::cas::toolbox::numden_matrix(ctx, m, numOut, denOut);
    outs[0] = detail::fromSymMatrix(ctxPtr, numOut, mr);
    if (outs.size() >= 2u)
        outs[1] = detail::fromSymMatrix(ctxPtr, denOut, mr);
}

Value numden(const Value &x, keel::Allocator *mr)
{
    Value out;
    numden(x, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value partfrac(const Value &f, const Value &v, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, f) : detail::toSymExpr(v, ctx, "partfrac");
    return detail::mapSymUnary(f, ctx, [&](detail::Expr e) {
        const detail::Expr pf = stem::cas::partfrac(ctx, e, var);
        return pf.is_null() ? e : pf;
    }, mr, "partfrac");
}

Value subs(const Value &s, const Value &oldVal, const Value &newVal, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    keel::Array<detail::Expr> fromList;
    keel::Array<detail::Expr> toList;
    const Value *broadcastTarget = nullptr;
    if (newVal.isUnset()) {
        fromList.push_back(detail::defaultSymVar(ctx, s));
        toList = detail::toSymVector(oldVal, ctx, "subs");
        if (toList.size() > 1u)
            broadcastTarget = &oldVal;
    } else {
        fromList = detail::toSymVector(oldVal, ctx, "subs");
        toList = detail::toSymVector(newVal, ctx, "subs");
        if (fromList.size() == 1u && toList.size() > 1u) {
            broadcastTarget = &newVal;
        } else if (fromList.size() != toList.size()) {
            detail::casFail("nk:subs:lengthMismatch",
                            "subs: old and new substitution lists must have the same number of elements");
        }
    }
    if (broadcastTarget != nullptr) {
        const detail::SymMatrix S = detail::toSymMatrix(s, ctx, "subs");
        if (S.rows() == 1u && S.cols() == 1u) {
            const detail::SymMatrix T = detail::toSymMatrix(*broadcastTarget, ctx, "subs");
            detail::SymMatrix out(T.rows(), T.cols());
            detail::eachGridColMajor(T.rows(), T.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
                out(r, col) = ctx.subs(S(0u, 0u), fromList[0], T(r, col));
            });
            return detail::fromSymMatrix(ctxPtr, out, detail::resolveMr(mr));
        }
        detail::casFail("nk:subs:lengthMismatch",
                        "subs: old and new substitution lists must have the same number of elements");
    }
    if (fromList.size() == 1u) {
        return detail::mapSymUnary(s, ctx, [&](detail::Expr e) {
            return ctx.subs(e, fromList[0], toList[0]);
        }, mr, "subs");
    }
    return detail::mapSymUnary(s, ctx, [&](detail::Expr e) {
        return stem::cas::toolbox::subs_multi_rec(ctx, e, fromList.as_ref(), toList.as_ref());
    }, mr, "subs");
}

} // namespace numkit::cas
