// src/sym_algebra.cpp — Algebraic manipulation, polynomial helpers, and substitution APIs.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <stem/cas/core/simplify.h>
#include <stem/cas/poly/zassenhaus.h>
#include <stem/cas/toolbox/algebra_calc.h>
#include <numkit/value/value_factory.hpp>
#include <keel/array.h>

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
    return fromBuffer(Dims(1u, desc.size()), keel::ArrayRef<keel::f64>(desc.data(), desc.size()), ValueType::DOUBLE, mr);
}

Value symvar(const Value &s, const Value &n, keel::Allocator *mr)
{
    if (!n.isUnset())
        keel::discard(argcheck::expectedPositiveInteger(argcheck::expectedReal(n, 2u, "n", "symvar"), 2u, "n", "symvar"));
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

Value simplify(const Value &x, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    keel::i32 steps = -1;
    static constexpr keel::StringRef kSimpOpts[] = {
        "steps", "ignoreanalyticconstraints", "seconds", "all", "criterion"};
    argcheck::forEachNvPair(opts, 0u, keel::ArrayRef<keel::StringRef>(kSimpOpts),
                            "simplify", "numkit:simplify:unknownOption",
                            [&](keel::usize hit, const Value &val) {
                                if (hit == 0u)
                                    steps = keel::as<keel::i32>(val.toScalar());
                            });
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    return detail::mapSymUnary(x, ctx, [&](detail::Expr e) {
        if (ctx.leaf_count(e) > 256u)
            return e;
        keel::Array<keel::String> symsFound;
        stem::cas::toolbox::collect_symbols_rec(ctx, e, symsFound);
        if (symsFound.size() > 6u && ctx.leaf_count(e) > 64u)
            return e;
        const keel::usize maxSteps = (steps > 0) ? keel::as<keel::usize>(steps) * 256u : 4096u;
        stem::cas::Budget b(maxSteps);
        return stem::cas::simplify(ctx, e, &b);
    }, mr, "simplify");
}

Value expand(const Value &x, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    static constexpr keel::StringRef kExpOpts[] = {
        "arithmeticonly", "ignoreanalyticconstraints"};
    argcheck::forEachNvPair(opts, 0u, keel::ArrayRef<keel::StringRef>(kExpOpts),
                            "expand", "numkit:expand:unknownOption",
                            [](keel::usize, const Value &) {});
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    return detail::mapSymUnary(x, ctx, [&](detail::Expr e) { return ctx.expand(e); }, mr, "expand");
}

namespace {

stem::cas::toolbox::FactorMode parseFactorModeArg(const Value &val, keel::StringRef fnName)
{
    if (!val.isText())
        detail::casFail(keel::format("nk:{}:invalidFactorMode", fnName),
                        keel::format("{}: 'FactorMode' must be 'rational', 'real', 'complex', or 'full'", fnName));
    const keel::String s = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(val.toString()));
    if (s.as_ref() == "rational") return stem::cas::toolbox::FactorMode::Rational;
    if (s.as_ref() == "real")     return stem::cas::toolbox::FactorMode::Real;
    if (s.as_ref() == "complex")  return stem::cas::toolbox::FactorMode::Complex;
    if (s.as_ref() == "full")     return stem::cas::toolbox::FactorMode::Full;
    detail::casFail(keel::format("nk:{}:invalidFactorMode", fnName),
                    keel::format("{}: unknown FactorMode '{}'", fnName, s));
}

} // namespace

void factor(const Value &x, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    keel::usize nvStart = 0u;
    Value vars;
    if (!opts.empty() && !opts[0].isText()) {
        vars = opts[0];
        nvStart = 1u;
    }
    stem::cas::toolbox::FactorMode mode = stem::cas::toolbox::FactorMode::Rational;
    static constexpr keel::StringRef kFacOpts[] = {"factormode"};
    argcheck::forEachNvPair(opts, nvStart, keel::ArrayRef<keel::StringRef>(kFacOpts),
                            "factor", "numkit:factor:unknownOption",
                            [&](keel::usize, const Value &val) {
                                mode = parseFactorModeArg(val, "factor");
                            });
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
    stem::cas::toolbox::factor_unpack(ctx, f, varVec.as_ref(), mode, facList, (outs.size() >= 2u) ? &mults : nullptr);
    outs[0] = detail::fromSymVector(ctxPtr, facList.as_ref(), /*column=*/false, mr);
    if (outs.size() >= 2u)
        outs[1] = fromBuffer(Dims(1u, mults.size()), keel::ArrayRef<keel::f64>(mults.data(), mults.size()), ValueType::DOUBLE, mr);
}

Value factor(const Value &x, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    Value out;
    factor(x, opts, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value collect(const Value &p, const Value &v, keel::Allocator *mr)
{
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(ctx, p) : detail::toSymExpr(v, ctx, "collect");
    return detail::mapSymUnary(p, ctx, [&](detail::Expr e) { return stem::cas::collect(ctx, e, var); }, mr, "collect");
}

void coeffs(const Value &p, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    argcheck::checkNargin(1u + opts.size(), 1u, 3u, "coeffs");
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr e = detail::toSymExpr(p, ctx, "coeffs");

    Value varArg;
    bool allFlag = false;
    if (opts.size() == 1u) {
        if (opts[0].isText() &&
            stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(opts[0].toString())).as_ref() == "all") {
            allFlag = true;
        } else {
            varArg = opts[0];
        }
    } else if (opts.size() == 2u) {
        varArg = opts[0];
        if (!opts[1].isText() ||
            stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(opts[1].toString())).as_ref() != "all") {
            detail::casFail("nk:coeffs:invalidOption", "coeffs: third argument must be 'All'");
        }
        allFlag = true;
    }

    detail::Expr var;
    if (!varArg.isUnset()) {
        var = detail::toSymExpr(varArg, ctx, "coeffs");
        if (ctx.kind(var) != detail::NodeKind::Symbol ||
            stem::cas::toolbox::is_reserved_constant_symbol(ctx.symbol_name(var))) {
            detail::casFail("nk:coeffs:invalidVar", "coeffs: variable argument must be a symbolic variable");
        }
    } else {
        var = detail::defaultSymVar(ctx, p);
    }

    const stem::cas::PolyCoeffsResult res = stem::cas::coeffs(ctx, e, var);
    if (allFlag) {
        keel::Array<detail::Expr> desc;
        stem::cas::toolbox::reverse_exprs(res.dense.as_ref(), desc);
        outs[0] = detail::fromSymVector(ctxPtr, desc.as_ref(), /*column=*/false, mr);
        if (outs.size() >= 2u) {
            keel::Array<detail::Expr> monoms(res.dense.size());
            const keel::usize n = res.dense.size();
            detail::eachIdx(n, [&](keel::usize i) {
                const keel::usize deg = n - 1u - i;
                monoms[i] = (deg == 0u) ? ctx.one()
                                        : ((deg == 1u) ? var : ctx.pow(var, ctx.number(keel::as<keel::i64>(deg))));
            });
            outs[1] = detail::fromSymVector(ctxPtr, monoms.as_ref(), /*column=*/false, mr);
        }
        return;
    }
    outs[0] = detail::fromSymVector(ctxPtr, res.coefficients.as_ref(), /*column=*/false, mr);
    if (outs.size() >= 2u)
        outs[1] = detail::fromSymVector(ctxPtr, res.terms.as_ref(), /*column=*/false, mr);
}

Value coeffs(const Value &p, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    Value out;
    coeffs(p, opts, keel::MutArrayRef<Value>(&out, 1u), mr);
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

Value partfrac(const Value &f, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    keel::usize nvStart = 0u;
    Value varVal;
    if (!opts.empty() && !opts[0].isText()) {
        varVal = opts[0];
        nvStart = 1u;
    } else if (!opts.empty() && opts[0].isText() &&
               !stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(opts[0].toString())).as_ref().equals_ignore_ascii_case("factormode")) {
        // 2nd arg could be variable name string if odd remaining args
        if (opts.size() == 1u || (opts.size() % 2u == 1u)) {
            varVal = opts[0];
            nvStart = 1u;
        }
    }
    stem::cas::toolbox::FactorMode mode = stem::cas::toolbox::FactorMode::Rational;
    static constexpr keel::StringRef kPfOpts[] = {"factormode"};
    argcheck::forEachNvPair(opts, nvStart, keel::ArrayRef<keel::StringRef>(kPfOpts),
                            "partfrac", "numkit:partfrac:unknownOption",
                            [&](keel::usize, const Value &val) {
                                mode = parseFactorModeArg(val, "partfrac");
                            });
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &ctx = *ctxPtr;
    const detail::Expr var = varVal.isUnset() ? detail::defaultSymVar(ctx, f) : detail::toSymExpr(varVal, ctx, "partfrac");
    const keel::i32 fmode = (mode == stem::cas::toolbox::FactorMode::Rational) ? 0
                            : ((mode == stem::cas::toolbox::FactorMode::Real) ? 1 : 2);
    return detail::mapSymUnary(f, ctx, [&](detail::Expr e) {
        const detail::Expr pf = stem::cas::partfrac(ctx, e, var, fmode);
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
