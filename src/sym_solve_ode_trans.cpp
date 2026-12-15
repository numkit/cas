// src/sym_solve_ode_trans.cpp — Symbolic solvers, ideals, ODE/PDE solvers, and integral transforms.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <stem/cas/core/simplify.h>
#include <stem/cas/core/symsolve.h>
#include <stem/cas/ode/dsolve.h>
#include <stem/cas/pde/pdsolve.h>
#include <stem/cas/poly/groebner.h>
#include <stem/cas/poly/solve.h>
#include <stem/cas/toolbox/algebra_calc.h>
#include <stem/cas/toolbox/dsolve_driver.h>
#include <stem/cas/transform/fourier.h>
#include <stem/cas/transform/laplace.h>
#include <stem/cas/transform/ztrans.h>
#include <numkit/value/object.hpp>
#include <numkit/value/struct_ops.hpp>
#include <keel/array.h>

namespace numkit::cas {

namespace {

[[nodiscard]] bool isPureVarArg(detail::Ctx &c, const Value &v) noexcept
{
    if (detail::isSymValue(v)) {
        const keel::usize n = objects::count(v);
        if (n == 0u)
            return false;
        bool ok = true;
        detail::eachIdx(n, [&](keel::usize i) {
            if (!ok)
                return;
            const ObjectState *st = objects::stateAt(v, i);
            if (!st || !st->native) {
                ok = false;
                return;
            }
            const detail::Expr e = static_cast<const detail::SymPayload *>(st->native.get())->expr;
            if (c.kind(e) != detail::NodeKind::Symbol ||
                stem::cas::toolbox::is_reserved_constant_symbol(c.symbol_name(e)))
                ok = false;
        });
        return ok;
    }
    if (v.isText()) {
        const keel::String s = stem::cas::toolbox::trim_ascii(v.toString());
        return stem::cas::toolbox::is_valid_identifier(s.as_ref()) &&
               !stem::cas::toolbox::is_reserved_constant_symbol(s.as_ref());
    }
    return false;
}

[[nodiscard]] bool isSolveOptionName(const Value &v, keel::StringRef &outName) noexcept
{
    if (!v.isText())
        return false;
    const keel::StringRef sr = v.asStringRef();
    if (sr.equals_ignore_ascii_case("Real") ||
        sr.equals_ignore_ascii_case("ReturnConditions") ||
        sr.equals_ignore_ascii_case("IgnoreAnalyticConstraints") ||
        sr.equals_ignore_ascii_case("IgnoreProperties") ||
        sr.equals_ignore_ascii_case("PrincipalValue") ||
        sr.equals_ignore_ascii_case("MaxDegree")) {
        outName = sr;
        return true;
    }
    return false;
}

void stripTrailingSolveOpts(keel::ArrayRef<Value> args, keel::usize &argEnd, bool &realOnly)
{
    if (argEnd < 3u)
        return;
    keel::StringRef optName;
    if (isSolveOptionName(args[argEnd - 2u], optName)) {
        if (optName.equals_ignore_ascii_case("Real")) {
            const Value &ov = args[argEnd - 1u];
            realOnly = ov.isLogical() ? ov.toBool() : (ov.isScalar() && ov.toScalar() != 0.0);
        }
        argEnd -= 2u;
        stripTrailingSolveOpts(args, argEnd, realOnly);
        return;
    }
    const Value &kCand = args[argEnd - 2u];
    const Value &vCand = args[argEnd - 1u];
    if (kCand.isText()) {
        const keel::StringRef ks = kCand.asStringRef();
        const bool valLooksLikeOpt = vCand.isLogical() || (vCand.isNumeric() && vCand.isScalar());
        const bool keyDoubleUnder = (ks.size() >= 2u && ks[0u] == '_' && ks[1u] == '_');
        if (valLooksLikeOpt || keyDoubleUnder)
            detail::casFail("nk:solve:unknownOption", keel::format("solve: unknown option '{}'", ks));
    }
}

[[nodiscard]] keel::usize findSolveVarStart(detail::Ctx &c, keel::ArrayRef<Value> args, keel::usize varStart) noexcept
{
    if (varStart <= 1u || !isPureVarArg(c, args[varStart - 1u]))
        return varStart;
    return findSolveVarStart(c, args, varStart - 1u);
}

void emitDsolveResult(const keel::Arc<detail::Ctx> &ctxPtr,
                      const stem::cas::toolbox::DsolveDriverResult &drv,
                      keel::MutArrayRef<Value> outs,
                      keel::Allocator *mr)
{
    if (outs.empty())
        return;
    if (!drv.is_struct) {
        outs[0] = detail::fromSymExpr(ctxPtr, drv.scalar_sol, mr);
        return;
    }
    if (outs.size() >= 2u) {
        keel::Array<keel::usize> order(drv.field_names.size());
        keel::iota(order.as_mut_ref(), keel::usize{0});
        keel::sort(order.begin(), order.end(), [&](keel::usize a, keel::usize b) {
            return drv.field_names[a].as_ref() < drv.field_names[b].as_ref();
        });
        const keel::usize nCopy = keel::min(outs.size(), order.size());
        detail::eachIdx(nCopy, [&](keel::usize i) {
            outs[i] = detail::fromSymExpr(ctxPtr, drv.field_vals[order[i]], mr);
        });
        return;
    }
    Value s = structs::create(mr);
    detail::eachIdx(drv.field_names.size(), [&](keel::usize i) {
        structs::fieldMut(s, drv.field_names[i].as_ref()) = detail::fromSymExpr(ctxPtr, drv.field_vals[i], mr);
    });
    outs[0] = keel::move(s);
}

} // namespace

void solve(const Value &eq1, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    const keel::Array<Value> all = detail::packArgs1(eq1, opts);
    argcheck::checkNargin(all.size(), 1u, 64u, "solve");
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;

    bool realOnly = false;
    keel::usize argEnd = all.size();
    stripTrailingSolveOpts(all.as_ref(), argEnd, realOnly);
    const keel::usize varStart = (argEnd >= 2u) ? findSolveVarStart(c, all.as_ref(), argEnd) : argEnd;

    keel::Array<detail::Expr> eqs;
    keel::Array<detail::Expr> stripped;
    detail::eachIdx(varStart, [&](keel::usize i) {
        const keel::Array<detail::Expr> part = detail::toSymVector(all[i], c, "solve");
        stem::cas::toolbox::strip_eq_list(c, part.as_ref(), stripped);
        keel::for_each(stripped.as_ref(), [&](detail::Expr e) { eqs.push_back(e); });
    });

    keel::Array<detail::Expr> vars;
    if (varStart < argEnd) {
        detail::eachIdx(argEnd - varStart, [&](keel::usize offset) {
            const keel::Array<detail::Expr> part = detail::toSymVector(all[varStart + offset], c, "solve");
            keel::for_each(part.as_ref(), [&](detail::Expr v) { vars.push_back(v); });
        });
    } else if (eqs.size() == 1u) {
        vars.push_back(detail::defaultSymVar(c, eq1));
    } else {
        keel::Array<keel::String> symNames;
        keel::for_each(eqs.as_ref(), [&](detail::Expr eq) {
            stem::cas::toolbox::collect_symbols_rec(c, eq, symNames);
        });
        keel::for_each(symNames.as_ref(), [&](const keel::String &nm) {
            vars.push_back(c.symbol(nm.as_ref()));
        });
    }

    if (eqs.size() == 1u && vars.size() == 1u) {
        keel::Array<detail::Expr> roots = stem::cas::solve_symbolic(c, eqs[0], vars[0]);
        if (realOnly) {
            keel::Array<detail::Expr> filtered;
            stem::cas::toolbox::filter_real_roots(c, roots.as_ref(), filtered);
            roots = keel::move(filtered);
        }
        outs[0] = detail::fromSymVector(ctxPtr, roots.as_ref(), /*column=*/true, mr);
        return;
    }

    keel::Array<keel::Array<detail::Expr>> tuples = stem::cas::solve_system(c, eqs, vars);
    if (realOnly) {
        keel::Array<keel::Array<detail::Expr>> filtered;
        stem::cas::toolbox::filter_real_tuples(c, tuples.as_ref(), filtered);
        tuples = keel::move(filtered);
    }

    const keel::usize k = vars.size();
    if (k > 1u && outs.size() >= k) {
        detail::eachIdx(k, [&](keel::usize j) {
            keel::Array<detail::Expr> colVec;
            stem::cas::toolbox::extract_tuple_column(tuples.as_ref(), j, colVec);
            outs[j] = detail::fromSymVector(ctxPtr, colVec.as_ref(), /*column=*/true, mr);
        });
        return;
    }

    Value s = structs::create(mr);
    detail::eachIdx(k, [&](keel::usize j) {
        keel::Array<detail::Expr> colVec;
        stem::cas::toolbox::extract_tuple_column(tuples.as_ref(), j, colVec);
        const keel::String vname = (c.kind(vars[j]) == detail::NodeKind::Symbol)
                                       ? keel::String::from(c.symbol_name(vars[j]))
                                       : keel::format("x{}", j + 1u);
        structs::fieldMut(s, vname.as_ref()) = detail::fromSymVector(ctxPtr, colVec.as_ref(), /*column=*/true, mr);
    });
    outs[0] = keel::move(s);
}

Value solve(const Value &eq1, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    Value out;
    solve(eq1, opts, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value groebner(const Value &polysVal, const Value &varsVal, const Value &orderVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> polys = detail::toSymVector(polysVal, c, "groebner");
    keel::Array<detail::Expr> vars;
    if (!varsVal.isUnset()) {
        vars = detail::toSymVector(varsVal, c, "groebner");
    } else {
        keel::Array<keel::String> symNames;
        keel::for_each(polys.as_ref(), [&](detail::Expr p) {
            stem::cas::toolbox::collect_symbols_rec(c, p, symNames);
        });
        keel::for_each(symNames.as_ref(), [&](const keel::String &nm) {
            vars.push_back(c.symbol(nm.as_ref()));
        });
    }
    stem::cas::MonomialOrder ord = stem::cas::MonomialOrder::Lex;
    if (!orderVal.isUnset() && orderVal.isText()) {
        const keel::String oStr = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(orderVal.toString()));
        if (oStr.as_ref() == "grevlex" || oStr.as_ref() == "grlex")
            ord = stem::cas::MonomialOrder::GrevLex;
        else if (oStr.as_ref() != "lex")
            detail::casFail("nk:groebner:invalidOrder",
                            "groebner: monomial order must be 'lex' or 'grevlex'");
    }
    const stem::cas::GroebnerResult res = stem::cas::groebner_basis(c, polys, vars, ord);
    if (!res.is_proved())
        detail::casFail("nk:groebner:failed",
                        keel::format("groebner: failed to compute Groebner basis ({})", res.reason));
    return detail::fromSymVector(ctxPtr, res.basis.as_ref(), /*column=*/false, mr);
}

Value polyreduce(const Value &fVal, const Value &basisVal, const Value &varsVal, const Value &orderVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr f = detail::toSymExpr(fVal, c, "polyreduce");
    const keel::Array<detail::Expr> G = detail::toSymVector(basisVal, c, "polyreduce");
    keel::Array<detail::Expr> vars;
    if (!varsVal.isUnset()) {
        vars = detail::toSymVector(varsVal, c, "polyreduce");
    } else {
        keel::Array<keel::String> symNames;
        stem::cas::toolbox::collect_symbols_rec(c, f, symNames);
        keel::for_each(G.as_ref(), [&](detail::Expr g) {
            stem::cas::toolbox::collect_symbols_rec(c, g, symNames);
        });
        keel::for_each(symNames.as_ref(), [&](const keel::String &nm) {
            vars.push_back(c.symbol(nm.as_ref()));
        });
    }
    stem::cas::MonomialOrder ord = stem::cas::MonomialOrder::Lex;
    if (!orderVal.isUnset() && orderVal.isText()) {
        const keel::String oStr = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(orderVal.toString()));
        if (oStr.as_ref() == "grevlex" || oStr.as_ref() == "grlex")
            ord = stem::cas::MonomialOrder::GrevLex;
    }
    const auto out = stem::cas::poly_reduce_multi(c, f, G, vars, ord);
    if (!out.is_ok())
        detail::casFail("nk:polyreduce:failed", "polyreduce: inputs must be polynomials in the specified variables");
    return detail::fromSymExpr(ctxPtr, *out, mr);
}

void dsolve(const Value &eq1, keel::ArrayRef<Value> opts, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    const keel::Array<Value> all = detail::packArgs1(eq1, opts);
    argcheck::checkNargin(all.size(), 1u, 16u, "dsolve");
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;

    // 0a. Classic string-equation API
    if (eq1.isText()) {
        keel::Array<keel::String> rawStrs;
        keel::Array<keel::StringRef> strRefs;
        bool allText = true;
        detail::eachIdx(all.size(), [&](keel::usize i) {
            if (!all[i].isText())
                allText = false;
        });
        if (allText) {
            rawStrs.reserve(all.size());
            strRefs.reserve(all.size());
            detail::eachIdx(all.size(), [&](keel::usize i) {
                rawStrs.push_back(all[i].toString());
                strRefs.push_back(rawStrs.back().as_ref());
            });
            const stem::cas::toolbox::DsolveDriverResult drv = stem::cas::toolbox::solve_string_dsolve(c, strRefs.as_ref());
            if (drv.handled) {
                if (!drv.ok)
                    detail::casFailStatus("dsolve", drv.err);
                emitDsolveResult(ctxPtr, drv, outs, mr);
                return;
            }
        }
    }

    // 0b. Symbolic-equation API
    if (detail::isSymValue(eq1)) {
        bool allSym = true;
        detail::eachIdx(all.size(), [&](keel::usize i) {
            if (!detail::isSymValue(all[i]))
                allSym = false;
        });
        if (allSym) {
            keel::Array<detail::Expr> items;
            detail::eachIdx(all.size(), [&](keel::usize i) {
                const keel::Array<detail::Expr> part = detail::toSymVector(all[i], c, "dsolve");
                keel::for_each(part.as_ref(), [&](detail::Expr e) { items.push_back(e); });
            });
            const stem::cas::toolbox::DsolveDriverResult drv = stem::cas::toolbox::solve_symeq_dsolve(c, items.as_ref());
            if (drv.handled) {
                if (!drv.ok)
                    detail::casFailStatus("dsolve", drv.err);
                emitDsolveResult(ctxPtr, drv, outs, mr);
                return;
            }
        }
    }

    // 1. First-order linear ODE system
    if (all[0].dims().rows() > 1u && all[0].dims().cols() > 1u) {
        const detail::SymMatrix A = detail::toSymMatrix(all[0], c, "dsolve");
        if (all.size() == 2u) {
            const stem::cas::OdeSystemResult res = stem::cas::dsolve_system1_linear(c, A, detail::toSymExpr(all[1], c, "dsolve"));
            if (!res.is_proved())
                detail::casFail("nk:dsolve:failed", keel::format("dsolve: linear system solve failed ({})", res.reason));
            outs[0] = detail::fromSymVector(ctxPtr, res.y.as_ref(), /*column=*/true, mr);
            return;
        }
        if (all.size() == 3u) {
            const stem::cas::OdeSystemResult res = stem::cas::dsolve_system1_linear(
                c, A, detail::toSymVector(all[1], c, "dsolve"), detail::toSymExpr(all[2], c, "dsolve"));
            if (!res.is_proved())
                detail::casFail("nk:dsolve:failed", keel::format("dsolve: linear system solve failed ({})", res.reason));
            outs[0] = detail::fromSymVector(ctxPtr, res.y.as_ref(), /*column=*/true, mr);
            return;
        }
        if (all.size() == 4u) {
            const stem::cas::OdeSystemResult res = stem::cas::dsolve_system1_linear_ivp(
                c, A, detail::toSymExpr(all[1], c, "dsolve"), detail::toSymExpr(all[2], c, "dsolve"),
                detail::toSymVector(all[3], c, "dsolve"));
            if (!res.is_proved())
                detail::casFail("nk:dsolve:failed", keel::format("dsolve: linear system IVP failed ({})", res.reason));
            outs[0] = detail::fromSymVector(ctxPtr, res.y.as_ref(), /*column=*/true, mr);
            return;
        }
        if (all.size() == 5u) {
            const stem::cas::OdeSystemResult res = stem::cas::dsolve_system1_linear_ivp(
                c, A, detail::toSymVector(all[1], c, "dsolve"), detail::toSymExpr(all[2], c, "dsolve"),
                detail::toSymExpr(all[3], c, "dsolve"), detail::toSymVector(all[4], c, "dsolve"));
            if (!res.is_proved())
                detail::casFail("nk:dsolve:failed", keel::format("dsolve: linear system IVP failed ({})", res.reason));
            outs[0] = detail::fromSymVector(ctxPtr, res.y.as_ref(), /*column=*/true, mr);
            return;
        }
    }

    // 2. N-th order constant-coefficient linear ODE
    if ((detail::isSymValue(all[0]) || all[0].isNumeric()) && all[0].numel() > 1u && all.size() >= 3u) {
        const keel::Array<detail::Expr> cf = detail::toSymVector(all[0], c, "dsolve");
        const detail::Expr f = detail::toSymExpr(all[1], c, "dsolve");
        const detail::Expr x = detail::toSymExpr(all[2], c, "dsolve");
        stem::cas::OdeResult res = (all.size() >= 5u)
            ? stem::cas::dsolve_n_linear_ivp(c, cf, f, x, detail::toSymExpr(all[3], c, "dsolve"), detail::toSymVector(all[4], c, "dsolve"))
            : stem::cas::dsolve_n_linear(c, cf, f, x);
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: N-th order ODE solve failed ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }

    // 3. Explicit 1st/2nd-order positional forms
    if (all.size() <= 3u) {
        const detail::Expr rExpr = detail::toSymExpr(all[0], c, "dsolve");
        const detail::Expr x = (all.size() >= 2u) ? detail::toSymExpr(all[1], c, "dsolve") : c.symbol("x");
        const detail::Expr y = (all.size() >= 3u) ? detail::toSymExpr(all[2], c, "dsolve") : c.symbol("y");
        const stem::cas::OdeResult res = stem::cas::dsolve1(c, rExpr, x, y);
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: could not solve 1st-order ODE ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }
    if (all.size() == 5u && !all[3].isChar()) {
        const detail::Expr a2 = detail::toSymExpr(all[2], c, "dsolve");
        const detail::Expr a3 = detail::toSymExpr(all[3], c, "dsolve");
        const detail::Expr a4 = detail::toSymExpr(all[4], c, "dsolve");
        if (c.kind(a2) == detail::NodeKind::Symbol && c.symbol_name(a2) == "y" &&
            !(c.kind(a4) == detail::NodeKind::Symbol && c.symbol_name(a4) == "x")) {
            const stem::cas::OdeResult res = stem::cas::dsolve1_ivp(
                c, detail::toSymExpr(all[0], c, "dsolve"), detail::toSymExpr(all[1], c, "dsolve"), a2, a3, a4);
            if (res.is_proved()) {
                outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
                return;
            }
        }
        const detail::Expr a = detail::toSymExpr(all[0], c, "dsolve");
        const detail::Expr b = detail::toSymExpr(all[1], c, "dsolve");
        stem::cas::OdeResult res = stem::cas::dsolve2_linear(c, a, b, a2, a3, a4);
        if (!res.is_proved()) res = stem::cas::dsolve2_euler_cauchy(c, a, b, a2, a3, a4);
        if (!res.is_proved()) res = stem::cas::dsolve2_special(c, a, b, a2, a3, a4);
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: could not solve 2nd-order ODE ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }
    if (all.size() == 4u) {
        const stem::cas::OdeResult res = stem::cas::dsolve2_nonlinear(
            c, detail::toSymExpr(all[0], c, "dsolve"), detail::toSymExpr(all[1], c, "dsolve"),
            detail::toSymExpr(all[2], c, "dsolve"), detail::toSymExpr(all[3], c, "dsolve"));
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: could not solve 2nd-order nonlinear ODE ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }
    if (all.size() == 7u) {
        const stem::cas::OdeResult res = stem::cas::dsolve2_nonlinear_ivp(
            c, detail::toSymExpr(all[0], c, "dsolve"), detail::toSymExpr(all[1], c, "dsolve"),
            detail::toSymExpr(all[2], c, "dsolve"), detail::toSymExpr(all[3], c, "dsolve"),
            detail::toSymExpr(all[4], c, "dsolve"), detail::toSymExpr(all[5], c, "dsolve"),
            detail::toSymExpr(all[6], c, "dsolve"));
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: 2nd-order nonlinear IVP failed ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }
    if (all.size() == 8u) {
        const detail::Expr a = detail::toSymExpr(all[0], c, "dsolve");
        const detail::Expr b = detail::toSymExpr(all[1], c, "dsolve");
        const detail::Expr d = detail::toSymExpr(all[2], c, "dsolve");
        const detail::Expr f = detail::toSymExpr(all[3], c, "dsolve");
        const detail::Expr x = detail::toSymExpr(all[4], c, "dsolve");
        const detail::Expr x0 = detail::toSymExpr(all[5], c, "dsolve");
        const detail::Expr y0 = detail::toSymExpr(all[6], c, "dsolve");
        const detail::Expr dy0 = detail::toSymExpr(all[7], c, "dsolve");
        stem::cas::OdeResult res = stem::cas::dsolve2_linear_ivp(c, a, b, d, f, x, x0, y0, dy0);
        if (!res.is_proved()) res = stem::cas::dsolve2_euler_cauchy_ivp(c, a, b, d, f, x, x0, y0, dy0);
        if (!res.is_proved()) res = stem::cas::dsolve2_special_ivp(c, a, b, d, f, x, x0, y0, dy0);
        if (!res.is_proved())
            detail::casFail("nk:dsolve:failed", keel::format("dsolve: 2nd-order IVP failed ({})", res.reason));
        outs[0] = detail::fromSymExpr(ctxPtr, res.y, mr);
        return;
    }
    detail::casFail("nk:dsolve:invalidArgs", "dsolve: unsupported argument count");
}

Value dsolve(const Value &eq1, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    Value out;
    dsolve(eq1, opts, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value pdsolve(const Value &pde, const Value &u, const Value &x, const Value &t, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    argcheck::checkNargin(4u + opts.size(), 4u, 8u, "pdsolve");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;

    if (pde.isText()) {
        const keel::String kind = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(pde.toString()));
        if (kind.as_ref() == "wave") {
            const detail::Expr phi = (!opts.empty()) ? detail::toSymExpr(opts[0], c, "pdsolve") : detail::Expr{};
            const detail::Expr psi = (opts.size() >= 2u) ? detail::toSymExpr(opts[1], c, "pdsolve") : detail::Expr{};
            const detail::Expr forcing = (opts.size() >= 3u) ? detail::toSymExpr(opts[2], c, "pdsolve") : detail::Expr{};
            const stem::cas::PdeResult res = stem::cas::pdsolve_wave_dalembert(
                c, detail::toSymExpr(u, c, "pdsolve"), detail::toSymExpr(x, c, "pdsolve"),
                detail::toSymExpr(t, c, "pdsolve"), phi, psi, forcing);
            if (!res.is_proved())
                detail::casFail("nk:pdsolve:failed", keel::format("pdsolve: wave PDE solve failed ({})", res.reason));
            return detail::fromSymExpr(ctxPtr, res.u, mr);
        }
        if (kind.as_ref() == "heat") {
            if (opts.size() < 2u)
                detail::casFail("nk:pdsolve:tooFewArgs", "pdsolve('heat', alpha, L, initU, x, t): expected at least 6 arguments");
            stem::cas::PdeBoundaryKind bc = stem::cas::PdeBoundaryKind::Dirichlet;
            if (opts.size() >= 3u && opts[2].isText()) {
                const keel::String bStr = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(opts[2].toString()));
                if (bStr.as_ref() == "neumann")
                    bc = stem::cas::PdeBoundaryKind::Neumann;
            }
            const keel::i32 maxModes = (opts.size() >= 4u) ? keel::as<keel::i32>(opts[3].toScalar()) : 5;
            const stem::cas::PdeResult res = stem::cas::pdsolve_heat_1d(
                c, detail::toSymExpr(u, c, "pdsolve"), detail::toSymExpr(x, c, "pdsolve"),
                detail::toSymExpr(t, c, "pdsolve"), detail::toSymExpr(opts[0], c, "pdsolve"),
                detail::toSymExpr(opts[1], c, "pdsolve"), bc, maxModes);
            if (!res.is_proved())
                detail::casFail("nk:pdsolve:failed", keel::format("pdsolve: heat PDE solve failed ({})", res.reason));
            return detail::fromSymExpr(ctxPtr, res.u, mr);
        }
    }

    if (opts.size() >= 2u) {
        const stem::cas::PdeResult res = stem::cas::pdsolve1_quasilinear(
            c, detail::toSymExpr(pde, c, "pdsolve"), detail::toSymExpr(u, c, "pdsolve"),
            detail::toSymExpr(x, c, "pdsolve"), detail::toSymExpr(t, c, "pdsolve"),
            detail::toSymExpr(opts[0], c, "pdsolve"), detail::toSymExpr(opts[1], c, "pdsolve"));
        if (!res.is_proved())
            detail::casFail("nk:pdsolve:failed", keel::format("pdsolve: 1st-order PDE solve failed ({})", res.reason));
        return detail::fromSymExpr(ctxPtr, res.u, mr);
    }
    detail::casFail("nk:pdsolve:invalidArgs", "pdsolve: unsupported PDE signature");
}

Value laplace(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr t = a.isUnset() ? detail::defaultSymVar(c, fVal, "t") : detail::toSymExpr(a, c, "laplace");
    const detail::Expr s = b.isUnset() ? c.symbol("s") : detail::toSymExpr(b, c, "laplace");
    return detail::mapSymUnary(fVal, c, [&](detail::Expr f) {
        const stem::cas::LaplaceResult res = stem::cas::laplace(c, f, t, s);
        if (res.is_proved())
            return res.expr;
        if (stem::cas::toolbox::contains_abstract_func_rec(c, f))
            return stem::cas::toolbox::laplace_with_abstract_fallback(c, f, t, s);
        detail::casFail("nk:laplace:unevaluated", keel::format("laplace: could not compute Laplace transform ({})", res.reason));
    }, mr, "laplace");
}

Value ilaplace(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr s = a.isUnset() ? detail::defaultSymVar(c, fVal, "s") : detail::toSymExpr(a, c, "ilaplace");
    const detail::Expr t = b.isUnset() ? c.symbol("t") : detail::toSymExpr(b, c, "ilaplace");
    return detail::mapSymUnary(fVal, c, [&](detail::Expr F) {
        const stem::cas::LaplaceResult res = stem::cas::ilaplace(c, F, s, t);
        if (res.is_proved())
            return res.expr;
        if (stem::cas::toolbox::contains_abstract_func_rec(c, F))
            return c.func("ilaplace", {F, s, t});
        detail::casFail("nk:ilaplace:unevaluated", keel::format("ilaplace: could not compute inverse Laplace transform ({})", res.reason));
    }, mr, "ilaplace");
}

Value fourier(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr t = a.isUnset() ? detail::defaultSymVar(c, fVal, "t") : detail::toSymExpr(a, c, "fourier");
    const detail::Expr w = b.isUnset() ? c.symbol("w") : detail::toSymExpr(b, c, "fourier");
    return detail::mapSymUnary(fVal, c, [&](detail::Expr f) {
        const stem::cas::FourierResult res = stem::cas::fourier(c, f, t, w);
        if (res.is_proved())
            return res.expr;
        detail::Expr distOut;
        if (stem::cas::toolbox::fourier_abs_distributional(c, f, t, w, distOut))
            return distOut;
        detail::casFail("nk:fourier:unevaluated", keel::format("fourier: could not compute Fourier transform ({})", res.reason));
    }, mr, "fourier");
}

Value ifourier(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr w = a.isUnset() ? detail::defaultSymVar(c, fVal, "w") : detail::toSymExpr(a, c, "ifourier");
    const detail::Expr t = !b.isUnset()
                               ? detail::toSymExpr(b, c, "ifourier")
                               : ((c.kind(w) == detail::NodeKind::Symbol && c.symbol_name(w) == "x") ? c.symbol("t") : c.symbol("x"));
    return detail::mapSymUnary(fVal, c, [&](detail::Expr F) {
        const stem::cas::FourierResult res = stem::cas::ifourier(c, F, w, t);
        if (res.is_proved())
            return res.expr;
        detail::Expr distOut;
        if (stem::cas::toolbox::ifourier_inv_w2_distributional(c, F, w, t, distOut))
            return distOut;
        detail::casFail("nk:ifourier:unevaluated", keel::format("ifourier: could not compute inverse Fourier transform ({})", res.reason));
    }, mr, "ifourier");
}

Value ztrans(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr n = a.isUnset() ? detail::defaultSymVar(c, fVal, "n") : detail::toSymExpr(a, c, "ztrans");
    const detail::Expr z = b.isUnset() ? c.symbol("z") : detail::toSymExpr(b, c, "ztrans");
    return detail::mapSymUnary(fVal, c, [&](detail::Expr f) {
        const stem::cas::ZTransResult res = stem::cas::ztrans(c, f, n, z);
        if (!res.is_proved())
            detail::casFail("nk:ztrans:unevaluated", keel::format("ztrans: could not compute Z-transform ({})", res.reason));
        return res.expr;
    }, mr, "ztrans");
}

Value iztrans(const Value &fVal, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr z = a.isUnset() ? detail::defaultSymVar(c, fVal, "z") : detail::toSymExpr(a, c, "iztrans");
    const detail::Expr n = b.isUnset() ? c.symbol("n") : detail::toSymExpr(b, c, "iztrans");
    return detail::mapSymUnary(fVal, c, [&](detail::Expr F) {
        const stem::cas::ZTransResult res = stem::cas::iztrans(c, F, z, n);
        if (!res.is_proved())
            detail::casFail("nk:iztrans:unevaluated", keel::format("iztrans: could not compute inverse Z-transform ({})", res.reason));
        return res.expr;
    }, mr, "iztrans");
}

Value rsolve(const Value &eqVal, const Value &yVal, const Value &nVal, const Value &icsVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> cf = detail::toSymVector(eqVal, c, "rsolve");
    const detail::Expr forcing = detail::toSymExpr(yVal, c, "rsolve");
    const detail::Expr n = nVal.isUnset() ? c.symbol("n") : detail::toSymExpr(nVal, c, "rsolve");
    const stem::cas::RsolveResult res = icsVal.isUnset()
        ? stem::cas::rsolve(c, cf, forcing, n)
        : stem::cas::rsolve_ivp(c, cf, forcing, n, detail::toSymVector(icsVal, c, "rsolve"));
    if (!res.is_proved())
        detail::casFail("nk:rsolve:failed", keel::format("rsolve: could not solve recurrence ({})", res.reason));
    return detail::fromSymExpr(ctxPtr, res.y, mr);
}

} // namespace numkit::cas
