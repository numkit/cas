// src/sym_create_assume.cpp — Symbolic construction, declarations, assumptions, precision, and formatting APIs.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <numkit/sys/plugin.hpp>
#include <stem/cas/core/simplify.h>
#include <stem/cas/toolbox/algebra_calc.h>
#include <stem/cas/toolbox/syms_decl.h>
#include <numkit/value/object.hpp>
#include <numkit/value/cell_ops.hpp>
#include <numkit/value/coercions.hpp>

namespace numkit::cas {

namespace {
thread_local keel::i32 gCasDigits = 32;
} // namespace

namespace detail {

Value symAssumeCondition(const Value &condVal, keel::Allocator *)
{
    auto ctxPtr = defaultCtx();
    stem::cas::toolbox::assume_matrix_conditions(*ctxPtr, toSymMatrix(condVal, *ctxPtr, "assume"));
    return condVal;
}

void extractSymsVarDeclNames(keel::ArrayRef<keel::StringRef> args, keel::Array<keel::String> &out)
{
    stem::cas::toolbox::extract_syms_vardecl_names(args, out);
}

} // namespace detail

Value sym(const Value &x, const Value &flag, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    if (x.isUnset())
        return detail::fromSymExpr(ctxPtr, c.zero(), mr);

    if (!flag.isUnset()) {
        if (flag.isText()) {
            const keel::String rawFlag = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(flag.toString()));
            if (x.isNumeric() || x.isLogical()) {
                const keel::StringRef fl = rawFlag.as_ref();
                if (fl != "r" && fl != "d" && fl != "f" && fl != "e") {
                    detail::casFail("nk:sym:invalidFlag",
                                    keel::format("sym: unknown conversion flag '{}'", rawFlag));
                }
                const char mode = fl[0];
                if (x.isScalar()) {
                    detail::Expr res;
                    stem::cas::toolbox::ToolboxStatus st;
                    if (x.isComplex()) {
                        const keel::c64 z = x.toComplexScalar();
                        detail::Expr re, im;
                        if (!stem::cas::toolbox::double_to_sym_expr_mode(c, z.re, mode, gCasDigits, re, st) ||
                            !stem::cas::toolbox::double_to_sym_expr_mode(c, z.im, mode, gCasDigits, im, st))
                            detail::casFailStatus("sym", st);
                        res = (z.im == 0.0) ? re : c.add({re, c.mul({im, c.symbol("I")})});
                    } else {
                        if (!stem::cas::toolbox::double_to_sym_expr_mode(c, x.toScalar(), mode, gCasDigits, res, st))
                            detail::casFailStatus("sym", st);
                    }
                    return detail::fromSymExpr(ctxPtr, res, mr);
                }
                const detail::SymMatrix baseMat = detail::toSymMatrix(x, c, "sym");
                detail::SymMatrix outMat(baseMat.rows(), baseMat.cols(), c.zero());
                keel::ArenaTemp scratch = keel::get_scratch(mr);
                if (x.isComplex()) {
                    const auto cv = coerce::viewComplex(x, scratch);
                    detail::eachGridColMajor(baseMat.rows(), baseMat.cols(), [&](keel::usize r, keel::usize col, keel::usize lin) {
                        detail::Expr re, im;
                        stem::cas::toolbox::ToolboxStatus st;
                        if (!stem::cas::toolbox::double_to_sym_expr_mode(c, cv[lin].re, mode, gCasDigits, re, st) ||
                            !stem::cas::toolbox::double_to_sym_expr_mode(c, cv[lin].im, mode, gCasDigits, im, st))
                            detail::casFailStatus("sym", st);
                        outMat(r, col) = (cv[lin].im == 0.0) ? re : c.add({re, c.mul({im, c.symbol("I")})});
                    });
                } else {
                    const auto dv = coerce::viewDouble(x, scratch);
                    detail::eachGridColMajor(baseMat.rows(), baseMat.cols(), [&](keel::usize r, keel::usize col, keel::usize lin) {
                        detail::Expr elem;
                        stem::cas::toolbox::ToolboxStatus st;
                        if (!stem::cas::toolbox::double_to_sym_expr_mode(c, dv[lin], mode, gCasDigits, elem, st))
                            detail::casFailStatus("sym", st);
                        outMat(r, col) = elem;
                    });
                }
                return detail::fromSymMatrix(ctxPtr, outMat, mr);
            }
            stem::cas::AssumeDomain dom = stem::cas::AssumeDomain::Any;
            bool isClr = false;
            if (!stem::cas::toolbox::parse_assume_domain(rawFlag, dom, isClr)) {
                detail::casFail("nk:sym:invalidAssumption",
                                keel::format("sym: unknown assumption '{}'", rawFlag));
            }
            Value out = sym(x, Value(), mr);
            keel::Array<keel::String> symsFound;
            detail::collectSymbolsFromValue(out, c, symsFound);
            stem::cas::toolbox::apply_assume_domain(c, symsFound.as_ref(), dom);
            return out;
        }
        if (x.isText() && flag.isNumeric()) {
            const keel::String base = stem::cas::toolbox::trim_ascii(x.toString());
            if (!stem::cas::toolbox::is_valid_identifier(base)) {
                detail::casFail("nk:sym:invalidPrefix",
                                keel::format("sym: matrix symbol prefix '{}' must be a valid identifier", base));
            }
            keel::usize rows = 1u, cols = 1u;
            if (flag.numel() == 1u) {
                const keel::i32 n = keel::as<keel::i32>(flag.toScalar());
                if (n < 0)
                    detail::casFail("nk:sym:negativeSize", "sym: dimensions must be non-negative");
                rows = keel::as<keel::usize>(n);
                cols = keel::as<keel::usize>(n);
            } else if (flag.numel() == 2u) {
                keel::ArenaTemp scratch = keel::get_scratch(mr);
                const auto dv = coerce::viewDouble(flag, scratch);
                const keel::i32 r = keel::as<keel::i32>(dv[0]);
                const keel::i32 col = keel::as<keel::i32>(dv[1]);
                if (r < 0 || col < 0)
                    detail::casFail("nk:sym:negativeSize", "sym: dimensions must be non-negative");
                rows = keel::as<keel::usize>(r);
                cols = keel::as<keel::usize>(col);
            } else {
                detail::casFail("nk:sym:invalidSizeVec", "sym: dimension vector must have 1 or 2 elements");
            }
            return detail::fromSymMatrix(ctxPtr, stem::cas::toolbox::create_prefix_symbol_matrix(c, base, rows, cols), mr);
        }
        detail::casFail("nk:sym:invalidSecondArg",
                        "sym: second argument must be an assumption string or dimension vector");
    }

    if (detail::isSymValue(x))
        return x;
    if (x.isText()) {
        const keel::String s = stem::cas::toolbox::trim_ascii(x.toString());
        if (s.size() >= 2u && s[0u] == '[' && s[s.size() - 1u] == ']')
            return detail::fromSymMatrix(ctxPtr, detail::toSymMatrix(x, c, "sym"), mr);
        return detail::fromSymExpr(ctxPtr, detail::parseExprFlexible(c, s, "sym"), mr);
    }
    if (x.isNumeric() || x.isLogical()) {
        if (x.isScalar()) {
            const detail::Expr e = x.isComplex() ? detail::complexToSymExpr(c, x.toComplexScalar(), "sym")
                                                 : detail::doubleToSymExpr(c, x.toScalar(), "sym");
            return detail::fromSymExpr(ctxPtr, e, mr);
        }
        return detail::fromSymMatrix(ctxPtr, detail::toSymMatrix(x, c, "sym"), mr);
    }
    if (x.isCell())
        return detail::fromSymMatrix(ctxPtr, detail::toSymMatrix(x, c, "sym"), mr);
    detail::casFail("nk:sym:unsupportedInput", "sym: unsupported input type");
}

Value symfun(const Value &formulaVal, const Value &var1, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    argcheck::checkNargin(2u + opts.size(), 2u, 64u, "symfun");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix bodyMat = detail::toSymMatrix(formulaVal, c, "symfun");
    keel::Array<detail::Expr> params;
    auto pushVars = [&](const Value &v) {
        keel::Array<detail::Expr> part = detail::toSymVector(v, c, "symfun");
        detail::eachIdx(part.size(), [&](keel::usize j) {
            if (c.kind(part[j]) != detail::NodeKind::Symbol) {
                detail::casFail("nk:symfun:invalidInput",
                                "symfun: input variables must be symbolic variables");
            }
            params.push_back(part[j]);
        });
    };
    pushVars(var1);
    detail::eachIdx(opts.size(), [&](keel::usize i) { pushVars(opts[i]); });
    if (params.empty())
        detail::casFail("nk:symfun:invalidInput", "symfun: at least one input variable is required");
    return detail::fromSymfunMatrix(ctxPtr, bodyMat, params.as_ref(), mr);
}

void syms(const Value &arg1, keel::ArrayRef<Value> opts, PluginContext *ctx, keel::Allocator *mr)
{
    const keel::Array<Value> all = detail::packArgs1(arg1, opts);
    argcheck::checkNargin(all.size(), 1u, 64u, "syms");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;

    keel::Array<keel::String> rawStrs;
    rawStrs.reserve(all.size());
    detail::eachIdx(all.size(), [&](keel::usize i) {
        if (!all[i].isText()) {
            detail::casFail("nk:syms:invalidVarName",
                            "syms: arguments must be variable names (strings)");
        }
        rawStrs.push_back(all[i].toString());
    });
    keel::Array<keel::StringRef> toks;
    toks.reserve(rawStrs.size());
    detail::eachIdx(rawStrs.size(), [&](keel::usize i) { toks.push_back(rawStrs[i].as_ref()); });

    bool clearedOut = false;
    keel::Array<stem::cas::toolbox::SymsBinding> bindings;
    stem::cas::toolbox::ToolboxStatus st;
    if (!stem::cas::toolbox::execute_syms_command(c, toks.as_ref(), clearedOut, bindings, st))
        detail::casFailStatus("syms", st);

    if (ctx) {
        detail::eachIdx(bindings.size(), [&](keel::usize i) {
            Value v = bindings[i].is_fun
                          ? detail::fromSymfunExpr(ctxPtr, bindings[i].expr, bindings[i].fun_params.as_ref(), mr)
                          : detail::fromSymExpr(ctxPtr, bindings[i].expr, mr);
            ctx->assignToCaller(0, bindings[i].name.as_ref(), keel::move(v));
        });
    }
}

Value formula(const Value &f, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    if (detail::isSymfunValue(f)) {
        const ObjectState *st = objects::stateConst(f);
        if (st && st->native) {
            const auto *sp = static_cast<const detail::SymPayload *>(st->native.get());
            if (sp->funIsMatrix)
                return detail::fromSymMatrix(ctxPtr, sp->funBodyMat, mr);
            return detail::fromSymExpr(ctxPtr, sp->expr, mr);
        }
    }
    return detail::fromSymMatrix(ctxPtr, detail::toSymMatrix(f, *ctxPtr, "formula"), mr);
}

Value argnames(const Value &f, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    if (detail::isSymfunValue(f)) {
        const ObjectState *st = objects::stateConst(f);
        if (st && st->native) {
            const auto *sp = static_cast<const detail::SymPayload *>(st->native.get());
            return detail::fromSymVector(ctxPtr, sp->funParams.as_ref(), /*column=*/false, mr);
        }
    }
    return detail::fromSymVector(ctxPtr, {}, /*column=*/false, mr);
}

Value lhs(const Value &eq, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr e = detail::toSymExpr(eq, c, "lhs");
    if (stem::cas::toolbox::is_sym_relational_expr(c, e))
        return detail::fromSymExpr(ctxPtr, c.child(e, 0u), mr);
    detail::casFail("nk:lhs:notEquation", "lhs: argument must be a symbolic equation or inequality");
}

Value rhs(const Value &eq, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr e = detail::toSymExpr(eq, c, "rhs");
    if (stem::cas::toolbox::is_sym_relational_expr(c, e))
        return detail::fromSymExpr(ctxPtr, c.child(e, 1u), mr);
    detail::casFail("nk:rhs:notEquation", "rhs: argument must be a symbolic equation or inequality");
}

Value isAlways(const Value &cond, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    stem::cas::toolbox::TriBool unknownPolicy = stem::cas::toolbox::TriBool::False;
    bool errorOnUnknown = false;
    static constexpr keel::StringRef kIsAlwaysOpts[] = {"unknown"};
    argcheck::forEachNvPair(opts, 0u, keel::ArrayRef<keel::StringRef>(kIsAlwaysOpts),
                            "isAlways", "numkit:isAlways:unknownOption",
                            [&](keel::usize, const Value &val) {
        if (!val.isText())
            detail::casFail("nk:isAlways:invalidUnknownOption",
                            "isAlways: 'Unknown' option must be 'false', 'true', or 'error'");
        const keel::String s = stem::cas::toolbox::to_lower_ascii(stem::cas::toolbox::trim_ascii(val.toString()));
        if (s.as_ref() == "false") {
            unknownPolicy = stem::cas::toolbox::TriBool::False;
            errorOnUnknown = false;
        } else if (s.as_ref() == "true") {
            unknownPolicy = stem::cas::toolbox::TriBool::True;
            errorOnUnknown = false;
        } else if (s.as_ref() == "error") {
            errorOnUnknown = true;
        } else {
            detail::casFail("nk:isAlways:invalidUnknownOption",
                            keel::format("isAlways: invalid 'Unknown' value '{}'", s));
        }
    });

    if (cond.isLogical())
        return cond;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    detail::SymMatrix m = detail::toSymMatrix(cond, c, "isAlways");
    Value out = Value::matrix(m.rows(), m.cols(), ValueType::LOGICAL, mr);
    stem::cas::toolbox::ToolboxStatus st;
    if (!stem::cas::toolbox::matrix_is_always_tri(
            c, m, unknownPolicy, errorOnUnknown,
            keel::MutArrayRef<keel::u8>(out.logicalSpanMut().data(), out.numel()), st)) {
        detail::casFailStatus("isAlways", st);
    }
    return out;
}

Value matlabFunction(const Value &f, keel::ArrayRef<Value> opts, PluginContext *ctx, keel::Allocator *mr)
{
    argcheck::checkNargin(1u + opts.size(), 1u, 16u, "matlabFunction");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    keel::Array<detail::SymMatrix> mats;
    mats.push_back(detail::toSymMatrix(f, c, "matlabFunction"));

    keel::usize nvStart = 0u;
    bool sawText = false;
    detail::eachIdx(opts.size(), [&](keel::usize i) {
        if (sawText)
            return;
        if (opts[i].isText()) {
            sawText = true;
            return;
        }
        mats.push_back(detail::toSymMatrix(opts[i], c, "matlabFunction"));
        nvStart = i + 1u;
    });

    bool hasVars = false;
    Value varsArg;
    static constexpr keel::StringRef kMatFunOpts[] = {"vars", "outputs", "optimize", "sparse"};
    argcheck::forEachNvPair(opts, nvStart, keel::ArrayRef<keel::StringRef>(kMatFunOpts),
                            "matlabFunction", "numkit:matlabFunction:unknownOption",
                            [&](keel::usize hit, const Value &val) {
                                if (hit == 0u) {
                                    hasVars = true;
                                    varsArg = val;
                                }
                            });

    keel::Array<keel::String> paramNames;
    keel::Array<detail::Expr> vecFrom;
    keel::Array<keel::String> vecTo;
    if (hasVars) {
        if (varsArg.isCell()) {
            detail::eachIdx(varsArg.numel(), [&](keel::usize i) {
                keel::Array<detail::Expr> ev = detail::toSymVector(cells::at(varsArg, i), c, "matlabFunction");
                if (ev.size() == 1u && c.kind(ev[0]) == detail::NodeKind::Symbol) {
                    paramNames.push_back(keel::String::from(c.symbol_name(ev[0])));
                } else {
                    const keel::String pname = keel::format("in{}", i + 1u);
                    paramNames.push_back(pname.clone());
                    detail::eachIdx(ev.size(), [&](keel::usize k) {
                        vecFrom.push_back(ev[k]);
                        vecTo.push_back(keel::format("{}({})", pname, k + 1u));
                    });
                }
            });
        } else {
            keel::Array<detail::Expr> ev = detail::toSymVector(varsArg, c, "matlabFunction");
            keel::for_each(ev.as_ref(), [&](detail::Expr v) {
                if (c.kind(v) == detail::NodeKind::Symbol)
                    paramNames.push_back(keel::String::from(c.symbol_name(v)));
            });
        }
    } else if (detail::isSymfunValue(f) && mats.size() == 1u) {
        const ObjectState *st = objects::stateConst(f);
        if (st && st->native) {
            const auto *sp = static_cast<const detail::SymPayload *>(st->native.get());
            keel::for_each(sp->funParams.as_ref(), [&](detail::Expr v) {
                if (c.kind(v) == detail::NodeKind::Symbol)
                    paramNames.push_back(keel::String::from(c.symbol_name(v)));
            });
        }
    } else {
        detail::eachIdx(mats.size(), [&](keel::usize mi) {
            const auto &m = mats[mi];
            detail::eachGridColMajor(m.rows(), m.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
                stem::cas::toolbox::collect_symbols_rec(c, m(r, col), paramNames);
            });
        });
    }

    const keel::String src = stem::cas::toolbox::format_vectorized_multi_function_source(
        c, mats.as_mut_ref(), paramNames.as_ref(), vecFrom.as_ref(), vecTo.as_ref());
    if (ctx) {
        if (const ExternalFunc *s2f = ctx->findExternal("str2func")) {
            Value sargs[1] = {Value::fromString(src.as_ref(), mr)};
            Value souts[1];
            CallContext cctx{ctx, nullptr};
            (*s2f)(keel::ArrayRef<Value>(sargs, 1u), 1u, keel::MutArrayRef<Value>(souts, 1u), cctx);
            return keel::move(souts[0]);
        }
    }
    return Value::fromString(src.as_ref(), mr);
}

Value assume(const Value &x, const Value &domain, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    if (domain.isUnset())
        return detail::symAssumeCondition(x, mr);
    if (!domain.isText()) {
        argcheck::detail::fail(
            "assume: input 2 (domain) must be a string or character vector.",
            "assume", "numkit:assume:invalidDomain");
    }
    if (!detail::isSymValue(x) && !x.isText())
        detail::casFail("nk:assume:invalidTarget", "assume: first argument must be a symbolic variable");

    const keel::String domStr = domain.toString();
    stem::cas::AssumeDomain dom = stem::cas::AssumeDomain::Any;
    bool isClr = false;
    if (!stem::cas::toolbox::parse_assume_domain(domStr, dom, isClr)) {
        detail::casFail("nk:assume:invalidDomain",
                        keel::format("assume: unknown assumption domain '{}' (expected 'real', 'positive', 'negative', 'nonnegative', 'integer', or 'clear')",
                                     domStr));
    }
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    keel::Array<keel::String> symsFound;
    detail::collectSymbolsFromValue(x, c, symsFound);
    if (symsFound.empty())
        detail::casFail("nk:assume:noSymbol", "assume: target does not contain any symbolic variable");
    stem::cas::toolbox::apply_assume_domain(c, symsFound.as_ref(), dom);
    return detail::fromSymExpr(ctxPtr, c.symbol(symsFound[0]), mr);
}

Value assumptions(const Value &x, keel::Allocator *mr)
{
    if (!detail::isSymValue(x) && !x.isText())
        detail::casFail("nk:assumptions:invalidTarget", "assumptions: expected a symbolic variable");
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr e = detail::toSymExpr(x, c, "assumptions");
    if (c.kind(e) != detail::NodeKind::Symbol)
        detail::casFail("nk:assumptions:notSymbol", "assumptions: expected a single symbolic variable");
    switch (c.assumption(e)) {
    case stem::cas::AssumeDomain::Real:        return Value::fromString("real", mr);
    case stem::cas::AssumeDomain::Positive:    return Value::fromString("positive", mr);
    case stem::cas::AssumeDomain::Negative:    return Value::fromString("negative", mr);
    case stem::cas::AssumeDomain::NonNegative: return Value::fromString("nonnegative", mr);
    case stem::cas::AssumeDomain::Integer:     return Value::fromString("integer", mr);
    case stem::cas::AssumeDomain::Any:
    default:
        if (c.has_bound(c.symbol_name(e)))
            return Value::fromString("real", mr);
        return detail::fromSymVector(ctxPtr, {}, /*column=*/false, mr);
    }
}

Value vpa(const Value &x, const Value &d, keel::Allocator *mr)
{
    keel::i32 prec = gCasDigits;
    if (!d.isUnset()) {
        const keel::f64 dv = argcheck::expectedPositiveInteger(
            argcheck::expectedReal(d, 2u, "d", "vpa"), 2u, "d", "vpa");
        prec = keel::as<keel::i32>(dv);
    }
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    return detail::mapSymUnary(x, c, [&](detail::Expr e) {
        return stem::cas::toolbox::vpa_eval_expr(c, e, prec);
    }, mr, "vpa");
}

void digits(const Value &d, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    if (!d.isUnset()) {
        const keel::f64 v = argcheck::expectedPositiveInteger(
            argcheck::expectedReal(d, 1u, "d", "digits"), 1u, "d", "digits");
        if (v < 2.0) {
            argcheck::detail::fail(
                "digits: input 1 (d) must be an integer >= 2.",
                "digits", "numkit:digits:invalidPrecision");
        }
    }
    mr = detail::resolveMr(mr);
    const keel::i32 prev = gCasDigits;
    if (!d.isUnset())
        gCasDigits = keel::as<keel::i32>(d.toScalar());
    if (!outs.empty())
        outs[0] = Value::scalar(keel::as<keel::f64>(prev), mr);
}

Value digits(const Value &d, keel::Allocator *mr)
{
    Value out;
    digits(d, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value latex(const Value &x, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    const detail::SymMatrix m = detail::toSymMatrix(x, *ctxPtr, "latex");
    return Value::fromString(stem::cas::toolbox::format_latex_matrix(*ctxPtr, m), mr);
}

Value ccode(const Value &x, keel::ArrayRef<Value> opts, keel::Allocator *mr)
{
    static constexpr keel::StringRef kCcodeOpts[] = {"file", "comments", "optimize"};
    argcheck::forEachNvPair(opts, 0u, keel::ArrayRef<keel::StringRef>(kCcodeOpts),
                            "ccode", "numkit:ccode:unknownOption",
                            [](keel::usize, const Value &) {});
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    const detail::SymMatrix m = detail::toSymMatrix(x, *ctxPtr, "ccode");
    return Value::fromString(stem::cas::toolbox::format_ccode_matrix(*ctxPtr, m), mr);
}

void pretty(const Value &x, PluginContext *ctx, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    Value s;
    if (detail::isSymValue(x)) {
        if (objects::count(x) == 1u && x.dims().rows() == 1u && x.dims().cols() == 1u)
            s = Value::fromString(c.to_string(detail::toSymExpr(x, c, "pretty")), mr);
        else
            s = Value::fromString(detail::toSymMatrix(x, c, "pretty").to_string(c), mr);
    } else if (x.isText()) {
        s = Value::fromString(x.toString(), mr);
    } else {
        s = Value::fromString(c.to_string(detail::toSymExpr(x, c, "pretty")), mr);
    }
    if (outs.empty()) {
        if (ctx) {
            if (const ExternalFunc *dispFn = ctx->findExternal("disp")) {
                Value dargs[1] = {s};
                Value douts[1];
                CallContext cctx{ctx, nullptr};
                (*dispFn)(keel::ArrayRef<Value>(dargs, 1u), 0u, keel::MutArrayRef<Value>(douts, 1u), cctx);
            }
        }
        return;
    }
    outs[0] = keel::move(s);
}

Value pretty(const Value &x, PluginContext *ctx, keel::Allocator *mr)
{
    Value out;
    pretty(x, ctx, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

} // namespace numkit::cas
