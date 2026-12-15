// src/sym_bridge.cpp — Core Ctx singleton, SymPayload, and Value <-> stem::cas::Expr/SymMatrix conversion.
#include "cas_internal.hpp"
#include <numkit/value/value_factory.hpp>
#include <numkit/value/object.hpp>
#include <numkit/value/cell_ops.hpp>
#include <numkit/value/coercions.hpp>

namespace numkit::cas::detail {

using namespace stem::cas;
using namespace stem::cas::toolbox;

keel::Arc<Ctx> defaultCtx()
{
    static keel::Arc<Ctx> instance = keel::make_arc<Ctx>();
    return instance;
}

void casFail(keel::StringRef id, keel::StringRef msg)
{
    keel::StringRef fn = "sym";
    const keel::usize p1 = id.find(':');
    if (p1 != keel::kInvalidIndex) {
        const keel::StringRef rest = id.substr(p1 + 1u);
        const keel::usize p2 = rest.find(':');
        if (p2 != keel::kInvalidIndex)
            fn = rest.substr(0u, p2);
    }
    argcheck::detail::fail(msg, fn, id);
}

void casFailStatus(keel::StringRef fnName, const ToolboxStatus &st)
{
    const keel::String id = keel::format("nk:{}:{}", fnName, st.tag.empty() ? keel::StringRef("failed") : st.tag.as_ref());
    casFail(id, st.msg);
}

keel::Arc<NativePayload> SymPayload::clone(keel::Allocator *alloc) const
{
    keel::Array<Expr> paramsCopy;
    paramsCopy.reserve(funParams.size());
    eachIdx(funParams.size(), [&](keel::usize i) { paramsCopy.push_back(funParams[i]); });
    if (funIsMatrix)
        return keel::make_arc_in<SymPayload>(resolveMr(alloc), ctx, funBodyMat.clone(), keel::move(paramsCopy));
    return keel::make_arc_in<SymPayload>(resolveMr(alloc), ctx, expr, keel::move(paramsCopy));
}

keel::f64 SymPayload::asDouble() const
{
    if (!ctx || expr.is_null())
        return 0.0;
    auto out = ctx->eval_f64(expr);
    if (!out.is_ok()) {
        casFail("nk:sym:unresolvedSymbol",
                keel::format("double: symbolic expression '{}' contains unresolved symbols or cannot be evaluated to double",
                             ctx->to_string(expr)));
    }
    return *out;
}

keel::Arc<NativePayload> SymPayload::fromScalarDouble(keel::f64 v, keel::Allocator *alloc) const
{
    auto c = ctx ? ctx : defaultCtx();
    return keel::make_arc_in<SymPayload>(resolveMr(alloc), c, doubleToSymExpr(*c, v));
}

bool isSymValue(const Value &v) noexcept
{
    return v.isObject()
        && (numkit::objects::classNameRef(v) == "sym" || numkit::objects::classNameRef(v) == "symfun");
}

bool isSymfunValue(const Value &v) noexcept
{
    return v.isObject() && numkit::objects::classNameRef(v) == "symfun";
}

Expr doubleToSymExpr(Ctx &c, keel::f64 v, keel::StringRef fnName)
{
    Expr out;
    ToolboxStatus st;
    if (!double_to_sym_expr(c, v, out, st))
        casFailStatus(fnName, st);
    return out;
}

Expr complexToSymExpr(Ctx &c, keel::c64 z, keel::StringRef fnName)
{
    Expr out;
    ToolboxStatus st;
    if (!complex_to_sym_expr(c, z, out, st))
        casFailStatus(fnName, st);
    return out;
}

Expr parseExprFlexible(Ctx &c, keel::StringRef raw, keel::StringRef fnName)
{
    Expr out;
    ToolboxStatus st;
    if (!parse_expr_flexible(c, raw, fnName, out, st))
        casFailStatus(fnName, st);
    return out;
}

void collectSymbolsFromValue(const Value &v, Ctx &c, keel::Array<keel::String> &out)
{
    if (isSymValue(v)) {
        eachIdx(numkit::objects::count(v), [&](keel::usize i) {
            const ObjectState *st = numkit::objects::stateAt(v, i);
            if (st && st->native)
                collect_symbols_rec(c, static_cast<const SymPayload *>(st->native.get())->expr, out);
        });
    } else if (v.isText()) {
        Expr e = parseExprFlexible(c, v.toString(), "symvar");
        collect_symbols_rec(c, e, out);
    }
}

Expr defaultSymVar(Ctx &c, const Value &v, keel::StringRef fallback)
{
    keel::Array<keel::String> syms;
    collectSymbolsFromValue(v, c, syms);
    return pick_default_symvar(c, syms.as_ref(), fallback);
}

Expr toSymExpr(const Value &v, Ctx &c, keel::StringRef fnName)
{
    if (isSymValue(v)) {
        if (numkit::objects::count(v) != 1u) {
            casFail(keel::format("nk:{}:expectedScalarSym", fnName),
                    keel::format("{}: expected scalar sym expression", fnName));
        }
        const ObjectState *st = numkit::objects::stateConst(v);
        if (!st || !st->native)
            return c.zero();
        return static_cast<const SymPayload *>(st->native.get())->expr;
    }
    if (v.isNumeric() || v.isLogical()) {
        if (!v.isScalar()) {
            casFail(keel::format("nk:{}:expectedScalar", fnName),
                    keel::format("{}: expected scalar argument", fnName));
        }
        return v.isComplex() ? complexToSymExpr(c, v.toComplexScalar(), fnName)
                             : doubleToSymExpr(c, v.toScalar(), fnName);
    }
    if (v.isText())
        return parseExprFlexible(c, v.toString(), fnName);
    casFail(keel::format("nk:{}:invalidSymArg", fnName),
            keel::format("{}: cannot convert argument to symbolic expression", fnName));
}

SymMatrix toSymMatrix(const Value &v, Ctx &c, keel::StringRef fnName)
{
    if (isSymValue(v)) {
        const keel::usize rows = v.dims().rows();
        const keel::usize cols = v.dims().cols();
        SymMatrix M(rows, cols, c.zero());
        eachGridColMajor(rows, cols, [&](keel::usize r, keel::usize col, keel::usize k) {
            const ObjectState *st = numkit::objects::stateAt(v, k);
            if (st && st->native)
                M(r, col) = static_cast<const SymPayload *>(st->native.get())->expr;
        });
        return M;
    }
    if (v.isNumeric() || v.isLogical()) {
        if (v.isEmpty())
            return SymMatrix(0u, 0u);
        const keel::usize rows = v.dims().rows();
        const keel::usize cols = v.dims().cols();
        keel::Array<Expr> elems;
        keel::ArenaTemp scratch = keel::get_scratch();
        ToolboxStatus ts;
        if (v.isComplex()) {
            if (!complexes_to_sym_exprs(c, numkit::coerce::viewComplex(v, scratch), elems, ts))
                casFailStatus(fnName, ts);
        } else {
            if (!doubles_to_sym_exprs(c, numkit::coerce::viewDouble(v, scratch), elems, ts))
                casFailStatus(fnName, ts);
        }
        SymMatrix M(rows, cols, c.zero());
        eachGridColMajor(rows, cols, [&](keel::usize r, keel::usize col, keel::usize k) {
            M(r, col) = elems[k];
        });
        return M;
    }
    if (v.isText()) {
        SymMatrix M;
        ToolboxStatus st;
        if (!parse_sym_matrix_string(c, v.toString(), fnName, M, st))
            casFailStatus(fnName, st);
        return M;
    }
    if (v.isCell()) {
        const keel::usize rows = v.dims().rows();
        const keel::usize cols = v.dims().cols();
        SymMatrix M(rows, cols, c.zero());
        eachGridColMajor(rows, cols, [&](keel::usize r, keel::usize col, keel::usize k) {
            M(r, col) = toSymExpr(numkit::cells::at(v, k), c, fnName);
        });
        return M;
    }
    casFail(keel::format("nk:{}:invalidMatrixArg", fnName),
            keel::format("{}: cannot convert argument to symbolic matrix", fnName));
}

keel::Array<Expr> toSymVector(const Value &v, Ctx &c, keel::StringRef fnName)
{
    if (v.isCell()) {
        keel::Array<Expr> out;
        out.reserve(v.numel());
        eachIdx(v.numel(), [&](keel::usize i) { out.push_back(toSymExpr(numkit::cells::at(v, i), c, fnName)); });
        return out;
    }
    SymMatrix M = toSymMatrix(v, c, fnName);
    keel::Array<Expr> out;
    out.reserve(M.rows() * M.cols());
    eachIdx(M.rows(), [&](keel::usize r) {
        eachIdx(M.cols(), [&](keel::usize col) { out.push_back(M(r, col)); });
    });
    return out;
}

Value fromSymExpr(const keel::Arc<Ctx> &c, Expr e, keel::Allocator *mr)
{
    mr = resolveMr(mr);
    auto st = keel::make_arc_in<ObjectState>(mr, mr);
    st->native = keel::make_arc_in<SymPayload>(mr, c, e);
    return numkit::objects::create("sym", keel::move(st), /*isHandle=*/false, mr);
}

Value fromSymfunExpr(const keel::Arc<Ctx> &c, Expr e, keel::ArrayRef<Expr> params, keel::Allocator *mr)
{
    mr = resolveMr(mr);
    keel::Array<Expr> pvec;
    pvec.reserve(params.size());
    eachIdx(params.size(), [&](keel::usize i) { pvec.push_back(params[i]); });
    auto st = keel::make_arc_in<ObjectState>(mr, mr);
    st->native = keel::make_arc_in<SymPayload>(mr, c, e, keel::move(pvec));
    return numkit::objects::create("symfun", keel::move(st), /*isHandle=*/false, mr);
}

Value fromSymfunMatrix(const keel::Arc<Ctx> &c, const SymMatrix &body, keel::ArrayRef<Expr> params, keel::Allocator *mr)
{
    if (body.rows() == 1u && body.cols() == 1u)
        return fromSymfunExpr(c, body(0u, 0u), params, mr);
    mr = resolveMr(mr);
    keel::Array<Expr> pvec;
    pvec.reserve(params.size());
    eachIdx(params.size(), [&](keel::usize i) { pvec.push_back(params[i]); });
    auto st = keel::make_arc_in<ObjectState>(mr, mr);
    st->native = keel::make_arc_in<SymPayload>(mr, c, body.clone(), keel::move(pvec));
    return numkit::objects::create("symfun", keel::move(st), /*isHandle=*/false, mr);
}

Value fromSymMatrix(const keel::Arc<Ctx> &c, const SymMatrix &m, keel::Allocator *mr)
{
    mr = resolveMr(mr);
    const keel::usize rows = m.rows();
    const keel::usize cols = m.cols();
    if (rows == 1u && cols == 1u)
        return fromSymExpr(c, m(0u, 0u), mr);
    keel::Array<keel::Arc<ObjectState>> states(mr);
    states.reserve(rows * cols);
    eachGridColMajor(rows, cols, [&](keel::usize r, keel::usize col, keel::usize) {
        auto st = keel::make_arc_in<ObjectState>(mr, mr);
        st->native = keel::make_arc_in<SymPayload>(mr, c, m(r, col));
        states.push_back(keel::move(st));
    });
    return numkit::objects::createArray("sym", Dims(rows, cols), keel::move(states), /*isHandle=*/false, mr);
}

Value fromSymVector(const keel::Arc<Ctx> &c, keel::ArrayRef<Expr> vec, bool column, keel::Allocator *mr)
{
    mr = resolveMr(mr);
    if (vec.size() == 1u)
        return fromSymExpr(c, vec[0], mr);
    const keel::usize rows = column ? vec.size() : (vec.empty() ? 0u : 1u);
    const keel::usize cols = column ? (vec.empty() ? 0u : 1u) : vec.size();
    keel::Array<keel::Arc<ObjectState>> states(mr);
    states.reserve(vec.size());
    eachIdx(vec.size(), [&](keel::usize i) {
        auto st = keel::make_arc_in<ObjectState>(mr, mr);
        st->native = keel::make_arc_in<SymPayload>(mr, c, vec[i]);
        states.push_back(keel::move(st));
    });
    return numkit::objects::createArray("sym", Dims(rows, cols), keel::move(states), /*isHandle=*/false, mr);
}

Value symToDouble(const Value &v, keel::Allocator *mr)
{
    if (!isSymValue(v) && !v.isNumeric() && !v.isLogical() && !v.isText())
        casFail("nk:double:invalidType", "double: expected sym, numeric, or string expression");
    mr = resolveMr(mr);
    if (v.isNumeric() || v.isLogical()) {
        if (v.isScalar())
            return Value::scalar(v.toScalar(), mr);
        keel::ArenaTemp scratch = keel::get_scratch(mr);
        return fromBuffer(v.dims(), numkit::coerce::viewDouble(v, scratch), ValueType::DOUBLE, mr);
    }
    auto ctxPtr = defaultCtx();
    Ctx &c = *ctxPtr;
    if (isSymValue(v)) {
        const keel::usize n = numkit::objects::count(v);
        if (n == 0u)
            return Value::matrix(v.dims().rows(), v.dims().cols(), ValueType::DOUBLE, mr);
        keel::Array<Expr> exprs(n);
        eachIdx(n, [&](keel::usize i) {
            const ObjectState *st = numkit::objects::stateAt(v, i);
            exprs[i] = (st && st->native) ? static_cast<const SymPayload *>(st->native.get())->expr : c.zero();
        });
        keel::Array<keel::c64> cvals;
        bool anyComplex = false;
        ToolboxStatus ts;
        if (!eval_exprs_to_complex(c, exprs.as_ref(), cvals, anyComplex, ts))
            casFailStatus("double", ts);
        if (n == 1u && v.dims().rows() == 1u && v.dims().cols() == 1u) {
            return anyComplex ? Value::complexScalar(cvals[0].re, cvals[0].im, mr)
                              : Value::scalar(cvals[0].re, mr);
        }
        if (anyComplex)
            return fromBuffer(v.dims(), keel::ArrayRef<keel::c64>(cvals.data(), cvals.size()), ValueType::COMPLEX, mr);
        keel::Array<keel::f64> dvals(n);
        keel::transform(cvals.as_ref(), [](keel::c64 z) { return z.re; }, dvals.as_mut_ref());
        return fromBuffer(v.dims(), keel::ArrayRef<keel::f64>(dvals.data(), dvals.size()), ValueType::DOUBLE, mr);
    }
    Expr e = parseExprFlexible(c, v.toString(), "double");
    auto valRes = c.eval_f64(e);
    if (!valRes.is_ok()) {
        casFail("nk:double:unresolvedSymbol",
                keel::format("double: cannot convert symbolic expression '{}' to double", c.to_string(e)));
    }
    return Value::scalar(*valRes, mr);
}

Value symToChar(const Value &v, keel::Allocator *mr)
{
    mr = resolveMr(mr);
    auto ctxPtr = defaultCtx();
    Ctx &c = *ctxPtr;
    if (isSymValue(v)) {
        if (numkit::objects::count(v) == 1u && v.dims().rows() == 1u && v.dims().cols() == 1u)
            return Value::fromString(c.to_string(toSymExpr(v, c, "char")), mr);
        return Value::fromString(toSymMatrix(v, c, "char").to_string(c), mr);
    }
    if (v.isText())
        return Value::fromString(v.toString(), mr);
    return Value::fromString(c.to_string(toSymExpr(v, c, "char")), mr);
}

Value symElemFunc1(keel::StringRef fnName, const Value &v, keel::Allocator *mr)
{
    auto ctxPtr = defaultCtx();
    Ctx &c = *ctxPtr;
    keel::String fnStr = keel::String::from(fnName);
    return mapSymUnary(v, c, [&](Expr e) {
        return (fnStr.as_ref() == "sqrt") ? c.pow(e, c.number(Rational(1, 2))) : c.func(fnStr, e);
    }, mr, fnStr.as_ref());
}

Value symElemFunc2(keel::StringRef fnName, const Value &a, const Value &b, keel::Allocator *mr)
{
    auto ctxPtr = defaultCtx();
    Ctx &c = *ctxPtr;
    keel::String fnStr = keel::String::from(fnName);
    return mapSymElementwiseBinary(a, b, c, [&](Expr x, Expr y) {
        return c.func(fnStr, x, y);
    }, mr, fnStr.as_ref());
}

} // namespace numkit::cas::detail
