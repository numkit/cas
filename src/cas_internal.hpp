// src/cas_internal.hpp — Internal bridge, Value/Expr marshaling, and loop-free helpers for numkit::cas.
#pragma once

#include <keel/algo.h>
#include <keel/array.h>
#include <keel/core.h>
#include <keel/format.h>
#include <keel/memory.h>
#include <keel/ref.h>
#include <keel/smart_ptr.h>
#include <keel/string.h>

#include <stem/cas/core/expr.h>
#include <stem/cas/linalg/symmatrix.h>
#include <stem/cas/toolbox/common.h>

#include <numkit/value/argcheck.hpp>
#include <numkit/value/object.hpp>
#include <numkit/value/value.hpp>
#include <numkit/value/coercions.hpp>

namespace numkit::cas::detail {

using stem::cas::Ctx;
using stem::cas::Expr;
using stem::cas::NodeKind;
using stem::cas::Rational;
using stem::cas::SymMatrix;

struct SymPayload : public NativePayload
{
    keel::Arc<Ctx> ctx;
    Expr expr;
    SymMatrix funBodyMat;
    bool funIsMatrix = false;
    keel::Array<Expr> funParams;

    SymPayload() = default;
    SymPayload(keel::Arc<Ctx> c, Expr e)
        : ctx(keel::move(c)), expr(e)
    {
    }
    SymPayload(keel::Arc<Ctx> c, Expr e, keel::Array<Expr> params)
        : ctx(keel::move(c)), expr(e), funParams(keel::move(params))
    {
    }
    SymPayload(keel::Arc<Ctx> c, SymMatrix bodyMat, keel::Array<Expr> params)
        : ctx(keel::move(c)), expr(bodyMat.empty() ? Expr{} : bodyMat(0u, 0u)),
          funBodyMat(keel::move(bodyMat)), funIsMatrix(true), funParams(keel::move(params))
    {
    }

    keel::Arc<NativePayload> clone(keel::Allocator *alloc = nullptr) const override;
    keel::f64 asDouble() const override;
    keel::Arc<NativePayload> fromScalarDouble(keel::f64 v,
                                              keel::Allocator *alloc = nullptr) const override;
};

[[nodiscard]] inline keel::Allocator *resolveMr(keel::Allocator *mr) noexcept
{
    return mr ? mr : keel::default_allocator();
}

template <typename Fn>
inline void eachIdx(keel::usize n, Fn &&fn)
{
    for (keel::usize i = 0u; i < n; ++i)
        fn(i);
}

template <typename Fn>
inline void eachGridColMajor(keel::usize rows, keel::usize cols, Fn &&fn)
{
    eachIdx(rows * cols, [rows, &fn](keel::usize k) {
        fn(k % rows, k / rows, k);
    });
}

[[nodiscard]] inline keel::Array<Value> packArgs1(const Value &a0, keel::ArrayRef<Value> opts)
{
    keel::Array<Value> all;
    all.reserve(1u + opts.size());
    all.push_back(a0);
    for (const Value &v : opts)
        all.push_back(v);
    return all;
}

[[nodiscard]] keel::Arc<Ctx> defaultCtx();

[[noreturn]] void casFail(keel::StringRef id, keel::StringRef msg);
[[noreturn]] void casFailStatus(keel::StringRef fnName, const stem::cas::toolbox::ToolboxStatus &st);

[[nodiscard]] bool isSymValue(const Value &v) noexcept;
[[nodiscard]] bool isSymfunValue(const Value &v) noexcept;

[[nodiscard]] Expr doubleToSymExpr(Ctx &c, keel::f64 v, keel::StringRef fnName = "sym");
[[nodiscard]] Expr complexToSymExpr(Ctx &c, keel::c64 z, keel::StringRef fnName = "sym");
[[nodiscard]] Expr parseExprFlexible(Ctx &c, keel::StringRef raw, keel::StringRef fnName);
[[nodiscard]] Expr defaultSymVar(Ctx &c, const Value &v, keel::StringRef fallback = "x");
void collectSymbolsFromValue(const Value &v, Ctx &c, keel::Array<keel::String> &out);

[[nodiscard]] Expr toSymExpr(const Value &v, Ctx &c, keel::StringRef fnName = "sym");
[[nodiscard]] SymMatrix toSymMatrix(const Value &v, Ctx &c, keel::StringRef fnName = "sym");
[[nodiscard]] keel::Array<Expr> toSymVector(const Value &v, Ctx &c, keel::StringRef fnName = "sym");

[[nodiscard]] Value fromSymExpr(const keel::Arc<Ctx> &c, Expr e, keel::Allocator *mr = nullptr);
[[nodiscard]] Value fromSymfunExpr(const keel::Arc<Ctx> &c, Expr e, keel::ArrayRef<Expr> params, keel::Allocator *mr = nullptr);
[[nodiscard]] Value fromSymfunMatrix(const keel::Arc<Ctx> &c, const SymMatrix &body, keel::ArrayRef<Expr> params, keel::Allocator *mr = nullptr);
[[nodiscard]] Value fromSymMatrix(const keel::Arc<Ctx> &c, const SymMatrix &m, keel::Allocator *mr = nullptr);
[[nodiscard]] Value fromSymVector(const keel::Arc<Ctx> &c, keel::ArrayRef<Expr> vec, bool column = true, keel::Allocator *mr = nullptr);

template <typename UnaryFn>
[[nodiscard]] inline Value mapSymUnary(const Value &v, Ctx &c, UnaryFn &&fn,
                                       keel::Allocator *mr, keel::StringRef fnName)
{
    mr = resolveMr(mr);
    auto ctxPtr = defaultCtx();
    if (isSymValue(v)) {
        const keel::usize n = numkit::objects::count(v);
        if (n == 0u)
            return v;
        if (n == 1u && v.dims().rows() == 1u && v.dims().cols() == 1u)
            return fromSymExpr(ctxPtr, fn(toSymExpr(v, c, fnName)), mr);
        keel::Array<keel::Arc<ObjectState>> states(mr);
        states.reserve(n);
        eachIdx(n, [&](keel::usize i) {
            const ObjectState *st = numkit::objects::stateAt(v, i);
            Expr in = (st && st->native) ? static_cast<const SymPayload *>(st->native.get())->expr : c.zero();
            auto nst = keel::make_arc_in<ObjectState>(mr, mr);
            nst->native = keel::make_arc_in<SymPayload>(mr, ctxPtr, fn(in));
            states.push_back(keel::move(nst));
        });
        return numkit::objects::createArray("sym", v.dims(), keel::move(states), /*isHandle=*/false, mr);
    }
    if (v.isNumeric() || v.isLogical()) {
        if (v.isEmpty())
            return numkit::objects::createArray("sym", v.dims(), keel::Array<keel::Arc<ObjectState>>(mr), false, mr);
        keel::Array<Expr> elems;
        keel::ArenaTemp scratch = keel::get_scratch(mr);
        stem::cas::toolbox::ToolboxStatus ts;
        if (v.isComplex()) {
            if (!stem::cas::toolbox::complexes_to_sym_exprs(c, numkit::coerce::viewComplex(v, scratch), elems, ts))
                casFailStatus(fnName, ts);
        } else {
            if (!stem::cas::toolbox::doubles_to_sym_exprs(c, numkit::coerce::viewDouble(v, scratch), elems, ts))
                casFailStatus(fnName, ts);
        }
        if (v.isScalar() && elems.size() == 1u)
            return fromSymExpr(ctxPtr, fn(elems[0]), mr);
        keel::Array<keel::Arc<ObjectState>> states(mr);
        states.reserve(elems.size());
        eachIdx(elems.size(), [&](keel::usize i) {
            auto nst = keel::make_arc_in<ObjectState>(mr, mr);
            nst->native = keel::make_arc_in<SymPayload>(mr, ctxPtr, fn(elems[i]));
            states.push_back(keel::move(nst));
        });
        return numkit::objects::createArray("sym", v.dims(), keel::move(states), /*isHandle=*/false, mr);
    }
    if (v.isText())
        return fromSymExpr(ctxPtr, fn(parseExprFlexible(c, v.toString(), fnName)), mr);
    casFail(keel::format("nk:{}:invalidType", fnName),
            keel::format("{}: expected sym, numeric, or string argument", fnName));
}

template <typename BinaryFn>
[[nodiscard]] inline Value mapSymElementwiseBinary(const Value &a, const Value &b, Ctx &c, BinaryFn &&fn,
                                                   keel::Allocator *mr, keel::StringRef fnName)
{
    mr = resolveMr(mr);
    auto ctxPtr = defaultCtx();
    SymMatrix A = toSymMatrix(a, c, fnName);
    SymMatrix B = toSymMatrix(b, c, fnName);
    const bool aScalar = (A.rows() == 1u && A.cols() == 1u);
    const bool bScalar = (B.rows() == 1u && B.cols() == 1u);
    if (aScalar && bScalar)
        return fromSymExpr(ctxPtr, fn(A(0u, 0u), B(0u, 0u)), mr);
    if (aScalar) {
        SymMatrix out(B.rows(), B.cols(), c.zero());
        eachGridColMajor(B.rows(), B.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
            out(r, col) = fn(A(0u, 0u), B(r, col));
        });
        return fromSymMatrix(ctxPtr, out, mr);
    }
    if (bScalar) {
        SymMatrix out(A.rows(), A.cols(), c.zero());
        eachGridColMajor(A.rows(), A.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
            out(r, col) = fn(A(r, col), B(0u, 0u));
        });
        return fromSymMatrix(ctxPtr, out, mr);
    }
    if (A.rows() != B.rows() || A.cols() != B.cols())
        casFail(keel::format("nk:{}:dimMismatch", fnName),
                keel::format("{}: matrix dimensions must agree", fnName));
    SymMatrix out(A.rows(), A.cols(), c.zero());
    eachGridColMajor(A.rows(), A.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
        out(r, col) = fn(A(r, col), B(r, col));
    });
    return fromSymMatrix(ctxPtr, out, mr);
}

[[nodiscard]] Value symToDouble(const Value &v, keel::Allocator *mr = nullptr);
[[nodiscard]] Value symToChar(const Value &v, keel::Allocator *mr = nullptr);
[[nodiscard]] Value symElemFunc1(keel::StringRef fnName, const Value &v, keel::Allocator *mr = nullptr);
[[nodiscard]] Value symElemFunc2(keel::StringRef fnName, const Value &a, const Value &b, keel::Allocator *mr = nullptr);
[[nodiscard]] Value symAssumeCondition(const Value &condVal, keel::Allocator *mr = nullptr);

void extractSymsVarDeclNames(keel::ArrayRef<keel::StringRef> args, keel::Array<keel::String> &out);

[[nodiscard]] BuiltinClass makeSymBuiltinClass();
[[nodiscard]] BuiltinClass makeSymfunBuiltinClass();

} // namespace numkit::cas::detail
