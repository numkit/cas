// src/sym_class.cpp — BuiltinClass operator, method, and subsref dispatch for sym and symfun.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <numkit/sys/plugin.hpp>
#include <stem/cas/toolbox/algebra_calc.h>
#include <numkit/value/subscripts.hpp>
#include <numkit/value/tensor_ops.hpp>
#include <numkit/value/object.hpp>
#include <keel/array.h>

namespace numkit::cas::detail {

namespace {

[[nodiscard]] inline keel::Allocator *ctxMr(const CallContext &ctx) noexcept
{
    return ctx.engine ? ctx.engine->allocator() : nullptr;
}

[[nodiscard]] inline keel::MutArrayRef<Value> sliceOuts(keel::MutArrayRef<Value> outs, keel::usize nargout) noexcept
{
    const keel::usize want = (nargout == 0u) ? 1u : nargout;
    return keel::MutArrayRef<Value>(outs.data(), keel::min(want, outs.size()));
}

[[nodiscard]] inline Value optArg(keel::ArrayRef<Value> rest, keel::usize idx)
{
    return (idx < rest.size()) ? rest[idx] : Value();
}

void addUnaryElemMethod(BuiltinClass &cls, keel::StringRef fn)
{
    cls.methods.put(keel::String::from(fn), [fn](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        if (!rest.empty())
            casFail(keel::format("nk:{}:tooManyInputs", fn), keel::format("{}: expected 1 input argument", fn));
        outs[0] = symElemFunc1(fn, self, ctxMr(ctx));
    });
}

struct BinarySpecEntry { keel::StringRef mName; keel::StringRef casName; };

void addBinarySpecMethod(BuiltinClass &cls, BinarySpecEntry entry)
{
    cls.methods.put(keel::String::from(entry.mName), [entry](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        if (rest.size() != 1u)
            casFail(keel::format("nk:{}:arity", entry.mName), keel::format("{}: expected 2 input arguments", entry.mName));
        outs[0] = symElemFunc2(entry.casName, self, rest[0], ctxMr(ctx));
    });
}

[[nodiscard]] keel::Array<keel::usize> resolveSymDimIdx(const Value &raw, keel::usize dimSize, Ctx &c, keel::Allocator *mr)
{
    if (isSymValue(raw) && numkit::objects::count(raw) > 0u) {
        keel::Array<Expr> exprs(numkit::objects::count(raw));
        bool valid = true;
        eachIdx(numkit::objects::count(raw), [&](keel::usize i) {
            const ObjectState *st = numkit::objects::stateAt(raw, i);
            if (!st || !st->native)
                valid = false;
            else
                exprs[i] = static_cast<const SymPayload *>(st->native.get())->expr;
        });
        if (valid && stem::cas::toolbox::is_sym_relational_all(c, exprs.as_ref()))
            return resolveIndices(isAlways(raw, {}, mr), dimSize, mr);
    }
    return resolveIndices(raw, dimSize, mr);
}

} // namespace

BuiltinClass makeSymBuiltinClass()
{
    BuiltinClass cls;
    cls.name = keel::String::from("sym");
    cls.isHandle = false;

    cls.construct = [](keel::ArrayRef<Value> args, CallContext &ctx) -> Value {
        argcheck::checkNargin(args.size(), 0u, 2u, "sym");
        return sym(optArg(args, 0u), optArg(args, 1u), ctxMr(ctx));
    };

    cls.dispText = [](const Value &self) -> keel::String {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        if (numkit::objects::count(self) == 0u)
            return keel::String::from("  [empty sym]\n");
        if (numkit::objects::count(self) == 1u && self.dims().rows() == 1u && self.dims().cols() == 1u)
            return keel::format("  {}\n", c.to_string(toSymExpr(self, c, "disp")));
        return keel::format("  {}\n", toSymMatrix(self, c, "disp").to_string(c));
    };

    // Binary & unary operator overloads
    cls.ops.put(keel::String::from("plus"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.add({a, b}); }, ctxMr(ctx), "plus");
    });
    cls.ops.put(keel::String::from("minus"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.add({a, c.neg(b)}); }, ctxMr(ctx), "minus");
    });
    cls.ops.put(keel::String::from("uminus"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymUnary(self, c, [&](Expr a) { return c.neg(a); }, ctxMr(ctx), "uminus");
    });
    cls.ops.put(keel::String::from("uplus"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &) {
        outs[0] = self;
    });
    cls.ops.put(keel::String::from("times"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.mul({a, b}); }, ctxMr(ctx), "times");
    });
    cls.ops.put(keel::String::from("mtimes"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = ctxMr(ctx);
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        const SymMatrix A = toSymMatrix(args[0], c, "mtimes");
        const SymMatrix B = toSymMatrix(args[1], c, "mtimes");
        if (A.rows() == 1u && A.cols() == 1u) {
            outs[0] = fromSymMatrix(ctxPtr, B.scale(c, A(0u, 0u)), mr);
            return;
        }
        if (B.rows() == 1u && B.cols() == 1u) {
            outs[0] = fromSymMatrix(ctxPtr, A.scale(c, B(0u, 0u)), mr);
            return;
        }
        if (A.cols() != B.rows())
            casFail("nk:mtimes:innerDimMismatch", "mtimes: inner matrix dimensions must agree");
        const auto prod = A.mul(c, B);
        if (!prod.is_ok())
            casFail("nk:mtimes:innerDimMismatch", "mtimes: inner matrix dimensions must agree");
        outs[0] = fromSymMatrix(ctxPtr, *prod, mr);
    });
    cls.ops.put(keel::String::from("rdivide"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) {
            if (c.is_zero(b))
                casFail("nk:rdivide:divByZero", "rdivide: symbolic division by zero");
            return c.div(a, b);
        }, ctxMr(ctx), "rdivide");
    });
    cls.ops.put(keel::String::from("mrdivide"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = ctxMr(ctx);
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        const SymMatrix B = toSymMatrix(args[1], c, "mrdivide");
        if (B.rows() == 1u && B.cols() == 1u) {
            if (c.is_zero(B(0u, 0u)))
                casFail("nk:mrdivide:divByZero", "mrdivide: symbolic division by zero");
            outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.div(a, b); }, mr, "mrdivide");
            return;
        }
        const SymMatrix A = toSymMatrix(args[0], c, "mrdivide");
        if (!B.is_square() || A.cols() != B.rows())
            casFail("nk:mrdivide:dimMismatch", "mrdivide: matrix dimensions must agree");
        const auto Binv = stem::cas::inv(c, B);
        if (!Binv.is_ok() || Binv->empty())
            casFail("nk:mrdivide:singular", "mrdivide: divisor matrix is singular");
        const auto prod = A.mul(c, *Binv);
        if (!prod.is_ok())
            casFail("nk:mrdivide:dimMismatch", "mrdivide: matrix dimensions must agree");
        outs[0] = fromSymMatrix(ctxPtr, *prod, mr);
    });
    cls.ops.put(keel::String::from("ldivide"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) {
            if (c.is_zero(a))
                casFail("nk:ldivide:divByZero", "ldivide: symbolic division by zero");
            return c.div(b, a);
        }, ctxMr(ctx), "ldivide");
    });
    cls.ops.put(keel::String::from("mldivide"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = ctxMr(ctx);
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        const SymMatrix A = toSymMatrix(args[0], c, "mldivide");
        if (A.rows() == 1u && A.cols() == 1u) {
            if (c.is_zero(A(0u, 0u)))
                casFail("nk:mldivide:divByZero", "mldivide: symbolic division by zero");
            outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.div(b, a); }, mr, "mldivide");
            return;
        }
        outs[0] = linsolve(args[0], args[1], mr);
    });
    cls.ops.put(keel::String::from("power"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.pow(a, b); }, ctxMr(ctx), "power");
    });
    cls.ops.put(keel::String::from("mpower"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = ctxMr(ctx);
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        const SymMatrix A = toSymMatrix(args[0], c, "mpower");
        const SymMatrix B = toSymMatrix(args[1], c, "mpower");
        if (A.rows() == 1u && A.cols() == 1u && B.rows() == 1u && B.cols() == 1u) {
            outs[0] = fromSymExpr(ctxPtr, c.pow(A(0u, 0u), B(0u, 0u)), mr);
            return;
        }
        if (!A.is_square() || B.rows() != 1u || B.cols() != 1u || c.kind(B(0u, 0u)) != NodeKind::Number)
            casFail("nk:mpower:invalidMatrixPower", "mpower: matrix power requires a square matrix and an integer scalar exponent");
        const auto expRes = c.number_value(B(0u, 0u)).to_i64();
        if (!expRes.is_ok())
            casFail("nk:mpower:nonIntegerMatrixPower", "mpower: matrix exponent must be an integer");
        SymMatrix res;
        stem::cas::toolbox::ToolboxStatus ts;
        if (!stem::cas::toolbox::symmatrix_pow_int(c, A, keel::as<keel::i32>(*expRes), res, ts))
            casFailStatus("mpower", ts);
        outs[0] = fromSymMatrix(ctxPtr, res, mr);
    });

    auto transposeOp = [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = numkit::objects::transpose(self, ctxMr(ctx));
    };
    cls.ops.put(keel::String::from("transpose"), transposeOp);
    cls.ops.put(keel::String::from("ctranspose"), transposeOp);

    auto makeRelOp = [](keel::StringRef casRelName, keel::StringRef opLabel) {
        return [casRelName, opLabel](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
            auto ctxPtr = defaultCtx();
            Ctx &c = *ctxPtr;
            outs[0] = mapSymElementwiseBinary(args[0], args[1], c, [&](Expr a, Expr b) { return c.func(casRelName, a, b); }, ctxMr(ctx), opLabel);
        };
    };
    cls.ops.put(keel::String::from("eq"), makeRelOp("__eq", "eq"));
    cls.ops.put(keel::String::from("ne"), makeRelOp("__ne", "ne"));
    cls.ops.put(keel::String::from("lt"), makeRelOp("__lt", "lt"));
    cls.ops.put(keel::String::from("le"), makeRelOp("__le", "le"));
    cls.ops.put(keel::String::from("gt"), makeRelOp("__gt", "gt"));
    cls.ops.put(keel::String::from("ge"), makeRelOp("__ge", "ge"));

    static constexpr keel::StringRef kUnaryElemFns[] = {
        "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh",
        "exp", "log", "sqrt", "abs", "erf", "erfc", "erfi", "gamma", "airyAi", "airyBi", "heaviside", "Ei"
    };
    keel::for_each(keel::ArrayRef<keel::StringRef>(kUnaryElemFns), [&](keel::StringRef fn) { addUnaryElemMethod(cls, fn); });

    static constexpr BinarySpecEntry kBinarySpecFns[] = {
        {"besselj", "besselJ"}, {"bessely", "besselY"}, {"besseli", "besselI"}, {"besselk", "besselK"},
        {"besselJ", "besselJ"}, {"besselY", "besselY"}, {"besselI", "besselI"}, {"besselK", "besselK"},
        {"legendreP", "legendreP"}, {"legendreQ", "legendreQ"},
        {"chebyshevT", "chebyshevT"}, {"chebyshevU", "chebyshevU"},
        {"hermiteH", "hermiteH"}
    };
    keel::for_each(keel::ArrayRef<BinarySpecEntry>(kBinarySpecFns), [&](BinarySpecEntry entry) { addBinarySpecMethod(cls, entry); });

    cls.methods.put(keel::String::from("laguerreL"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 3u, "laguerreL");
        outs[0] = laguerreL(self, rest[0], optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("dirac"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "dirac");
        outs[0] = dirac(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("zeta"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "zeta");
        outs[0] = zeta(self, optArg(rest, 0u), ctxMr(ctx));
    });

    // Methods forwarding to public C++ Value APIs
    cls.methods.put(keel::String::from("double"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = symToDouble(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("vpa"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "vpa");
        outs[0] = vpa(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("char"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = symToChar(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("vectorize"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 1u, "vectorize");
        keel::Allocator *mr = ctxMr(ctx);
        const keel::String src = symToChar(self, mr).toString();
        keel::String out(mr);
        out.reserve(src.size() + 8u);
        eachIdx(src.size(), [&](keel::usize i) {
            const char ch = src[i];
            if ((ch == '*' || ch == '/' || ch == '^') && (out.empty() || out.back() != '.'))
                out.push_back('.');
            out.push_back(ch);
        });
        outs[0] = Value::fromString(out.as_ref(), mr);
    });
    cls.methods.put(keel::String::from("latex"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargout(nargout, 1u, "latex");
        outs[0] = latex(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("ccode"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = ccode(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("pretty"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value>, CallContext &ctx) {
        argcheck::checkNargout(nargout, 0u, "pretty");
        pretty(self, ctx.engine, keel::MutArrayRef<Value>{}, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("simplify"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = simplify(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("expand"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = expand(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("factor"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        factor(self, rest, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("collect"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "collect");
        outs[0] = collect(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("coeffs"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        coeffs(self, rest, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("numden"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        numden(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("partfrac"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = partfrac(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("subs"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 3u, "subs");
        outs[0] = subs(self, rest[0], optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("symvar"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "symvar");
        outs[0] = symvar(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("sym2poly"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "sym2poly");
        outs[0] = sym2poly(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("diff"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = diff(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("int"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 4u, "int");
        outs[0] = symint(self, optArg(rest, 0u), optArg(rest, 1u), optArg(rest, 2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("limit"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 4u, "limit");
        outs[0] = limit(self, optArg(rest, 0u), optArg(rest, 1u), optArg(rest, 2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("taylor"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = taylor(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("laurent"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 4u, "laurent");
        outs[0] = laurent(self, optArg(rest, 0u), optArg(rest, 1u), optArg(rest, 2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("mtaylor"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 4u, "mtaylor");
        outs[0] = mtaylor(self, rest[0], optArg(rest, 1u), optArg(rest, 2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("pade"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        pade(self, rest, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("residue"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "residue");
        outs[0] = residue(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("symsum"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 3u, 4u, "symsum");
        outs[0] = symsum(self, rest[0], rest[1], optArg(rest, 2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("solve"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        solve(self, rest, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("dsolve"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        dsolve(self, rest, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("laplace"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "laplace");
        outs[0] = laplace(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("ilaplace"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "ilaplace");
        outs[0] = ilaplace(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("fourier"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "fourier");
        outs[0] = fourier(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("ifourier"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "ifourier");
        outs[0] = ifourier(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("ztrans"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "ztrans");
        outs[0] = ztrans(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("iztrans"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 3u, "iztrans");
        outs[0] = iztrans(self, optArg(rest, 0u), optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("det"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = det(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("inv"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = inv(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("trace"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = trace(self, ctxMr(ctx));
    });
    auto adjMethod = [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = adjugate(self, ctxMr(ctx));
    };
    cls.methods.put(keel::String::from("adjugate"), adjMethod);
    cls.methods.put(keel::String::from("adjoint"), adjMethod);
    cls.methods.put(keel::String::from("charpoly"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "charpoly");
        outs[0] = charpoly(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("rank"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = rank(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("rref"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        rref(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    auto nullMethod = [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = nullspace(self, ctxMr(ctx));
    };
    cls.methods.put(keel::String::from("null"), nullMethod);
    cls.methods.put(keel::String::from("nullspace"), nullMethod);
    cls.methods.put(keel::String::from("linsolve"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 2u, "linsolve");
        outs[0] = linsolve(self, rest[0], ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("lu"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        lu(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("qr"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        qr(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("eig"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        eig(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("jordan"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        jordan(self, sliceOuts(outs, nargout), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("expm"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "expm");
        outs[0] = expm(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("jacobian"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "jacobian");
        outs[0] = jacobian(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("gradient"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "gradient");
        outs[0] = gradient(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("hessian"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "hessian");
        outs[0] = hessian(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("divergence"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 2u, "divergence");
        outs[0] = divergence(self, rest[0], ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("curl"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 2u, "curl");
        outs[0] = curl(self, rest[0], ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("laplacian"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "laplacian");
        outs[0] = laplacian(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("wronskian"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "wronskian");
        outs[0] = wronskian(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("potential"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 2u, 3u, "potential");
        outs[0] = potential(self, rest[0], optArg(rest, 1u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("diag"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "diag");
        const keel::i64 k = rest.empty() ? 0 : keel::as<keel::i64>(rest[0].toScalar());
        auto ctxPtr = defaultCtx();
        outs[0] = fromSymMatrix(ctxPtr, stem::cas::sym_diag(*ctxPtr, toSymMatrix(self, *ctxPtr, "diag"), k), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("sum"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "sum");
        const keel::i32 d = rest.empty() ? 0 : keel::as<keel::i32>(rest[0].toScalar());
        auto ctxPtr = defaultCtx();
        outs[0] = fromSymMatrix(ctxPtr, stem::cas::sym_sum(*ctxPtr, toSymMatrix(self, *ctxPtr, "sum"), d), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("prod"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "prod");
        const keel::i32 d = rest.empty() ? 0 : keel::as<keel::i32>(rest[0].toScalar());
        auto ctxPtr = defaultCtx();
        outs[0] = fromSymMatrix(ctxPtr, stem::cas::sym_prod(*ctxPtr, toSymMatrix(self, *ctxPtr, "prod"), d), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("assume"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(1u + rest.size(), 1u, 2u, "assume");
        outs[0] = assume(self, optArg(rest, 0u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("eval"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = ctxMr(ctx);
        auto ctxPtr = defaultCtx();
        const keel::String src = stem::cas::toolbox::format_eval_source(*ctxPtr, toSymMatrix(self, *ctxPtr, "eval"));
        if (ctx.engine) {
            if (const ExternalFunc *evalFn = ctx.engine->findExternal("eval", ctx.env)) {
                Value eargs[1] = {Value::fromString(src.as_ref(), mr)};
                (*evalFn)(keel::ArrayRef<Value>(eargs, 1u), (nargout == 0u) ? 1u : nargout, outs, ctx);
                return;
            }
        }
        outs[0] = symToDouble(self, mr);
    });
    cls.methods.put(keel::String::from("assumptions"), [](Value &self, keel::ArrayRef<Value>, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargout(nargout, 1u, "assumptions");
        outs[0] = assumptions(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("lhs"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = lhs(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("rhs"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = rhs(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("isAlways"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = isAlways(self, rest, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("logical"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = isAlways(self, {}, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("formula"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = formula(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("argnames"), [](Value &self, keel::ArrayRef<Value>, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = argnames(self, ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("__indexAssign"), [](Value &, keel::ArrayRef<Value> args, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        argcheck::checkNargin(args.size(), 2u, 64u, "symfun");
        outs[0] = symfun(args[0], args[1], args.slice(2u), ctxMr(ctx));
    });
    cls.methods.put(keel::String::from("matlabFunction"), [](Value &self, keel::ArrayRef<Value> rest, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        outs[0] = matlabFunction(self, rest, ctx.engine, ctxMr(ctx));
    });

    cls.subsref = [](Value &self, keel::ArrayRef<Value> idxArgs, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = resolveMr(ctxMr(ctx));
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        if (idxArgs.size() == 1u) {
            const auto idxs = resolveSymDimIdx(idxArgs[0], numkit::objects::count(self), c, mr);
            outs[0] = numkit::objects::subArray(self, idxs.as_ref(), mr);
            return;
        }
        if (idxArgs.size() >= 2u) {
            const keel::usize nIdx = idxArgs.size();
            const Dims &sd = self.dims();
            const keel::usize srcNdim = sd.ndims();
            keel::Array<keel::usize> srcDims(nIdx);
            keel::Array<keel::Array<keel::usize>> dimIdxs(nIdx);
            eachIdx(nIdx, [&](keel::usize d) {
                keel::usize dimSize = 1u;
                if (d + 1u == nIdx && srcNdim > nIdx) {
                    dimSize = 1u;
                    eachIdx(srcNdim - d, [&](keel::usize off) { dimSize *= sd.dim(keel::as<keel::i32>(d + off)); });
                } else if (d < srcNdim) {
                    dimSize = sd.dim(keel::as<keel::i32>(d));
                }
                srcDims[d] = dimSize;
                dimIdxs[d] = resolveSymDimIdx(idxArgs[d], dimSize, c, mr);
            });
            keel::Array<keel::usize> lin(mr);
            keel::Array<keel::usize> outDims(mr);
            keel::discard(stem::cas::toolbox::build_nd_subscript_linear_indices(srcDims.as_ref(), dimIdxs.as_ref(), lin, outDims));
            Value sub = numkit::objects::subArray(self, lin.as_ref(), mr);
            if (outDims.size() == 2u) {
                if (sub.dims().rows() != outDims[0] || sub.dims().cols() != outDims[1])
                    sub = reshape2D(sub, outDims[0], outDims[1], mr);
            } else {
                keel::Array<keel::Arc<ObjectState>> states(mr);
                states.reserve(numkit::objects::count(sub));
                eachIdx(numkit::objects::count(sub), [&](keel::usize k) {
                    const ObjectState *st = numkit::objects::stateAt(sub, k);
                    states.push_back(st ? st->deepCopy(mr) : keel::make_arc_in<ObjectState>(mr, mr));
                });
                sub = numkit::objects::createArray(numkit::objects::classNameRef(self),
                                         Dims(outDims.data(), keel::as<keel::i32>(outDims.size())),
                                         keel::move(states), /*isHandle=*/false, mr);
            }
            outs[0] = keel::move(sub);
            return;
        }
        casFail("nk:sym:badIndex", "sym: unsupported multi-dimensional indexing");
    };

    return cls;
}

BuiltinClass makeSymfunBuiltinClass()
{
    BuiltinClass cls = makeSymBuiltinClass();
    cls.name = keel::String::from("symfun");
    cls.superclasses.push_back(keel::String::from("sym"));
    cls.construct = [](keel::ArrayRef<Value> args, CallContext &ctx) -> Value {
        argcheck::checkNargin(args.size(), 2u, 64u, "symfun");
        return symfun(args[0], args[1], args.slice(2u), ctxMr(ctx));
    };
    cls.subsref = [](Value &self, keel::ArrayRef<Value> idxArgs, keel::usize, keel::MutArrayRef<Value> outs, CallContext &ctx) {
        keel::Allocator *mr = resolveMr(ctxMr(ctx));
        auto ctxPtr = defaultCtx();
        Ctx &c = *ctxPtr;
        const ObjectState *st = numkit::objects::stateConst(self);
        if (!st || !st->native) {
            outs[0] = fromSymExpr(ctxPtr, c.zero(), mr);
            return;
        }
        const auto *sp = static_cast<const SymPayload *>(st->native.get());
        if (idxArgs.size() != sp->funParams.size()) {
            casFail("nk:symfun:arity",
                    keel::format("symfun: expected {} input argument(s), got {}",
                                 sp->funParams.size(), idxArgs.size()));
        }
        keel::Array<Expr> subVals;
        subVals.reserve(idxArgs.size());
        eachIdx(idxArgs.size(), [&](keel::usize i) { subVals.push_back(toSymExpr(idxArgs[i], c, "symfun")); });
        if (sp->funIsMatrix) {
            SymMatrix out(sp->funBodyMat.rows(), sp->funBodyMat.cols(), c.zero());
            eachGridColMajor(sp->funBodyMat.rows(), sp->funBodyMat.cols(), [&](keel::usize r, keel::usize col, keel::usize) {
                out(r, col) = c.simplify(stem::cas::toolbox::subs_multi_rec(c, sp->funBodyMat(r, col), sp->funParams.as_ref(), subVals.as_ref()));
            });
            outs[0] = fromSymMatrix(ctxPtr, out, mr);
            return;
        }
        const Expr res = stem::cas::toolbox::subs_multi_rec(c, sp->expr, sp->funParams.as_ref(), subVals.as_ref());
        outs[0] = fromSymExpr(ctxPtr, c.simplify(res), mr);
    };
    return cls;
}

} // namespace numkit::cas::detail
