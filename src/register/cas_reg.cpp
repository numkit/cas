// src/register/cas_reg.cpp — Registration hub for Symbolic Math Toolbox (numkit::cas).
#include <keel/array.h>
#include <keel/core.h>
#include <keel/memory.h>
#include <keel/ref.h>
#include <keel/string.h>
#include <numkit/cas/library.hpp>
#include <numkit/cas/sym_value.hpp>
#include <numkit/sys/plugin.hpp>
#include <numkit/value/argcheck.hpp>


namespace numkit::cas::detail {

inline keel::Allocator *mrOf(const CallContext &ctx) noexcept
{
    return ctx.engine ? ctx.engine->allocator() : nullptr;
}

inline keel::MutArrayRef<Value> sliceOuts(keel::MutArrayRef<Value> outs, keel::usize nargout) noexcept
{
    const keel::usize want = (nargout == 0u) ? 1u : nargout;
    return keel::MutArrayRef<Value>(outs.data(), keel::min(want, outs.size()));
}

void sym_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 0, 2, "sym");
    outs[0] = symCreate(args, mrOf(ctx));
}

void symfun_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 64, "symfun");
    outs[0] = symfunCreate(args, mrOf(ctx));
}

void formula_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "formula");
    outs[0] = symFormula(args[0], mrOf(ctx));
}

void argnames_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "argnames");
    outs[0] = symArgnames(args[0], mrOf(ctx));
}

void lhs_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "lhs");
    outs[0] = symLhs(args[0], mrOf(ctx));
}

void rhs_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "rhs");
    outs[0] = symRhs(args[0], mrOf(ctx));
}

void isAlways_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "isAlways");
    outs[0] = symIsAlways(args[0], mrOf(ctx));
}

void matlabFunction_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 16, "matlabFunction");
    keel::Allocator *mr = mrOf(ctx);
    keel::String src = symMatlabFunctionSource(args, mr);
    if (ctx.engine) {
        if (const ExternalFunc *s2f = ctx.engine->findExternal("str2func", ctx.env)) {
            Value sargs[1] = {Value::fromString(src, mr)};
            (*s2f)(keel::ArrayRef<Value>(sargs, 1), 1, outs, ctx);
            return;
        }
    }
    outs[0] = Value::fromString(src, mr);
}

void syms_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 64, "syms");
    keel::Array<keel::Pair<keel::String, Value>> bindings;
    symsCommand(args, bindings, mrOf(ctx));
    if (ctx.engine) {
        for (auto &kv : bindings) {
            ctx.engine->assignToCaller(0, kv.first, keel::move(kv.second));
        }
    }
    if (!outs.empty()) {
        outs[0] = Value();
    }
}

void assume_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "assume");
    if (args.size() == 1) {
        outs[0] = symAssumeCond(args[0], mrOf(ctx));
        return;
    }
    if (!(args[1].isChar() || args[1].isString())) {
        argcheck::detail::fail("assume: input 2 (domain) must be a string or character vector.", "assume", "numkit:assume:invalidDomain");
    }
    outs[0] = symAssume(args[0], args[1].toString(), mrOf(ctx));
}

void assumptions_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "assumptions");
    outs[0] = symAssumptions(args[0], mrOf(ctx));
}

void vpa_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "vpa");
    outs[0] = symVpa(args, mrOf(ctx));
}

void digits_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 0, 1, "digits");
    Value prev = symDigits(args.empty() ? Value() : args[0], mrOf(ctx));
    outs[0] = (args.size() == 1u && nargout == 0u) ? Value() : keel::move(prev);
}

void poly2sym_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "poly2sym");
    outs[0] = symPoly2sym(args, mrOf(ctx));
}

void sym2poly_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "sym2poly");
    outs[0] = symSym2poly(args, mrOf(ctx));
}

void symvar_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "symvar");
    outs[0] = symSymvar(args, mrOf(ctx));
}

void simplify_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "simplify");
    outs[0] = symSimplify(args[0], mrOf(ctx));
}

void expand_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "expand");
    outs[0] = symExpand(args[0], mrOf(ctx));
}

void factor_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "factor");
    symFactor(args[0], (args.size() >= 2u) ? args[1] : Value(), sliceOuts(outs, nargout), mrOf(ctx));
}

void collect_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "collect");
    outs[0] = symCollect(args, mrOf(ctx));
}

void coeffs_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "coeffs");
    symCoeffs(args[0], (args.size() >= 2u) ? args[1] : Value(), sliceOuts(outs, nargout), mrOf(ctx));
}

void numden_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "numden");
    symNumden(args[0], sliceOuts(outs, nargout), mrOf(ctx));
}

void partfrac_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "partfrac");
    outs[0] = symPartfrac(args, mrOf(ctx));
}

void subs_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 3, "subs");
    outs[0] = symSubs(args, mrOf(ctx));
}

void int_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 4, "int");
    outs[0] = symInt(args, mrOf(ctx));
}

void limit_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 4, "limit");
    outs[0] = symLimit(args, mrOf(ctx));
}

void taylor_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 4, "taylor");
    outs[0] = symTaylor(args, mrOf(ctx));
}

void laurent_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 5, "laurent");
    outs[0] = symLaurent(args, mrOf(ctx));
}

void mtaylor_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 4, "mtaylor");
    outs[0] = symMtaylor(args, mrOf(ctx));
}

void pade_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 3, 5, "pade");
    symPade(args[0], args[1], args[2],
            (args.size() >= 4u) ? args[3] : Value(),
            (args.size() >= 5u) ? args[4] : Value(),
            sliceOuts(outs, nargout),
            mrOf(ctx));
}

void symsum_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 4, "symsum");
    outs[0] = symSymsum(args, mrOf(ctx));
}

void finitediff_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "finitediff");
    outs[0] = symFiniteDiff(args, mrOf(ctx));
}

void eulermaclaurin_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 4, 5, "eulermaclaurin");
    outs[0] = symEulerMaclaurin(args, mrOf(ctx));
}

void solve_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 64, "solve");
    symSolve(args, sliceOuts(outs, nargout), mrOf(ctx));
}

void groebner_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "groebner");
    outs[0] = symGroebner(args, mrOf(ctx));
}

void polyreduce_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 4, "polyreduce");
    outs[0] = symPolyReduce(args, mrOf(ctx));
}

void dsolve_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 16, "dsolve");
    Value res = symDsolve(args, mrOf(ctx));
    if (nargout >= 2 && res.isStruct() && !res.isStructArray()) {
        keel::Array<keel::String> names = res.fieldNamesInOrder();
        for (keel::usize i = 1; i < names.size(); ++i) {
            keel::usize j = i;
            while (j > 0 && names[j].as_ref() < names[j - 1].as_ref()) {
                keel::swap(names[j], names[j - 1]);
                --j;
            }
        }
        const keel::usize nCopy = keel::min(keel::min(nargout, outs.size()), names.size());
        for (keel::usize i = 0; i < nCopy; ++i)
            outs[i] = res.field(names[i].as_ref());
        return;
    }
    outs[0] = keel::move(res);
}

void pdsolve_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 4, 8, "pdsolve");
    outs[0] = symPdsolve(args, mrOf(ctx));
}

void laplace_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "laplace");
    outs[0] = symLaplace(args, mrOf(ctx));
}

void ilaplace_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "ilaplace");
    outs[0] = symIlaplace(args, mrOf(ctx));
}

void fourier_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "fourier");
    outs[0] = symFourier(args, mrOf(ctx));
}

void ifourier_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "ifourier");
    outs[0] = symIfourier(args, mrOf(ctx));
}

void ztrans_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "ztrans");
    outs[0] = symZtrans(args, mrOf(ctx));
}

void iztrans_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 3, "iztrans");
    outs[0] = symIztrans(args, mrOf(ctx));
}

void rsolve_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 4, "rsolve");
    outs[0] = symRsolve(args, mrOf(ctx));
}

void latex_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "latex");
    outs[0] = symLatex(args[0], mrOf(ctx));
}

void ccode_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "ccode");
    outs[0] = symCCode(args[0], mrOf(ctx));
}

void pretty_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "pretty");
    Value s = symPretty(args[0], mrOf(ctx));
    if (nargout == 0 && ctx.engine) {
        if (const ExternalFunc *dispFn = ctx.engine->findExternal("disp", ctx.env)) {
            Value dargs[1] = {s};
            Value douts[1];
            (*dispFn)(keel::ArrayRef<Value>(dargs, 1), 0, keel::MutArrayRef<Value>(douts, 1), ctx);
        }
    } else {
        outs[0] = keel::move(s);
    }
}

void charpoly_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "charpoly");
    outs[0] = symCharpoly(args, mrOf(ctx));
}

void adjugate_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "adjugate");
    outs[0] = symAdjugate(args[0], mrOf(ctx));
}

void jordan_reg(keel::ArrayRef<Value> args, keel::usize nargout, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "jordan");
    symJordan(args[0], sliceOuts(outs, nargout), mrOf(ctx));
}

void jacobian_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "jacobian");
    outs[0] = symJacobian(args, mrOf(ctx));
}

void gradient_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "gradient");
    outs[0] = symGradient(args, mrOf(ctx));
}

void hessian_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "hessian");
    outs[0] = symHessian(args, mrOf(ctx));
}

void divergence_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "divergence");
    outs[0] = symDivergence(args[0], args[1], mrOf(ctx));
}

void curl_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "curl");
    outs[0] = symCurl(args[0], args[1], mrOf(ctx));
}

void laplacian_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "laplacian");
    outs[0] = symLaplacian(args, mrOf(ctx));
}

void wronskian_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 2, "wronskian");
    outs[0] = symWronskian(args, mrOf(ctx));
}

void potential_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "potential");
    outs[0] = symPotential(args[0], args[1], mrOf(ctx));
}

void eulerlagrange_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 4, 4, "eulerlagrange");
    outs[0] = symEulerLagrange(args, mrOf(ctx));
}

void hamiltonian_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 3, 3, "hamiltonian");
    outs[0] = symHamiltonian(args, mrOf(ctx));
}

void legendretransform_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 3, 3, "legendretransform");
    outs[0] = symLegendreTransform(args, mrOf(ctx));
}

void poissonbracket_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 4, 4, "poissonbracket");
    outs[0] = symPoissonBracket(args, mrOf(ctx));
}

void lagrangeextrema_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 3, 3, "lagrangeextrema");
    outs[0] = symLagrangeExtrema(args, mrOf(ctx));
}

void frenetserret_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "frenetserret");
    outs[0] = symFrenetSerret(args, mrOf(ctx));
}

void surfacecurvature_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 3, 3, "surfacecurvature");
    outs[0] = symSurfaceCurvature(args, mrOf(ctx));
}

void christoffel_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "christoffel");
    outs[0] = symChristoffel(args[0], args[1], mrOf(ctx));
}

void riemann_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "riemann");
    outs[0] = symRiemann(args[0], args[1], mrOf(ctx));
}

void ricci_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "ricci");
    outs[0] = symRicci(args[0], args[1], mrOf(ctx));
}

void scalarcurvature_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "scalarcurvature");
    outs[0] = symScalarCurvature(args[0], args[1], mrOf(ctx));
}

void geodesic_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 4, 4, "geodesic");
    outs[0] = symGeodesic(args, mrOf(ctx));
}

void lineintegral_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 5, 5, "lineintegral");
    outs[0] = symLineIntegral(args, mrOf(ctx));
}

void surfaceintegral_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 8, 8, "surfaceintegral");
    outs[0] = symSurfaceIntegral(args, mrOf(ctx));
}

void airyAi_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "airyAi");
    outs[0] = symElemFunc1("airyAi", args[0], mrOf(ctx));
}

void airyBi_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "airyBi");
    outs[0] = symElemFunc1("airyBi", args[0], mrOf(ctx));
}

void legendreP_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "legendreP");
    outs[0] = symElemFunc2("legendreP", args[0], args[1], mrOf(ctx));
}

void chebyshevT_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "chebyshevT");
    outs[0] = symElemFunc2("chebyshevT", args[0], args[1], mrOf(ctx));
}

void chebyshevU_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "chebyshevU");
    outs[0] = symElemFunc2("chebyshevU", args[0], args[1], mrOf(ctx));
}

void hermiteH_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "hermiteH");
    outs[0] = symElemFunc2("hermiteH", args[0], args[1], mrOf(ctx));
}

void laguerreL_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 2, 2, "laguerreL");
    outs[0] = symElemFunc2("laguerreL", args[0], args[1], mrOf(ctx));
}

void heaviside_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "heaviside");
    outs[0] = symElemFunc1("heaviside", args[0], mrOf(ctx));
}

void dirac_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "dirac");
    outs[0] = symElemFunc1("dirac", args[0], mrOf(ctx));
}

void zeta_reg(keel::ArrayRef<Value> args, keel::usize /*nargout*/, keel::MutArrayRef<Value> outs, CallContext &ctx)
{
    argcheck::checkNargin(args.size(), 1, 1, "zeta");
    outs[0] = symElemFunc1("zeta", args[0], mrOf(ctx));
}

} // namespace numkit::cas::detail

namespace numkit {

void CasLibrary::install(PluginContext &engine)
{
    engine.registerClass(cas::makeSymBuiltinClass());
    engine.registerClass(cas::makeSymfunBuiltinClass());

    engine.registerFunction("cas", "sym", &cas::detail::sym_reg);
    engine.registerFunction("cas", "symfun", &cas::detail::symfun_reg);
    engine.registerFunction("cas", "syms", &cas::detail::syms_reg);
    engine.registerVarDeclCommand(
        "syms",
        [](keel::ArrayRef<keel::StringRef> args, keel::Array<keel::String> &out) {
            auto isFlag = [](keel::StringRef s) noexcept {
                return s == "real" || s == "positive" || s == "negative"
                    || s == "nonnegative" || s == "integer" || s == "clear";
            };
            auto pushTokNames = [&](keel::StringRef raw) {
                if (raw.empty() || isFlag(raw))
                    return;
                const keel::usize lp = raw.find('(');
                if (lp == keel::kInvalidIndex) {
                    out.push_back(keel::String::from(raw));
                    return;
                }
                keel::StringRef fn = raw.substr(0, lp);
                while (!fn.empty() && fn.back() == ' ') fn.remove_suffix(1);
                if (!fn.empty())
                    out.push_back(keel::String::from(fn));
                keel::usize rp = raw.rfind(')');
                if (rp == keel::kInvalidIndex || rp <= lp) rp = raw.size();
                keel::StringRef inside = raw.substr(lp + 1, rp - lp - 1);
                keel::usize p = 0;
                while (p < inside.size()) {
                    keel::usize comma = inside.find(',', p);
                    if (comma == keel::kInvalidIndex) comma = inside.size();
                    keel::StringRef arg = inside.substr(p, comma - p);
                    while (!arg.empty() && (arg.front() == ' ' || arg.front() == '\t')) arg.remove_prefix(1);
                    while (!arg.empty() && (arg.back() == ' ' || arg.back() == '\t' || arg.back() == ')')) arg.remove_suffix(1);
                    if (!arg.empty() && !isFlag(arg))
                        out.push_back(keel::String::from(arg));
                    p = (comma < inside.size()) ? comma + 1 : inside.size();
                }
            };
            keel::String joined;
            keel::i32 depth = 0;
            for (keel::usize i = 0; i < args.size(); ++i) {
                const keel::StringRef tok = args[i];
                if (depth > 0) {
                    joined.append(tok);
                    for (char c : tok) {
                        if (c == '(') ++depth;
                        else if (c == ')') --depth;
                    }
                    if (depth <= 0) {
                        pushTokNames(joined.as_ref());
                        joined.clear();
                        depth = 0;
                    }
                    continue;
                }
                keel::i32 d = 0;
                for (char c : tok) {
                    if (c == '(') ++d;
                    else if (c == ')') --d;
                }
                if (d > 0) {
                    joined = keel::String::from(tok);
                    depth = d;
                } else {
                    pushTokNames(tok);
                }
            }
            if (!joined.empty())
                pushTokNames(joined.as_ref());
        });
    engine.registerFunction("cas", "formula", &cas::detail::formula_reg);
    engine.registerFunction("cas", "argnames", &cas::detail::argnames_reg);
    engine.registerFunction("cas", "lhs", &cas::detail::lhs_reg);
    engine.registerFunction("cas", "rhs", &cas::detail::rhs_reg);
    engine.registerFunction("cas", "isAlways", &cas::detail::isAlways_reg);
    engine.registerFunction("cas", "matlabFunction", &cas::detail::matlabFunction_reg);
    engine.registerFunction("cas", "assume", &cas::detail::assume_reg);
    engine.registerFunction("cas", "assumptions", &cas::detail::assumptions_reg);
    engine.registerFunction("cas", "vpa", &cas::detail::vpa_reg);
    engine.registerFunction("cas", "digits", &cas::detail::digits_reg);
    engine.registerFunction("cas", "poly2sym", &cas::detail::poly2sym_reg);
    engine.registerFunction("cas", "sym2poly", &cas::detail::sym2poly_reg);
    engine.registerFunction("cas", "symvar", &cas::detail::symvar_reg);
    engine.registerFunction("cas", "simplify", &cas::detail::simplify_reg);
    engine.registerFunction("cas", "expand", &cas::detail::expand_reg);
    engine.registerFunction("cas", "factor", &cas::detail::factor_reg);
    engine.registerFunction("cas", "collect", &cas::detail::collect_reg);
    engine.registerFunction("cas", "coeffs", &cas::detail::coeffs_reg);
    engine.registerFunction("cas", "numden", &cas::detail::numden_reg);
    engine.registerFunction("cas", "partfrac", &cas::detail::partfrac_reg);
    engine.registerFunction("cas", "subs", &cas::detail::subs_reg);
    engine.registerFunction("cas", "int", &cas::detail::int_reg);
    engine.registerFunction("cas", "defint", &cas::detail::int_reg);
    engine.registerFunction("cas", "limit", &cas::detail::limit_reg);
    engine.registerFunction("cas", "taylor", &cas::detail::taylor_reg);
    engine.registerFunction("cas", "laurent", &cas::detail::laurent_reg);
    engine.registerFunction("cas", "mtaylor", &cas::detail::mtaylor_reg);
    engine.registerFunction("cas", "pade", &cas::detail::pade_reg);
    engine.registerFunction("cas", "symsum", &cas::detail::symsum_reg);
    engine.registerFunction("cas", "finitediff", &cas::detail::finitediff_reg);
    engine.registerFunction("cas", "eulermaclaurin", &cas::detail::eulermaclaurin_reg);
    engine.registerFunction("cas", "solve", &cas::detail::solve_reg);
    engine.registerFunction("cas", "groebner", &cas::detail::groebner_reg);
    engine.registerFunction("cas", "polyreduce", &cas::detail::polyreduce_reg);
    engine.registerFunction("cas", "dsolve", &cas::detail::dsolve_reg);
    engine.registerFunction("cas", "pdsolve", &cas::detail::pdsolve_reg);
    engine.registerFunction("cas", "laplace", &cas::detail::laplace_reg);
    engine.registerFunction("cas", "ilaplace", &cas::detail::ilaplace_reg);
    engine.registerFunction("cas", "fourier", &cas::detail::fourier_reg);
    engine.registerFunction("cas", "ifourier", &cas::detail::ifourier_reg);
    engine.registerFunction("cas", "ztrans", &cas::detail::ztrans_reg);
    engine.registerFunction("cas", "iztrans", &cas::detail::iztrans_reg);
    engine.registerFunction("cas", "rsolve", &cas::detail::rsolve_reg);
    engine.registerFunction("cas", "latex", &cas::detail::latex_reg);
    engine.registerFunction("cas", "ccode", &cas::detail::ccode_reg);
    engine.registerFunction("cas", "pretty", &cas::detail::pretty_reg);
    engine.registerFunction("cas", "charpoly", &cas::detail::charpoly_reg);
    engine.registerFunction("cas", "adjugate", &cas::detail::adjugate_reg);
    engine.registerFunction("cas", "jordan", &cas::detail::jordan_reg);
    engine.registerFunction("cas", "jacobian", &cas::detail::jacobian_reg);
    engine.registerFunction("cas", "gradient", &cas::detail::gradient_reg);
    engine.registerFunction("cas", "hessian", &cas::detail::hessian_reg);
    engine.registerFunction("cas", "divergence", &cas::detail::divergence_reg);
    engine.registerFunction("cas", "curl", &cas::detail::curl_reg);
    engine.registerFunction("cas", "laplacian", &cas::detail::laplacian_reg);
    engine.registerFunction("cas", "wronskian", &cas::detail::wronskian_reg);
    engine.registerFunction("cas", "potential", &cas::detail::potential_reg);
    engine.registerFunction("cas", "eulerlagrange", &cas::detail::eulerlagrange_reg);
    engine.registerFunction("cas", "hamiltonian", &cas::detail::hamiltonian_reg);
    engine.registerFunction("cas", "legendretransform", &cas::detail::legendretransform_reg);
    engine.registerFunction("cas", "poissonbracket", &cas::detail::poissonbracket_reg);
    engine.registerFunction("cas", "lagrangeextrema", &cas::detail::lagrangeextrema_reg);
    engine.registerFunction("cas", "frenetserret", &cas::detail::frenetserret_reg);
    engine.registerFunction("cas", "surfacecurvature", &cas::detail::surfacecurvature_reg);
    engine.registerFunction("cas", "christoffel", &cas::detail::christoffel_reg);
    engine.registerFunction("cas", "riemann", &cas::detail::riemann_reg);
    engine.registerFunction("cas", "ricci", &cas::detail::ricci_reg);
    engine.registerFunction("cas", "scalarcurvature", &cas::detail::scalarcurvature_reg);
    engine.registerFunction("cas", "geodesic", &cas::detail::geodesic_reg);
    engine.registerFunction("cas", "lineintegral", &cas::detail::lineintegral_reg);
    engine.registerFunction("cas", "surfaceintegral", &cas::detail::surfaceintegral_reg);
    engine.registerFunction("cas", "airyAi", &cas::detail::airyAi_reg);
    engine.registerFunction("cas", "airyBi", &cas::detail::airyBi_reg);
    engine.registerFunction("cas", "legendreP", &cas::detail::legendreP_reg);
    engine.registerFunction("cas", "chebyshevT", &cas::detail::chebyshevT_reg);
    engine.registerFunction("cas", "chebyshevU", &cas::detail::chebyshevU_reg);
    engine.registerFunction("cas", "hermiteH", &cas::detail::hermiteH_reg);
    engine.registerFunction("cas", "laguerreL", &cas::detail::laguerreL_reg);
    engine.registerFunction("cas", "heaviside", &cas::detail::heaviside_reg);
    engine.registerFunction("cas", "dirac", &cas::detail::dirac_reg);
    engine.registerFunction("cas", "zeta", &cas::detail::zeta_reg);
}

} // namespace numkit
