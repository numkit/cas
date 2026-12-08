// src/module.cpp — Declarative plugin registration table and dynamic module entry point for numkit::cas.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <numkit/sys/bind.hpp>
#include <numkit/sys/plugin.hpp>

namespace numkit::cas {

namespace {

inline constexpr BuiltinEntry kEntries[] = {
    sys::entry<"sym", &sym, 0u>(),
    sys::entry<"symfun", &symfun, 2u>(),
    sys::entry<"syms", &syms, 1u>(),
    sys::entry<"formula", &formula>(),
    sys::entry<"argnames", &argnames>(),
    sys::entry<"lhs", &lhs>(),
    sys::entry<"rhs", &rhs>(),
    sys::entry<"isAlways", &isAlways>(),
    sys::entry<"matlabFunction", &matlabFunction, 1u>(),
    sys::entry<"assume", &assume, 1u>(),
    sys::entry<"assumptions", &assumptions>(),
    sys::entry<"vpa", &vpa, 1u>(),
    sys::entryMulti<"digits", 0u, 1u, 1u, &digits, true>(),
    sys::entry<"poly2sym", &poly2sym, 1u>(),
    sys::entry<"sym2poly", &sym2poly, 1u>(),
    sys::entry<"symvar", &symvar, 1u>(),
    sys::entry<"simplify", &simplify>(),
    sys::entry<"expand", &expand>(),
    sys::entryMulti<"factor", 1u, 2u, 2u, &factor>(),
    sys::entry<"collect", &collect, 1u>(),
    sys::entryMulti<"coeffs", 1u, 2u, 2u, &coeffs>(),
    sys::entryMulti<"numden", 1u, 1u, 2u, &numden>(),
    sys::entry<"partfrac", &partfrac, 1u>(),
    sys::entry<"subs", &subs, 2u>(),
    sys::entry<"int", &symint, 1u>(),
    sys::entry<"defint", &symint, 1u>(),
    sys::entry<"limit", &limit, 1u>(),
    sys::entry<"taylor", &taylor, 1u>(),
    sys::entry<"laurent", &laurent, 1u>(),
    sys::entry<"mtaylor", &mtaylor, 2u>(),
    sys::entryMulti<"pade", 3u, 5u, 3u, &pade>(),
    sys::entry<"symsum", &symsum, 3u>(),
    sys::entry<"finitediff", &finitediff, 1u>(),
    sys::entry<"eulermaclaurin", &eulermaclaurin, 4u>(),
    sys::entryMultiOpts<"solve", 1u, 1u, 8u, &solve>(),
    sys::entry<"groebner", &groebner, 1u>(),
    sys::entry<"polyreduce", &polyreduce, 2u>(),
    sys::entryMultiOpts<"dsolve", 1u, 1u, 16u, &dsolve>(),
    sys::entry<"pdsolve", &pdsolve, 4u>(),
    sys::entry<"laplace", &laplace, 1u>(),
    sys::entry<"ilaplace", &ilaplace, 1u>(),
    sys::entry<"fourier", &fourier, 1u>(),
    sys::entry<"ifourier", &ifourier, 1u>(),
    sys::entry<"ztrans", &ztrans, 1u>(),
    sys::entry<"iztrans", &iztrans, 1u>(),
    sys::entry<"rsolve", &rsolve, 2u>(),
    sys::entry<"latex", &latex>(),
    sys::entry<"ccode", &ccode>(),
    sys::entryMultiCtx<"pretty", 1u, 1u, 1u, &pretty, true>(),
    sys::entry<"charpoly", &charpoly, 1u>(),
    sys::entry<"adjugate", &adjugate>(),
    sys::entryMulti<"jordan", 1u, 1u, 3u, &jordan>(),
    sys::entry<"jacobian", &jacobian, 1u>(),
    sys::entry<"gradient", &gradient, 1u>(),
    sys::entry<"hessian", &hessian, 1u>(),
    sys::entry<"divergence", &divergence>(),
    sys::entry<"curl", &curl>(),
    sys::entry<"laplacian", &laplacian, 1u>(),
    sys::entry<"wronskian", &wronskian, 1u>(),
    sys::entry<"potential", &potential>(),
    sys::entry<"eulerlagrange", &eulerlagrange, 4u>(),
    sys::entry<"hamiltonian", &hamiltonian>(),
    sys::entry<"legendretransform", &legendretransform>(),
    sys::entry<"poissonbracket", &poissonbracket>(),
    sys::entry<"lagrangeextrema", &lagrangeextrema, 2u>(),
    sys::entry<"frenetserret", &frenetserret, 1u>(),
    sys::entry<"surfacecurvature", &surfacecurvature>(),
    sys::entry<"christoffel", &christoffel>(),
    sys::entry<"riemann", &riemann>(),
    sys::entry<"ricci", &ricci>(),
    sys::entry<"scalarcurvature", &scalarcurvature>(),
    sys::entry<"geodesic", &geodesic, 2u>(),
    sys::entry<"lineintegral", &lineintegral>(),
    sys::entry<"surfaceintegral", &surfaceintegral>(),
    sys::entry<"airyAi", &airyAi>(),
    sys::entry<"airyBi", &airyBi>(),
    sys::entry<"legendreP", &legendreP>(),
    sys::entry<"chebyshevT", &chebyshevT>(),
    sys::entry<"chebyshevU", &chebyshevU>(),
    sys::entry<"hermiteH", &hermiteH>(),
    sys::entry<"laguerreL", &laguerreL>(),
    sys::entry<"heaviside", &heaviside>(),
    sys::entry<"dirac", &dirac>(),
    sys::entry<"zeta", &zeta>(),
};

} // namespace

void install(PluginContext &ctx)
{
    ctx.registerClass(detail::makeSymBuiltinClass());
    ctx.registerClass(detail::makeSymfunBuiltinClass());
    ctx.registerFunctions("cas", kEntries);
    ctx.registerVarDeclCommand("syms", &detail::extractSymsVarDeclNames);
}

} // namespace numkit::cas

extern "C" NUMKIT_PLUGIN_EXPORT bool numkit_plugin_init(numkit::PluginContext &ctx)
{
    if (ctx.abiVersion() != NUMKIT_PLUGIN_ABI_VERSION)
        return false;
    numkit::cas::install(ctx);
    return true;
}
