// src/sym_linalg_vec_geom.cpp — Symbolic linear algebra, vector calculus, variational mechanics, and differential geometry.
#include "cas_internal.hpp"
#include <numkit/cas.hpp>
#include <stem/cas/core/simplify.h>
#include <stem/cas/integrate/ratint.h>
#include <stem/cas/toolbox/algebra_calc.h>
#include <numkit/value/cell_ops.hpp>
#include <numkit/value/struct_ops.hpp>
#include <keel/array.h>

namespace numkit::cas {

namespace {

void requireMatrixSquare(keel::StringRef fn, const Value &a)
{
    if (!detail::isSymValue(a) && !a.isNumeric() && !a.isLogical()) {
        detail::casFail(keel::format("nk:{}:invalidType", fn),
                        keel::format("{}: expected symbolic or numeric matrix", fn));
    }
    if (a.dims().rows() != a.dims().cols()) {
        detail::casFail(keel::format("nk:{}:notSquare", fn),
                        keel::format("{}: matrix must be square", fn));
    }
}

void requireMatrixAny(keel::StringRef fn, const Value &a)
{
    if (!detail::isSymValue(a) && !a.isNumeric() && !a.isLogical()) {
        detail::casFail(keel::format("nk:{}:invalidType", fn),
                        keel::format("{}: expected symbolic or numeric matrix", fn));
    }
}

[[nodiscard]] keel::Array<detail::Expr> resolveCoordsOrDefaultX(detail::Ctx &c, const Value &coordsVal, const Value &exprSrc, keel::StringRef fn)
{
    if (!coordsVal.isUnset()) {
        if (!coordsVal.isCell() && (coordsVal.dims().ndims() > 2u ||
            (coordsVal.dims().rows() > 1u && coordsVal.dims().cols() > 1u))) {
            detail::casFail(keel::format("nk:{}:nonVectorVars", fn),
                            keel::format("{}: variables argument must be a vector of symbols", fn));
        }
        keel::Array<detail::Expr> vars = detail::toSymVector(coordsVal, c, fn);
        detail::eachIdx(vars.size(), [&](keel::usize i) {
            if (c.kind(vars[i]) != detail::NodeKind::Symbol ||
                stem::cas::toolbox::is_reserved_constant_symbol(c.symbol_name(vars[i]))) {
                detail::casFail(keel::format("nk:{}:invalidVar", fn),
                                keel::format("{}: variables must be symbolic variables", fn));
            }
        });
        return vars;
    }
    keel::Array<keel::String> names;
    detail::collectSymbolsFromValue(exprSrc, c, names);
    keel::Array<detail::Expr> vars;
    vars.reserve(names.size());
    keel::for_each(names.as_ref(), [&](const keel::String &nm) { vars.push_back(c.symbol(nm.as_ref())); });
    if (vars.empty())
        vars.push_back(c.symbol("x"));
    return vars;
}

} // namespace

Value det(const Value &a, keel::Allocator *mr)
{
    requireMatrixSquare("det", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const auto d = stem::cas::det(c, detail::toSymMatrix(a, c, "det"));
    if (!d.is_ok())
        detail::casFail("nk:det:notSquare", "det: matrix must be square");
    return detail::fromSymExpr(ctxPtr, *d, mr);
}

Value inv(const Value &a, keel::Allocator *mr)
{
    requireMatrixSquare("inv", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "inv");
    if (m.empty())
        return detail::fromSymMatrix(ctxPtr, m, mr);
    const auto minv = stem::cas::inv(c, m);
    if (!minv.is_ok() || minv->empty())
        detail::casFail("nk:inv:singular", "inv: symbolic matrix is singular");
    return detail::fromSymMatrix(ctxPtr, *minv, mr);
}

Value trace(const Value &a, keel::Allocator *mr)
{
    requireMatrixSquare("trace", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const auto tr = detail::toSymMatrix(a, c, "trace").trace(c);
    if (!tr.is_ok())
        detail::casFail("nk:trace:notSquare", "trace: matrix must be square");
    return detail::fromSymExpr(ctxPtr, *tr, mr);
}

Value adjugate(const Value &a, keel::Allocator *mr)
{
    requireMatrixSquare("adjugate", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "adjugate");
    if (m.empty())
        return detail::fromSymMatrix(ctxPtr, m, mr);
    const auto adj = stem::cas::adjugate(c, m);
    if (!adj.is_ok())
        detail::casFail("nk:adjugate:notSquare", "adjugate: matrix must be square");
    return detail::fromSymMatrix(ctxPtr, *adj, mr);
}

Value charpoly(const Value &a, const Value &v, keel::Allocator *mr)
{
    requireMatrixSquare("charpoly", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "charpoly");
    if (!v.isUnset()) {
        const auto cp = stem::cas::charpoly(c, m, detail::toSymExpr(v, c, "charpoly"));
        if (!cp.is_ok())
            detail::casFail("nk:charpoly:notSquare", "charpoly: matrix must be square");
        return detail::fromSymExpr(ctxPtr, *cp, mr);
    }
    const detail::Expr lam = c.symbol("__lambda_cp");
    const auto cp = stem::cas::charpoly(c, m, lam);
    if (!cp.is_ok())
        detail::casFail("nk:charpoly:notSquare", "charpoly: matrix must be square");
    const stem::cas::PolyCoeffsResult res = stem::cas::coeffs(c, *cp, lam);
    keel::Array<detail::Expr> desc;
    stem::cas::toolbox::reverse_exprs(res.dense.as_ref(), desc);
    Value outSym = detail::fromSymVector(ctxPtr, desc.as_ref(), /*column=*/false, mr);
    if (!detail::isSymValue(a))
        return detail::symToDouble(outSym, mr);
    return outSym;
}

Value rank(const Value &a, keel::Allocator *mr)
{
    requireMatrixAny("rank", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    return Value::scalar(keel::as<keel::f64>(stem::cas::rank(c, detail::toSymMatrix(a, c, "rank"))), mr);
}

void rref(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    requireMatrixAny("rref", a);
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const auto rrefRes = stem::cas::rref(c, detail::toSymMatrix(a, c, "rref"));
    if (!rrefRes.is_ok())
        detail::casFail("nk:rref:failed", "rref: symbolic row reduction failed");
    outs[0] = detail::fromSymMatrix(ctxPtr, rrefRes->matrix, mr);
    if (outs.size() >= 2u) {
        const auto &pivots = rrefRes->pivot_cols;
        Value jb = Value::matrix(1u, pivots.size(), ValueType::DOUBLE, mr);
        stem::cas::toolbox::rref_pivots_to_f64(pivots.as_ref(), keel::MutArrayRef<keel::f64>(jb.dataMut<keel::f64>(), pivots.size()));
        outs[1] = keel::move(jb);
    }
}

Value rref(const Value &a, keel::Allocator *mr)
{
    Value out;
    rref(a, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value nullspace(const Value &a, keel::Allocator *mr)
{
    requireMatrixAny("null", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "null");
    const keel::Array<detail::SymMatrix> basis = stem::cas::nullspace(c, m);
    detail::SymMatrix z;
    stem::cas::toolbox::nullspace_to_matrix(c, m.cols(), basis.as_ref(), z);
    return detail::fromSymMatrix(ctxPtr, z, mr);
}

Value linsolve(const Value &a, const Value &b, keel::Allocator *mr)
{
    requireMatrixAny("linsolve", a);
    requireMatrixAny("linsolve", b);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix ma = detail::toSymMatrix(a, c, "linsolve");
    const detail::SymMatrix mb = detail::toSymMatrix(b, c, "linsolve");
    if (ma.rows() != mb.rows())
        detail::casFail("nk:linsolve:dimMismatch", "linsolve: A and B must have the same number of rows");
    if (ma.empty() && mb.empty())
        return detail::fromSymMatrix(ctxPtr, detail::SymMatrix(ma.cols(), mb.cols()), mr);
    const auto x = stem::cas::linsolve(c, ma, mb);
    if (!x.is_ok() || (x->empty() && !ma.empty()))
        detail::casFail("nk:linsolve:singular", "linsolve: symbolic linear system is singular or inconsistent");
    return detail::fromSymMatrix(ctxPtr, *x, mr);
}

void lu(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    requireMatrixAny("lu", a);
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::LuDecomposition res = stem::cas::lu(c, detail::toSymMatrix(a, c, "lu"));
    if (!res.is_proved())
        detail::casFail("nk:lu:failed", keel::format("lu: symbolic LU decomposition failed ({})", res.reason));
    if (outs.size() <= 2u) {
        const auto pl = res.p.transpose().mul(c, res.l);
        if (!pl.is_ok())
            detail::casFail("nk:lu:failed", "lu: matrix multiplication failed");
        outs[0] = detail::fromSymMatrix(ctxPtr, *pl, mr);
        if (outs.size() >= 2u)
            outs[1] = detail::fromSymMatrix(ctxPtr, res.u, mr);
    } else {
        outs[0] = detail::fromSymMatrix(ctxPtr, res.l, mr);
        outs[1] = detail::fromSymMatrix(ctxPtr, res.u, mr);
        outs[2] = detail::fromSymMatrix(ctxPtr, res.p, mr);
    }
}

Value lu(const Value &a, keel::Allocator *mr)
{
    Value out;
    lu(a, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

void qr(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    requireMatrixAny("qr", a);
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::QrDecomposition res = stem::cas::qr(c, detail::toSymMatrix(a, c, "qr"));
    if (!res.is_proved())
        detail::casFail("nk:qr:failed", keel::format("qr: symbolic QR decomposition failed ({})", res.reason));
    outs[0] = detail::fromSymMatrix(ctxPtr, res.q, mr);
    if (outs.size() >= 2u)
        outs[1] = detail::fromSymMatrix(ctxPtr, res.r, mr);
}

Value qr(const Value &a, keel::Allocator *mr)
{
    Value out;
    qr(a, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

void eig(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    requireMatrixSquare("eig", a);
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "eig");
    if (outs.size() <= 1u) {
        const keel::Array<detail::Expr> vals = stem::cas::eigenvalues(c, m);
        outs[0] = detail::fromSymVector(ctxPtr, vals.as_ref(), /*column=*/true, mr);
        return;
    }
    const keel::Array<stem::cas::EigenPair> pairs = stem::cas::eigenvectors(c, m);
    detail::SymMatrix vOut, dOut;
    stem::cas::toolbox::eig_pairs_to_matrices(c, m.rows(), pairs.as_ref(), vOut, dOut);
    outs[0] = detail::fromSymMatrix(ctxPtr, vOut, mr);
    outs[1] = detail::fromSymMatrix(ctxPtr, dOut, mr);
}

Value eig(const Value &a, keel::Allocator *mr)
{
    Value out;
    eig(a, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

void jordan(const Value &a, keel::MutArrayRef<Value> outs, keel::Allocator *mr)
{
    requireMatrixSquare("jordan", a);
    mr = detail::resolveMr(mr);
    if (outs.empty())
        return;
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::JordanDecomposition res = stem::cas::jordan_form(c, detail::toSymMatrix(a, c, "jordan"));
    if (!res.is_proved())
        detail::casFail("nk:jordan:failed", keel::format("jordan: Jordan canonical form failed ({})", res.reason));
    if (outs.size() <= 1u) {
        outs[0] = detail::fromSymMatrix(ctxPtr, res.j, mr);
    } else {
        outs[0] = detail::fromSymMatrix(ctxPtr, res.p, mr);
        outs[1] = detail::fromSymMatrix(ctxPtr, res.j, mr);
        if (outs.size() >= 3u)
            outs[2] = detail::fromSymMatrix(ctxPtr, res.p_inv, mr);
    }
}

Value jordan(const Value &a, keel::Allocator *mr)
{
    Value out;
    jordan(a, keel::MutArrayRef<Value>(&out, 1u), mr);
    return out;
}

Value expm(const Value &a, const Value &t, keel::Allocator *mr)
{
    requireMatrixSquare("expm", a);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix m = detail::toSymMatrix(a, c, "expm");
    if (m.empty())
        return detail::fromSymMatrix(ctxPtr, m, mr);
    if (!t.isUnset()) {
        const auto phi = stem::cas::matrix_exp(c, m, detail::toSymExpr(t, c, "expm"));
        if (!phi.is_ok() || phi->empty())
            detail::casFail("nk:expm:failed", "expm: symbolic matrix exponential failed");
        return detail::fromSymMatrix(ctxPtr, *phi, mr);
    }
    const detail::Expr tSym = c.symbol("__t_expm");
    const auto phi = stem::cas::matrix_exp(c, m, tSym);
    if (!phi.is_ok() || phi->empty())
        detail::casFail("nk:expm:failed", "expm: symbolic matrix exponential failed");
    return detail::fromSymMatrix(ctxPtr, phi->subs(c, tSym, c.one()), mr);
}

Value jacobian(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> funcs = detail::toSymVector(f, c, "jacobian");
    const keel::Array<detail::Expr> vars = resolveCoordsOrDefaultX(c, v, f, "jacobian");
    return detail::fromSymMatrix(ctxPtr, stem::cas::jacobian(c, funcs, vars), mr);
}

Value gradient(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    return detail::fromSymMatrix(ctxPtr, stem::cas::gradient(c, detail::toSymExpr(f, c, "gradient"), resolveCoordsOrDefaultX(c, v, f, "gradient")), mr);
}

Value hessian(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    return detail::fromSymMatrix(ctxPtr, stem::cas::hessian(c, detail::toSymExpr(f, c, "hessian"), resolveCoordsOrDefaultX(c, v, f, "hessian")), mr);
}

Value divergence(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> fVec = detail::toSymVector(f, c, "divergence");
    const keel::Array<detail::Expr> vVec = detail::toSymVector(v, c, "divergence");
    if (fVec.size() != vVec.size() || fVec.empty())
        detail::casFail("nk:divergence:dimMismatch", "divergence: vector field F and coordinate vector vars must have the same non-zero length");
    return detail::fromSymExpr(ctxPtr, stem::cas::divergence(c, fVec, vVec), mr);
}

Value curl(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> fVec = detail::toSymVector(f, c, "curl");
    const keel::Array<detail::Expr> vVec = detail::toSymVector(v, c, "curl");
    if (fVec.size() != 3u || vVec.size() != 3u)
        detail::casFail("nk:curl:expected3D", "curl: vector field F and coordinate vector vars must have 3 components");
    return detail::fromSymMatrix(ctxPtr, stem::cas::curl(c, fVec, vVec), mr);
}

Value laplacian(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    return detail::fromSymExpr(ctxPtr, stem::cas::laplacian(c, detail::toSymExpr(f, c, "laplacian"), resolveCoordsOrDefaultX(c, v, f, "laplacian")), mr);
}

Value wronskian(const Value &f, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> funcs = detail::toSymVector(f, c, "wronskian");
    const detail::Expr var = v.isUnset() ? detail::defaultSymVar(c, f) : detail::toSymExpr(v, c, "wronskian");
    return detail::fromSymExpr(ctxPtr, stem::cas::wronskian(c, funcs, var), mr);
}

Value potential(const Value &f, const Value &v, const Value &y, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> fVec = detail::toSymVector(f, c, "potential");
    const keel::Array<detail::Expr> vVec = detail::toSymVector(v, c, "potential");
    if (fVec.empty() || fVec.size() != vVec.size())
        detail::casFail("nk:potential:dimMismatch", "potential: vector field and variable vector must have the same length");
    detail::eachIdx(vVec.size(), [&](keel::usize i) {
        if (c.kind(vVec[i]) != detail::NodeKind::Symbol)
            detail::casFail("nk:potential:invalidVar", "potential: second argument must be symbolic variables");
    });
    const stem::cas::PotentialResult res = stem::cas::scalar_potential(c, fVec.as_ref(), vVec.as_ref());
    if (!res.is_proved())
        return detail::fromSymExpr(ctxPtr, c.symbol("NaN"), mr);
    detail::Expr phi = res.phi;
    if (!y.isUnset()) {
        const keel::Array<detail::Expr> yVec = detail::toSymVector(y, c, "potential");
        if (yVec.size() != vVec.size())
            detail::casFail("nk:potential:dimMismatch", "potential: base point must have the same length as variable vector");
        const detail::Expr phi0 = stem::cas::toolbox::subs_multi_rec(c, phi, vVec.as_ref(), yVec.as_ref());
        phi = stem::cas::simplify(c, c.add({phi, c.neg(phi0)}));
    }
    return detail::fromSymExpr(ctxPtr, phi, mr);
}

Value eulerlagrange(const Value &l, const Value &t, const Value &q, const Value &qdot, const Value &ddqVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> ddq = ddqVal.isUnset() ? keel::Array<detail::Expr>{} : detail::toSymVector(ddqVal, c, "eulerlagrange");
    const stem::cas::EulerLagrangeResult res = stem::cas::euler_lagrange(
        c, detail::toSymExpr(l, c, "eulerlagrange"), detail::toSymExpr(t, c, "eulerlagrange"),
        detail::toSymVector(q, c, "eulerlagrange"), detail::toSymVector(qdot, c, "eulerlagrange"), ddq);
    return detail::fromSymVector(ctxPtr, res.equations.as_ref(), /*column=*/true, mr);
}

Value hamiltonian(const Value &h, const Value &q, const Value &p, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::HamiltonEquationsResult res = stem::cas::hamilton_equations(
        c, detail::toSymExpr(h, c, "hamiltonian"), detail::toSymVector(q, c, "hamiltonian"), detail::toSymVector(p, c, "hamiltonian"));
    if (!res.is_proved())
        detail::casFail("nk:hamiltonian:failed", keel::format("hamiltonian: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "H") = detail::fromSymExpr(ctxPtr, res.hamiltonian, mr);
    structs::fieldMut(s, "dqdt") = detail::fromSymVector(ctxPtr, res.dqdt.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "dpdt") = detail::fromSymVector(ctxPtr, res.dpdt.as_ref(), /*column=*/true, mr);
    return s;
}

Value legendretransform(const Value &l, const Value &q, const Value &dq, const Value &p, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::HamiltonEquationsResult res = stem::cas::legendre_transform(
        c, detail::toSymExpr(l, c, "legendretransform"), detail::toSymVector(q, c, "legendretransform"),
        detail::toSymVector(dq, c, "legendretransform"), detail::toSymVector(p, c, "legendretransform"));
    if (!res.is_proved())
        detail::casFail("nk:legendretransform:failed", keel::format("legendretransform: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "H") = detail::fromSymExpr(ctxPtr, res.hamiltonian, mr);
    structs::fieldMut(s, "dqdt") = detail::fromSymVector(ctxPtr, res.dqdt.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "dpdt") = detail::fromSymVector(ctxPtr, res.dpdt.as_ref(), /*column=*/true, mr);
    return s;
}

Value poissonbracket(const Value &f, const Value &g, const Value &q, const Value &p, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr out = stem::cas::poisson_bracket(
        c, detail::toSymExpr(f, c, "poissonbracket"), detail::toSymExpr(g, c, "poissonbracket"),
        detail::toSymVector(q, c, "poissonbracket"), detail::toSymVector(p, c, "poissonbracket"));
    if (out.is_null())
        detail::casFail("nk:poissonbracket:failed", "poissonbracket: q and p must have the same length");
    return detail::fromSymExpr(ctxPtr, out, mr);
}

Value lagrangeextrema(const Value &f, const Value &vars, const Value &constraintsVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> constraints = constraintsVal.isUnset() ? keel::Array<detail::Expr>{} : detail::toSymVector(constraintsVal, c, "lagrangeextrema");
    const stem::cas::LagrangeExtremaResult res = stem::cas::lagrange_extrema(
        c, detail::toSymExpr(f, c, "lagrangeextrema"), detail::toSymVector(vars, c, "lagrangeextrema"), constraints);
    if (!res.is_proved())
        detail::casFail("nk:lagrangeextrema:failed", keel::format("lagrangeextrema: {}", res.reason));
    keel::Array<detail::Expr> vals;
    vals.reserve(res.points.size());
    detail::eachIdx(res.points.size(), [&](keel::usize i) { vals.push_back(res.points[i].value); });
    return detail::fromSymVector(ctxPtr, vals.as_ref(), /*column=*/true, mr);
}

Value frenetserret(const Value &r, const Value &tVal, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::Expr t = tVal.isUnset() ? detail::defaultSymVar(c, r, "t") : detail::toSymExpr(tVal, c, "frenetserret");
    const stem::cas::FrenetSerretResult res = stem::cas::frenet_serret(c, detail::toSymVector(r, c, "frenetserret"), t);
    if (!res.is_proved())
        detail::casFail("nk:frenetserret:failed", keel::format("frenetserret: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "T") = detail::fromSymVector(ctxPtr, res.tangent.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "N") = detail::fromSymVector(ctxPtr, res.normal.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "B") = detail::fromSymVector(ctxPtr, res.binormal.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "speed") = detail::fromSymExpr(ctxPtr, res.speed, mr);
    structs::fieldMut(s, "curvature") = detail::fromSymExpr(ctxPtr, res.curvature, mr);
    structs::fieldMut(s, "torsion") = detail::fromSymExpr(ctxPtr, res.torsion, mr);
    return s;
}

Value surfacecurvature(const Value &r, const Value &u, const Value &v, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::SurfaceCurvatureResult res = stem::cas::surface_curvature(
        c, detail::toSymVector(r, c, "surfacecurvature"), detail::toSymExpr(u, c, "surfacecurvature"), detail::toSymExpr(v, c, "surfacecurvature"));
    if (!res.is_proved())
        detail::casFail("nk:surfacecurvature:failed", keel::format("surfacecurvature: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "firstForm") = detail::fromSymMatrix(ctxPtr, res.first_form, mr);
    structs::fieldMut(s, "secondForm") = detail::fromSymMatrix(ctxPtr, res.second_form, mr);
    structs::fieldMut(s, "shapeOperator") = detail::fromSymMatrix(ctxPtr, res.shape_operator, mr);
    structs::fieldMut(s, "normal") = detail::fromSymVector(ctxPtr, res.normal.as_ref(), /*column=*/true, mr);
    structs::fieldMut(s, "gaussianCurvature") = detail::fromSymExpr(ctxPtr, res.gaussian_curvature, mr);
    structs::fieldMut(s, "meanCurvature") = detail::fromSymExpr(ctxPtr, res.mean_curvature, mr);
    return s;
}

Value christoffel(const Value &g, const Value &coords, keel::Allocator *mr)
{
    requireMatrixSquare("christoffel", g);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::ChristoffelResult res = stem::cas::christoffel_symbols(
        c, detail::toSymMatrix(g, c, "christoffel"), detail::toSymVector(coords, c, "christoffel"));
    if (!res.is_proved())
        detail::casFail("nk:christoffel:failed", keel::format("christoffel: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "inverseMetric") = detail::fromSymMatrix(ctxPtr, res.inverse_metric, mr);
    Value gammaCell = cells::create(1u, res.second_kind.size(), mr);
    detail::eachIdx(res.second_kind.size(), [&](keel::usize k) {
        cells::atMut(gammaCell, k) = detail::fromSymMatrix(ctxPtr, res.second_kind[k], mr);
    });
    structs::fieldMut(s, "secondKind") = keel::move(gammaCell);
    return s;
}

Value riemann(const Value &g, const Value &coords, keel::Allocator *mr)
{
    requireMatrixSquare("riemann", g);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const stem::cas::RiemannCurvatureResult res = stem::cas::riemann_tensor(
        c, detail::toSymMatrix(g, c, "riemann"), detail::toSymVector(coords, c, "riemann"));
    if (!res.is_proved())
        detail::casFail("nk:riemann:failed", keel::format("riemann: {}", res.reason));
    Value s = structs::create(mr);
    structs::fieldMut(s, "ricci") = detail::fromSymMatrix(ctxPtr, res.ricci, mr);
    structs::fieldMut(s, "scalarCurvature") = detail::fromSymExpr(ctxPtr, res.scalar_curvature, mr);
    structs::fieldMut(s, "einstein") = detail::fromSymMatrix(ctxPtr, res.einstein, mr);
    return s;
}

Value ricci(const Value &g, const Value &coords, keel::Allocator *mr)
{
    requireMatrixSquare("ricci", g);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const detail::SymMatrix gm = detail::toSymMatrix(g, c, "ricci");
    if (gm.empty())
        return detail::fromSymMatrix(ctxPtr, gm, mr);
    const auto r = stem::cas::ricci_tensor(c, gm, detail::toSymVector(coords, c, "ricci"));
    if (!r.is_ok() || r->empty())
        detail::casFail("nk:ricci:failed", "ricci: metric is singular or dimensions do not match coordinates");
    return detail::fromSymMatrix(ctxPtr, *r, mr);
}

Value scalarcurvature(const Value &g, const Value &coords, keel::Allocator *mr)
{
    requireMatrixSquare("scalarcurvature", g);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const auto r = stem::cas::scalar_curvature(c, detail::toSymMatrix(g, c, "scalarcurvature"), detail::toSymVector(coords, c, "scalarcurvature"));
    if (!r.is_ok() || r->is_null())
        detail::casFail("nk:scalarcurvature:failed", "scalarcurvature: metric is singular or dimensions do not match");
    return detail::fromSymExpr(ctxPtr, *r, mr);
}

Value geodesic(const Value &g, const Value &coords, const Value &velVal, const Value &accVal, keel::Allocator *mr)
{
    requireMatrixSquare("geodesic", g);
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> vel = velVal.isUnset() ? keel::Array<detail::Expr>{} : detail::toSymVector(velVal, c, "geodesic");
    const keel::Array<detail::Expr> acc = accVal.isUnset() ? keel::Array<detail::Expr>{} : detail::toSymVector(accVal, c, "geodesic");
    const stem::cas::GeodesicResult res = stem::cas::geodesic_equations(
        c, detail::toSymMatrix(g, c, "geodesic"), detail::toSymVector(coords, c, "geodesic"), vel, acc);
    if (!res.is_proved())
        detail::casFail("nk:geodesic:failed", keel::format("geodesic: {}", res.reason));
    return detail::fromSymVector(ctxPtr, res.equations.as_ref(), /*column=*/true, mr);
}

Value lineintegral(const Value &f, const Value &vars, const Value &curve, const Value &t, const Value &a, const Value &b, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> vVec = detail::toSymVector(vars, c, "lineintegral");
    const keel::Array<detail::Expr> cVec = detail::toSymVector(curve, c, "lineintegral");
    const detail::Expr tSym = detail::toSymExpr(t, c, "lineintegral");
    const detail::Expr aSym = detail::toSymExpr(a, c, "lineintegral");
    const detail::Expr bSym = detail::toSymExpr(b, c, "lineintegral");
    const stem::cas::DefiniteIntegral res = (f.numel() > 1u)
        ? stem::cas::line_integral_vector(c, detail::toSymVector(f, c, "lineintegral"), vVec, cVec, tSym, aSym, bSym)
        : stem::cas::line_integral_scalar(c, detail::toSymExpr(f, c, "lineintegral"), vVec, cVec, tSym, aSym, bSym);
    if (!res.is_proved())
        detail::casFail("nk:lineintegral:failed", keel::format("lineintegral: {}", res.reason));
    return detail::fromSymExpr(ctxPtr, res.value, mr);
}

Value surfaceintegral(const Value &f, const Value &vars, const Value &surface,
                      const Value &u, const Value &u0, const Value &u1,
                      const Value &v, const Value &v0, const Value &v1, keel::Allocator *mr)
{
    mr = detail::resolveMr(mr);
    auto ctxPtr = detail::defaultCtx();
    detail::Ctx &c = *ctxPtr;
    const keel::Array<detail::Expr> vVec = detail::toSymVector(vars, c, "surfaceintegral");
    const keel::Array<detail::Expr> sVec = detail::toSymVector(surface, c, "surfaceintegral");
    const stem::cas::DefiniteBound uB{detail::toSymExpr(u, c, "surfaceintegral"), detail::toSymExpr(u0, c, "surfaceintegral"), detail::toSymExpr(u1, c, "surfaceintegral")};
    const stem::cas::DefiniteBound vB{detail::toSymExpr(v, c, "surfaceintegral"), detail::toSymExpr(v0, c, "surfaceintegral"), detail::toSymExpr(v1, c, "surfaceintegral")};
    const stem::cas::DefiniteIntegral res = (f.numel() > 1u)
        ? stem::cas::surface_integral_vector(c, detail::toSymVector(f, c, "surfaceintegral"), vVec, sVec, uB, vB)
        : stem::cas::surface_integral_scalar(c, detail::toSymExpr(f, c, "surfaceintegral"), vVec, sVec, uB, vB);
    if (!res.is_proved())
        detail::casFail("nk:surfaceintegral:failed", keel::format("surfaceintegral: {}", res.reason));
    return detail::fromSymExpr(ctxPtr, res.value, mr);
}

} // namespace numkit::cas
