//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_SOLVE_QP_H
#define METRIKO_SOLVE_QP_H
#include "matrix_ops.h"
#include "sparse_solver.h"

namespace metriko {
// min 1/2 x^T H x + g^T x  s.t.  A x >= b, H positive definite, by the predictor-corrector interior point method of
// nocedal and wright, numerical optimization (2nd ed.), algorithm 16.4: slacks y = A x - b >= 0 and multipliers l >= 0,
// every newton step solved on the normal equations (H + A^T Y^-1 L A) dx = ... (16.62), the starting point by the
// heuristic of p. 484. x is the starting point and the result. returns whether the primal residual and the
// complementarity reached tol, false e.g. on an infeasible problem
// Use scaled constraints and diagonal damping for the continuous IGM solve.
// Keep the original LDLT steps and stopping criteria for iterative rounding.
template<bool scaled = false>
inline bool solve_convex_qp(const SprsD& H, const VecXd& g, SprsD A, VecXd b, VecXd& x, const int maxIter = 200, const double tol = 1e-9) {
    const int m = A.rows();
    if constexpr (scaled) {
        // every row is divided by its largest coefficient: the same set, and one tolerance fits rows of any scale
        VecXd sc = VecXd::Zero(m);
        for (const auto& [r, c, v]: nonzeros(A)) sc(r) = std::max(sc(r), std::abs(v));
        sc = (sc.array() > 0).select(sc.cwiseInverse(), 1.);
        A = sc.asDiagonal() * A;
        b = b.cwiseProduct(sc);
    }
    const SprsD At = A.transpose();
    SprsD Id(H.rows(), H.cols());
    if constexpr (scaled) Id.setIdentity();
    std::conditional_t<scaled, SparseLLT<SprsD>, SparseLDLT<SprsD>> solver;
    bool analyzed = false;
    VecXd y, l;

    // plain: without the multiples of the identity that restore definiteness where the weights l / y, spread over many
    // orders of magnitude, break cholesky down numerically (a slightly damped newton step)
    auto factorize = [&](const bool plain) {
        const SprsD M = H + At * l.cwiseQuotient(y).asDiagonal() * A;
        if (!analyzed) { solver.analyzePattern(M); analyzed = true; }
        solver.factorize(M);
        if constexpr (scaled) if (!plain && solver.info() != Eigen::Success) {
            const double d = VecXd(M.diagonal()).cwiseAbs().maxCoeff();
            for (const double reg: {1e-12, 1e-10, 1e-8, 1e-6}) {
                solver.factorize(SprsD(M + reg * d * Id));
                if (solver.info() == Eigen::Success) break;
            }
        }
        return solver.info() == Eigen::Success;
    };
    // the newton step (16.58) whose complementarity rows L dy + Y dl read r3
    auto step = [&](const VecXd& rd, const VecXd& rp, const VecXd& r3, VecXd& dx, VecXd& dy, VecXd& dl) {
        dx = solver.solve(VecXd(-rd + At * (r3 - l.cwiseProduct(rp)).cwiseQuotient(y)));
        dy = A * dx + rp;
        dl = (r3 - l.cwiseProduct(dy)).cwiseQuotient(y);
    };
    // the largest a in (0, 1] keeping v + a dv >= 0
    auto max_step = [](const VecXd& v, const VecXd& dv) {
        double a = 1;
        for (int i = 0; i < v.size(); ++i) if (dv(i) < 0) a = std::min(a, -v(i) / dv(i));
        return a;
    };

    // starting point: one affine step from (x, |A x - b|, 1), then the slacks and multipliers lifted to at least 1
    VecXd dx, dy, dl, dxa, dya, dla;
    y = (A * x - b).cwiseAbs().cwiseMax(1.);
    l = VecXd::Ones(m);
    if (!factorize(false)) return false;
    step(H * x + g - At * l, A * x - y - b, -l.cwiseProduct(y), dxa, dya, dla);
    y = (y + dya).cwiseAbs().cwiseMax(1.);
    l = (l + dla).cwiseAbs().cwiseMax(1.);

    const double bn = 1 + b.lpNorm<Eigen::Infinity>();
    // the best acceptable iterate: past it the slacks of the active rows vanish, the normal equations lose their
    // definiteness and the dual residual grows again
    VecXd xBest;
    double rdBest = INF, muMin = INF;
    int sinceBest = 0, smallSteps = 0;
    vec<double> rpHist;
    for (int it = 0; it < maxIter; ++it) {
        const VecXd Hx = H * x, Atl = At * l;
        VecXd rd = Hx + g - Atl;
        VecXd rp = A * x - y - b;
        double mu = y.dot(l) / m;
        const double rpn = rp.lpNorm<Eigen::Infinity>(), rdn = rd.lpNorm<Eigen::Infinity>();
        // the dual residual is measured relative to the terms it is the difference of
        double gn = g.lpNorm<Eigen::Infinity>();
        if constexpr (scaled) gn = std::max({gn, Hx.lpNorm<Eigen::Infinity>(), Atl.lpNorm<Eigen::Infinity>()});
        // acceptable: primal feasible and complementary
        const bool acceptable = rpn <= tol * bn && mu <= tol;
        if (acceptable && rdn <= tol * (1 + gn)) return true;
        if constexpr (scaled) {
            if (acceptable) {
                if (rdn < rdBest) { rdBest = rdn; xBest = x; sinceBest = 0; }
                else if (++sinceBest >= 5) break;
            } else {
                // infeasible: the primal residual stands still (within 10 % over 10 iterations) while the complementarity,
                // which a converging run only lowers, has grown a thousandfold over its smallest value
                muMin = std::min(muMin, mu);
                rpHist.push_back(rpn);
                if (rpHist.size() > 10 && rpn > 0.9 * rpHist[rpHist.size() - 11] && mu > 1e3 * muMin && rpn > tol * bn) return false;
            }
        }
        // an acceptable iterate on which cholesky breaks down: the dual residual is at the floor the conditioning leaves
        if (!factorize(acceptable)) {
            if constexpr (!scaled) return acceptable;
            break;
        }
        if constexpr (scaled) if (!x.allFinite() || rpn > 1e12 * bn) return false;

        // predictor: the affine scaling step, giving the centering sigma = (mu_aff / mu)^3
        step(rd, rp, -l.cwiseProduct(y), dxa, dya, dla);
        double aa = std::min(max_step(y, dya), max_step(l, dla));
        double sigma = std::pow((y + aa * dya).dot(l + aa * dla) / m / mu, 3);

        // corrector, with the second order term of the affine step
        step(rd, rp, VecXd(-l.cwiseProduct(y) - dla.cwiseProduct(dya) + VecXd::Constant(m, sigma * mu)), dx, dy, dl);
        double a = std::min(1., 0.995 * std::min(max_step(y, dy), max_step(l, dl)));
        x += a * dx;
        y += a * dy;
        l += a * dl;
        // infeasible: the steps vanish with the primal residual left standing
        if constexpr (scaled) {
            smallSteps = !acceptable && a < 1e-6 ? smallSteps + 1 : 0;
            if (smallSteps >= 4) return false;
        }
    }
    if constexpr (!scaled) return (A * x - y - b).lpNorm<Eigen::Infinity>() <= tol * bn && y.dot(l) / m <= tol;
    if (xBest.size()) x = xBest;
    return xBest.size() > 0;
}
}
#endif
