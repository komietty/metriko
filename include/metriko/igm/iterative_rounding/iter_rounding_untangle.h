//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_ITER_ROUNDING_UNTANGLE_H
#define METRIKO_ITER_ROUNDING_UNTANGLE_H
#include "metriko/common/typedef.h"
#include "metriko/solver/matrix_ops.h"

namespace metriko {
// the untangling of garanzha et al. 2021 ("foldover-free maps in 50 lines of code"): alg. 1 with the update of eq. (6),
// each eps minimized as on its line 5 (there by l-bfgs-b) by newton steps on the modified hessian of sec. 4.1. the
// energy f + lambda g of eq. (1) leaves the global rotation free, so the convex term mu |J - I|^2 (not in the paper)
// keeps the map following the field
struct Untangle {
    SprsD  K;       // 4 nF x nw: the per face flattened jacobian [J00 J10 J01 J11] as a linear function of w
    VecXd  k0;      // its constant part
    VecXd  vol;     // per face area in the target metric
    double lmd = 1; // the shape / area trade-off of eq. (1)
    double mu  = 1; // the weight of the alignment term, original

    // per face vol (|J|^2 / chi + lambda (D^2 + 1) / chi + mu |J - I|^2), D = det J and chi(D, eps) of eq. (2)
    double eval(const VecXd& a, double eps, VecXd* grad, vec<Mat4d>* hess) const {
        auto nF = vol.size();
        auto F = 0.;
        if (grad) grad->resize(4 * nF);
        if (hess) hess->resize(nF);
        for (int f = 0; f < nF; ++f) {
            Mat2d J = Eigen::Map<const Mat2d>(a.data() + 4 * f); // J_t of eq. (5), column-major
            Mat2d R = J - Mat2d::Identity();                     // not in the paper
            auto  D = J.determinant();                 // det J
            if (eps == 0 && D <= 0) return INF;        // eq. (1)
            auto sqrt  = std::sqrt(eps * eps + D * D); // eq. (2)
            auto chi   = (D + sqrt) / 2;               // eq. (2)
            auto chd   = (1 + D / sqrt) / 2;           // d chi / dD
            auto f_eps = J.squaredNorm();              // eq. (3), f
            auto g_eps = lmd * (D * D + 1);            // eq. (3), g
            F += vol(f) * ((f_eps + g_eps) / chi + mu * R.squaredNorm()); // eq. (5); mu term not in the paper

            if (!grad) continue;
            Mat2d dD; // dD/da, the cofactor matrix
            dD << J(1, 1), -J(1, 0), -J(0, 1),  J(0, 0);
            auto phD = 2 * lmd * D / chi - (f_eps + g_eps) * chd / (chi * chi); // dPhi/dD, sec. 4.1
            grad->segment<4>(4 * f) = (vol(f) * (2 * J / chi + phD * dD + 2 * mu * R)).reshaped(); // gradient of eq. (8)

            if (!hess) continue;
            // the hessian of Phi(J, D) with chi linearized at D (sec. 4.1), over the flattened J
            Vec4d j = J.reshaped(), d = dD.reshaped();
            auto  paa = 2 / chi;                    // eq. (9), M+
            Vec4d paD = -2 * j * chd / (chi * chi); // eq. (9), M+
            auto  pDD = 2 * lmd / chi - 4 * lmd * D * chd / (chi * chi) + 2 * (f_eps + g_eps) * chd * chd / (chi * chi * chi); // eq. (9), M+
            Mat4d M = paa * Mat4d::Identity() + paD * d.transpose() + d * paD.transpose() + pDD * d * d.transpose();           // eq. (9), M+- dropped
            (*hess)[f] = vol(f) * (M + 2 * mu * Mat4d::Identity()); // mu term not in the paper
        }
        return F;
    }

    // D_- of eq. (6): the smallest jacobian determinant over the faces
    static double min_det(const VecXd& a) {
        auto J = a.reshaped(4, a.size() / 4);
        return (J.row(0).cwiseProduct(J.row(3)) - J.row(2).cwiseProduct(J.row(1))).minCoeff();
    }

    // alg. 1 line 7: the modified hessian H+ (sec. 4.1) and the gradient, in w. returns F
    double compute_hessian(const VecXd& a, const double eps, SprsD& H, VecXd& g) const {
        const int nF = vol.size();
        VecXd ga;
        vec<Mat4d> ha;
        auto F = eval(a, eps, &ga, &ha); // eq. (5)
        vec<TripD> T;
        T.reserve(16 * nF);
        for (int f = 0; f < nF; ++f)
        for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            T.emplace_back(4 * f + i, 4 * f + j, ha[f](i, j));

        SprsD Ma = sparse(4 * nF, 4 * nF, T);
        H = (K.transpose() * Ma * K).pruned(); // H+, alg. 1 line 7
        g = K.transpose() * ga;                // grad F
        return F;
    }

    // alg. 1 lines 7-8: a newton step with a line search. returns F before and after
    std::pair<double, double> newton_step(VecXd& w, VecXd& a, const double eps, auto& llt, bool& analyzed) const {
        SprsD H;
        VecXd g;
        auto F0 = compute_hessian(a, eps, H, g);
        if (!analyzed) { llt.analyzePattern(H); analyzed = true; }
        llt.factorize(H); // positive definite (sec. 4.1); cholesky, not cg

        if (llt.info() != Eigen::Success) return {F0, std::numeric_limits<double>::quiet_NaN()};
        VecXd dw = -llt.solve(g); // alg. 1 line 7
        VecXd w1, a1;
        double tau = 1;
        double F1 = F0;

        for (int ls = 0; ls < 60; ++ls, tau /= 2) { // alg. 1 line 8, by armijo backtracking
            w1 = w + tau * dw;
            a1 = K * w1 + k0;
            F1 = eval(a1, eps, nullptr, nullptr);
            if (F1 <= F0 + 1e-4 * tau * g.dot(dw)) break;
        }
        if (F1 < F0) { w = w1; a = a1; } else F1 = F0;
        return {F0, F1};
    }

    // alg. 1: true once no face is inverted and the energy has settled, after polish steps on eq. (1)
    template<class LLT = Eigen::SimplicialLLT<SprsD>>
    bool solve(VecXd& w, const int max_iter, const int polish = 0, double eps = 1) const { // eps = 1: sec. 2.3
        LLT llt;
        bool analyzed = false;
        VecXd a = K * w + k0;
        double Fp = eval(a, eps, nullptr, nullptr); // for alg. 1 line 11

        constexpr int inner = 30; // not in the paper
        for (int k = 0; k < max_iter; ++k) { // alg. 1 line 2-11
            double F0 = 0, F1 = 0;
            for (int i = 0; i < inner; ++i) { // alg. 1 takes one step per k
                const auto [f0, f1] = newton_step(w, a, eps, llt, analyzed);
                if (i == 0) F0 = f0;
                F1 = f1;
                if (std::isnan(f1) || f0 - f1 <= 1e-4 * f0) break; // 1e-4 not in the paper
            }
            if (std::isnan(F1)) return false;

            double min = min_det(a);
            double sig = std::max(0.1, 1 - F1 / F0);
            if (min < 0) {
                double r = std::sqrt(min * min + eps * eps);
                eps *= 1 - sig * r / (std::abs(min) + r); // eq. (6), D_- < 0
            } else { eps *= 1 - sig; }                    // eq. (6), D_- >= 0

            double Fk = eval(a, eps, nullptr, nullptr);
            if (min > 0 && Fk > (1 - 1e-3) * Fp) { // alg. 1 line 11
                // not in the paper: polish at eps = 0, eq. (1) itself
                for (int i = 0; i < polish; ++i)
                    if (auto [f0, f1] = newton_step(w, a, 0., llt, analyzed); std::isnan(f1) || f0 - f1 <= 1e-6 * f0) break;
                return true; // alg. 1 line 12
            }
            Fp = Fk;
        }
        return false;
    }
};
}
#endif
