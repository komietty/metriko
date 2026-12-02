//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_UNTANGLE_H
#define METRIKO_UNTANGLE_H
#include "metriko/common/typedef.h"
#include "metriko/solver/matrix_ops.h"

namespace metriko {
// the untangling of garanzha et al. 2021 ("foldover-free maps in 50 lines of code"): alg. 1, newton steps on the
// modified hessian of sec. 4.1, the update of eq. (6). the energy f + lambda g of eq. (1) leaves the global rotation
// free, so the convex term mu |J - I|^2 (not in the paper) keeps the map following the field
struct Untangle {
    SprsD  K;        // 4 nF x nw: the per face flattened jacobian [J00 J10 J01 J11] as a linear function of w
    VecXd  k0;       // its constant part
    VecXd  vol;      // per face area in the target metric
    double lambda;   // the shape / area trade-off of eq. (1)
    double mu;       // the weight of the alignment term

    struct Eval { double F; double Dmin; };

    // per face vol (|a|^2 / chi + lambda (D^2 + 1) / chi + mu |a - e|^2), chi(D, eps) of eq. (2)
    Eval eval(const VecXd& a, double eps, VecXd* grad, vec<Eigen::Matrix4d>* hess) const {
        const int nF = vol.size();
        double F = 0, Dmin = std::numeric_limits<double>::infinity();
        if (grad) grad->resize(4 * nF);
        if (hess) hess->resize(nF);
        for (int f = 0; f < nF; ++f) {
            const Eigen::Vector4d af = a.segment<4>(4 * f);
            const Eigen::Vector4d e(1, 0, 0, 1);
            const double D   = af(0) * af(3) - af(2) * af(1);
            if (eps == 0 && D <= 0) return {std::numeric_limits<double>::infinity(), std::min(Dmin, D)};
            const double sq  = std::sqrt(eps * eps + D * D);
            const double chi = (D + sq) / 2;
            const double chd = (1 + D / sq) / 2;   // d chi / dD
            const double s   = af.squaredNorm() + lambda * (D * D + 1);
            F += vol(f) * (s / chi + mu * (af - e).squaredNorm());
            Dmin = std::min(Dmin, D);
            if (!grad) continue;
            const Eigen::Vector4d dD(af(3), -af(2), -af(1), af(0));
            const double phD = 2 * lambda * D / chi - s * chd / (chi * chi);
            grad->segment<4>(4 * f) = vol(f) * (2 * af / chi + phD * dD + 2 * mu * (af - e));
            if (!hess) continue;
            // the hessian of Phi(a, D) with chi linearized at D (sec. 4.1)
            const double paa = 2 / chi;
            const Eigen::Vector4d paD = -2 * af * chd / (chi * chi);
            const double pDD = 2 * lambda / chi - 4 * lambda * D * chd / (chi * chi) + 2 * s * chd * chd / (chi * chi * chi);
            Eigen::Matrix4d M = paa * Eigen::Matrix4d::Identity() + paD * dD.transpose() + dD * paD.transpose() + pDD * dD * dD.transpose();
            (*hess)[f] = vol(f) * (M + 2 * mu * Eigen::Matrix4d::Identity());
        }
        return {F, Dmin};
    }

    // a newton step with a backtracking line search. returns F before and after
    std::pair<double, double> step(VecXd& w, VecXd& a, const double eps, Eigen::SimplicialLLT<SprsD>& llt, bool& analyzed) const {
        const int nF = vol.size();
        VecXd ga;
        vec<Eigen::Matrix4d> ha;
        const double F0 = eval(a, eps, &ga, &ha).F;
        vec<TripD> T;
        T.reserve(16 * nF);
        for (int f = 0; f < nF; ++f)
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) T.emplace_back(4 * f + i, 4 * f + j, ha[f](i, j));
        SprsD Ma(4 * nF, 4 * nF);
        Ma.setFromTriplets(T.begin(), T.end());
        const SprsD H = (K.transpose() * Ma * K).pruned();
        const VecXd g = K.transpose() * ga;
        if (!analyzed) { llt.analyzePattern(H); analyzed = true; }
        // positive definite in exact arithmetic (sec. 4.1): shifted when rounding breaks the factorization
        llt.factorize(H);
        for (double d = 1e-12; llt.info() != Eigen::Success && d < 1; d *= 10) {
            SprsD Hd = H;
            for (int i = 0; i < Hd.rows(); ++i) Hd.coeffRef(i, i) *= 1 + d;
            llt.factorize(Hd);
        }
        if (llt.info() != Eigen::Success) return {F0, std::numeric_limits<double>::quiet_NaN()};
        const VecXd dw = -llt.solve(g);
        double tau = 1;
        double F1 = F0;
        VecXd w1, a1;
        for (int ls = 0; ls < 60; ++ls, tau /= 2) {
            w1 = w + tau * dw;
            a1 = K * w1 + k0;
            F1 = eval(a1, eps, nullptr, nullptr).F;
            if (F1 <= F0 + 1e-4 * tau * g.dot(dw)) break;
        }
        if (F1 < F0) { w = w1; a = a1; } else F1 = F0;
        return {F0, F1};
    }

    // alg. 1: true once no face is inverted and the energy has settled
    bool solve(VecXd& w, const int max_iter) const {
        Eigen::SimplicialLLT<SprsD> llt;
        bool analyzed = false;
        double eps = 1;
        VecXd a = K * w + k0;
        double Fprev = eval(a, eps, nullptr, nullptr).F;

        constexpr int inner = 30;
        for (int k = 0; k < max_iter; ++k) {
            double F0 = 0, F1 = 0;
            for (int i = 0; i < inner; ++i) {
                const auto [f0, f1] = step(w, a, eps, llt, analyzed);
                if (i == 0) F0 = f0;
                F1 = f1;
                if (std::isnan(f1) || f0 - f1 <= 1e-4 * f0) break;
            }
            if (std::isnan(F1)) return false;
            const double Dmin  = eval(a, eps, nullptr, nullptr).Dmin;
            const double sigma = std::max(0.1, 1 - F1 / F0);
            if (Dmin < 0) { const double r = std::sqrt(Dmin * Dmin + eps * eps); eps *= 1 - sigma * r / (std::abs(Dmin) + r); }
            else          { eps *= 1 - sigma; }

            const double Fk = eval(a, eps, nullptr, nullptr).F;
            if (Dmin > 0 && Fk > (1 - 1e-3) * Fprev) return true;
            Fprev = Fk;
        }
        return false;
    }

    // from a map with no inverted face, eq. (1) itself (eps = 0) is minimized, infinite on inverted faces (sec. 2.1)
    void optimize(VecXd& w, const int max_iter, const double rel_tol) const {
        Eigen::SimplicialLLT<SprsD> llt;
        bool analyzed = false;
        VecXd a = K * w + k0;
        for (int k = 0; k < max_iter; ++k) {
            const auto [F0, F1] = step(w, a, 0., llt, analyzed);
            if (std::isnan(F1) || F0 - F1 <= rel_tol * F0) return;
        }
    }
};
}
#endif
