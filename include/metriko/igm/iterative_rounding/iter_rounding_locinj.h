//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_ITER_ROUNDING_LOCINJ_H
#define METRIKO_ITER_ROUNDING_LOCINJ_H
#include <functional>
#include <igl/slice.h>
#include "metriko/common/typedef.h"
#include "metriko/common/utilities.h"
#include "metriko/solver/matrix_ops.h"
#include "metriko/solver/solve_qp.h"
#include "iter_rounding_init.h"
#include "iter_rounding_untangle.h"

namespace metriko {
// the conservative convex consistent orientation of bommes et al. 2013, sec. 3.1: a face stays positively oriented while
// every corner ui stays in its sector of a trisector centered at m, eq. (4). m is the first fermat point of the
// reference triangle, where the directions ei to its corners are 120 degrees apart, so the ray bisecting the sectors
// of ui and ui+1 is -ei+2. a reference with an angle above 100 degrees is virtually split along the altitude of that
// angle (fig. 4, right). the map being linear on a face, ui - m = J (pi - m) for its jacobian J relative to the
// reference corners pi: every condition is a row of L over J, flattened [J00 J10 J01 J11], with L J >= rhs. a
// degenerate reference is left unconstrained
inline void convex_orientation(const MatXc& ref, SprsD& L, VecXd& rhs) {
    vec<TripD> T;
    vec<double> r;   // per row its normalization delta: the right hand side is delta epsilon
    auto eps = INF;

    std::function<void(int, Row3c)> pose = [&](int f, Row3c p) {
        Vec3d a, w;  // the angles, and the first fermat point in barycentric coordinates a csc(A + pi/3) : ...
        auto p_nxt = [&p](int i) { return p[(i + 1) % 3]; };
        auto p_prv = [&p](int i) { return p[(i + 2) % 3]; };
        for (int i = 0; i < 3; ++i) {
            a(i) = std::arg((p_prv(i) - p[i]) / (p_nxt(i) - p[i]));
            w(i) = std::abs(p_prv(i) - p_nxt(i)) / std::sin(a(i) + PI / 3);
        }
        if (int k; a.maxCoeff(&k) > 100. / 180. * PI) { // split at the foot d of the altitude
            auto b = p_nxt(k);
            auto c = p_prv(k);
            auto d = b + (c - b) * std::real((p[k] - b) / (c - b));
            pose(f, {p[k], b, d});
            pose(f, {p[k], d, c});
            return;
        }
        for (int i = 0; i < 3; ++i) eps = std::min(eps, 0.01 * std::abs(p_nxt(i) - p[i]));

        auto m = w.dot(p) / w.sum();
        for (int i = 0; i < 3; ++i) {
            auto q = p[i] - m;
            for (auto n: {complex(0, -1) * normalize(p_nxt(i) - m), complex(0, 1) * normalize(p_prv(i) - m)}) {
                auto d = 1 / dot(q, n); // normalizes the reference value to 1
                for (int c = 0; c < 2; ++c) {
                    auto v = d * n * (c == 0 ? q.real() : q.imag()); // on J0c and J1c
                    T.emplace_back(r.size(), 4 * f + 2 * c,     v.real());
                    T.emplace_back(r.size(), 4 * f + 2 * c + 1, v.imag());
                }
                r.push_back(d);
            }
        }
    };

    for (int f = 0; f < ref.rows(); ++f)
        if (cross(ref(f, 1) - ref(f, 0), ref(f, 2) - ref(f, 0)) > 0) pose(f, ref.row(f));

    // 2 epsilon bounds the distance between two vertices of the same triangle from below, epsilon being 1% of the
    // smallest reference edge length (of the triangles the conditions are written on, the split ones included)
    L = sparse(r.size(), 4 * ref.rows(), T);
    rhs = eps * Eigen::Map<VecXd>(r.data(), r.size());
}

// the locally injective map closest to the field under the pinned values. false if none is found
template<bool continuous = false>
inline bool integrate_locinj(
    const NaiveIntegration& ni,
    const VecXi& fixedIdcs,
    const VecXd& fixedVals,
    const SprsD& weightMatrix,
    const double length,
    const VecXd& field, // intrinsic field
    const MatXc& crnrP, // per face its corners in the face basis
    const int N,
    const int nF,
    const std::function<bool(const VecXd& x)>& iter_cb,
    const bool untangle, // iterative rounding falls back immediately, continuous maps retry in a separate pass
    VecXd& fullx,
    const VecXd& turn = {} // optional per-face rotation of the reference gradients
) {
    // bommes et al. 2013, sec. 3.1 and step 1 of sec. 3.4: the poisson energy minimized under the conservative
    // convex orientation constraints (4), with the reference triangles given by the field. x = UFull (xp + Z w)
    SprsD Wn = weightMatrix / VecXd(weightMatrix.diagonal()).mean();
    SprsD constMat(fixedIdcs.size(), ni.UFull.cols());
    igl::slice(ni.UFull, fixedIdcs, 1, constMat);
    VecXd xp;
    SprsD Z = sparse_null_space(constMat, fixedVals, xp);
    if ((constMat * xp - fixedVals).cwiseAbs().maxCoeff() > 1e-6) return false; // contradicting pins
    SprsD E = ni.X2F.transpose() * Wn * ni.X2F * length;
    VecXd f = ni.X2F.transpose() * Wn * field;
    SprsD H = (Z.transpose() * E * Z).pruned();
    VecXd g = Z.transpose() * (E * xp - f);

    // per face the jacobian J T^-1 relative to the field, T the gradients the field asks for, as K w + k0; the
    // reference triangle, the corners mapped by T, and its area
    MatXc ref(nF, 3);
    VecXd vol(nF);
    vec<TripD> aT;
    for (int t = 0; t < nF; ++t) {
        Mat2d Tm;
        Tm << field(2 * N * t + 0), field(2 * N * t + 1),
              field(2 * N * t + 2), field(2 * N * t + 3);
        Tm /= length;
        if (turn.size()) Tm = Tm * Eigen::Rotation2Dd(-turn(t)).toRotationMatrix();
        Mat2d Ti = Tm.inverse();
        for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c)
        for (int q = 0; q < 2; ++q)
            aT.emplace_back(4 * t + r + 2 * c, 2 * N * t + 2 * r + q, Ti(q, c));

        for (int j = 0; j < 3; ++j) ref(t, j) = crnrP(t, j).real() * complex(Tm(0, 0), Tm(1, 0)) + crnrP(t, j).imag() * complex(Tm(0, 1), Tm(1, 1));

        vol(t) = cross(ref(t, 1) - ref(t, 0), ref(t, 2) - ref(t, 0)) / 2;
    }
    SprsD At = sparse(4 * nF, ni.X2F.rows(), aT);
    SprsD K  = (At * ni.X2F * Z).pruned();
    VecXd k0 = At * (ni.X2F * xp);
    SprsD L;
    VecXd rhs;
    convex_orientation(ref, L, rhs);
    SprsD A = (L * K).pruned();
    VecXd b = rhs - L * k0;

    // the poisson solution under the pinned values
    std::conditional_t<continuous, SparseLLT<SprsD>, Eigen::SimplicialLLT<SprsD>> llt(H);
    if (llt.info() != Eigen::Success) return false;
    VecXd w0 = llt.solve(-g);
    if (!w0.allFinite()) return false;
    VecXd w = w0;

    // sec. 3.4, lazy constraints: start without conditions (4); while an inactive one is violated, add every
    // inactive one whose normalized value is below 0.5 and solve again
    vec active(A.rows(), false);
    int nActive = 0;
    bool ok = !(continuous && untangle);
    while (ok) {
        VecXd r = A * w - b;
        bool violated = false;
        for (int i = 0; i < r.size(); ++i) if (!active[i] && r(i) < 0) violated = true;
        if (!violated) break;
        vec<TripD> T;
        for (int i = 0;        i < r.size(); ++i) if (!active[i] && r(i) < 0.5) { active[i] = true; ++nActive; }
        for (int i = 0, k = 0; i < r.size(); ++i) if (active[i]) T.emplace_back(k++, i, 1.);
        SprsD S = sparse(nActive, A.rows(), T);
        ok = solve_convex_qp<continuous>(H, g, SprsD(S * A), VecXd(S * b), w);
    }
    fullx = ni.UFull * (xp + Z * w);

    if (ok && iter_cb(fullx)) return true;
    if (!untangle) return false;

    // the conditions (4) are a conservative convexification around the field: they can exclude maps that do
    // exist (campen et al. 2019). failing them, the poisson solution is untangled instead by the penalty
    // method of garanzha et al. 2021 (iter_rounding_untangle.h, with the alignment term stated there), the same seamless
    // constraints holding through x = UFull (xp + Z w)
    w  = w0;
    ok = Untangle{.K=K, .k0=k0, .vol=vol}.solve(w, 2000, 200);
    fullx = ni.UFull * (xp + Z * w);
    return ok && iter_cb(fullx);
}
}
#endif
