//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_CONVEX_ORIENTATION_H
#define METRIKO_CONVEX_ORIENTATION_H
#include <numbers>
#include "metriko/common/typedef.h"

namespace metriko {
// the conservative convex consistent orientation of bommes et al. 2013, sec. 3.1: a triangle (u0, u1, u2) is kept
// positively oriented by keeping every ui inside the sector Si of a trisector centered at m = sum ai ui, eq. (4). the
// trisector is taken from the reference triangle: m at its first fermat point, the rays si bisecting the directions to
// the vertices. triangles with a reference angle above 100 degrees are virtually split along the altitude of that
// angle (fig. 4, right). the map being linear on a face, ui - m = J (pi - pm) for the jacobian J of the face relative
// to its reference corners pi: the conditions are rows over J, the same for a split triangle
struct ConvexOrientation {
    SprsD L;     // rows over the per face jacobian, flattened [J00 J10 J01 J11]
    VecXd rhs;   // L J >= rhs

    // ref: per face the reference corners [p0 p1 p2], ccw
    explicit ConvexOrientation(const MatXd& ref) {
        using V2 = Eigen::Vector2d;
        using Tri = std::array<V2, 3>;
        const int nF = ref.rows();

        // the triangles the conditions are posed on: the reference triangles, virtually split at an angle above 100
        // degrees. a degenerate reference triangle is left unconstrained
        vec<std::pair<int, Tri>> subs;
        for (int f = 0; f < nF; ++f) {
            Tri p;
            for (int i = 0; i < 3; ++i) p[i] = ref.row(f).segment<2>(2 * i);
            const double area = (p[1] - p[0]).x() * (p[2] - p[0]).y() - (p[1] - p[0]).y() * (p[2] - p[0]).x();
            if (!(area > 0) || !std::isfinite(area)) continue;
            int big = -1;
            for (int i = 0; i < 3; ++i) {
                const V2 e1 = p[(i + 1) % 3] - p[i], e2 = p[(i + 2) % 3] - p[i];
                if (std::acos(std::clamp(e1.normalized().dot(e2.normalized()), -1., 1.)) > 100. / 180. * std::numbers::pi) big = i;
            }
            if (big < 0) { subs.emplace_back(f, p); continue; }
            const V2 &a = p[big], &b = p[(big + 1) % 3], &c = p[(big + 2) % 3];
            const V2 d = b + (a - b).dot(c - b) / (c - b).squaredNorm() * (c - b); // the foot of the altitude
            subs.emplace_back(f, Tri{a, b, d});
            subs.emplace_back(f, Tri{a, d, c});
        }

        // eq. (4): 2 epsilon bounds the distance between two vertices of the same triangle from below, epsilon being 1%
        // of the smallest reference edge length
        double eps = std::numeric_limits<double>::infinity();
        for (const auto& [f, p]: subs) for (int i = 0; i < 3; ++i) eps = std::min(eps, 0.01 * (p[(i + 1) % 3] - p[i]).norm());

        vec<TripD> T;
        vec<double> r;
        auto perp = [](const V2& s) { return V2(-s.y(), s.x()); };
        for (const auto& [f, p]: subs) {
            // the first fermat point: barycentric a csc(A + pi/3) : b csc(B + pi/3) : c csc(C + pi/3)
            Eigen::Vector3d bc;
            for (int i = 0; i < 3; ++i) {
                const V2 e1 = p[(i + 1) % 3] - p[i], e2 = p[(i + 2) % 3] - p[i];
                const double ang = std::atan2(e1.x() * e2.y() - e1.y() * e2.x(), e1.dot(e2));
                bc(i) = (p[(i + 1) % 3] - p[(i + 2) % 3]).norm() / std::sin(ang + std::numbers::pi / 3);
            }
            bc /= bc.sum();
            const V2 m = bc(0) * p[0] + bc(1) * p[1] + bc(2) * p[2];
            std::array<V2, 3> dir;
            for (int i = 0; i < 3; ++i) dir[i] = (p[i] - m).normalized();
            for (int i = 0; i < 3; ++i) {
                const V2 si  = (dir[(i + 2) % 3] + dir[i]).normalized();   // the ray between u(i-1) and ui
                const V2 si1 = (dir[i] + dir[(i + 1) % 3]).normalized();   // the ray between ui and u(i+1)
                for (const V2 n: {perp(si), V2(-perp(si1))}) {
                    const V2 q = p[i] - m;
                    const double delta = 1 / q.dot(n);   // normalizes the reference value to 1
                    for (int a = 0; a < 2; ++a) for (int c = 0; c < 2; ++c) T.emplace_back(r.size(), 4 * f + a + 2 * c, delta * n(a) * q(c));
                    r.push_back(delta * eps);
                }
            }
        }
        L.resize(r.size(), 4 * nF);
        L.setFromTriplets(T.begin(), T.end());
        rhs = Eigen::Map<VecXd>(r.data(), r.size());
    }
};
}
#endif
