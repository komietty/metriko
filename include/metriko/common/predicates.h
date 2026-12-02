//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_PREDICATES_H
#define METRIKO_PREDICATES_H
#include <cmath>
#include "typedef.h"

namespace metriko {
// Todo: still using epsilon predicates... consider using strict predicates
inline double orientation(
    const complex pa,
    const complex pb,
    const complex pc
) {
    double acx = pa.real() - pc.real();
    double bcx = pb.real() - pc.real();
    double acy = pa.imag() - pc.imag();
    double bcy = pb.imag() - pc.imag();
    return acx * bcy - acy * bcx;
}

// the exact sign of orientation(pa, pb, pc): a floating point filter (the error bound A of shewchuk 1997), and where
// it cannot decide, the determinant as an exact expansion: every difference split into its rounded value and error,
// every product into its value and error by fma, all summed by grow-expansion, the sign that of the largest term
inline int orient2d(const complex pa, const complex pb, const complex pc) {
    const double acx = pa.real() - pc.real(), bcx = pb.real() - pc.real();
    const double acy = pa.imag() - pc.imag(), bcy = pb.imag() - pc.imag();
    const double l = acx * bcy, r = acy * bcx, det = l - r;
    const double bound = 3.3306690738754716e-16 * (std::abs(l) + std::abs(r));
    if (det >  bound) return  1;
    if (det < -bound) return -1;

    auto two_sum  = [](double a, double b, double& x, double& y) { x = a + b; const double bv = x - a; const double av = x - bv; y = (a - av) + (b - bv); };
    auto diff_err = [](double a, double b, double x) { const double bv = a - x; const double av = x + bv; return (a - av) + (bv - b); };
    const double dx[4] = {acx, diff_err(pa.real(), pc.real(), acx), bcx, diff_err(pb.real(), pc.real(), bcx)};
    const double dy[4] = {acy, diff_err(pa.imag(), pc.imag(), acy), bcy, diff_err(pb.imag(), pc.imag(), bcy)};
    double e[32];
    int n = 0;
    auto grow = [&](double b) { double q = b; for (int i = 0; i < n; ++i) two_sum(q, e[i], q, e[i]); e[n++] = q; };
    for (int i = 0; i < 2; ++i)
    for (int j = 2; j < 4; ++j) {
        const double p = dx[i] * dy[j], q = dy[i] * dx[j];
        grow( p); grow( std::fma(dx[i], dy[j], -p));
        grow(-q); grow(-std::fma(dy[i], dx[j], -q));
    }
    for (int i = n - 1; i >= 0; --i) if (e[i] != 0) return e[i] > 0 ? 1 : -1;
    return 0;
}

// Todo: consider using side_distance or side_ratio
inline bool is_collinear(
    const complex pa,
    const complex pb,
    const complex pc,
    const double eps = EPS
) {
    double o = orientation(pa, pb, pc);
    return abs(o) < eps;
}

// Todo: consider using side_distance or side_ratio
inline bool is_points_into(
    const complex p1,
    const complex p2,
    const complex p3,
    const complex uv,
    const double eps = EPS
) {
    return orientation(p1, p2, uv) > eps && orientation(p1, p3, uv) < -eps;
}

// Todo: consider using side_distance or side_ratio
inline bool is_inside_triangle(
    const complex pa,
    const complex pb,
    const complex pc,
    const complex uv
) {
    return orientation(pa, pb, uv) > EPS &&
           orientation(pb, pc, uv) > EPS &&
           orientation(pc, pa, uv) > EPS;
}

inline double side_distance(
    const complex a,
    const complex b,
    const complex p
) {
    return orientation(a, b, p) / std::abs(b - a);
}

inline double side_ratio(
    const complex a,
    const complex b,
    const complex p
) {
    return orientation(a, b, p) / std::norm(b - a);
}

inline bool is_inside_segment(
    const complex a,
    const complex b,
    const complex p
) {
    auto ab = b - a;
    auto ap = p - a;
    auto l  = std::abs(ab); if (l < EPS) return false;
    auto d  = (ab.real() * ap.real() + ab.imag() * ap.imag()) / (l * l);
    return std::abs(side_ratio(a, b, p)) < EPS && d > EPS && d < 1 - EPS;
}
}
#endif
