//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include "metriko/igm/iterative_rounding/iter_rounding_untangle.h"
#include "quantize.h"

namespace metriko::igm_detail {
inline int next_corner(int h) { return h % 3 == 2 ? h - 2 : h + 1; }

// Coudert-Osmont et al. 2024, Alg. 1 line 3: lower the distortion of a valid map with every integer fixed.
// shape holds every face rotated so that the field directions are the uv axes.
inline void optimize(const MatXi& F, const vec<int>& twin, const VecXi& singular,
                     const VecXc& shape, VecXc& uv, auto valid) {
    const int nF = F.rows();
    // Cones stay. A regular vertex moves by one vector, turned into the chart of each of its corners.
    // Without cones one vertex fixes the translation.
    const int anchor = singular.any() ? -1 : F(0,0);
    vec<int> column(singular.size(), -1);
    vec<complex> turn(3 * nF);
    int n = 0;
    for (int start = 0; start < 3 * nF; ++start) {
        const int v = F(start / 3, start % 3);
        if (singular[v] || v == anchor || column[v] >= 0) continue;
        column[v] = n;
        n += 2;
        turn[start] = 1.;
        for (int h = start, g; (g = next_corner(twin[h])) != start; h = g)
            turn[g] = turn[h] * rotation(quarter_turn((uv[twin[h]] - uv[g]) / (uv[next_corner(h)] - uv[h])));
    }

    // Per face the Jacobian [J00 J10 J01 J11] relative to its shape is K w + k0.
    auto outer = [](complex z, complex g) {
        return Vec4d(z.real() * g.real(), z.imag() * g.real(), z.real() * g.imag(), z.imag() * g.imag());
    };
    vec<TripD> T;
    VecXd k0 = VecXd::Zero(4 * nF), vol(nF);
    for (int f = 0; f < nF; ++f) {
        const complex* p = &shape[3*f];
        vol[f] = cross(p[1] - p[0], p[2] - p[0]) / 2;
        for (int j = 0; j < 3; ++j) {
            const int h = 3*f + j, c = column[F(f,j)];
            // Gradient of the hat function of corner j.
            const complex g = complex(0, 1) * (p[(j+2)%3] - p[(j+1)%3]) / (2 * vol[f]);
            k0.segment<4>(4*f) += outer(uv[h], g);
            for (int k = 0; c >= 0 && k < 2; ++k) {
                const Vec4d d = outer(turn[h] * (k ? complex(0, 1) : complex(1)), g);
                for (int i = 0; i < 4; ++i) T.emplace_back(4*f + i, c + k, d[i]);
            }
        }
    }

    // A sliver of the subdivision keeps 1 % of the mean weight: otherwise the regularization lets it flip for free.
    vol = vol.cwiseMax(1e-2 * vol.mean());
    // Start below eps = 1, where large faces flip and often end in a double covering (Garanzha et al. 2022, sec. 4.2).
    VecXd w = VecXd::Zero(n);
    if (!n || !Untangle{.K = sparse(4 * nF, n, T), .k0 = k0, .vol = vol}.solve<SparseLLT<SprsD>>(w, 20, 200, 1e-2)) return;
    VecXc next = uv;
    for (int h = 0; h < 3 * nF; ++h)
        if (const int c = column[F(h/3, h%3)]; c >= 0) next[h] += turn[h] * complex(w[c], w[c+1]);
    if (valid(next)) uv = std::move(next);
}
}
