//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QEX_SANITIZATION_H
#define METRIKO_QEX_SANITIZATION_H
#include "common.h"
#include "metriko/common/predicates.h"

namespace metriko::qex {
    // consistent truncation of ebke et al. 2013 (sec. 4, libQEx consistent_truncation): around every vertex the first
    // corner is truncated to the precision of its one-ring, put on the fixed point of the vertex transition, and
    // carried to the other corners by the transitions
    inline void sanitization(
        Hmesh& mesh,
        const VecXi& matching,
        const VecXi& singular,
        const int rosyN
    ) {
        VecXc& cfn = mesh.cfn;
        VecXc heR;
        VecXc heT;
        compute_trs_matrix(mesh, matching, rosyN, heR, heT);
        for (Vert v: mesh.verts) {
            double max_u = 0, max_t = 0;
            for (Half h: v.adjHalfs()) {
                const complex uv = cfn(h.next().crnr().id);
                const complex t  = heT(h.id);
                max_u = std::max({max_u, std::abs(uv.real()), std::abs(uv.imag())});
                max_t = std::max({max_t, std::abs(t.real()), std::abs(t.imag())});
            }
            double max_v = max_u + max_t + 1;
            max_v = std::pow(2., std::ceil(std::log2(max_v)) + 1);

            const Half h0 = v.half();
            complex& c0 = cfn(h0.next().crnr().id);
            c0 = complex((c0.real() + max_v) - max_v, (c0.imag() + max_v) - max_v);

            complex R = 1, T = 0;
            for (Half h: v.adjHalfs()) {
                if (h == h0) continue;
                R = heR(h.twin().id) * R;
                T = heR(h.twin().id) * T + heT(h.twin().id);
            }
            T = heR(h0.twin().id) * T + heT(h0.twin().id);
            R = heR(h0.twin().id) * R;
            const int r = std::lround(std::arg(R) / (PI / 2)) & 3;
            if (r == 1) c0 = complex((T.real() - T.imag()) / 2, (T.real() + T.imag()) / 2);
            if (r == 2) c0 = complex(T.real() / 2, T.imag() / 2);
            if (r == 3) c0 = complex((T.real() + T.imag()) / 2, (T.imag() - T.real()) / 2);
            // a cone of angle 2 pi k, k != 1, has no fixed point: it goes on its grid point (not in libQEx)
            if (r == 0 && singular[v.id] != 0) {
                double angle = 0;
                for (Half h: v.adjHalfs()) {
                    const complex c = cfn(h.next().crnr().id), n = cfn(h.prev().crnr().id), w = cfn(h.crnr().id);
                    angle += std::arg((w - c) / (n - c));
                }
                if (std::lround(angle / (PI / 2)) != 4) c0 = complex(std::round(c0.real()), std::round(c0.imag()));
            }

            complex u = c0;
            for (Half h: v.adjHalfs()) {
                if (h == h0) continue;
                u = heR(h.twin().id) * u + heT(h.twin().id);
                cfn(h.next().crnr().id) = u;
            }
        }
    }
}
#endif
