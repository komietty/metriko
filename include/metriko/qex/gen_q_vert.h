//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QEX_GEN_Q_VERT_H
#define METRIKO_QEX_GEN_Q_VERT_H
#include "common.h"
#include "metriko/hmesh/hmloc.h"

namespace metriko::qex {
    inline void generate_q_vert(
        const Hmesh &mesh,
        vec<Qvert> &vqvs,
        vec<Qvert> &eqvs,
        vec<Qvert> &fqvs
    ) {
        // vert_q_vert: a corner exactly on a grid point (one corner suffices, the transitions are exact)
        for (Vert v: mesh.verts) {
            auto uv = v.half().next().crnr().uv();
            if (uv.real() == std::round(uv.real()) && uv.imag() == std::round(uv.imag()))
                vqvs.emplace_back(complex(std::fmod(std::abs(uv.real()), 1.), std::fmod(std::abs(uv.imag()), 1.)), v.pos(), v.id);
        }

        // edge_q_vert: a grid point exactly on the edge, strictly between its ends
        for (Edge e: mesh.edges) {
            auto uv1 = e.half().cr_t().uv();
            auto uv2 = e.half().cr_h().uv();
            if (uv1 == uv2) continue;
            const bool ax = uv1.real() != uv2.real();
            auto co = [&](const complex x) { return ax ? x.real() : x.imag(); };
            auto [minX, minY, maxX, maxY] = get_minmax_int({uv1, uv2});
            for (int x = minX; x <= maxX; x++) {
            for (int y = minY; y <= maxY; y++) {
                auto xy = complex(x, y);
                if (orient2d(uv1, uv2, xy) != 0 || !(std::min(co(uv1), co(uv2)) < co(xy) && co(xy) < std::max(co(uv1), co(uv2)))) continue;
                auto a = ((xy - uv1) / (uv2 - uv1)).real();
                eqvs.emplace_back(xy, e.lerp(a), e.id);
            }}
        }

        // face_q_vert: a grid point strictly inside a positively oriented face
        for (Face f: mesh.faces) {
            auto [c1, c2, c3] = f.crnrs();
            auto [minX, minY, maxX, maxY] = get_minmax_int({c1.uv(), c2.uv(), c3.uv()});
            for (int x = minX; x <= maxX; x++) {
            for (int y = minY; y <= maxY; y++) {
                auto c = complex(x, y);
                if (orient2d(c1.uv(), c2.uv(), c) > 0 && orient2d(c2.uv(), c3.uv(), c) > 0 && orient2d(c3.uv(), c1.uv(), c) > 0)
                    fqvs.emplace_back(c, f.uv2pos(c), f.id);
            }}
        }
    }
}
#endif
