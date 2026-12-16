//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QEX_GEN_Q_PORT_H
#define METRIKO_QEX_GEN_Q_PORT_H
#include "common.h"
#include "metriko/hmesh/hmloc.h"

namespace metriko::qex {
    inline void generate_eqvert_qport(
        const Hmesh &mesh,
        const vec<Qvert> &eqverts,
        vec<Qport> &qports
    ) {
        for (const Qvert &qv: eqverts) {
            vec<std::pair<double, Qport>> ps;
            Edge e = mesh.edges[qv.sid];
            for (const Half h: vec{e.half(), e.half().twin()}) {
                auto c1  = h.next().crnr();
                auto c2  = h.prev().crnr();
                auto uv1 = c1.uv();
                auto uv2 = c2.uv();
                Row3d p1 = c1.pos();
                Row3d p2 = c2.pos();
                auto uv  = nearby_grid(lerp(uv1, uv2, (qv.pos - p1).norm() / (p2 - p1).norm())); // the grid point in this chart

                for (int i = 0; i < 4; i++) {
                    auto d  = get_quater_rot(i);
                    const int o = orient2d(uv1, uv2, uv + d);

                    if (o == 0 ?
                        !h.isCanonical() : // if collinear, always non cano face will be skipped
                        o < 0              // if not collinear dir must be inside face otherwise skipped
                    ) continue;

                    double k = std::arg(d / (uv2 - uv1)); // angle from the edge: [0, pi] in this chart
                    if (k < 0) k += TwoPI;                // exact anti-parallel may yield -pi
                    ps.emplace_back((h.isCanonical() ? 0 : PI) + k, Qport(-1, -1, e.id, h.face().id, uv, d, qv.pos));
                }
            }

            METRIKO_CHECK(ps.size() == 4, "edge {}: {} ports at the q-vert", e.id, ps.size());
            rg::sort(ps, {}, [](const auto& p) { return p.first; });

            const int s = ps.size();
            for (int i = 0; i < s; i++) { ps[i].second.idx = qports.size() + i; }
            for (int i = 0; i < s; i++) {
                ps[i].second.prev_id = ps[(i - 1 + s) % s].second.idx;
                ps[i].second.next_id = ps[(i + 1    ) % s].second.idx;
                qports.push_back(ps[i].second);
            }
        }
    }

    inline void generate_fqvert_qport(
        const Hmesh &mesh,
        const vec<Qvert> &fqverts,
        vec<Qport> &qports
    ) {
        for (const Qvert &qv: fqverts) {
            Face f = mesh.faces[qv.sid];
            for (int i = 0; i < 4; i++) {
                qports.emplace_back(qports.size(), -1, -1, f.id, qv.uv, get_quater_rot(i), qv.pos);
            }
            for (int i = 0; i < 4; i++) {
                int l = qports.size();
                qports[l - i - 1].next_id = qports[l - (i - 1 + 4) % 4 - 1].idx;
                qports[l - i - 1].prev_id = qports[l - (i + 1 + 4) % 4 - 1].idx;
            }
        }
    }

    inline void generate_vqvert_qport(
        const Hmesh &mesh,
        const vec<Qvert> &vqverts,
        vec<Qport> &qports
    ) {
        for (const Qvert &qv: vqverts) {
            vec<std::pair<double, Qport>> ps;
            auto acc = 0.;
            auto v = mesh.verts[qv.sid];
            for (Crnr c: v.adjCrnrs()) {
                auto uv1 = c.uv();
                auto uv2 = c.next().uv();
                auto uv3 = c.prev().uv();
                for (int i = 0; i < 4; i++) {
                    auto d  = get_quater_rot(i);
                    bool f1 = orient2d(uv1, uv2, uv1 + d) > 0 && orient2d(uv1, uv3, uv1 + d) < 0;
                    bool f2 = orient2d(uv1, uv2, uv1 + d) == 0;
                    bool f3 = dot(uv2 - uv1, d) > 0;
                    if (f1 || (f2 && f3)) {
                        ps.emplace_back(
                            acc + std::arg(d / (uv2 - uv1)),
                            Qport{-1, v.id, -1, c.face().id, uv1, d, qv.pos}
                        );
                    }
                }
                acc += std::arg((uv3 - uv1) / (uv2 - uv1));
            }

            rg::sort(ps, {}, [](const auto& p) { return p.first; });

            const int s = ps.size();
            for (int i = 0; i < s; i++) { ps[i].second.idx = qports.size() + i; }
            for (int i = 0; i < s; i++) {
                ps[i].second.prev_id = ps[(i - 1 + s) % s].second.idx;
                ps[i].second.next_id = ps[(i + 1    ) % s].second.idx;
                qports.push_back(ps[i].second);
            }
        }
    }
}
#endif
