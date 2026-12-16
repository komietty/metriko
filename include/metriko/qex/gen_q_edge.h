//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QEX_GEN_Q_EDGE_H
#define METRIKO_QEX_GEN_Q_EDGE_H
#include <map>
#include <print>
#include "common.h"
#include "metriko/hmesh/hmloc.h"

namespace metriko::qex {
    // exact: after the consistent truncation the predicates agree in every chart (ebke et al. 2013, sec. 4)
    inline int orient_sign(const complex a, const complex b, const complex c) { return orient2d(a, b, c); }

    // closed point-in-triangle test (points on an edge or a vertex count as inside)
    inline bool is_inside_face_closed(const Face f, const complex p) {
        auto a = f.m->cfn(f.id * 3), b = f.m->cfn(f.id * 3 + 1), c = f.m->cfn(f.id * 3 + 2);
        auto s = orient_sign(a, b, c);
        if (s == 0) return false;
        return orient_sign(a, b, p) * s >= 0 &&
               orient_sign(b, c, p) * s >= 0 &&
               orient_sign(c, a, p) * s >= 0;
    }

    // does the closed segment [p,q] meet the half-open segment (a,b]?
    inline bool meets_half_open(const complex a, const complex b, const complex p, const complex q) {
        const int op = orient_sign(a, b, p), oq = orient_sign(a, b, q);
        if (op == 0 && oq == 0) { // collinear: overlap along an axis where a and b differ
            const bool ax = a.real() != b.real();
            auto co = [&](const complex x) { return ax ? x.real() : x.imag(); };
            const double s = co(b) > co(a) ? 1 : -1;
            auto t_pos = [&](const complex x) { return (co(x) - co(a)) * s > 0; };  // beyond a
            auto t_le1 = [&](const complex x) { return (co(x) - co(b)) * s <= 0; }; // not beyond b
            return (t_pos(p) || t_pos(q)) && (t_le1(p) || t_le1(q));
        }
        if (op * oq > 0) return false; // p and q strictly on one side of the ray line
        int oa = orient_sign(p, q, a);
        int ob = orient_sign(p, q, b);
        if (oa * ob > 0)        return false; // a and b strictly on one side of the edge line
        if (oa == 0 && ob != 0) return false; // the only contact is the excluded point a
        return true;
    }

    // PICK_NEXT_EDGE of Ebke et al. 2013 (Alg. 5): the edge of f other than the one entered through that
    // meets (a,b]. if two edges meet it (the ray passes through a vertex or runs along an edge), take the one
    // with fewer endpoints on the ray line, which steps around the vertex until the ray leaves properly
    inline std::optional<Half> pick_next_half(
        const complex a,
        const complex b,
        const Face f,
        const int skip_hid
    ) {
        std::optional<Half> pick;
        int best = 3;
        for (Half h: f.adjHalfs()) {
            if (h.id == skip_hid) continue;
            const complex p = h.cr_t().uv();
            const complex q = h.cr_h().uv();
            if (!meets_half_open(a, b, p, q)) continue;
            const int on_line = (orient_sign(a, b, p) == 0) + (orient_sign(a, b, q) == 0);
            if (on_line < best) { best = on_line; pick = h; }
        }
        return pick;
    }

    inline vec<Qedge> generate_q_edge(
        const Hmesh &hm,
        const VecXi &matching,
        vec<Qport> &qports
    ) {
        vec<Qedge> qedges;
        VecXc heR;
        VecXc heT;
        compute_trs_matrix(hm, matching, 4, heR, heT);

        // ports grouped by carrier for the arrival lookup
        std::map<int, vec<Qport*>> byV, byE, byF;
        for (Qport &p: qports) {
            if      (p.vid >= 0) byV[p.vid].push_back(&p);
            else if (p.eid >= 0) byE[p.eid].push_back(&p);
            else                 byF[p.fid].push_back(&p);
        }

        for (Qport &pfr: qports) {
            if (pfr.isConnected) continue;
            complex a = pfr.uv;
            complex d = pfr.dir;
            complex b = a + d;
            int fid  = pfr.fid;
            int e_in = -1;
            if (pfr.eid >= 0) { // an eqvert port starts on its own edge: never cross back over it
                Half h0 = hm.edges[pfr.eid].half();
                e_in = (h0.face().id == fid ? h0 : h0.twin()).id;
            }

            for (int step = 0; step < 1000; ++step) {
                Face f = hm.faces[fid];

                if (is_inside_face_closed(f, b)) {
                    // the target grid point lies in the closure of f: a port at b pointing back along -d, read in
                    // the chart of its own face (vertex, edge, then face q-vertices)
                    Qport* hit = nullptr;
                    for (Half h: f.adjHalfs()) {
                        if (h.cr_t().uv() != b || !byV.contains(h.tail().id)) continue;
                        complex R = 1; // the rotation from the chart of f to the one of g
                        for (Half g: h.tail().adjHalfs(h)) {
                            if (g != h) R = heR(g.twin().id) * R;
                            for (Qport* p: byV[h.tail().id])
                                if (!p->isConnected && p != &pfr && p->fid == g.face().id && p->dir == -(R * d)) { hit = p; break; }
                            if (hit) break;
                        }
                        if (hit) break;
                    }
                    if (!hit) {
                        for (Half h: f.adjHalfs()) {
                            if (orient_sign(h.cr_t().uv(), h.cr_h().uv(), b) != 0 || !byE.contains(h.edge().id)) continue;
                            for (Qport* p: byE[h.edge().id]) {
                                if (p->isConnected || p == &pfr) continue;
                                const bool own = p->fid == f.id;
                                const complex pb = own ? b : heR(h.id) * b + heT(h.id);
                                const complex pd = own ? -d : -(heR(h.id) * d);
                                if (p->uv == pb && p->dir == pd) { hit = p; break; }
                            }
                            if (hit) break;
                        }
                    }
                    if (!hit && byF.contains(fid)) {
                        for (Qport* p: byF[fid])
                            if (!p->isConnected && p != &pfr && p->uv == b && p->dir == -d) { hit = p; break; }
                    }
                    if (hit) {
                        pfr.isConnected = true;
                        hit->isConnected = true;
                        qedges.emplace_back(pfr, *hit);
                    }
                    break; // reached b: paired, or left dangling
                }

                auto nh = pick_next_half(a, b, f, e_in);
                if (!nh) break; // numerically inconsistent chart: leave dangling
                METRIKO_CHECK(!nh->twin().isBoundary(), "a q-edge reaches the mesh boundary (not handled yet)");
                auto r = heR(nh->id);
                auto t = heT(nh->id);
                a = r * a + t;
                b = r * b + t;
                d = r * d;
                fid  = nh->twin().face().id;
                e_in = nh->twin().id;
            }
        }

        for (const Qport& p: qports)
            if (!p.isConnected) std::println("[qedge] unpaired port {} (vid {}, eid {}, fid {})", p.idx, p.vid, p.eid, p.fid);

        return qedges;
    }
}
#endif
