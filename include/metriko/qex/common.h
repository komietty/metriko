//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QEX_COMMON_H
#define METRIKO_QEX_COMMON_H
#include "metriko/hmesh/hmesh.h"
#include "metriko/common/utilities.h"
#include "metriko/common/predicates.h"

namespace metriko::qex {
class Qvert {
public:
    const complex uv; //
    const Row3d pos;  //
    const int sid;    // simplex id (either vid, eid or fid)

    Qvert(
        const complex uv,
        const Row3d &pos,
        const int sid
    ) : uv(uv), pos(pos), sid(sid) { }
};

class Qport {
public:
    int idx;
    int vid;
    int eid;
    int fid;
    complex uv;
    complex dir;
    Row3d pos;
    bool isConnected = false;
    int next_id = -1;
    int prev_id = -1;

    Qport(
        const int idx,
        const int vid,
        const int eid,
        const int fid,
        const complex uv,
        const complex dir,
        const Row3d &pos
    ) : idx(idx), vid(vid), eid(eid), fid(fid), uv(uv), dir(dir), pos(pos) {
    }
};

class Qedge {
public:
    const Qport &port1;
    const Qport &port2;
    Qedge(const Qport &p1, const Qport &p2) : port1(p1), port2(p2) { }
};

class Qhalf {
public:
    const Qedge &qe; //
    const int idx;   //
    const bool cano; // cannonical flag
    const Qport &port1() const { return cano ? qe.port1 : qe.port2; }
    const Qport &port2() const { return cano ? qe.port2 : qe.port1; }
    Qhalf(const Qedge &qe, const int idx, const bool cano) : qe(qe), idx(idx), cano(cano) { }
};

class Qface {
public:
    vec<Qhalf> qhalfs;
};

// the transition of every halfedge as in libQEx (extract_transition_functions): the rotation from the two images of
// the edge (from the matching where one is degenerate), the translation rounded, the exact inverse for the twin
inline void compute_trs_matrix(
    const Hmesh &hm,
    const VecXi &matching,
    const int rosyN,
    VecXc &heR,
    VecXc &heT
) {
    heR.resize(hm.nH);
    heT.resize(hm.nH);
    for (Edge e: hm.edges) {
        Half h = e.half();
        if (h.twin().isBoundary()) { heR(h.id) = 1; heT(h.id) = 0; heR(h.twin().id) = 1; heT(h.twin().id) = 0; continue; }
        const complex l0 = h.cr_t().uv();        // tail of h in its face
        const complex l1 = h.cr_h().uv();        // head of h in its face
        const complex r0 = h.twin().cr_h().uv(); // tail of h in the twin's face
        const complex r1 = h.twin().cr_t().uv(); // head of h in the twin's face
        int m = l0 != l1 && r0 != r1 ? std::lround(std::arg((r1 - r0) / (l1 - l0)) / (PI / 2)) : matching[e.id];
        m = (m % rosyN + rosyN) % rosyN;
        const complex r  = get_quater_rot(m);
        const complex t0 = r0 - r * l0;
        const complex t  = complex(std::round(t0.real()), std::round(t0.imag()));
        heR(h.id)        = r;
        heT(h.id)        = t;
        heR(h.twin().id) = std::conj(r);
        heT(h.twin().id) = -(std::conj(r) * t);
    }
}

inline complex nearby_grid(const complex a) {
    return {std::round(a.real()), std::round(a.imag())};
}

inline double nearby_grid(double x, double dir) {
    if (dir == 0) return x;
    double f = abs(fmod(x, 1.));
    if (f < EPS || 1 - f < EPS) x += dir * EPS;
    x = dir > 0 ? std::ceil(x) : std::floor(x);
    return x;
}

inline complex nearby_grid(complex uv, complex dir) {
    return {
        nearby_grid(uv.real(), dir.real()),
        nearby_grid(uv.imag(), dir.imag())
    };
}
}
#endif
