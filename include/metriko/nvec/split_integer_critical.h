//
// Copyright (C) 2026 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_SPLIT_INTEGER_CRITICAL_H
#define METRIKO_SPLIT_INTEGER_CRITICAL_H
#include "face_rosy_field.h"

namespace metriko::igm_detail {
struct SplitField {
    std::unique_ptr<Hmesh> mesh;
    std::unique_ptr<FaceRosyField> field;
};

// Bommes et al. 2013, sec. 3.2. In a triangle with three singular corners
// split the edge opposite an angle above 110 degrees, longest edges first.
inline SplitField split_integer_critical(const FaceRosyField& field) {
    const Hmesh& m = field.mesh;
    vec<Half> critical;
    for (Face f: m.faces) {
        if (rg::any_of(f.verts(), [&](Vert v) { return !field.singular(v.id); })) continue;
        for (Half h: f.adjHalfs()) {
            const double cosine = -h.vec().normalized().dot(h.prev().vec().normalized());
            if (cosine < std::cos(110. * PI / 180.)) critical.push_back(h.next());
        }
    }
    if (critical.empty()) return {};
    rg::sort(critical, std::greater{}, &Half::len);

    // Splitting introduces a regular vertex, so only original, untouched
    // triangles can still be critical. Their neighbours may already be split.
    MatXd V = m.pos;
    MatXi F = m.idx;
    V.conservativeResize(m.nV + critical.size(), 3);
    F.conservativeResize(m.nF + 2 * critical.size(), 3);
    VecXi parent = VecXi::LinSpaced(F.rows(), 0, F.rows() - 1);
    vec<vec<int>> children(m.nF);
    int nV = m.nV, nF = m.nF;
    for (Half h: critical) {
        if (!children[h.face().id].empty()) continue;
        V.row(nV) = h.lerp(0.5);
        for (Half side: {h, h.twin()}) {
            const int p = side.face().id, a = side.tail().id, b = side.head().id;
            auto& faces = children[p];
            if (faces.empty()) faces.push_back(p);
            for (int f: faces) {
                int j = 0;
                while (j < 3 && (F(f, j) != a || F(f, (j + 1) % 3) != b)) ++j;
                if (j == 3) continue;
                const int c = F(f, (j + 2) % 3);
                F.row(f) << a, nV, c;
                F.row(nF) << nV, b, c;
                parent(nF) = p;
                faces.push_back(nF++);
                break;
            }
        }
        ++nV;
    }

    SplitField out;
    out.mesh = std::make_unique<Hmesh>(V.topRows(nV), F.topRows(nF));
    out.field = std::make_unique<FaceRosyField>(*out.mesh, 4);
    auto& split = *out.field;
    split.singular = VecXi::Zero(nV);
    split.singular.head(m.nV) = field.singular;
    split.field.resize(nF, 4);
    for (Face f: split.mesh.faces) {
        const Face p = m.faces[parent(f.id)];
        for (int i = 0; i < 4; ++i) {
            const complex d = field.field(p.id, i);
            const Row3d direction = d.real() * p.basisX() + d.imag() * p.basisY();
            split.field(f.id, i) = {direction.dot(f.basisX()), direction.dot(f.basisY())};
        }
    }
    // New edges within a parent have zero rotation. Other edges inherit the
    // parent's rotation and matching, with their direction taken into account.
    split.matching = VecXi::Zero(split.mesh.nE);
    split.rotation = VecXd::Zero(split.mesh.nE);
    for (Edge e: split.mesh.edges) {
        const int a = parent(e.face0().id), b = parent(e.face1().id);
        if (a == b) continue;
        for (Half h: m.faces[a].adjHalfs()) if (h.twin().face().id == b) {
            const int sign = h.cano() ? 1 : -1;
            split.matching(e.id) = (4 + sign * field.matching(h.edge().id)) % 4;
            split.rotation(e.id) = sign * field.rotation(h.edge().id);
            break;
        }
    }
    return out;
}
}
#endif
