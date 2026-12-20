//
// Copyright (C) 2026 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_IGM_FIELD_H
#define METRIKO_IGM_FIELD_H
#include <map>
#include "face_rosy_field.h"
#include "metriko/solver/matrix_ops.h"

namespace metriko::igm_detail {
// All field edits here are for closed surfaces. Use the same positive cotan weights
// to diffuse curvature, estimate distortion and redistribute the field rotation.
inline double weight(Edge e) { return std::max(e.cot(), 1e-5); }

inline SprsD vertex_laplacian(const Hmesh& m, const VecXd& diagonal) {
    vec<TripD> T;
    for (Edge e: m.edges) {
        const int a = e.vert0().id, b = e.vert1().id;
        const double w = weight(e);
        T.emplace_back(a, a, w);
        T.emplace_back(b, b, w);
        T.emplace_back(a, b, -w);
        T.emplace_back(b, a, -w);
    }
    for (int v = 0; v < m.nV; ++v) T.emplace_back(v, v, diagonal(v));
    return sparse(m.nV, m.nV, T);
}

// The divergence of the added rotations is K - M phi / t. Subtracting it
// from the angle defect K leaves the curvature after one implicit heat step.
inline VecXd diffuse_curvature(const Hmesh& m, double t) {
    if (t == 0.) return {};
    Eigen::SimplicialLLT<SprsD> solve(vertex_laplacian(m, m.baryDualArea / t));
    METRIKO_CHECK(solve.info() == Eigen::Success, "curvature diffusion failed");
    const VecXd phi = solve.solve(m.angleDefect);
    VecXd turn(m.nE);
    for (Edge e: m.edges) turn(e.id) = weight(e) * (phi(e.vert0().id) - phi(e.vert1().id));
    return turn;
}

// After changing edge matchings by whole quarter turns, rotate the face frames
// to minimize the remaining weighted squared rotation across edges.
inline double apply_edit(FaceRosyField& field, const VecXi& edit) {
    const Hmesh& m = field.mesh;
    const VecXd mass = m.faceArea / m.faceArea.sum();
    vec<TripD> T;
    VecXd w(m.nE);
    for (Edge e: m.edges) {
        w(e.id) = 1 / weight(e);
        T.emplace_back(e.id, e.face0().id, -1.);
        T.emplace_back(e.id, e.face1().id, 1.);
    }
    const SprsD D = sparse(m.nE, m.nF, T);
    const SprsD G = SprsD(D.transpose() * w.asDiagonal() * D) + SprsD((1e-9 * mass).asDiagonal());
    Eigen::SimplicialLDLT<SprsD> solve(G);
    if (solve.info() != Eigen::Success) return INF;
    field.rotation += (PI / 2) * edit.cast<double>();
    VecXd angle = solve.solve(-D.transpose() * w.cwiseProduct(field.rotation));
    angle.array() -= mass.dot(angle);
    field.rotation += D * angle;
    for (Face f: m.faces) {
        field.field.row(f.id) *= std::polar(1., angle(f.id));
        field.compressed(f.id) *= std::polar(1., 4 * angle(f.id));
    }
    for (Edge e: m.edges) field.matching(e.id) = ((field.matching(e.id) + edit(e.id)) % 4 + 4) % 4;
    return field.rotation.dot(w.cwiseProduct(field.rotation));
}

// Visit vertices by shortest edge distance. The path back to the source is
// reconstructed only for the vertices that can receive a singularity.
template<class Visit>
void visit_nearby(Vert source, double limit, Visit visit) {
    std::map<int, std::pair<double, Half>> reached;
    std::set<std::pair<double, int>> open{{0., source.id}};
    reached[source.id] = {0., {}};
    while (!open.empty()) {
        const auto [dist, v] = *open.begin();
        open.erase(open.begin());
        auto path = [&] {
            vec<Half> p;
            for (int i = v; i != source.id; i = p.back().tail().id) p.push_back(reached.at(i).second);
            return p;
        };
        if (!visit(v, dist, path)) break;
        for (Half h: source.m->verts[v].adjHalfs()) {
            const int u = h.head().id;
            const double d = dist + h.len();
            if (d >= limit) continue;
            auto it = reached.find(u);
            if (it != reached.end()) {
                if (d >= it->second.first) continue;
                open.erase({it->second.first, u});
            }
            reached[u] = {d, h};
            open.emplace(d, u);
        }
    }
}

inline void move_index(VecXi& index, VecXi& edit, const vec<Half>& path, int amount) {
    index(path.back().tail().id) -= amount;
    index(path.front().head().id) += amount;
    for (Half h: path) edit(h.edge().id) += h.cano() ? amount : -amount;
}

// Cancel nearby opposite indices while limiting the growth in conformal distortion.
inline bool remove_cone_pairs(FaceRosyField& field) {
    const Hmesh& m = field.mesh;
    const VecXd mass = m.baryDualArea / m.faceArea.sum();
    Eigen::SimplicialLDLT<SprsD> solve(vertex_laplacian(m, 1e-9 * mass));
    if (solve.info() != Eigen::Success) return false;
    auto distortion = [&](const VecXi& index) {
        VecXd u = solve.solve((PI / 2) * index.cast<double>() - m.angleDefect);
        u.array() -= mass.dot(u);
        return std::sqrt(u.dot(mass.cwiseProduct(u)));
    };

    struct Pair { double distance; int a, b; vec<Half> path; };
    vec<Pair> pairs;
    auto& index = field.singular;
    for (Vert a: m.verts) if (index(a.id)) {
        visit_nearby(a, 1., [&](int b, double dist, auto path) {
            if (b > a.id && index(b) == -index(a.id)) pairs.push_back({dist, a.id, b, path()});
            return true;
        });
    }
    rg::sort(pairs, {}, &Pair::distance);
    VecXi edit = VecXi::Zero(m.nE);
    double energy = distortion(index), allowance = 0.1;
    // A cancellation can make a previously rejected pair affordable.
    bool changed;
    do {
        changed = false;
        for (const auto& p: pairs) {
            if (!index(p.a) || !index(p.b)) continue;
            VecXi candidate = index;
            candidate(p.a) = candidate(p.b) = 0;
            const double next = distortion(candidate);
            if (next - energy >= allowance * energy) continue;
            move_index(index, edit, p.path, index(p.a));
            energy = next;
            allowance *= 0.9;
            changed = true;
        }
    } while (changed);
    return edit.isZero() || std::isfinite(apply_edit(field, edit));
}

// Distribute the excess positive index to regular vertices about three grid
// units away, spacing the first steps of their paths around the cone.
inline bool split_high_cones(FaceRosyField& field) {
    auto& index = field.singular;
    VecXi edit = VecXi::Zero(field.mesh.nE);
    for (Vert a: field.mesh.verts) {
        const int excess = index(a.id) - 1;
        if (excess <= 0) continue;
        std::map<int, vec<Half>> ring;
        visit_nearby(a, INF, [&](int b, double dist, auto path) {
            if (dist >= 3. && index(b) == 0) ring.emplace(b, path());
            return std::ssize(ring) < 8 * excess;
        });
        if (std::ssize(ring) < excess) continue;
        for (int i = 0; i < excess; ++i) {
            const double desired = TwoPI * i / excess;
            auto best = rg::min_element(ring, {}, [&](const auto& entry) {
                const double angle = entry.second.back().varg();
                return std::pair{std::abs(std::remainder(angle - desired, TwoPI)), angle};
            });
            move_index(index, edit, best->second, 1);
            ring.erase(best);
        }
    }
    return edit.isZero() || std::isfinite(apply_edit(field, edit));
}

// A cone-free torus must have zero rotation along both handle loops. A primal
// spanning tree and a disjoint dual tree leave exactly two generator edges.
inline bool fix_holonomy(FaceRosyField& field) {
    const Hmesh& m = field.mesh;
    if (m.nEularChars != 0 || !field.singular.isZero()) return true;
    vec<Half> parent(m.nV);
    vec<bool> tree(m.nE, false);
    vec<int> queue{0};
    for (size_t i = 0; i < queue.size(); ++i) for (Half h: m.verts[queue[i]].adjHalfs()) {
        const int b = h.head().id;
        if (!b || parent[b].id >= 0) continue;
        parent[b] = h.twin();
        tree[h.edge().id] = true;
        queue.push_back(b);
    }

    // Propagate an orientation through the dual tree. The mismatch on each
    // remaining edge gives the required correction modulo four.
    VecXi label = VecXi::Constant(m.nF, -1);
    label(0) = 0;
    queue.assign(1, 0);
    for (size_t i = 0; i < queue.size(); ++i) for (Half h: m.faces[queue[i]].adjHalfs()) {
        const int e = h.edge().id, b = h.twin().face().id;
        if (tree[e] || label(b) >= 0) continue;
        label(b) = (label(queue[i]) + (h.cano() ? 1 : -1) * field.matching(e) + 4) % 4;
        tree[e] = true;
        queue.push_back(b);
    }

    vec<VecXi> edits{VecXi::Zero(m.nE)};
    for (Edge e: m.edges) if (!tree[e.id]) {
        const int turns = (label(e.face1().id) - label(e.face0().id) - field.matching(e.id) + 8) % 4;
        if (!turns) continue;
        VecXi loop = VecXi::Zero(m.nE);
        loop(e.id) = 1;
        auto walk = [&](int v, int sign) {
            for (Half h = parent[v]; h.id >= 0; h = parent[h.head().id])
                loop(h.edge().id) += h.cano() ? sign : -sign;
        };
        walk(e.vert1().id, 1);
        walk(e.vert0().id, -1);
        // A half turn has two equally short lifts. Keep both until relaxation.
        for (int i = edits.size() - 1; i >= 0; --i) {
            if (turns == 2) edits.push_back(edits[i] - 2 * loop);
            edits[i] += (turns == 3 ? -1 : turns) * loop;
        }
    }
    if (edits.front().isZero()) return true;
    auto best = edits.begin();
    if (edits.size() > 1) {
        double least = INF;
        for (auto it = edits.begin(); it != edits.end(); ++it) {
            auto candidate = field;
            const double energy = apply_edit(candidate, *it);
            if (energy < least) { least = energy; best = it; }
        }
    }
    return std::isfinite(apply_edit(field, *best));
}
}
#endif
