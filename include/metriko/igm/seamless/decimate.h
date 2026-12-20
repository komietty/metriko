//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include <list>
#include "metriko/hmesh/hmesh.h"

namespace metriko::igm_detail {

inline int quarter_turn(complex z) {
    return (static_cast<int>(std::lround(std::arg(z) / (PI / 2))) + 4) % 4;
}
inline complex rotation(int turns) { return get_quater_rot(turns); }

using Corners = std::array<complex, 3>;

struct Source {
    int face;
    Corners p;  // original face unfolded into the current triangle's chart
};

struct Triangle {
    std::array<int, 3> v;
    Corners p;
    vec<Source> sources;

    int corner(int vertex) const {
        assert(v[0] == vertex || v[1] == vertex || v[2] == vertex);
        return v[0] == vertex ? 0 : v[1] == vertex ? 1 : 2;
    }
};

inline double twice_area(const Corners& p) { return cross(p[1] - p[0], p[2] - p[0]); }
inline double max_edge_squared(const Corners& p) {
    return std::max({std::norm(p[1] - p[0]), std::norm(p[2] - p[1]), std::norm(p[0] - p[2])});
}

// The same source may appear on several sheets of the map. Transfer it only through
// a positive-area intersection of all three triangles, including the old one.
inline bool overlaps(const Corners& source, const Corners& old, const Corners& next) {
    const double scale = std::sqrt(std::max({max_edge_squared(source), max_edge_squared(old), max_edge_squared(next)}));
    // Clipping a convex polygon by each of six half-planes adds at most six corners.
    std::array<complex, 9> polygon, clipped;
    std::copy(source.begin(), source.end(), polygon.begin());
    int n = 3;
    for (const auto* boundary: {&next, &old}) for (int k = 0; k < 3; ++k) {
        const complex a = (*boundary)[k], e = (*boundary)[(k + 1) % 3] - a;
        const double eps = 1e-12 * scale * std::abs(e);
        auto side = [&](complex p) {
            const double d = cross(e, p - a);
            return std::abs(d) <= eps ? 0. : d;
        };
        int m = 0;
        complex x = polygon[n - 1];
        double u = side(x);
        for (int i = 0; i < n; ++i) {
            const complex y = polygon[i];
            const double v = side(y);
            const bool crossing = u * v < 0;
            if (m + crossing + (v >= 0) > std::ssize(clipped)) return false;
            if (crossing) clipped[m++] = x + (y - x) * (u / (u - v));
            if (v >= 0) clipped[m++] = y;
            x = y;
            u = v;
        }
        if (m < 3) return false;
        std::copy_n(clipped.begin(), m, polygon.begin());
        n = m;
    }
    double area = 0;
    for (int i = 2; i < n; ++i) area += cross(polygon[i - 1] - polygon[0], polygon[i] - polygon[0]);
    return area > 1e-19 * scale * scale;
}

// Coudert-Osmont et al. (2024), sec. 4.1. List iterators stay valid while a
// patch is replaced. Each vertex stores only the faces currently incident on it.
struct Decimator {
    using Face = std::list<Triangle>::iterator;
    struct Chart {
        complex origin, turn;
        complex local(complex p) const { return std::conj(turn) * (p - origin); }
        complex operator()(complex p) const { return origin + turn * p; }
    };
    using Patch = vec<std::pair<Face, Chart>>;

    std::list<Triangle> triangles;
    vec<vec<Face>> incident;
    vec<bool> fixed;

    Face find(int a, int b) {
        for (Face f: incident[a]) if (f->v[(f->corner(a) + 1) % 3] == b) return f;
        return triangles.end();
    }

    void add(Triangle t) {
        Face f = triangles.insert(triangles.end(), std::move(t));
        for (int v: f->v) incident[v].push_back(f);
    }

    void remove(const Patch& patch) {
        for (const auto& [f, chart]: patch) {
            for (int v: f->v) std::erase(incident[v], f);
            triangles.erase(f);
        }
    }

    // Each chart maps the shared patch coordinates to a face's own coordinates.
    void add(Triangle t, const Chart& chart, const Patch& patch) {
        for (const auto& [f, old]: patch) {
            auto transfer = [&](Corners p) {
                for (auto& z: p) z = chart(old.local(z));
                return p;
            };
            const Corners before = transfer(f->p);
            for (const auto& s: f->sources) {
                const Corners p = transfer(s.p);
                if (!overlaps(p, before, t.p)) continue;
                auto same = [&](const Source& q) {
                    if (q.face != s.face) return false;
                    // A tiny face can have been unfolded across a much larger patch.
                    const double eps = 1e-10 * std::sqrt(std::max(max_edge_squared(t.p), max_edge_squared(p)));
                    return equal(q.p[0], p[0], eps) && equal(q.p[1], p[1], eps);
                };
                if (rg::none_of(t.sources, same)) t.sources.push_back({s.face, p});
            }
        }
        add(std::move(t));
    }

    // Collapse b onto a. Unfold the fan with b at the origin and check every
    // replacement before editing either the connectivity or the source lists.
    bool collapse(int b, int a) {
        if (fixed[b]) return false;
        Face first = find(b, a), last = find(a, b);
        if (first == triangles.end() || last == triangles.end()) return false;
        // The link of the edge consists of exactly the two opposite vertices.
        int common = 0;
        for (Face f: incident[b]) {
            int v = f->v[(f->corner(b) + 1) % 3];
            if (find(a, v) != triangles.end()) ++common;
        }
        if (common != 2 || (incident[a].size() == 3 && incident[b].size() == 3)) return false;

        Patch patch;
        const complex target = first->p[first->corner(a)] - first->p[first->corner(b)];
        complex turn = 1.;
        for (Face f = first; ; ) {
            const int k = f->corner(b), j = (k + 2) % 3;
            Chart chart{f->p[k], turn};
            patch.emplace_back(f, chart);
            if (f == last) break;
            if (f != first) {
                Corners p = f->p;
                p[k] = chart(target);
                if (!(twice_area(p) > 1e-10 * max_edge_squared(p))) return false;
            }
            Face g = find(b, f->v[j]);
            if (g == triangles.end() || patch.size() >= incident[b].size()) return false;
            const int i = g->corner(b);
            turn *= rotation(quarter_turn((g->p[(i + 1) % 3] - g->p[i]) / (f->p[j] - f->p[k])));
            f = g;
        }
        if (patch.size() != incident[b].size()) return false;
        for (const auto& [f, chart]: patch) {
            if (f == first || f == last) continue;
            Triangle t{f->v, f->p, {}};
            int k = f->corner(b);
            t.v[k] = a;
            t.p[k] = chart(target);
            add(std::move(t), chart, patch);
        }
        remove(patch);
        return true;
    }

    // Replace the non-Delaunay diagonal ab by cd in the chart of (a,b,c).
    bool flip(int a, int b) {
        Face f = find(a, b), g = find(b, a);
        if (f == triangles.end() || g == triangles.end()) return false;
        const int i = f->corner(a), j = g->corner(b);
        const int c = f->v[(i + 2) % 3], d = g->v[(j + 2) % 3];
        if (c == d || find(c, d) != triangles.end() || find(d, c) != triangles.end()) return false;

        const complex pa = f->p[i], pb = f->p[(i + 1) % 3], pc = f->p[(i + 2) % 3];
        const complex turn = rotation(quarter_turn((pb - pa) / (g->p[j] - g->p[(j + 1) % 3])));
        const Chart left{pa, 1.}, right{g->p[(j + 1) % 3], std::conj(turn)};
        const complex pd = left(right.local(g->p[(j + 2) % 3]));
        const complex x = pa - pd, y = pb - pd, z = pc - pd;
        const double incircle = std::norm(x) * cross(y, z) - std::norm(y) * cross(x, z) + std::norm(z) * cross(x, y);
        const double scale = std::max(max_edge_squared(f->p), std::norm(x));
        if (!(incircle > 1e-9 * scale * scale)) return false;

        Triangle u{{c, a, d}, {pc, pa, pd}, {}}, v{{c, d, b}, {pc, pd, pb}, {}};
        if (!(twice_area(u.p) > 1e-10 * scale && twice_area(v.p) > 1e-10 * scale)) return false;
        const Patch patch{{f, left}, {g, right}};
        add(std::move(u), left, patch);
        add(std::move(v), left, patch);
        remove(patch);
        return true;
    }

    enum Operation { Collapse, Flip };

    bool pass(Operation operation) {
        vec<std::tuple<double, int, int>> edges;
        for (const auto& t: triangles) for (int k = 0; k < 3; ++k) {
            const int j = (k + 1) % 3;
            if (t.v[k] < t.v[j]) edges.emplace_back(std::abs(t.p[j] - t.p[k]), t.v[k], t.v[j]);
        }
        if (operation == Collapse) std::sort(edges.begin(), edges.end(), [](const auto& x, const auto& y) {
            return std::get<0>(x) > std::get<0>(y);
        });
        bool changed = false;
        for (const auto& [length, a, b]: edges) {
            if (operation == Collapse ? (collapse(b, a) || collapse(a, b)) : flip(a, b)) changed = true;
        }
        return changed;
    }
};

inline vec<Triangle> decimate(const Hmesh& mesh, const VecXi& singular, const MatXd& cfn) {
    Decimator m;
    m.incident.resize(mesh.nV);
    m.fixed.resize(mesh.nV);
    for (int v = 0; v < mesh.nV; ++v) m.fixed[v] = singular(v) != 0 || mesh.verts[v].isBoundary();
    for (int f = 0; f < mesh.nF; ++f) {
        Triangle t;
        for (int k = 0; k < 3; ++k) {
            t.v[k] = mesh.idx(f, k);
            t.p[k] = {cfn(f, 4 * k), cfn(f, 4 * k + 1)};
        }
        if (!(twice_area(t.p) > 0)) return {};
        t.sources.push_back({f, t.p});
        m.add(std::move(t));
    }
    bool flipped;
    do {
        while (m.pass(Decimator::Collapse)) {}
        flipped = false;
        while (m.pass(Decimator::Flip)) flipped = true;
    } while (flipped);
    return {std::make_move_iterator(m.triangles.begin()), std::make_move_iterator(m.triangles.end())};
}
}
