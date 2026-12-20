//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include <map>
#include "decimate.h"

namespace metriko::igm_detail {

struct Subdivision {
    struct Interpolant {
        int face;
        Corners weights;  // real and imaginary parts are weights of corners 1 and 2
    };
    MatXd pos;
    MatXi idx;
    vec<Interpolant> interpolants;
    vec<complex> shape;  // per corner, the field-aligned original face in the chart of the coarse triangle

    VecXc interpolate(const vec<complex>& omega) const {
        VecXc uv(3 * idx.rows());
        for (int f = 0; f < idx.rows(); ++f) {
            const auto& [i, weights] = interpolants[f];
            // With corner 0 at the origin, the other corners are omega_0 and -omega_2.
            for (int k = 0; k < 3; ++k)
                uv(3*f+k) = weights[k].real() * omega[3*i] - weights[k].imag() * omega[3*i+2];
        }
        return uv;
    }
};

// Coarse vertices are a subset of the original vertices. Every new point
// in their common subdivision is a crossing of an original and a coarse edge.
inline std::optional<Subdivision> subdivide(const Hmesh& mesh, const vec<Triangle>& coarse,
                                            const MatXd& corners, const MatXc& shape) {
    Subdivision result;
    vec<Row3i> faces;
    vec<Row3d> added;
    vec<double> coverage(mesh.nF, 0.);

    // Both incident triangles on each side must use the same vertex ID.
    // An edge can cross the same coarse edge more than once on the surface.
    // Both sides also share the crossing's parameter along the coarse edge, so their maps agree exactly.
    struct Crossing { double t; int id; double s; };
    std::map<std::array<int, 4>, vec<Crossing>> crossings;
    auto vertex = [&](int a, int b, int c, int d, double t, double s, double tolerance) {
        if (a > b) {
            std::swap(a, b);
            t = 1. - t;
        }
        const bool flip = c > d;
        if (flip) { std::swap(c, d); s = 1. - s; }
        auto& splits = crossings[{a, b, c, d}];
        for (const auto& x: splits) if (std::abs(t - x.t) < tolerance) return std::pair{x.id, flip ? 1. - x.s : x.s};
        const int id = mesh.nV + added.size();
        added.emplace_back((1. - t) * mesh.pos.row(a) + t * mesh.pos.row(b));
        splits.push_back({t, id, s});
        return std::pair{id, flip ? 1. - s : s};
    };

    struct Point { int id; complex p; complex w; };
    vec<Point> polygon;
    for (int i = 0; i < std::ssize(coarse); ++i) {
        const Triangle& triangle = coarse[i];
        const Corners& a = triangle.p;
        for (const auto& [f, b]: triangle.sources) {
            polygon.clear();
            const complex turn = rotation(quarter_turn(
                (b[1] - b[0]) / complex(corners(f,4) - corners(f,0), corners(f,5) - corners(f,1))));
            auto aligned = [&](complex p) {
                const complex w = calc_coefficient(b[0], b[1], b[2], p);
                return turn * (shape(f,0) + w.real() * (shape(f,1) - shape(f,0)) + w.imag() * (shape(f,2) - shape(f,0)));
            };
            const double eps = 1e-10 * std::sqrt(std::max(max_edge_squared(a), max_edge_squared(b)));
            // Walk along the source boundary in counterclockwise order. Keep
            // endpoints inside the coarse face and insert only strict crossings.
            for (int j = 0; j < 3; ++j) {
                const int next = (j + 1) % 3;
                const complex u = b[next] - b[j];
                const int v0 = mesh.idx(f, j), v1 = mesh.idx(f, next);
                bool inside = true;
                vec<std::tuple<double, int, complex>> hits;
                for (int k = 0; k < 3; ++k) {
                    const int l = (k + 1) % 3;
                    const complex v = a[l] - a[k];
                    const double x = cross(v, b[j] - a[k]), y = cross(v, b[next] - a[k]);
                    if (x < -eps * std::abs(v)) inside = false;
                    if (x * y >= 0 || std::min(std::abs(x), std::abs(y)) <= eps * std::abs(v)) continue;
                    const double r = cross(u, a[k] - b[j]), s = cross(u, a[l] - b[j]);
                    if (r * s >= 0 || std::min(std::abs(r), std::abs(s)) <= eps * std::abs(u)) continue;
                    const double t = x / (x - y);
                    // Express the chart tolerance as a fraction of the source edge.
                    const double tolerance = std::max(1e-8, eps / std::abs(u));
                    const auto [id, sk] = vertex(v0, v1, triangle.v[k], triangle.v[l], t, r / (r - s), tolerance);
                    // Weights of corners 1 and 2 at the point sk of the way from corner k to corner l.
                    Corners w{};
                    w[k] = 1. - sk;
                    w[l] = sk;
                    hits.emplace_back(t, id, complex(w[1].real(), w[2].real()));
                }
                // A coarse corner gets its exact unit weight.
                const complex corner = v0 == triangle.v[1] ? 1. : v0 == triangle.v[2] ? complex(0, 1) : 0.;
                const bool isCorner = rg::contains(triangle.v, v0);
                if (inside) polygon.push_back({v0, b[j], isCorner ? corner : calc_coefficient(a[0], a[1], a[2], b[j])});
                rg::sort(hits, {}, [](const auto& x) { return std::get<0>(x); });
                for (auto [t, id, w]: hits) polygon.push_back({id, b[j] + t * u, w});
            }

            // The intersection is convex. Store its fan once, independent of grid width.
            for (int j = 1; j + 1 < std::ssize(polygon); ++j) {
                const Point x = polygon[0], y = polygon[j], z = polygon[j+1];
                const double area = cross(y.p - x.p, z.p - x.p);
                if (!(area > 0)) return std::nullopt;
                coverage[f] += area / twice_area(b);
                faces.emplace_back(x.id, y.id, z.id);
                result.interpolants.push_back({i, {x.w, y.w, z.w}});
                for (Point q: {x, y, z}) result.shape.push_back(aligned(q.p));
            }
        }
    }
    for (double fraction: coverage) if (!(std::abs(fraction - 1.) < 1e-6)) return std::nullopt;
    result.pos.resize(mesh.nV + added.size(), 3);
    result.pos.topRows(mesh.nV) = mesh.pos;
    for (int i = 0; i < std::ssize(added); ++i) result.pos.row(mesh.nV + i) = added[i];
    result.idx.resize(faces.size(), 3);
    for (int f = 0; f < std::ssize(faces); ++f) result.idx.row(f) = faces[f];
    return result;
}
}
