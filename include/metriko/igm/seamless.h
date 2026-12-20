//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include <expected>
#include <map>
#include <set>
#include "metriko/hmesh/cleanup.h"
#include "seamless/continuous.h"
#include "seamless/optimize.h"
#include "seamless/quantize.h"
#include "seamless/subdivision.h"

namespace metriko {

struct SeamlessGrid {
    VecXc uv;           // corner j of face f is uv[3*f+j]
    double areaRatio;   // UV area divided by the requested number of grid cells
};

struct SeamlessMap {
    MatXd pos;          // common subdivision in input units
    MatXi idx;
    VecXi singular;     // vertex index in quarter turns
    std::map<double, SeamlessGrid> grids;
};

namespace igm_detail {
// Walk one fan per vertex. Unvisited corners indicate a disconnected component
// or a vertex shared by multiple fans, neither of which Hmesh can parameterize.
inline bool closed_surface(int vertices, const MatXi& faces) {
    auto vertex = [&](int f, int j) { return faces(f,j); };
    const auto twin = opposites(faces.rows(), vertex);
    if (twin.empty()) return false;
    vec<bool> seen(vertices);
    vec<int> pending{0};
    int visited = 0;
    while (!pending.empty()) {
        const int start = pending.back();
        pending.pop_back();
        const int v = vertex(start / 3, start % 3);
        if (seen[v]) continue;
        seen[v] = true;
        int h = start;
        do {
            ++visited;
            pending.push_back(twin[h]);
            h = next_corner(twin[h]);
        } while (h != start);
    }
    return visited == faces.size() && !rg::contains(seen, false);
}

inline bool valid_grid(const MatXi& faces, const vec<int>& twin, const VecXi& singular,
                       const VecXc& uv, double expectedArea) {
    constexpr double tol = 1e-6;
    if (uv.size() != faces.size() || !uv.allFinite() || !std::isfinite(expectedArea)) return false;
    auto integer = [](complex z) {
        return std::abs(z.real() - std::round(z.real())) <= tol &&
               std::abs(z.imag() - std::round(z.imag())) <= tol;
    };
    VecXd angles = VecXd::Zero(singular.size());
    double area = 0;
    for (int f = 0; f < faces.rows(); ++f) {
        const int i = 3*f;
        const double det = cross(uv[i+1] - uv[i], uv[i+2] - uv[i]);
        if (!(det > 0)) return false;
        area += det / 2;
        for (int j = 0; j < 3; ++j) {
            const int h = i+j, g = twin[h], v = faces(f,j);
            const complex a = uv[h], b = uv[next_corner(h)];
            if (singular[v] && !integer(a)) return false;
            angles[v] += std::arg((uv[i + (j+2)%3] - a) / (b - a));
            if (g < h) continue;
            // Both endpoints must give the same integer transition.
            const complex c = uv[next_corner(g)], d = uv[g];
            const complex r = rotation(quarter_turn((d - c) / (b - a)));
            const complex t = c - r*a;
            if (!integer(t) || !(std::abs(d - r*b - t) <= tol)) return false;
        }
    }
    for (int v = 0; v < angles.size(); ++v)
        if (!(std::abs(angles[v] - (TwoPI - singular[v] * PI / 2)) <= tol)) return false;
    return std::abs(area - expectedArea) <= tol * std::max(1., expectedArea);
}

// The continuous map and the overlay are independent of the output density.
inline bool build_grids(const Hmesh& mesh, const VecXi& singular, const MatXd& corners, const MatXc& shape,
                        const std::set<double>& scales, const vec<double>& requested, double unit,
                        SeamlessMap& result) {
    const auto coarse = decimate(mesh, singular, corners);
    const double cells = mesh.faceArea.sum();
    Quantizer quantizer;
    if (!quantizer.initialize(coarse, cells)) return false;
    auto sub = subdivide(mesh, coarse, corners, shape);
    if (!sub || !sub->pos.allFinite()) return false;
    const auto& F = sub->idx;
    if (2*sub->pos.rows() - F.rows() != 2*mesh.nV - mesh.nF) return false;
    const auto twin = opposites(F.rows(), [&](int f, int j) { return F(f,j); });
    if (twin.empty()) return false;
    sub->pos *= unit;
    if (!sub->pos.allFinite()) return false;
    for (int f = 0; f < F.rows(); ++f) {
        const Row3d a = sub->pos.row(F(f,1)) - sub->pos.row(F(f,0));
        const Row3d b = sub->pos.row(F(f,2)) - sub->pos.row(F(f,0));
        if (!(a.cross(b).squaredNorm() > 0)) return false;
    }
    SeamlessMap map;
    map.singular = VecXi::Zero(sub->pos.rows());
    map.singular.head(mesh.nV) = singular;
    for (double scale : scales) {
        const double ratio = *scales.begin() / scale;
        const double target = cells * ratio * ratio;
        if (!quantizer.fit(ratio, target, [&](const vec<complex>& edges, double areaRatio) {
            VecXc uv = sub->interpolate(edges);
            if (!valid_grid(F, twin, map.singular, uv, target * areaRatio)) return false;
            map.grids[scale] = {std::move(uv), areaRatio};
            return true;
        })) return false;
        if (!rg::contains(requested, scale)) continue;
        auto& grid = map.grids[scale];
        const VecXc aligned = ratio * Eigen::Map<const VecXc>(sub->shape.data(), sub->shape.size());
        optimize(F, twin, map.singular, aligned, grid.uv, [&](const VecXc& uv) {
            return valid_grid(F, twin, map.singular, uv, target * grid.areaRatio);
        });
    }
    map.pos = std::move(sub->pos);
    map.idx = std::move(sub->idx);
    result = std::move(map);
    return true;
}
}

// Scales are fractions of the bounding-box diagonal of a closed triangle mesh.
inline std::expected<SeamlessMap, std::string> compute_seamless_map(
    MatXd V, MatXi F, const vec<double>& scales = {0.02, 0.05, 0.08}
) {
    if (scales.empty() || rg::any_of(scales, [](double s) { return !std::isfinite(s) || s <= 0; }))
        return std::unexpected("Expected positive, finite grid scales");
    if (V.rows() < 4 || F.rows() < 4 || V.cols() != 3 || F.cols() != 3 || !V.allFinite() ||
        F.minCoeff() < 0 || F.maxCoeff() >= V.rows())
        return std::unexpected("Invalid triangle mesh");
    if (!(grid_unit(V, 1.) > 0)) return std::unexpected("Mesh has zero extent");
    if (!igm_detail::closed_surface(V.rows(), F))
        return std::unexpected("Expected one closed, consistently oriented manifold without isolated vertices");
    try {
        cleanup_mesh(V, F);
        if (!F.rows() || !V.allFinite()) return std::unexpected("Invalid mesh after cleanup");
        // Use the same continuation for a single coarse request as for the full set.
        std::set<double> steps(scales.begin(), scales.end());
        steps.insert(std::min(0.02, *steps.begin()));
        if (*steps.rbegin() > 0.05) steps.insert(0.05);
        const double unit = grid_unit(V, *steps.begin());
        if (!(unit > 0) || !std::isfinite(unit)) return std::unexpected("Invalid grid unit");
        const Hmesh mesh(MatXd(V / unit), F);
        if (!mesh.faceArea.allFinite() || mesh.faceArea.minCoeff() <= 0)
            return std::unexpected("Degenerate triangles after cleanup");
        SeamlessMap result;
        const bool ok = igm_detail::try_continuous_maps(mesh, *steps.begin(),
            [&](const Hmesh& m, const VecXi& indices, const MatXd& corners, const MatXc& shape) {
                return igm_detail::build_grids(m, indices, corners, shape, steps, scales, unit, result);
            });
        if (!ok) return std::unexpected("No valid seamless integer grid map for the requested scales");
        std::erase_if(result.grids, [&](const auto& grid) { return !rg::contains(scales, grid.first); });
        return result;
    } catch (const std::exception& e) {
        return std::unexpected(e.what());
    }
}
}
