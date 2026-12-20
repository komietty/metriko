//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include "metriko/nvec/igm_field.h"
#include "metriko/nvec/split_integer_critical.h"
#include "metriko/solver/seam_basis.h"
#include "../parameterization.h"

namespace metriko::igm_detail {
// Rotate the reference triangles to minimize the squared rotation across
// edges. Keep the field in the Poisson objective unchanged.
inline VecXd reference_turns(const FaceRosyField& field) {
    const Hmesh& m = field.mesh;
    vec<TripD> T;
    VecXd rhs = VecXd::Zero(m.nF);
    for (Edge e: m.edges) {
        const int a = e.face0().id, b = e.face1().id;
        T.emplace_back(a, a, 1.);
        T.emplace_back(b, b, 1.);
        T.emplace_back(a, b, -1.);
        T.emplace_back(b, a, -1.);
        rhs(a) += field.rotation(e.id);
        rhs(b) -= field.rotation(e.id);
    }
    for (int f = 0; f < m.nF; ++f) T.emplace_back(f, f, 1e-6);
    Eigen::SimplicialLLT<SprsD> solve(sparse(m.nF, m.nF, T));
    if (solve.info() != Eigen::Success) return {};
    return solve.solve(rhs);
}

// shape receives every face rotated so that the field directions are the uv axes.
inline MatXd continuous_map(const FaceRosyField& field, double scale, bool untangle, MatXc& shape) {
    const Hmesh& m = field.mesh;
    const auto seam = compute_seam(field);
    const auto cut = compute_cut_mesh(m, seam);
    const auto combed = compute_combbed_field(field, seam);
    const auto ext = compute_extrinsic_field(*combed, 4);
    RosyParameterization rp(m, *cut, ext, field.singular, combed->matching, seam, 4, scale);
    rp.setup();
    const bool ok = rp.integrate([&](const SprsD& W, double length, const SprsD& C, const SprsD& G,
                                     const VecXd& target, const MatXc& corners, const auto& isLI) {
        NaiveIntegration ni(G, seam_basis(C, rp.singularIdcs, rp.fixedIdcs));
        shape.resize(m.nF, 3);
        for (int f = 0; f < m.nF; ++f)
            shape.row(f) = std::conj(complex(target(8*f), target(8*f+1))) / length * corners.row(f);
        auto solve = [&](const VecXd& turn) {
            return integrate_locinj<true>(ni, rp.fixedIdcs, rp.fixedVals, W, length, target, corners,
                                          4, m.nF, isLI, untangle, rp.fullx, turn);
        };
        if (solve({})) return true;
        if (untangle) return false;
        const VecXd turn = reference_turns(field);
        return turn.size() && turn.allFinite() && solve(turn);
    });
    if (!ok) return {};
    return std::move(rp.cfn);
}

// All scales share this map. Try convex orientation constraints first, then
// untangle only the failed fields on low-genus surfaces.
template<class Accept>
bool try_continuous_maps(const Hmesh& mesh, double scale, Accept&& accept) {
    struct Candidate { double time; bool split = false; };
    vec<Candidate> candidates{{16.}, {4.}, {1.}, {0.}}, retry;
    auto attempt = [&](Candidate candidate, bool untangle) {
        const auto [time, split] = candidate;
        FaceRosyField field(mesh, 4, FieldType::Smoothest, 4., diffuse_curvature(mesh, time));
        if (time == 1. && !remove_cone_pairs(field)) return false;
        if (!fix_holonomy(field)) return false;
        if (split && !split_high_cones(field)) return false;
        if (field.singular.maxCoeff() >= 4) {
            // An index of four leaves no cone angle. Defer redistribution
            // until fields with smaller indices have had a chance.
            if (!split) candidates.push_back({time, true});
            return false;
        }
        const auto refined = split_integer_critical(field);
        const auto& current = refined.field ? *refined.field : field;
        MatXc shape;
        const MatXd corners = continuous_map(current, scale, untangle, shape);
        if (corners.size()) return accept(current.mesh, current.singular, corners, shape);
        if (!untangle) retry.push_back(candidate);
        return false;
    };
    for (size_t i = 0; i < candidates.size(); ++i) if (attempt(candidates[i], false)) return true;
    const int genus = 1 - mesh.nEularChars / 2;
    if (genus <= 5) for (auto candidate: retry) if (attempt(candidate, true)) return true;
    return false;
}
}
