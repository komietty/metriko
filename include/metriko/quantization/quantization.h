//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QUANTIZATION_H
#define METRIKO_QUANTIZATION_H
#include "quantization_basisloop.h"
#include "quantization_weight.h"
#include "quantization_constraint.h"
#include "quantization_validation.h"
#include "metriko/solver/matrix_ops.h"

namespace metriko {
    inline void validate_quantization(const Emesh &tm, const VecXd &X) {
        for (const Equad &tquad: tm.live_tquads()) {
            for (int i = 0; i < 2; i++) {
                int sumA = 0;
                int sumB = 0;
                for (int thid: tquad.thids(i))     { sumA += (int) X[tm.thalfs[thid].teid]; }
                for (int thid: tquad.thids(i + 2)) { sumB += (int) X[tm.thalfs[thid].teid]; }
                METRIKO_CHECK(sumA == sumB, "tquad {} side {}: {} vs {}", tquad.id, i, sumA, sumB);
            }
        }
    }

    // an arc of the strip graph: from thalf `fr` (entering its tquad) to thalf
    // `to` = twin of a thalf on the opposite side. traversing the arc means the
    // loop passes the tedge of `to`.
    struct StripArc { int fr; int to; int teid; };

    inline vec<StripArc> build_strip_arcs(const Emesh& tm, const VecXi& th2side) {
        vec<StripArc> arcs;
        for (const Ehalf& th: tm.thalfs) {
        for (const auto& d: th.tquad().data) {
            if (d.side == (th2side[th.id] + 2) % 4) {
                const Ehalf& to = tm.thalfs[d.thid].twin();
                arcs.push_back({th.id, to.id, to.teid});
            }
        }}
        return arcs;
    }

    // the quantization of campen et al. 2015, sec. 6: stage I adds generating vectors through zero arcs until it is
    // valid, stage II adds or subtracts them while it stays valid (sec. 5.2) and the deviation from the ideal lengths
    // falls. a generating vector is the circuit of least weight w+ or w- through an arc in the strip graph (sec. 6.2)
    inline VecXd compute_quantization(const Emesh& tm, const Mgrph& mg) {
        const int nte = (int)tm.tedges.size(), nth = (int)tm.thalfs.size();
        VecXd R = VecXd::Zero(nte);
        for (const Ehalf& th: tm.thalfs) if (th.id != -1) R[th.teid] = th.r;
        vec<bool> live(nte, false);
        for (const auto& [teid, _]: tm.live_tedges()) live[teid] = true;
        const SeparationTest sep(tm);
        auto weights = [&](const VecXd& x, bool minus) {
            VecXd w = VecXd::Constant(nte, std::numeric_limits<double>::infinity());
            for (int j = 0; j < nte; ++j) if (live[j] && !(minus && x[j] == 0)) w[j] = compute_weight(R[j], x[j], nte, minus);
            return w;
        };
        vec<vec<std::pair<int, int>>> out(nth); // thalf -> (next thalf, its tedge)
        for (const auto& a: build_strip_arcs(tm, thalf_sides(tm))) out[a.fr].emplace_back(a.to, a.teid);
        vec dist(nth, std::numeric_limits<double>::infinity());
        vec prev(nth, -1);
        vec<int> touched;
        auto circuit = [&](int bgn, const VecXd& w, double& cost) -> VecXd { // by dijkstra, the labels reset as touched
            std::priority_queue<std::pair<double, int>, vec<std::pair<double, int>>, std::greater<>> pq;
            dist[bgn] = 0;
            touched.push_back(bgn);
            pq.emplace(0, bgn);
            double best = std::numeric_limits<double>::infinity();
            int last = -1;
            while (!pq.empty()) {
                auto [d, u] = pq.top();
                pq.pop();
                if (d > dist[u] || d >= best) continue;
                for (auto [t, teid]: out[u]) {
                    if (!std::isfinite(w[teid])) continue;
                    const double nd = d + w[teid];
                    if (t == bgn) { if (nd < best) { best = nd; last = u; } continue; }
                    if (nd < dist[t]) { if (std::isinf(dist[t])) touched.push_back(t); dist[t] = nd; prev[t] = u; pq.emplace(nd, t); }
                }
            }
            cost = best;
            VecXd v;
            if (last >= 0) {
                v = VecXd::Zero(nte);
                v[tm.thalfs[bgn].teid] += 1;
                for (int u = last; u != bgn; u = prev[u]) v[tm.thalfs[u].teid] += 1;
            }
            for (int u: touched) { dist[u] = std::numeric_limits<double>::infinity(); prev[u] = -1; }
            touched.clear();
            return v;
        };
        auto generate = [&](int teid, const VecXd& w) { double c0, c1; VecXd v0 = circuit(2 * teid, w, c0), v1 = circuit(2 * teid + 1, w, c1); return c1 < c0 ? v1 : v0; };

        VecXd X = VecXd::Zero(nte);
        for (int guard = 0; guard <= nte; ++guard) { // stage I
            int e = -1;
            const VecXd wp = weights(X, false);
            for (int j = 0; j < nte; ++j) if (live[j] && X[j] == 0 && (e < 0 || wp[j] < wp[e])) e = j;
            if (e < 0) break;
            VecXd v = generate(e, wp);
            METRIKO_CHECK(v.size() > 0, "no generating vector through tedge {}", e);
            X += v;
            if (compute_validation(mg, tm, X) && sep.violation(X).empty()) break;
        }
        SeparationTest::Incremental inc(sep, X);
        for (bool improved = true; improved;) { // stage II
            improved = false;
            const VecXd wp = weights(X, false), wm = weights(X, true);
            vec<std::tuple<double, int, int>> cand; // weight, arc, sign
            for (int j = 0; j < nte; ++j) {
                if (live[j]) cand.emplace_back(wp[j], j, 1);
                if (live[j] && std::isfinite(wm[j])) cand.emplace_back(wm[j], j, -1);
            }
            rg::sort(cand);
            for (auto [_, j, sgn]: cand) {
                const VecXd v = generate(j, sgn > 0 ? wp : wm);
                if (v.size() == 0) continue;
                double de = 0; // the change of the energy over the arcs v passes
                for (int k = 0; k < nte; ++k) if (v[k] != 0 && live[k]) { const double a = X[k] / R[k] - 1, b = (X[k] + sgn * v[k]) / R[k] - 1; de += b * b - a * a; }
                const VecXd x1 = X + sgn * v;
                if (!(de < 0) || (x1.array() < 0).any() || !inc.valid(X, x1)) continue;
                if (((x1.array() == 0) && (X.array() != 0)).any() && !compute_validation(mg, tm, x1)) continue;
                inc.accept(X, x1);
                X = x1;
                improved = true;
                break;
            }
        }
        METRIKO_CHECK(sep.violation(X).empty(), "the quantization does not separate the singularities");
        METRIKO_CHECK((compute_constraint(tm) * X).norm() < 1e-12, "result breaks the quantization constraint");
        return X;
    }
}
#endif
