//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QUANTIZATION_VALIDATION_H
#define METRIKO_QUANTIZATION_VALIDATION_H
#include <optional>
#include <queue>
#include <set>
#include <unordered_set>
#include "metriko/tmesh/emesh.h"

namespace metriko {
inline bool compute_validation(
    const Mgrph &mg,
    const Emesh &tm,
    const VecXd &X
) {
    if ((X.array() < 0).any()) return false;

    vec<vec<int>> adjs(mg.mnodes.size());
    for (const auto& [teid, nids] : tm.live_tedges())
        if (X[teid] == 0) {
            adjs[nids.front()].push_back(nids.back());
            adjs[nids.back()].push_back(nids.front());
        }

    vec visited(mg.mnodes.size(), false);

    for (int i = 0; i < mg.mnodes.size(); ++i) {
        if (mg.mnodes[i].jt != JunctionType::F || visited[i]) continue;

        int start_nid = i;
        std::queue<int> q;
        q.push(start_nid);
        visited[start_nid] = true;

        while (!q.empty()) {
            int curr_nid = q.front();
            q.pop();

            if (curr_nid != start_nid && mg.mnodes[curr_nid].jt == JunctionType::F) return false;

            for (int next_nid : adjs[curr_nid])
                if (!visited[next_nid]) {
                    visited[next_nid] = true;
                    q.push(next_nid);
                }
        }
    }

    return true;
}

// the separation test of campen et al. 2015 (sec. 5.2): no two singularities at parametric distance zero. from every
// singularity the arc paths keeping u at zero, and the ones keeping v at zero, are searched breadth first, never taking
// the other coordinate further from zero; the quantization is invalid if one reaches another singularity at (0, 0)
struct SeparationTest {
    const Emesh& tm;
    vec<vec<std::pair<int, int>>> next;  // thalf -> the thalfs leaving its end, with the turn to each (quarter turns ccw)
    vec<vec<std::pair<int, int>>> leave; // singular node -> the thalfs leaving it, with their headings

    explicit SeparationTest(const Emesh& tm): tm(tm), next(tm.thalfs.size()), leave(tm.tnodes.size()) {
        auto side = [&](int thid) { return tm.thalfs[thid].side(); };
        for (const Ehalf& th: tm.thalfs) {
            if (th.id == -1) continue;
            for (int cur = th.id, acc = 0, guard = 0; guard < 64; ++guard) {
                const int nx = tm.step_next(cur);
                acc += side(nx) != side(cur) ? 1 : 2;
                if (nx == th.twid) break;
                next[th.id].emplace_back(nx, 2 - acc);
                cur = tm.thalfs[nx].twid;
            }
        }
        for (const Ehalf& th: tm.thalfs) {
            const int n = th.nid_fr();
            if (th.id == -1 || !tm.is_fixed(n) || !leave[n].empty()) continue;
            for (int o = th.id, h = 0, guard = 0; guard < 64; ++guard) {
                leave[n].emplace_back(o, h);
                const int p = tm.step_prev(o);
                h += side(o) != side(p) ? 1 : 2;
                o = tm.thalfs[p].twid;
                if (o == th.id) break;
            }
        }
    }

    // the zero tedges along a path from s to another singularity at (0, 0), empty if there is none. the tedges the
    // search reads go into foot: it runs the same under any quantization that agrees with X on these
    vec<int> search(const VecXd& X, int s, vec<int>* foot = nullptr) const {
        static constexpr int du[4] = {1, 0, -1, 0}, dv[4] = {0, 1, 0, -1};
        struct St { int th; int h; long u; long v; int from; };
        std::set<int> read;
        for (int axis: {0, 1}) { // 0: u stays zero, 1: v stays zero
            std::set<std::tuple<int, int, long, long>> seen;
            std::queue<int> q;
            vec<St> all;
            auto step = [&](int th, int h, long u, long v, int from) -> std::optional<St> {
                h = ((h % 4) + 4) % 4;
                const int teid = tm.thalfs[th].teid;
                if (foot) read.insert(teid);
                const long x = std::lround(X[teid]);
                if (x != 0 && h % 2 == axis) return std::nullopt;
                return St{th, h, u + x * du[h], v + x * dv[h], from};
            };
            auto push = [&](const St& t) { if (seen.emplace(t.th, t.h, t.u, t.v).second) { all.push_back(t); q.push(all.size() - 1); } };
            for (auto [o, h]: leave[s]) if (auto t = step(o, h, 0, 0, -1)) push(*t);
            for (; !q.empty(); q.pop()) {
                const int ci = q.front();
                const St c = all[ci];
                const int n = tm.thalfs[c.th].nid_to();
                if (c.u == 0 && c.v == 0 && n != s && tm.is_fixed(n)) {
                    vec<int> zs;
                    for (int i = ci; i >= 0; i = all[i].from) if (X[tm.thalfs[all[i].th].teid] == 0) zs.push_back(tm.thalfs[all[i].th].teid);
                    if (foot) foot->assign(read.begin(), read.end());
                    return zs;
                }
                const long far = std::abs(axis == 0 ? c.v : c.u);
                for (auto [nx, t]: next[c.th])
                    if (auto m = step(nx, c.h + t, c.u, c.v, ci); m && !(std::abs(axis == 0 ? m->v : m->u) > far && far > 0)) push(*m);
            }
        }
        if (foot) foot->assign(read.begin(), read.end());
        return {};
    }

    vec<int> violation(const VecXd& X) const {
        for (int s = 0; s < leave.size(); ++s) if (!leave[s].empty()) if (auto zs = search(X, s); !zs.empty()) return zs;
        return {};
    }

    // the test of a valid X against a change to X1: only the searches that read a changed tedge run again
    struct Incremental {
        const SeparationTest& sep;
        vec<vec<int>> foot;                 // singular node -> the tedges its search reads
        vec<std::unordered_set<int>> users; // tedge -> the singular nodes whose search reads it
        explicit Incremental(const SeparationTest& sep, const VecXd& X): sep(sep), foot(sep.leave.size()), users(sep.tm.tedges.size()) {
            for (int s = 0; s < sep.leave.size(); ++s) if (!sep.leave[s].empty()) { sep.search(X, s, &foot[s]); for (int e: foot[s]) users[e].insert(s); }
        }
        std::set<int> affected(const VecXd& X, const VecXd& X1) const {
            std::set<int> res;
            for (int e = 0; e < X.size(); ++e) if (X1[e] != X[e]) res.insert(users[e].begin(), users[e].end());
            return res;
        }
        bool valid(const VecXd& X, const VecXd& X1) const { for (int s: affected(X, X1)) if (!sep.search(X1, s).empty()) return false; return true; }
        void accept(const VecXd& X, const VecXd& X1) {
            for (int s: affected(X, X1)) {
                for (int e: foot[s]) users[e].erase(s);
                sep.search(X1, s, &foot[s]);
                for (int e: foot[s]) users[e].insert(s);
            }
        }
    };
};
}
#endif
