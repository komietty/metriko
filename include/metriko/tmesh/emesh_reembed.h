//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_EMESH_REEMBED_H
#define METRIKO_EMESH_REEMBED_H
#include <functional>
#include <queue>
#include <set>
#include "emesh.h"
#include "metriko/tutte/tutte.h"

// re-embedding of the quantized t-mesh onto the edges of its mesh (lyon et al. 2019, sec. 6.1): every tnode is the
// vertex of its own id, every tedge a vertex path, every face labelled with its tquad. the zero-arc collapse (1), the
// non-simple zero-patch split (2) and the simple zero-patch collapse (3) are applied until none applies. an arc is
// re-embedded by the shortest edge path through the faces of its tquads, touching no other arc; the faces are refined
// where there is none
namespace metriko {

// a triangle mesh refined in place. halfedge 3 f + j of face f runs from its corner j to its corner j + 1
struct TriMesh {
    vec<Row3d> pos;
    vec<std::array<int, 3>> tri;
    umap<uint64_t, int> he; // directed edge -> halfedge
    vec<int> out;           // vertex -> a halfedge leaving it

    static uint64_t key(int u, int w) { return uint64_t(uint32_t(u)) << 32 | uint32_t(w); }
    static uint64_t ekey(int u, int w) { return u < w ? key(u, w) : key(w, u); }

    int nV() const { return pos.size(); }
    int nF() const { return tri.size(); }
    int tail(int h) const { return tri[h / 3][h % 3]; }
    int head(int h) const { return tri[h / 3][(h % 3 + 1) % 3]; }
    int prev(int h) const { return h / 3 * 3 + (h % 3 + 2) % 3; }
    int half(int u, int w) const { auto it = he.find(key(u, w)); return it == he.end() ? -1 : it->second; }
    int twin(int h) const { return half(head(h), tail(h)); }
    vec<int> around(int v) const { // the halfedges leaving v, ccw
        vec<int> r;
        for (int g = out[v]; ; ) { r.push_back(g); g = twin(prev(g)); if (g == out[v] || g < 0) break; }
        return r;
    }
    void index(int f) { for (int j = 0; j < 3; ++j) { he[key(tri[f][j], tri[f][(j + 1) % 3])] = 3 * f + j; out[tri[f][j]] = 3 * f + j; } }
    void unindex(int f) { for (int j = 0; j < 3; ++j) he.erase(key(tri[f][j], tri[f][(j + 1) % 3])); }

    explicit TriMesh(const Hmesh& hm) {
        for (auto p: hm.pos.rowwise()) pos.emplace_back(p);
        for (auto f: hm.idx.rowwise()) tri.push_back({f(0), f(1), f(2)});
        out.assign(nV(), -1);
        for (int f = 0; f < nF(); ++f) index(f);
    }
    // (u, w) split at its midpoint m: (u, w, c), (w, u, d) become (u, m, c), (w, m, d), (m, w, c), (m, u, d)
    int split_edge(int u, int w) {
        const int i = half(u, w) / 3, k = half(w, u) / 3, m = nV();
        const int c = tri[i][0] + tri[i][1] + tri[i][2] - u - w, d = tri[k][0] + tri[k][1] + tri[k][2] - u - w;
        pos.push_back((pos[u] + pos[w]) / 2);
        out.push_back(-1);
        unindex(i); unindex(k);
        tri[i] = {u, m, c}; tri[k] = {w, m, d};
        tri.push_back({m, w, c}); tri.push_back({m, u, d});
        for (int f: {i, k, nF() - 2, nF() - 1}) index(f);
        return m;
    }
    void split_face(int f) {
        const auto [a, b, c] = tri[f];
        const int m = nV();
        pos.push_back((pos[a] + pos[b] + pos[c]) / 3);
        out.push_back(-1);
        unindex(f);
        tri[f] = {a, b, m};
        tri.push_back({b, c, m}); tri.push_back({c, a, m});
        for (int g: {f, nF() - 2, nF() - 1}) index(g);
    }
};

struct Reembedding {
    TriMesh mesh;
    Emesh& tm;
    vec<int> lab;             // face -> tquad
    vec<int> vocc;            // vertex -> number of arcs through it
    umap<uint64_t, int> eocc; // edge -> the arc along it
    umap<uint64_t, int> mt;   // directed seam edge -> its matching
    vec<int> singular;
    // per input face the linear map of the integer-grid map, and per face here its input face: arcs are routed in the
    // metric of the map, which keeps the patches close to their rectangles
    const vec<Eigen::Matrix<double, 2, 3>>* metric = nullptr;
    vec<int> parent;
    bool wide = false; // the last route went through the wider set of tquads

    Reembedding(const Hmesh& hm, Emesh& tm, const vec<bool>& seam, const VecXi& matching, const VecXi& singular0): mesh(hm), tm(tm) {
        for (Edge e: hm.edges) {
            if (!seam[e.id]) continue;
            mt[TriMesh::key(e.half().tail().id, e.half().head().id)] =  matching(e.id);
            mt[TriMesh::key(e.half().head().id, e.half().tail().id)] = -matching(e.id);
        }
        singular.assign(singular0.data(), singular0.data() + singular0.size());
        vocc.assign(mesh.nV(), 0);
        for (const auto& [teid, _]: tm.live_tedges()) mark(teid, 1);
    }

    vec<Ehalf>& thalfs() { return tm.thalfs; }
    vec<Eedge>& tedges() { return tm.tedges; }
    vec<Equad>& tquads() { return tm.tquads; }
    bool fixed(int v) const { return v < singular.size() && singular[v] != 0; }
    double xof(int teid) { return thalfs()[2 * teid].x; } // a tedge and its thalfs 2 teid, 2 teid + 1 are made together
    int arc(int u, int w) const { auto it = eocc.find(TriMesh::ekey(u, w)); return it == eocc.end() ? -1 : it->second; }
    int face_left(int u, int w) const { const int h = mesh.half(u, w); METRIKO_CHECK(h >= 0, "no edge {} {}", u, w); return h / 3; }
    double weight(int u, int w) const {
        if (!metric) return (mesh.pos[u] - mesh.pos[w]).norm();
        return ((*metric)[parent[face_left(u, w)]] * (mesh.pos[w] - mesh.pos[u]).transpose()).norm();
    }
    double length(const vec<int>& ns) const { double r = 0; for (size_t k = 0; k + 1 < ns.size(); ++k) r += (mesh.pos[ns[k + 1]] - mesh.pos[ns[k]]).norm(); return r; }
    vec<int> path_of(int thid) { auto ns = tedges()[thalfs()[thid].teid].nids; if (!thalfs()[thid].cano) rg::reverse(ns); return ns; }

    void mark(int teid, int s) {
        const auto& ns = tedges()[teid].nids;
        for (int n: ns) vocc[n] += s;
        for (size_t k = 0; k + 1 < ns.size(); ++k)
            if (s > 0) eocc[TriMesh::ekey(ns[k], ns[k + 1])] = teid; else eocc.erase(TriMesh::ekey(ns[k], ns[k + 1]));
    }
    void set_path(int teid, vec<int> ns) {
        mark(teid, -1);
        tedges()[teid].nids = std::move(ns);
        mark(teid, 1);
        thalfs()[2 * teid].r = thalfs()[2 * teid + 1].r = length(tedges()[teid].nids);
    }
    void remove_tedge(int teid) {
        mark(teid, -1);
        for (int th: {2 * teid, 2 * teid + 1}) { std::erase_if(tquads()[thalfs()[th].tqid].data, [&](const Edata& e) { return e.thid == th; }); thalfs()[th] = {}; }
        tedges()[teid] = {};
    }
    // the seam, the labels and the arcs follow a split edge
    int split_edge(int u, int w) {
        const int i = face_left(u, w), k = face_left(w, u);
        const int m = mesh.split_edge(u, w);
        lab.push_back(lab[i]); lab.push_back(lab[k]);
        if (metric) { parent.push_back(parent[i]); parent.push_back(parent[k]); }
        vocc.push_back(0);
        singular.push_back(0);
        if (auto it = mt.find(TriMesh::key(u, w)); it != mt.end()) {
            const int x = it->second;
            mt.erase(TriMesh::key(u, w)); mt.erase(TriMesh::key(w, u));
            mt[TriMesh::key(u, m)] = mt[TriMesh::key(m, w)] = x;
            mt[TriMesh::key(m, u)] = mt[TriMesh::key(w, m)] = -x;
        }
        if (const int t = arc(u, w); t >= 0) {
            auto& ns = tedges()[t].nids;
            for (size_t q = 0; q + 1 < ns.size(); ++q)
                if ((ns[q] == u && ns[q + 1] == w) || (ns[q] == w && ns[q + 1] == u)) { ns.insert(ns.begin() + q + 1, m); break; }
            eocc.erase(TriMesh::ekey(u, w));
            eocc[TriMesh::ekey(u, m)] = eocc[TriMesh::ekey(m, w)] = t;
            vocc[m] = 1;
        }
        return m;
    }
    void split_face(int f) {
        mesh.split_face(f);
        lab.push_back(lab[f]); lab.push_back(lab[f]);
        if (metric) { parent.push_back(parent[f]); parent.push_back(parent[f]); }
        vocc.push_back(0);
        singular.push_back(0);
    }

    // the faces labelled with one of olds are shared out among news, each flooding from its own arcs
    void relabel(const vec<int>& olds, const vec<int>& news) {
        vec<int> pool;
        for (int f = 0; f < mesh.nF(); ++f) if (rg::contains(olds, lab[f])) { pool.push_back(f); lab[f] = -2; }
        for (int t: news) {
            std::queue<int> q;
            for (const auto& [thid, _]: tquads()[t].data) {
                const auto ns = path_of(thid);
                for (size_t k = 0; k + 1 < ns.size(); ++k) if (int f = face_left(ns[k], ns[k + 1]); lab[f] == -2) { lab[f] = t; q.push(f); }
            }
            for (; !q.empty(); q.pop())
                for (int j = 0, f = q.front(); j < 3; ++j) {
                    const int u = mesh.tri[f][j], w = mesh.tri[f][(j + 1) % 3];
                    if (int g = face_left(w, u); arc(u, w) < 0 && lab[g] == -2) { lab[g] = t; q.push(g); }
                }
        }
        for (int f: pool) METRIKO_CHECK(lab[f] != -2, "face {} left in no tquad of {}", f, news);
    }

    // the neighbours a path may leave fr to / reach to from, where restricted
    struct Ends { vec<int> first, last; bool fixed_first = false, fixed_last = false; };

    // the vertices a path from fr to to may pass: on no arc but the free ones, and not blocked
    auto passable(int fr, int to, const vec<int>& free, const vec<int>& blocked) {
        umap<int, int> fo;
        for (int t: free) for (int n: tedges()[t].nids) ++fo[n];
        return [=, this](int v) { return v == fr || v == to || (vocc[v] == (fo.contains(v) ? fo.at(v) : 0) && !rg::contains(blocked, v)); };
    }

    // dijkstra's shortest edge path from fr over the edges step admits to the first vertex done accepts, empty if none
    vec<int> dijkstra(int fr, auto&& step, auto&& done) {
        umap<int, double> dist = {{fr, 0}};
        umap<int, int> prev;
        std::priority_queue<std::pair<double, int>, vec<std::pair<double, int>>, std::greater<>> pq;
        for (pq.emplace(0, fr); !pq.empty(); ) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d > dist[u]) continue;
            if (done(u)) { vec<int> p = {u}; while (p.back() != fr) p.push_back(prev[p.back()]); rg::reverse(p); return p; }
            for (int h: mesh.around(u))
                if (const int w = mesh.head(h); step(u, w, h))
                    if (const double nd = d + weight(u, w); !dist.contains(w) || nd < dist[w]) { dist[w] = nd; prev[w] = u; pq.emplace(nd, w); }
        }
        return {};
    }
    bool inside(int h, const vec<int>& S) { return rg::contains(S, lab[h / 3]) && rg::contains(S, lab[mesh.twin(h) / 3]); }

    // the path from fr to to through the faces of the tquads in S
    vec<int> route(int fr, int to, const vec<int>& S, const vec<int>& free, const vec<int>& blocked, const Ends& ends) {
        if (fr == to) return {};
        const auto ok = passable(fr, to, free, blocked);
        return dijkstra(fr, [&](int u, int w, int h) {
            if (!ok(w) || (u == fr && ends.fixed_first && !rg::contains(ends.first, w)) || (w == to && ends.fixed_last && !rg::contains(ends.last, u))) return false;
            const int t = arc(u, w);
            return t >= 0 ? rg::contains(free, t) : inside(h, S);
        }, [&](int u) { return u == to; });
    }

    // along a chain of faces of S from fr to to, every crossed edge with both ends closed to the path is split. with no
    // such chain, or when faces is set, the faces of S around fr and to are split at their centroids instead
    bool refine(int fr, int to, const vec<int>& S, const vec<int>& free, const vec<int>& blocked, const Ends& e, bool faces) {
        const auto ok = passable(fr, to, free, blocked);
        auto inS = [&](int f) { return rg::contains(S, lab[f]); };
        if (!faces) {
            umap<int, int> from;
            std::queue<int> q;
            for (int h: mesh.around(fr))
                if (!e.fixed_first || rg::contains(e.first, mesh.head(h)))
                    for (int f: {h / 3, mesh.twin(h) / 3}) if (inS(f) && !from.contains(f)) { from[f] = -1; q.push(f); }
            int hit = -1;
            for (; !q.empty() && hit < 0; q.pop()) {
                const int g = q.front();
                for (int j = 0; j < 3; ++j)
                    if (mesh.tri[g][j] == to && (!e.fixed_last || rg::contains(e.last, mesh.tri[g][(j + 1) % 3]) || rg::contains(e.last, mesh.tri[g][(j + 2) % 3]))) hit = g;
                for (int j = 0; j < 3 && hit < 0; ++j) {
                    const int u = mesh.tri[g][j], w = mesh.tri[g][(j + 1) % 3];
                    const int k = face_left(w, u), t = arc(u, w);
                    if (!from.contains(k) && inS(k) && (t < 0 || rg::contains(free, t))) { from[k] = g; q.push(k); }
                }
            }
            if (hit >= 0) {
                vec<std::pair<int, int>> es;
                for (int f = hit; from[f] >= 0; f = from[f])
                    for (int j = 0; j < 3; ++j) {
                        const int u = mesh.tri[f][j], w = mesh.tri[f][(j + 1) % 3];
                        if (face_left(w, u) == from[f] && arc(u, w) < 0 && !ok(u) && !ok(w)) es.emplace_back(u, w);
                    }
                for (auto [u, w]: es) split_edge(u, w);
                if (!es.empty()) return true;
            }
        }
        std::set<int> fs;
        for (int v: {fr, to}) for (int h: mesh.around(v)) for (int f: {h / 3, mesh.twin(h) / 3}) if (inS(f)) fs.insert(f);
        for (int f: fs) split_face(f);
        return !fs.empty();
    }

    // the path from fr to to through the faces of S, or of the wider Sw, refining S as long as neither has one
    vec<int> route_or_refine(int fr, int to, const vec<int>& S, const vec<int>& free, const vec<int>& blocked = {}, std::function<Ends()> ends = {}, const vec<int>& Sw = {}) {
        auto touches = [&](int v) { for (int h: mesh.around(v)) if (rg::contains(S, lab[h / 3])) return true; return false; };
        for (int r = 0; r < 16; ++r) {
            const Ends e = ends ? ends() : Ends{};
            if (auto p = route(fr, to, S, free, blocked, e); !p.empty()) return p;
            wide = false;
            if (!Sw.empty()) if (auto p = route(fr, to, Sw, free, blocked, e); !p.empty()) { wide = true; return p; }
            if (!touches(fr) || !touches(to) || !refine(fr, to, S, free, blocked, e, r % 4 == 3)) break;
        }
        METRIKO_FAIL("no path from {} to {} through tquads {}", fr, to, S);
    }

    // the neighbours of v strictly between its neighbours lo and hi, ccw
    vec<int> between(int v, int lo, int hi) {
        vec<int> ns, res;
        for (int h: mesh.around(v)) ns.push_back(mesh.head(h));
        auto i = rg::find(ns, lo) - ns.begin();
        METRIKO_CHECK(i < ns.size() && rg::contains(ns, hi), "vertices {} and {} are not around {}", lo, hi, v);
        for (size_t k = 1; k < ns.size(); ++k) { int w = ns[(i + k) % ns.size()]; if (w == hi && lo != hi) break; if (w != lo) res.push_back(w); }
        return res;
    }
    // the neighbours of v along the arcs before and after its neighbour w, ccw
    std::pair<int, int> flanks(int v, int w) {
        vec<std::pair<int, int>> ns;
        for (int h: mesh.around(v)) ns.emplace_back(mesh.head(h), arc(v, mesh.head(h)));
        auto i = rg::find(ns, w, &std::pair<int, int>::first) - ns.begin();
        const int t = ns[i].second;
        int lo = -1, hi = -1;
        for (size_t k = 1; k < ns.size() && hi < 0; ++k) { auto [x, a] = ns[(i + k) % ns.size()];              if (a >= 0 && a != t) hi = x; }
        for (size_t k = 1; k < ns.size() && lo < 0; ++k) { auto [x, a] = ns[(i + ns.size() - k) % ns.size()]; if (a >= 0 && a != t) lo = x; }
        return {lo, hi};
    }
    // the arcs ending at n other than skip, ccw from skip
    vec<int> arcs_around(int n, int skip) {
        const auto hs = mesh.around(n);
        int at = -1;
        for (int i = 0; i < hs.size(); ++i) if (arc(n, mesh.head(hs[i])) == skip) at = i;
        METRIKO_CHECK(at >= 0, "arc {} does not leave node {}", skip, n);
        vec<int> res;
        for (int i = 1; i < hs.size(); ++i)
            if (const int t = arc(n, mesh.head(hs[(at + i) % hs.size()])); t >= 0 && t != skip && (tedges()[t].nids.front() == n || tedges()[t].nids.back() == n)) res.push_back(t);
        return res;
    }

    // (1) zero-arc collapse: a is removed and the other arcs at its non-critical end n0 are re-embedded from n1 one after
    // the other around n0, each leaving n1 next to the one before it
    bool collapse_arc(int a) {
        const auto an = tedges()[a].nids;
        int n0 = an.front(), n1 = an.back();
        auto degree = [&](int n) { int d = 0; for (int h: mesh.around(n)) d += arc(n, mesh.head(h)) >= 0; return d; };
        if (fixed(n0) || (!fixed(n1) && degree(n1) < degree(n0))) std::swap(n0, n1);
        if (fixed(n0)) return false;
        METRIKO_CHECK(n0 != n1, "zero arc {} is a loop", a);

        const auto bs = arcs_around(n0, a);
        vec<int> blocked = an;
        std::erase(blocked, n1);
        const int a1 = an.front() == n1 ? an[1] : an[an.size() - 2];
        vec<int> dead; // tquads that lost every arc, absorbed by the next re-embedding
        auto drop = [&](int teid) {
            const vec<int> tqs = {thalfs()[2 * teid].tqid, thalfs()[2 * teid + 1].tqid};
            remove_tedge(teid);
            for (int t: tqs) if (tquads()[t].id != -1 && tquads()[t].data.empty()) { tquads()[t].id = -1; dead.push_back(t); }
        };
        const int Pa = thalfs()[2 * a].tqid, Qa = thalfs()[2 * a + 1].tqid;
        drop(a);
        vec<int> rest; // a zero arc parallel to a is contracted with it, one with a length becomes a loop at n1
        for (int b: bs) {
            const auto& bn = tedges()[b].nids;
            if ((bn.front() == n0 ? bn.back() : bn.front()) != n1 || xof(b) != 0) rest.push_back(b); else drop(b);
        }
        METRIKO_CHECK(!rest.empty() || dead.empty(), "node {} has no arc left to absorb tquads {}", n0, dead);
        auto [lo1, hi1] = flanks(n1, a1);
        vec<int> Sall = dead; // every tquad around n0 and a, for an arc whose own two do not reach n1
        for (int t: {Pa, Qa}) if (!rg::contains(Sall, t)) Sall.push_back(t);
        for (int b: rest) for (int th: {2 * b, 2 * b + 1}) if (!rg::contains(Sall, thalfs()[th].tqid)) Sall.push_back(thalfs()[th].tqid);

        for (int b: rest) {
            const int L = thalfs()[2 * b].tqid, R = thalfs()[2 * b + 1].tqid;
            vec<int> S = {L, R};
            S.insert(S.end(), dead.begin(), dead.end());
            const bool fwd = tedges()[b].nids.front() == n0;
            const int  m   = fwd ? tedges()[b].nids.back() : tedges()[b].nids.front();
            auto first = [&] { Ends e; if (lo1 >= 0 && hi1 >= 0) { e.first = between(n1, lo1, hi1); e.fixed_first = true; } return e; };
            vec<int> p, kept, bl = blocked;
            if (m != n1) { // b reaches m where it was
                p = route_or_refine(n1, m, S, {b}, blocked, [&, b, m, fwd] {
                    const auto& bn = tedges()[b].nids;
                    Ends e = first();
                    if (auto [lo, hi] = flanks(m, fwd ? bn[bn.size() - 2] : bn[1]); lo >= 0 && hi >= 0) { e.last = between(m, lo, hi); e.fixed_last = true; }
                    return e;
                }, Sall);
            } else { // the loop: from n1 to the second vertex of b, then on along b
                if (tedges()[b].nids.size() == 2) split_edge(tedges()[b].nids[0], tedges()[b].nids[1]);
                auto old = tedges()[b].nids;
                if (!fwd) rg::reverse(old);
                kept.assign(old.begin() + 1, old.end());
                bl.insert(bl.end(), kept.begin() + 1, kept.end() - 1);
                p = route_or_refine(n1, kept.front(), S, {b}, bl, first, Sall);
            }
            if (hi1 < 0) hi1 = p[1]; // n1 had no arc: the ones after this go round it, back to this one
            lo1 = p[1];
            if (!kept.empty()) p.insert(p.end(), kept.begin() + 1, kept.end());
            if (!fwd) rg::reverse(p);
            set_path(b, std::move(p));
            if (wide) { vec<int> live; for (int t: Sall) if (tquads()[t].id != -1) live.push_back(t); relabel(Sall, live); }
            else relabel(S, L == R ? vec{L} : vec{L, R});
            dead.clear();
        }
        return true;
    }

    // (3) simple zero-patch collapse: the tquad across the second arc takes the embedding of the first one
    bool collapse_patch(int z) {
        auto& d = tquads()[z].data;
        if (d.size() != 2 || (d[0].side + 2) % 4 != d[1].side) return false;
        const int t_in = d[0].thid, b_in = d[1].thid, b_out = thalfs()[b_in].twid, T = thalfs()[b_out].tqid, b = thalfs()[b_in].teid;
        METRIKO_CHECK(thalfs()[t_in].nid_fr() == thalfs()[b_in].nid_to() && thalfs()[t_in].nid_to() == thalfs()[b_in].nid_fr(), "zero patch {} is not closed by its two arcs", z);
        rg::find(tquads()[T].data, b_out, &Edata::thid)->thid = t_in;
        thalfs()[t_in].tqid = T;
        mark(b, -1);
        thalfs()[b_in] = thalfs()[b_out] = {};
        tedges()[b] = {};
        d.clear();
        tquads()[z].id = -1;
        for (int& l: lab) if (l == z) l = T;
        return true;
    }

    // the inner vertex of ns closest to fr by a path through the faces of S off the arcs; its index in ns, -1 for none
    int nearest_on(int fr, const vec<int>& ns, const vec<int>& S) {
        umap<int, int> at;
        for (size_t k = 1; k + 1 < ns.size(); ++k) at[ns[k]] = k;
        const auto p = dijkstra(fr, [&](int u, int w, int h) { return (vocc[w] == 0 || at.contains(w)) && arc(u, w) < 0 && inside(h, S); }, [&](int u) { return at.contains(u); });
        return p.empty() ? -1 : at[p.back()];
    }

    // splits the arc of th, x0 of its quantized length before the new node, at the inner vertex nearest to near through
    // the faces of S, or else at fraction frac of its way. returns the new node
    int split_arc(int th, double frac, double x0, int near, const vec<int>& S) {
        const int teid = thalfs()[th].teid;
        if (tedges()[teid].nids.size() == 2) split_edge(tedges()[teid].nids[0], tedges()[teid].nids[1]);
        const auto ns = path_of(th);
        const double len = length(ns);
        double acc = 0, best = 1e300;
        int at = near >= 0 ? nearest_on(near, ns, S) : -1;
        for (size_t k = 1; k + 1 < ns.size() && at < 0; ++k) {
            acc += (mesh.pos[ns[k]] - mesh.pos[ns[k - 1]]).norm();
            if (std::abs(acc / len - frac) < best) { best = std::abs(acc / len - frac); at = k; }
        }
        if (at < 0) at = 1;
        const double xt = thalfs()[th].x;
        const bool cano = thalfs()[th].cano;
        const int  i    = cano ? at : (int)ns.size() - 1 - at; // part 1 is nids[0..i], part 2 nids[i..]
        const auto cn   = tedges()[teid].nids;
        const double x1 = cano ? x0 : xt - x0;
        const vec<int> p1(cn.begin(), cn.begin() + i + 1), p2(cn.begin() + i, cn.end());
        const int c = 2 * teid, w = c + 1, t2 = tedges().size(), c2 = thalfs().size(), w2 = c2 + 1;
        mark(teid, -1);
        tedges()[teid].nids = p1;
        mark(teid, 1);
        tedges().push_back({.id = t2, .nids = p2});
        mark(t2, 1);
        thalfs().push_back({.tm = &tm, .id = c2, .twid = w2, .teid = t2, .tqid = thalfs()[c].tqid, .cano = true,  .x = xt - x1, .r = length(p2)});
        thalfs().push_back({.tm = &tm, .id = w2, .twid = c2, .teid = t2, .tqid = thalfs()[w].tqid, .cano = false, .x = xt - x1, .r = length(p2)});
        thalfs()[c].x = thalfs()[w].x = x1;
        thalfs()[c].r = thalfs()[w].r = length(p1);
        { auto& d = tquads()[thalfs()[c].tqid].data; auto it = rg::find(d, c, &Edata::thid); d.insert(it + 1, Edata{c2, it->side}); }
        { auto& d = tquads()[thalfs()[w].tqid].data; auto it = rg::find(d, w, &Edata::thid); d.insert(it,     Edata{w2, it->side}); }
        return cn[i];
    }

    // (2) non-simple zero-patch split: the first t-joint on a long side is joined by a new zero arc to the node at the
    // same offset on the other side, split off its arc if there is none
    bool split_patch(int z) {
        auto sum = [&](int s) { double x = 0; for (int th: tquads()[z].thids(s)) x += thalfs()[th].x; return x; };
        const int sA = sum(0) == 0 && sum(2) == 0 ? 1 : sum(1) == 0 && sum(3) == 0 ? 0 : -1, sC = (sA + 2) % 4;
        if (sA < 0) return false;
        auto& d0 = tquads()[z].data;
        if (d0.size() <= 2 || rg::any_of(d0, [&](const Edata& e) { return e.side % 2 != sA % 2; })) return false;
        for (int i = 0; ; ++i) if (d0[i].side == sA && d0[(i + d0.size() - 1) % d0.size()].side != sA) { rg::rotate(d0, d0.begin() + i); break; }
        auto run = [&](int s) { vec<int> r; for (const auto& e: tquads()[z].data) if (e.side == s) r.push_back(e.thid); return r; };
        const auto A = run(sA), C = run(sC);
        double X = 0, dA = 1e300, dC = 1e300, o = 0;
        for (int th: A) X += thalfs()[th].x;
        int iA = -1, iC = -1;
        for (int i = 0; i + 1 < A.size(); ++i) { o += thalfs()[A[i]].x; if (o > 0 && o < X && o < dA) { dA = o; iA = i; } }
        o = 0;
        for (int i = 0; i + 1 < C.size(); ++i) { o += thalfs()[C[i]].x; if (X - o > 0 && X - o < X && X - o < dC) { dC = X - o; iC = i; } }
        if (iA < 0 && iC < 0) return false;

        auto node_at = [&](const vec<int>& side, bool from_end, double off, int near) {
            for (double acc = 0; int th: side) {
                const double x = thalfs()[th].x, lo = from_end ? X - acc - x : acc, hi = from_end ? X - acc : acc + x;
                if ((from_end ? lo : hi) == off && th != side.back()) return thalfs()[th].nid_to();
                if (off > lo && off < hi) return split_arc(th, (from_end ? hi - off : off - lo) / x, from_end ? hi - off : off - lo, near, {z});
                acc += x;
            }
            METRIKO_FAIL("no point at offset {} on a side of zero patch {}", off, z);
        };
        int j, k;
        double t; // the offset of j on A from its start, the one of k on C from its end
        if (iA >= 0 && (iC < 0 || dA <= dC)) { j = thalfs()[A[iA]].nid_to(); k = node_at(C, true, dA, j); t = dA; }
        else                                 { k = thalfs()[C[iC]].nid_to(); j = node_at(A, false, dC, k); t = dC; }

        const auto d = tquads()[z].data;
        int ia = -1, ic = -1; // by their offsets: a side can pass one node twice
        double oa = 0, oc = 0;
        for (int i = 0; i < d.size(); ++i) {
            if (d[i].side == sA) { oa += thalfs()[d[i].thid].x; if (ia < 0 && oa == t && thalfs()[d[i].thid].nid_to() == j) ia = i; }
            if (d[i].side == sC) { oc += thalfs()[d[i].thid].x; if (ic < 0 && oc == X - t && thalfs()[d[i].thid].nid_to() == k) ic = i; }
        }
        METRIKO_CHECK(ia >= 0 && ic > ia, "zero patch {} has no nodes {} and {} on its long sides", z, j, k);
        auto p = route_or_refine(j, k, {z}, {}, {}, [&] { // into the patch where its sides pass j and k
            auto inner = [&](int arrive, int at) { const auto pa = path_of(d[arrive].thid), pl = path_of(d[(arrive + 1) % d.size()].thid); return between(at, pl[1], pa[pa.size() - 2]); };
            return Ends{inner(ia, j), inner(ic, k), true, true};
        });
        const int g = tedges().size(), gc = thalfs().size(), gt = gc + 1, z2 = tquads().size();
        tedges().push_back({.id = g, .nids = p});
        mark(g, 1);
        thalfs().push_back({.tm = &tm, .id = gc, .twid = gt, .teid = g, .tqid = z2, .cano = true,  .x = 0, .r = length(p)});
        thalfs().push_back({.tm = &tm, .id = gt, .twid = gc, .teid = g, .tqid = z,  .cano = false, .x = 0, .r = length(p)});
        // z keeps A after j, C up to k, then g back to j; z2 takes C after k, A up to j, then g on to k
        vec<Edata> d1(d.begin() + ia + 1, d.begin() + ic + 1), d2(d.begin() + ic + 1, d.end());
        d1.push_back({gt, (sA + 3) % 4});
        d2.insert(d2.end(), d.begin(), d.begin() + ia + 1);
        d2.push_back({gc, (sA + 1) % 4});
        tquads()[z].data = d1;
        tquads().push_back({.id = z2, .data = d2});
        for (const auto& e: d2) thalfs()[e.thid].tqid = z2;
        relabel({z}, {z, z2});
        return true;
    }
};

// the t-mesh on hm, every node the vertex of its own id
inline std::unique_ptr<Emesh> emesh_on(const Hmesh& hm, const VecXi& singular, vec<Eedge> tedges, vec<Ehalf> thalfs, vec<Equad> tquads) {
    auto em = std::make_unique<Emesh>(hm);
    for (Vert v: hm.verts) { em->tnodes.push_back(HmLocOnV{v.id}); em->fixed.push_back(singular[v.id] != 0); }
    em->tedges = std::move(tedges);
    em->thalfs = std::move(thalfs);
    em->tquads = std::move(tquads);
    for (auto& th: em->thalfs) th.tm = em.get();
    return em;
}

// tm0 embedded into hm along the paths of its segments, collapsed, and re-embedded onto hm refined, which comes back
// with its seam, matching and singularities
inline std::unique_ptr<Emesh> reembed_tmesh(std::unique_ptr<Hmesh>& hm, const Emesh& tm0, const vec<HalfData>& data, vec<bool>& seam, VecXi& matching, VecXi& singular,
                                            const vec<Eigen::Matrix<double, 2, 3>>* metric = nullptr, const vec<int>* parent = nullptr) {
    auto tm = emesh_on(*hm, singular, tm0.tedges, tm0.thalfs, tm0.tquads);
    for (auto& te: tm->tedges) te.nids.clear();
    for (const HalfData& d: data) { // sorted by thid, then order
        if (!tm0.thalfs[d.thid].cano) continue;
        auto& nids = tm->tedges[tm0.thalfs[d.thid].teid].nids;
        if (nids.empty()) nids.push_back(d.half.tail().id);
        nids.push_back(d.half.head().id);
    }
    Reembedding re(*hm, *tm, seam, matching, singular);
    if (metric && parent) { re.metric = metric; re.parent = *parent; }
    re.lab.assign(re.mesh.nF(), -1);
    vec<std::pair<int, int>> chords; // split once, a band of faces between two arcs has a free path along its middle
    for (int f = 0; f < re.mesh.nF(); ++f)
        for (int j = 0; j < 3; ++j)
            if (const int u = re.mesh.tri[f][j], w = re.mesh.tri[f][(j + 1) % 3]; u < w && re.arc(u, w) < 0 && re.vocc[u] > 0 && re.vocc[w] > 0) chords.emplace_back(u, w);
    for (auto [u, w]: chords) re.split_edge(u, w);
    vec<int> all;
    for (const auto& tq: tm->live_tquads()) all.push_back(tq.id);
    re.relabel({-1}, all);

    for (bool any = true; any; ) {
        any = false;
        for (int t = 0; t < tm->tedges.size(); ++t) if (tm->tedges[t].id != -1 && re.xof(t) == 0 && re.collapse_arc(t)) any = true;
        for (int z = 0; z < tm->tquads.size(); ++z) if (tm->tquads[z].id != -1 && re.collapse_patch(z)) any = true;
        for (int z = 0; z < tm->tquads.size() && !any; ++z) if (tm->tquads[z].id != -1 && re.split_patch(z)) any = true;
    }

    MatXd V(re.mesh.nV(), 3);
    MatXi F(re.mesh.nF(), 3);
    for (int v = 0; v < re.mesh.nV(); ++v) V.row(v) = re.mesh.pos[v];
    for (int f = 0; f < re.mesh.nF(); ++f) F.row(f) << re.mesh.tri[f][0], re.mesh.tri[f][1], re.mesh.tri[f][2];
    auto hm1 = std::make_unique<Hmesh>(V, F);
    seam = vec(hm1->nE, false);
    matching = VecXi::Zero(hm1->nE);
    for (Edge e: hm1->edges)
        if (auto it = re.mt.find(TriMesh::key(e.half().tail().id, e.half().head().id)); it != re.mt.end()) { seam[e.id] = true; matching(e.id) = it->second; }
    singular = Eigen::Map<VecXi>(re.singular.data(), re.singular.size());
    auto em = emesh_on(*hm1, singular, std::move(tm->tedges), std::move(tm->thalfs), std::move(tm->tquads));
    hm = std::move(hm1);
    return em;
}
}
#endif
