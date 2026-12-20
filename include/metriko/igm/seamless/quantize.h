//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#pragma once
#include <compare>
#include <cstdint>
#include "decimate.h"

namespace metriko::igm_detail {

// Halfedges are numbered 3 * face + corner. Require exactly one halfedge in
// each direction, both on the coarse surface and on its common subdivision.
inline vec<int> opposites(int faces, auto vertex) {
    using Key = std::uint64_t;
    auto key = [](int a, int b) { return (Key(a) << 32) | Key(b); };
    std::unordered_map<Key, int> edges;
    vec<int> twin(3 * faces, -1);
    for (int h = 0; h < 3 * faces; ++h) {
        const int a = vertex(h / 3, h % 3), b = vertex(h / 3, (h + 1) % 3);
        if (a == b || !edges.emplace(key(a, b), h).second) return {};
        if (auto it = edges.find(key(b, a)); it != edges.end()) {
            twin[it->second] = h;
            twin[h] = it->second;
        }
    }
    if (rg::contains(twin, -1)) return {};
    return twin;
}

// Coudert-Osmont et al. 2024, "Quad Mesh Quantization Without a T-Mesh",
// sec. 4.2. An integer edge update travels through faces in quarter turns.
// Open paths cancel closure errors. Cycles improve an already closed map.
class Quantizer {
    // Lexicographic path cost (sec. 4.4). Invalid triangles cost the most.
    struct Cost {
        double invalid = 0, uphill = 0, downhill = 0;
        auto operator<=>(const Cost&) const = default;
        Cost operator+(Cost b) const {
            return {invalid + b.invalid, uphill + b.uphill, downhill + b.downhill};
        }
    };
    struct Node {
        Cost cost;
        int prev = -1;
        bool visited = false;
    };
    struct Path {
        Cost cost{INF};
        vec<int> steps;
    };

    vec<int> twin, turn;
    vec<complex> reference, target, edge;
    vec<Node> nodes;
    vec<int> touched;
    vec<int> seen;  // stamp of the last apply that recorded a halfedge
    int stamp = 1;
    vec<std::pair<int, complex>> saved;

    complex gap(int f) const { return edge[3*f] + edge[3*f+1] + edge[3*f+2]; }

    // Check the orientation after transporting d from in to out.
    bool positive(int f, int in = -1, int out = -1, complex d = {}) const {
        auto e = [&](int h) { return edge[h] + (h == out ? d : h == in ? -d : complex{}); };
        const auto a = e(3*f), b = e(3*f+1), c = e(3*f+2);
        return cross(a, b) > 0 && cross(b, c) > 0 && cross(c, a) > 0;
    }

    Cost cost(int h, complex d, bool valid) const {
        if (!valid) return {1};
        const double gain = dot(d, target[h] - edge[h]);
        return gain > 0.5 ? Cost{0, 0, 1 / (0.5 + gain)} : Cost{0, 1 - gain};
    }

    // Dijkstra state 4*h + a leaves halfedge h with unit direction a.
    // Reset only states reached by the preceding search.
    void search(int start, int direction, bool cycle, Path& best) {
        for (int s : touched) nodes[s] = {};
        touched.clear();
        using Entry = std::pair<Cost, int>;
        auto later = [](const Entry& a, const Entry& b) { return a.first > b.first; };
        std::priority_queue<Entry, vec<Entry>, decltype(later)> queue;
        auto visit = [&](int state, Cost dist, int prev) {
            auto& node = nodes[state];
            if (node.visited || !(dist < best.cost)) return;
            if (node.prev < 0) touched.push_back(state);
            else if (!(dist < node.cost)) return;
            node = {dist, prev};
            queue.emplace(dist, state);
        };
        const int seed = 4 * start + direction;
        const complex delta = rotation(direction);
        visit(seed, cycle ? Cost{} : cost(start, delta, positive(start/3, -1, start, delta)), seed);
        int end = -1;
        while (!queue.empty()) {
            const auto [dist, s] = queue.top();
            queue.pop();
            if (!(dist < best.cost)) break;
            if (nodes[s].visited) continue;
            nodes[s].visited = true;
            const int h = s / 4, in = twin[h], f = in / 3;
            const int a = (s % 4 - turn[h] + 4) % 4;
            const complex d = rotation(a);
            const bool finish = cycle ? f == start/3 && a == direction && s != seed
                                      : f != start/3 && dot(d, gap(f)) > 0;
            if (finish) {
                const Cost last = cycle ? cost(start, d, positive(f, in, start, d))
                                        : Cost{positive(f, in, -1, d) ? 0. : 1.};
                if (dist + last < best.cost) { best.cost = dist + last; end = s; }
            }
            for (int out = 3*f; out < 3*f+3; ++out)
                if (out != in) visit(4*out+a, dist + cost(out, d, positive(f, in, out, d)), s);
        }
        if (end < 0) return;
        best.steps.clear();
        for (int s = end; s != seed; s = nodes[s].prev) best.steps.push_back(s);
        best.steps.push_back(seed);
    }

    // Each step updates both sides of its seam; summing over distinct halfedges gives a net-zero cycle exactly zero change.
    double apply(const Path& path, double sign = 1) {
        saved.clear();
        for (int s : path.steps) {
            const int h = s / 4;
            const complex d = sign * rotation(s % 4);
            for (int g : {h, twin[h]}) if (seen[g] != stamp) { seen[g] = stamp; saved.emplace_back(g, edge[g]); }
            edge[h] += d;
            edge[twin[h]] -= rotation(-turn[h]) * d;
        }
        ++stamp;
        double change = 0;
        for (const auto& [g, old] : saved)
            change += (std::norm(edge[g] - target[g]) - std::norm(old - target[g])) / std::norm(target[g]);
        return change;
    }

    static int dominant(complex z) {
        if (std::abs(z.real()) >= std::abs(z.imag())) return z.real() >= 0 ? 0 : 2;
        return z.imag() >= 0 ? 1 : 3;
    }

    bool close_triangles() {
        for (int f = 0; f < edge.size()/3; ++f) {
            while (gap(f) != complex{}) {
                const auto before = gap(f);
                const int direction = (dominant(before) + 2) % 4;
                Path path;
                for (int h = 3*f; h < 3*f+3; ++h) search(h, direction, false, path);
                if (path.steps.empty()) return false;
                apply(path);
                if (std::norm(gap(f)) >= std::norm(before)) return false;
            }
        }
        for (int f = 0; f < edge.size()/3; ++f)
            if (gap(f) != complex{} || !positive(f)) return false;
        return true;
    }

    void improve() {
        // Every accepted cycle preserves feasibility. Stop even if the energy
        // decrease is lost to floating point cancellation on very short edges.
        for (int sweep = 0; sweep < 128; ++sweep) {
            bool changed = false;
            for (int h = 0; h < edge.size(); ++h) for (int a = 0; a < 4; ++a) {
                // A closed map is already feasible. Prune a cycle as soon
                // as one of its steps would invert a triangle.
                Path path{Cost{1}, {}};
                search(h, a, true, path);
                if (path.steps.empty()) continue;
                const double change = apply(path);
                if (change < -1e-12 && rg::all_of(path.steps, [&](int s) {
                    return positive(s / 12) && positive(twin[s / 4] / 3);
                })) changed = true;
                else apply(path, -1);
            }
            if (!changed) break;
        }
    }

    double area(const vec<complex>& edges) const {
        double sum = 0;
        for (int h = 0; h < edges.size(); h += 3) sum += cross(edges[h], edges[h+1]);
        return sum / 2;
    }

public:
    bool initialize(const vec<Triangle>& triangles, double cells) {
        twin = opposites(triangles.size(), [&](int f, int k) { return triangles[f].v[k]; });
        if (twin.empty()) return false;
        for (const auto& t : triangles)
            for (int i = 0; i < 3; ++i) reference.push_back(t.p[(i+1)%3] - t.p[i]);
        for (int h = 0; h < twin.size(); ++h) {
            const auto v = reference[h], u = reference[twin[h]];
            if (!(std::abs(v) > 0 && std::abs(u) > 0)) return false;
            const int r = quarter_turn(-v / u);
            if (!(std::abs(v + rotation(r)*u) <= 1e-6)) return false;
            turn.push_back(r);
        }
        const double factor = std::sqrt(cells / area(reference));
        if (!(factor > 0) || !std::isfinite(factor)) return false;
        for (auto& z : reference) z *= factor;
        target = reference;
        edge.resize(twin.size());
        nodes.resize(4 * twin.size());
        seen.assign(twin.size(), 0);
        // Refine the initial lattice until rounding admits positive faces.
        for (int scale = 1; scale <= 1024; scale *= 2) {
            for (int h = 0; h < twin.size(); ++h) if (h < twin[h]) {
                const complex z = double(scale) * target[h];
                complex q(std::round(z.real()), std::round(z.imag()));
                if (q == complex{}) q = rotation(dominant(z));
                edge[h] = q;
                edge[twin[h]] = -rotation(-turn[h]) * q;
            }
            if (close_triangles()) return true;
        }
        return false;
    }

    // Start each coarser grid from the previous integer map. A positive
    // integer triangle needs at least half a cell, even after correction.
    bool fit(double lengthRatio, double cells, auto accept) {
        if (!(cells > 0) || !std::isfinite(cells)) return false;
        vec<complex> best;
        double error = INF;
        for (int pass = 0; pass < 4; ++pass) {
            for (int h = 0; h < edge.size(); ++h) target[h] = lengthRatio * reference[h];
            improve();
            const double ratio = area(edge) / cells;
            if (std::abs(ratio - 1) < error && accept(edge, ratio)) {
                error = std::abs(ratio - 1);
                best = edge;
            }
            if (ratio <= 1.10 || edge.size() / 6. > 1.10 * cells) break;
            lengthRatio *= std::clamp(1 / std::sqrt(ratio), 0.65, 0.90);
        }
        edge = std::move(best);
        return !edge.empty();
    }
};
}
