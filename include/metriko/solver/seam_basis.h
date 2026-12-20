//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_SEAM_BASIS_H
#define METRIKO_SEAM_BASIS_H
#include <map>
#include <numeric>
#include <set>
#include "metriko/solver/matrix_ops.h"

namespace metriko::igm_detail {
// Eliminate seam constraints using unit pivots. Pivot on sparse translation
// columns first, cone coordinates last and never on the translation gauge.
// If no unit pivot is available, the ordinary real kernel is still valid.
inline SprsD seam_basis(const SprsD& C, const VecXi& singular, const VecXi& fixed) {
    vec<int> prio(C.cols(), 0);
    for (int i: singular) prio[i] = 1;
    for (int i: fixed) prio[i] = -1;
    using Row = std::map<int, long long>;
    const int nx = C.cols();
    vec<Row> rows(C.rows());
    for (const auto& [r, c, v]: nonzeros(C)) {
        const long long k = std::llround(v);
        if (std::abs(v - (double)k) > 1e-9) return sparse_null_space(C); // not an integer matrix
        if (k != 0) rows[r][c] = k;
    }
    vec<std::set<int>> col_rows(nx);
    for (int r = 0; r < (int)rows.size(); ++r) for (auto [c, v]: rows[r]) col_rows[c].insert(r);
    vec<int> pivot_row(nx, -1);
    vec<bool> done(rows.size(), false);

    auto normalize = [&](int r) {
        long long g = 0;
        for (auto [c, v]: rows[r]) g = std::gcd(g, std::abs(v));
        if (g > 1) for (auto& [c, v]: rows[r]) v /= g;
    };

    for (;;) {
        bool progress = false, pending = false;
        for (int r = 0; r < (int)rows.size(); ++r) {
            if (done[r]) continue;
            if (rows[r].empty()) { done[r] = true; continue; }
            normalize(r);
            int p = -1;
            for (auto [c, v]: rows[r]) {
                if (std::abs(v) != 1 || prio[c] < 0) continue;
                if (p == -1 || prio[c] < prio[p] || (prio[c] == prio[p] && col_rows[c].size() < col_rows[p].size())) p = c;
            }
            if (p == -1) { pending = true; continue; } // no unit pivot yet: a later elimination may leave one
            if (rows[r][p] < 0) for (auto& [c, v]: rows[r]) v = -v;
            const vec<int> others(col_rows[p].begin(), col_rows[p].end());
            for (int j: others) {
                if (j == r) continue;
                const long long f = rows[j][p];
                for (auto [c, v]: rows[r]) {
                    auto it = rows[j].find(c);
                    // Leave the integer path before a product can overflow or lose precision.
                    if (std::abs(f) > (1LL << 52) / std::abs(v)) return sparse_null_space(C);
                    const long long nv = (it == rows[j].end() ? 0 : it->second) - f * v;
                    if (std::abs(nv) > (1LL << 52)) return sparse_null_space(C);
                    if (nv == 0) { if (it != rows[j].end()) { rows[j].erase(it); col_rows[c].erase(j); } }
                    else if (it == rows[j].end()) { rows[j][c] = nv; col_rows[c].insert(j); }
                    else it->second = nv;
                }
            }
            pivot_row[p] = r;
            done[r] = true;
            progress = true;
        }
        if (!pending) break;
        if (!progress) return sparse_null_space(C);
    }

    vec<int> free_col(nx, -1);
    int ny = 0;
    for (int c = 0; c < nx; ++c) if (pivot_row[c] == -1) free_col[c] = ny++;
    vec<TripD> T;
    for (int c = 0; c < nx; ++c) {
        if (pivot_row[c] == -1) { T.emplace_back(c, free_col[c], 1.); continue; }
        for (auto [k, v]: rows[pivot_row[c]]) if (k != c) T.emplace_back(c, free_col[k], -(double)v); // x_c = - sum v x_k
    }
    return sparse(nx, ny, T);
}
}
#endif
