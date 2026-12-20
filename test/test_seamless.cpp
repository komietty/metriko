//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#include "metriko/igm/seamless.h"

using namespace metriko;

// A thin box forces rounding up the short edge. The first map has 240
// cells for a target of 208. Check that the correction reduces this error.
static bool correct_density() {
    vec<igm_detail::Triangle> faces;
    auto side = [&](int a, int b, int c, int d, double height) {
        const complex u(10, 0), v(0, height);
        faces.push_back({{a,b,c}, {0.,u,u+v}, {}});
        faces.push_back({{a,c,d}, {0.,u+v,v}, {}});
    };
    side(0,3,2,1,10);
    side(4,5,6,7,10);
    side(0,1,5,4,.2);
    side(1,2,6,5,.2);
    side(2,3,7,6,.2);
    side(3,0,4,7,.2);
    igm_detail::Quantizer q;
    vec<double> ratios;
    if (!q.initialize(faces, 208) || !q.fit(1, 208, [&](const auto&, double ratio) {
        ratios.push_back(ratio);
        return true;
    })) return false;
    return ratios.size() > 1 && ratios.front() > 1.10 && std::abs(ratios.back() - 1) < 0.10;
}

int main() {
    MatXd V(8, 3);
    V << 0,0,0, 1,0,0, 1,1,0, 0,1,0,
         0,0,1, 1,0,1, 1,1,1, 0,1,1;
    MatXi F(12, 3);
    F << 0,2,1, 0,3,2, 4,5,6, 4,6,7,
         0,1,5, 0,5,4, 1,2,6, 1,6,5,
         2,3,7, 2,7,6, 3,0,4, 3,4,7;
    if (compute_seamless_map(V, F, {}) || compute_seamless_map(V, F, {0.}) ||
        compute_seamless_map(V, F.topRows(11))) return 1;

    auto map = compute_seamless_map(V, F, {0.08, 0.02, 0.05});
    if (!map || map->grids.size() != 3 || map->singular.sum() != 8) return 2;
    if (!map->pos.topRows(8).isApprox(V) || map->idx.rows() != 2 * map->pos.rows() - 4) return 3;
    for (double scale : {0.02, 0.05, 0.08}) {
        const auto& grid = map->grids.at(scale);
        if (grid.uv.size() != map->idx.size()) return 4;
        double area = 0;
        for (int h = 0; h < grid.uv.size(); h += 3) {
            const complex a = grid.uv[h+1] - grid.uv[h], b = grid.uv[h+2] - grid.uv[h];
            const double det = std::imag(std::conj(a) * b);
            if (!(det > 0)) return 5;
            area += det / 2;
        }
        // Unit cube surface area is six, squared bounding-box diagonal is three.
        const double target = 2 / (scale * scale);
        if (std::abs(area / target - grid.areaRatio) > 1e-8 || std::abs(grid.areaRatio - 1) > 0.2) return 6;
    }
    auto single = compute_seamless_map(V, F, {0.08});
    if (!single || single->grids.size() != 1 || !single->grids.contains(0.08)) return 7;
    if (!correct_density()) return 8;
}
