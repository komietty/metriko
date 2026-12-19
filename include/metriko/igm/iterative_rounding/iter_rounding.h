//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_ITER_ROUNDING_H
#define METRIKO_ITER_ROUNDING_H
#include <algorithm>
#include "iter_rounding_locinj.h"

namespace metriko {
    inline bool iterative_rounding(
        const VecXi &fixedIdcs,
        const VecXd &fixedVals,
        const SprsD &weightMatrix,
        const VecXi &singularIdcs,
        const VecXi &integerIdcs,
        const double length,
        const SprsD &Cfull,
        const SprsD &G2,
        const int N,
        const int n,
        const int nF,
        const bool seamless,
        const bool roundSeams,
        const bool locInj,
        const VecXd& field, // intrinsic field
        const MatXc& crnrP, // per face its corners in the face basis
        const std::function<bool(const VecXd& x)> &iter_cb,
        VecXd& fullx
    ) {
        NaiveIntegration ni(G2, Cfull, field, fixedIdcs, fixedVals, weightMatrix, length);
        fullx = ni.x0;
        if (!locInj) return !seamless; // rounding needs the locally injective solve

        vec<int>    I(fixedIdcs.begin(), fixedIdcs.end());
        vec<double> V(fixedVals.begin(), fixedVals.end());
        auto solve = [&](const bool untangle) {
            VecXd x;
            const VecXi i = Eigen::Map<VecXi>(I.data(), I.size());
            const VecXd v = Eigen::Map<VecXd>(V.data(), V.size());
            if (!integrate_locinj(ni, i, v, weightMatrix, length, field, crnrP, N, nF, iter_cb, untangle, x)) return false;
            fullx = x;
            return true;
        };

        if (!solve(true)) return false;
        if (!seamless) return true;

        // round the variable closest to an integer, pin it, solve again. bommes et al. 2013, sec. 3.4
        vec<int> left(singularIdcs.begin(), singularIdcs.end());
        vec<int> rest(integerIdcs.begin(), integerIdcs.end());
        if (roundSeams) { left = rest; rest.clear(); }
        for (;;) {
            if (left.empty()) { if (rest.empty()) return true; std::swap(left, rest); }
            auto it = rg::min_element(left, {}, [&](int i) { return std::abs(fullx(i) - std::round(fullx(i))); });
            const int i = *it;
            left.erase(it);
            if (rg::contains(I, i)) continue;
            const double x = fullx(i), r = std::round(x);
            I.push_back(i);
            V.push_back(r);
            if (std::abs(x - r) <= 1e-6 || solve(false)) continue;
            V.back() = x > r ? r + 1 : r - 1; // the other neighbouring integer
            if (solve(false)) continue;
            V.back() = r;
            if (!solve(true)) return false;
        }
    }
}
#endif
