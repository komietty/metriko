//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_ITER_ROUNDING_INIT_H
#define METRIKO_ITER_ROUNDING_INIT_H
#include <stdexcept>
#include <igl/local_basis.h>
#include <igl/slice.h>
#include <igl/speye.h>
#include <igl/unique.h>
#include "metriko/common/typedef.h"
#include "metriko/solver/matrix_ops.h"

namespace metriko {
    struct NaiveIntegration {
        SprsD UFull; // parmMat * URaw.
        SprsD X2F;   // convert x to the field with parameter length
        VecXd x0;

        // The continuous solver computes its own Poisson solution after pinning the gauge.
        NaiveIntegration(const SprsD& G2, SprsD basis)
            : UFull(std::move(basis)), X2F((G2 * UFull).pruned()) {}

        NaiveIntegration(
            const SprsD &G2,
            const SprsD &Cfull,
            const VecXd &F2,
            const VecXi &fixedIdcs,
            const VecXd &fixedVals,
            const SprsD &weightMatrix, // per face weight of the poisson energy, repeated over the 2N rows of the face
            const double length
        ) : NaiveIntegration(G2, sparse_null_space(Cfull)) {
            //----- Generating naive poisson solution -----
            // Compute poisson eq. so that the gradient of enegy function equal to zero.
            // Conceptually it computes uv to follow the given nvec with the constraint.
            // See eq. (6) in the report by Bommes(2012)
            // if isometricity is not important, then the solver below might have room for optimization
            // e.g. consider only the conformality... use conformal optimization

            SprsD E = X2F.transpose() * weightMatrix * X2F * length;
            VecXd f = X2F.transpose() * weightMatrix * F2;
            SprsD constMat(fixedIdcs.size(), UFull.cols());

            igl::slice(UFull, fixedIdcs, 1, constMat);

            vec<TripD> bmT;

            for (const auto& [r, c, v]: nonzeros(E)) bmT.emplace_back(r, c, v);
            for (const auto& [r, c, v]: nonzeros(constMat)) {
                bmT.emplace_back(r + E.rows(), c, v);
                bmT.emplace_back(c, r + E.rows(), v);
            }

            // the fixed values are constraints C x = v on a few variables only: write x = x0 + Z y, with Z the identity
            // on the untouched variables and the (dense, small) kernel of C on the touched ones. E restricted to y is
            // symmetric positive definite and is solved by cholesky; the LU of the full KKT system is the fallback
            VecXd XSmall;
            VecXd xp;
            const SprsD Z   = sparse_null_space(constMat, fixedVals, xp);
            const SprsD Ey  = Z.transpose() * E * Z;
            const VecXd rhs = Z.transpose() * (f - E * xp);
            SparseLLT<SprsD> llt(Ey); // type annotation is needed for wasm
            const VecXd y = llt.solve(rhs);
            // a (nearly) singular E passes the factorization but not the solve
            if (llt.info() == Eigen::Success && y.allFinite() && (Ey * y - rhs).norm() <= 1e-8 * std::max(rhs.norm(), 1.)) { XSmall = xp + Z * y; }
            else {
                SprsD bigMat = sparse(E.rows() + constMat.rows(), E.rows() + constMat.rows(), bmT);
                VecXd bigRhs(f.size() + fixedVals.size());
                bigRhs << f, fixedVals;
                Eigen::SparseLU solver(bigMat);
                if (solver.info() != Eigen::Success) METRIKO_FAIL("initial Poisson solve (SparseLU) failed");
                VecXd XSmallFull = solver.solve(bigRhs);
                XSmall = XSmallFull.head(UFull.cols());
            }

            x0 = UFull * XSmall;
        }
    };
}
#endif
