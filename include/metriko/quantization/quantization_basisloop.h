//
// Copyright (C) 2025 Saki Komikado <komietty@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.
//
#ifndef METRIKO_QUANTIZATION_BASISLOOP_H
#define METRIKO_QUANTIZATION_BASISLOOP_H
#include "metriko/tmesh/emesh.h"

namespace metriko {
    // side of every thalf within its tquad. emesh keeps it only inside the tquad data, so the quantization,
    // which looks it up for every step of the search, builds the table once
    inline VecXi thalf_sides(const Emesh& tm) {
        VecXi sides = VecXi::Constant(tm.thalfs.size(), -1);
        for (const Equad& tq: tm.live_tquads())
            for (const Edata& d: tq.data) sides[d.thid] = d.side;
        return sides;
    }
}
#endif
