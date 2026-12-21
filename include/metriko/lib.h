#ifndef METRIKO_LIB_H
#define METRIKO_LIB_H
#include <expected>
#include "hmesh/hmesh.h"
#include "hmesh/cleanup.h"
#include "nvec/face_rosy_field.h"
#include "igm/parameterization.h"
#include "igm/seamless.h"
#include "quantization/quantization.h"
#include "tmesh/emesh.h"
#include "tmesh/emesh_validate.h"
#include "tmesh/emesh_reembed.h"
#include "metriko/tutte/tutte_cutting.h"
#include "metriko/tutte/tutte_params.h"
#include "metriko/tutte/tutte_slim.h"
#include "metriko/qex/sanitization.h"
#include "metriko/qex/gen_q_vert.h"
#include "metriko/qex/gen_q_port.h"
#include "metriko/qex/gen_q_edge.h"
#include "metriko/qex/gen_q_face.h"
#include "patching.h"

namespace metriko {
constexpr int    slim_max_iter = 50;
constexpr double slim_rel_tol  = 1e-4;

struct RemeshStage {
    std::unique_ptr<Hmesh> hmesh;
    std::unique_ptr<Mgrph> mgrph;
    std::unique_ptr<Hmesh> hmesh_emb; // the mesh the t-mesh is embedded in
    std::unique_ptr<Emesh> emesh;
    std::unique_ptr<Hmesh> hmesh_cut; // the mesh with the t-mesh embedded, cut along the seam
    MatXd                  uv;        // per vertex of hmesh_cut: the slim result
    vec<qex::Qport>        q_ports;
    vec<qex::Qedge>        q_edges;
    vec<qex::Qface>        q_faces;
    MatXd                  q_pos;
    MatXi                  q_idx;
    MatXi                  q_val;
};

struct RemeshResult {
    MatXd pos;
    MatXi idx;
    MatXi val;
};

inline RemeshStage compute_quadrangulation_stage(
    const MatXd& V,
    const MatXi& F,
    const double scale,
    const bool calign,
    const bool refine,
    const bool repair
) {
    MatXd Vc = V;
    MatXi Fc = F;
    cleanup_mesh(Vc, Fc);
    auto unit = grid_unit(Vc, scale);
    auto hm   = std::make_unique<Hmesh>(MatXd(Vc / unit), Fc);
    auto rawf = FaceRosyField(*hm, 4, calign? FieldType::CurvatureAligned : FieldType::Smoothest);
    if (repair) {
        igm_detail::fix_holonomy(rawf);
        igm_detail::split_high_cones(rawf);
    }
    auto seam = compute_seam(rawf);
    auto cutm = compute_cut_mesh(*hm, seam);
    auto cmbf = compute_combbed_field(rawf, seam);
    auto extf = compute_extrinsic_field(*cmbf, 4);

    auto rp = RosyParameterization(*hm, *cutm, extf, cmbf->singular, cmbf->matching, seam, 4, scale);
    rp.setup();
    METRIKO_CHECK(rp.integ(), "the integer-grid map is not locally injective");

    hm->cfn = VecXc(hm->nF * 3);
    for (const Face f: hm->faces) {
        hm->cfn(f.id * 3 + 0) = complex{rp.cfn(f.id, 0), rp.cfn(f.id, 1)};
        hm->cfn(f.id * 3 + 1) = complex{rp.cfn(f.id, 4), rp.cfn(f.id, 5)};
        hm->cfn(f.id * 3 + 2) = complex{rp.cfn(f.id, 8), rp.cfn(f.id, 9)};
    }

    auto mg = std::make_unique<Mgrph>(*hm, cmbf->matching, cmbf->singular);
    auto tm = std::make_unique<Emesh>(*mg);
    auto X  = compute_quantization(*tm, *mg);
    validate_quantization(*tm, X);
    tm->set_x(X);

    ///--- embed the t-mesh into the mesh, then collapse its zero arcs on the mesh edges (lyon et al. 2019, sec. 6.1) ---///
    vec<bool> seam0;
    VecXi matching0;
    VecXi singular0;
    vec<HalfData> hdata0;
    vec<int> parent0;
    auto hm_emb0 = compute_embedding_cut_hmesh(*hm, *tm, seam, cmbf->matching, cmbf->singular, seam0, matching0, singular0, hdata0, &parent0);
    // per input face the linear map of the integer-grid map
    vec<Eigen::Matrix<double, 2, 3>> metric(hm->nF);
    for (Face f: hm->faces) {
        const Row3d bx = f.basisX(), by = f.basisY();
        Eigen::Matrix2d P, U;
        const Row3d p0 = hm->pos.row(hm->idx(f.id, 0)), p1 = hm->pos.row(hm->idx(f.id, 1)), p2 = hm->pos.row(hm->idx(f.id, 2));
        const Row3d e1 = p1 - p0, e2 = p2 - p0; // corner j of cfn is the vertex idx(f, j)
        P << e1.dot(bx), e2.dot(bx), e1.dot(by), e2.dot(by);
        const complex u0 = hm->cfn(3 * f.id), u1 = hm->cfn(3 * f.id + 1), u2 = hm->cfn(3 * f.id + 2);
        U << (u1 - u0).real(), (u2 - u0).real(), (u1 - u0).imag(), (u2 - u0).imag();
        Eigen::Matrix<double, 2, 3> B;
        B.row(0) = bx;
        B.row(1) = by;
        metric[f.id] = U * P.inverse() * B;
    }
    tm = reembed_tmesh(hm_emb0, *tm, hdata0, seam0, matching0, singular0, &metric, &parent0);
    validate_collapse_done(*tm);

    ///--- cut the embedded mesh along the collapsed t-mesh ---///
    vec<bool> seam1;
    VecXi matching1;
    VecXi singular1;
    vec<HalfData> hdata;
    auto hm_emb = compute_embedding_cut_hmesh(*hm_emb0, *tm, seam0, matching0, singular0, seam1, matching1, singular1, hdata);
    auto hm_cut = compute_cut_mesh(*hm_emb, seam1);

    MatXd uv_ebd = compute_tutte_parameterization(*hm_emb, *tm, seam1, hdata);
    MatXd uv_cut(hm_cut->nV, 2);
    for (auto v: hm_cut->verts) uv_cut.row(v.id) = uv_ebd.row(v.half().next().crnr().id);
    MatXd uv = seamless_slim(*hm_emb, *hm_cut, seam1, singular1, uv_cut, slim_max_iter, slim_rel_tol);

    // ------ qex on the slim result ------
    hm_emb->cfn = VecXc(hm_emb->nF * 3);
    for (int i = 0; i < hm_cut->nF; ++i) {
    for (int j = 0; j < 3; ++j) {
        int k = hm_cut->idx(i, j);
        hm_emb->cfn(i * 3 + j) = complex(uv(k, 0), uv(k, 1));
    }}

    qex::sanitization(*hm_emb, matching1, singular1, 4);

    vec<qex::Qport> q_ports;
    vec<qex::Qvert> vqvs, eqvs, fqvs;
    qex::generate_q_vert(*hm_emb, vqvs, eqvs, fqvs);
    qex::generate_vqvert_qport(*hm_emb, vqvs, q_ports);
    qex::generate_eqvert_qport(*hm_emb, eqvs, q_ports);
    qex::generate_fqvert_qport(*hm_emb, fqvs, q_ports);
    auto q_edges = qex::generate_q_edge(*hm_emb, matching1, q_ports);
    auto q_faces = qex::generate_q_faces(q_ports, q_edges);
    auto [q_pos, q_idx] = extract_quad_mesh(*hm, q_faces, refine);
    auto q_val = label_quad_patches(*tm, singular0, q_faces, q_idx);
    q_pos *= unit;

    return {
        std::move(hm),
        std::move(mg),
        std::move(hm_emb0),
        std::move(tm),
        std::move(hm_cut),
        std::move(uv),
        std::move(q_ports),
        std::move(q_edges),
        std::move(q_faces),
        std::move(q_pos),
        std::move(q_idx),
        std::move(q_val)
    };
}

// retry with a repaired field (holonomy of a cone-free torus, cones of index >= 2 split) when the plain field fails
inline RemeshStage compute_quadrangulation_impl(
    const MatXd& V,
    const MatXi& F,
    const double scale,
    const bool calign = false,
    const bool refine = true
) {
    try { return compute_quadrangulation_stage(V, F, scale, calign, refine, false); }
    catch (const std::exception&) { return compute_quadrangulation_stage(V, F, scale, calign, refine, true); }
}

inline std::expected<RemeshResult, std::string> compute_quadrangulation(
    const MatXd& V,
    const MatXi& F,
    const double s
) {
    try {
        auto q = compute_quadrangulation_impl(V, F, s);
        return RemeshResult{
            std::move(q.q_pos),
            std::move(q.q_idx),
            std::move(q.q_val)
        };
    }
    catch (const std::exception& ex) { return std::unexpected(ex.what()); }
    catch (...)                      { return std::unexpected("unknown error"); }
}
}
#endif
