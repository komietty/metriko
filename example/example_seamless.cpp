#include <chrono>
#include <print>
#include <igl/readOBJ.h>
#include <polyscope/surface_mesh.h>
#include "metriko/lib.h"

using namespace metriko;

// Quad mesh of an integer grid map by QEx. The matching of an edge is the quarter turn between its two charts.
static std::pair<MatXd, MatXi> extract_quads(const SeamlessMap& map, const VecXc& uv) {
    Hmesh hm(map.pos, map.idx);
    hm.cfn = uv;
    VecXi matching(hm.nE);
    for (Edge e: hm.edges) {
        const Half h = e.half(), t = h.twin();
        const complex a = h.prev().crnr().uv() - h.next().crnr().uv();
        const complex b = t.next().crnr().uv() - t.prev().crnr().uv();
        matching[e.id] = (std::lround(std::arg(b / a) / (PI / 2)) + 4) % 4;
    }
    qex::sanitization(hm, matching, map.singular, 4);
    vec<qex::Qport> ports;
    vec<qex::Qvert> vqvs, eqvs, fqvs;
    qex::generate_q_vert(hm, vqvs, eqvs, fqvs);
    qex::generate_vqvert_qport(hm, vqvs, ports);
    qex::generate_eqvert_qport(hm, eqvs, ports);
    qex::generate_fqvert_qport(hm, fqvs, ports);
    const auto edges = qex::generate_q_edge(hm, matching, ports);
    const auto faces = qex::generate_q_faces(ports, edges);
    return extract_quad_mesh(hm, faces);
}

// The grid is defined on the common subdivision returned by the solver.
int main(int argc, char** argv) {
    if (argc < 3) { std::println(stderr, "usage: example_seamless <mesh.obj> <scale>"); return 2; }
    MatXd V;
    MatXi F;
    if (!igl::readOBJ(argv[1], V, F)) return 2;
    const double scale = std::stod(argv[2]);

    const auto t0 = std::chrono::steady_clock::now();
    auto map = compute_seamless_map(std::move(V), std::move(F), {scale});
    std::println("[time] total {:8.0f} ms", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    if (!map) { std::println(stderr, "{}", map.error()); return 1; }
    const auto& grid = map->grids.at(scale);
    std::println("grid area / target = {:.3f}", grid.areaRatio);
    MatXd qpos;
    MatXi qidx;
    try {
        std::tie(qpos, qidx) = extract_quads(*map, grid.uv);
        std::println("quads = {}", qidx.rows());
    } catch (const std::exception& e) { std::println(stderr, "quad extraction failed: {}", e.what()); }
    if (argc > 3) return 0;
    MatXd uv(grid.uv.size(), 2);
    uv << grid.uv.real(), grid.uv.imag();

    polyscope::options::verbosity = 0;
    polyscope::options::programName = "metriko seamless";
    polyscope::init();
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
    auto* q = polyscope::registerSurfaceMesh("mesh", map->pos, map->idx)->addParameterizationQuantity("seamless map", uv);
    q->setStyle(polyscope::ParamVizStyle::GRID);
    q->setCheckerSize(1.); // one cell per integer
    q->setEnabled(true);
    if (qidx.rows()) polyscope::registerSurfaceMesh("quads", qpos, qidx)->setEdgeWidth(1.);
    polyscope::show();
    return 0;
}
