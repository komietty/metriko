#include <chrono>
#include <igl/readOBJ.h>
#include <polyscope/surface_mesh.h>
#include "metriko/lib.h"

using namespace metriko;

// the seamless integer grid map by iterative rounding, shown as a grid on the mesh
int main(int argc, char** argv) {
    if (argc < 3) { std::println(stderr, "usage: example_seamless <mesh.obj> <scale>"); return 2; }
    MatXd V;
    MatXi F;
    igl::readOBJ(argv[1], V, F);
    cleanup_mesh(V, F);
    const double scale = std::stod(argv[2]);

    const auto t0 = std::chrono::steady_clock::now();
    auto hm   = Hmesh(MatXd(V / grid_unit(V, scale)), F);
    auto rawf = FaceRosyField(hm, 4, FieldType::Smoothest);
    auto seam = compute_seam(rawf);
    auto cutm = compute_cut_mesh(hm, seam);
    auto cmbf = compute_combbed_field(rawf, seam);
    auto extf = compute_extrinsic_field(*cmbf, 4);

    auto rp = RosyParameterization(hm, *cutm, extf, cmbf->singular, cmbf->matching, seam, 4, scale);
    rp.seamless   = true;
    rp.roundSeams = false; // singularities on integers
    rp.setup();
    const bool ok = rp.integ();
    std::println("[time] total {:8.0f} ms", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    if (!ok) std::println(stderr, "rounding stopped early: the map shown is locally injective but not an integer grid map");

    MatXd uv(hm.nF * 3, 2); // per corner
    for (int f = 0; f < hm.nF; ++f)
    for (int j = 0; j < 3; ++j)
        uv.row(f * 3 + j) << rp.cfn(f, 4 * j), rp.cfn(f, 4 * j + 1);

    if (argc > 3) return ok ? 0 : 1; // any third argument: no window

    polyscope::options::verbosity = 0;
    polyscope::options::programName = "metriko seamless";
    polyscope::init();
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
    auto* q = polyscope::registerSurfaceMesh("mesh", V, F)->addParameterizationQuantity("seamless map", uv);
    q->setStyle(polyscope::ParamVizStyle::GRID);
    q->setCheckerSize(1.); // one cell per integer
    q->setEnabled(true);
    polyscope::show();
    return 0;
}
