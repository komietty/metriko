// singhist <mesh.obj> ...: per mesh the euler characteristic and the cone indices of the smoothest 4-rosy field on
// the cleaned mesh, as the pipeline computes them
#include <igl/readOBJ.h>
#include <map>
#include "metriko/lib.h"
using namespace metriko;
int main(int argc, char** argv) {
    for (int a = 1; a < argc; ++a) {
        MatXd V; MatXi F;
        igl::readOBJ(argv[a], V, F);
        cleanup_mesh(V, F);
        auto unit = grid_unit(V, 0.02);
        auto hm   = std::make_unique<Hmesh>(MatXd(V / unit), F);
        auto rawf = FaceRosyField(*hm, 4, FieldType::Smoothest);
        auto seam = compute_seam(rawf);
        auto cmbf = compute_combbed_field(rawf, seam);
        std::map<int, int> h;
        for (Vert v: hm->verts) if (cmbf->singular[v.id]) h[cmbf->singular[v.id]]++;
        std::string id = argv[a];
        id = id.substr(id.rfind('/') + 1);
        std::printf("%s chi=%d", id.c_str(), hm->nV - hm->nE + hm->nF);
        for (auto [k, c]: h) std::printf(" %d:%d", k, c);
        std::printf("\n");
    }
}
