// Minimal batch driver for Netgen's nglib (STL -> volume mesh -> MSH).
//
// The stock `netgen` executable is built only with the Tcl/Tk GUI; this
// driver uses the documented nglib C API instead, so the benchmark can run
// Netgen headless. Input is an ASCII STL (the closed surface), output is a
// Gmsh MSH v2 tetrahedral mesh.

#include <cmath>
#include <cstdio>
#include <cstdlib>

// The upstream nglib header is included inside its implementation namespace:
// `nglib.cpp` does `namespace nglib { #include "nglib.h" }`, so clients must
// do the same or the symbols do not match. Standard headers go first: the
// nglib header pulls in <stddef.h>, which must not be parsed inside the
// namespace.
namespace nglib {
#include "nglib.h"
}  // namespace nglib

using namespace nglib;

namespace {

double TetVolume(Ng_Mesh* mesh, const int* pi) {
    double a[3], b[3], c[3], d[3];
    Ng_GetPoint(mesh, pi[0], a);
    Ng_GetPoint(mesh, pi[1], b);
    Ng_GetPoint(mesh, pi[2], c);
    Ng_GetPoint(mesh, pi[3], d);
    const double ab[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double ac[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    const double ad[3] = {d[0] - a[0], d[1] - a[1], d[2] - a[2]};
    return ab[0] * (ac[1] * ad[2] - ac[2] * ad[1]) -
           ab[1] * (ac[0] * ad[2] - ac[2] * ad[0]) +
           ab[2] * (ac[0] * ad[1] - ac[1] * ad[0]);
}

bool WriteMsh(const char* path, Ng_Mesh* mesh) {
    const int np = Ng_GetNP(mesh);
    const int ne = Ng_GetNE(mesh);

    int tets = 0;
    for (int i = 1; i <= ne; ++i) {
        int pi[NG_VOLUME_ELEMENT_MAXPOINTS] = {0};
        if (Ng_GetVolumeElement(mesh, i, pi) == NG_TET) {
            ++tets;
        }
    }

    FILE* f = std::fopen(path, "w");
    if (f == nullptr) {
        return false;
    }
    std::fprintf(f, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n");
    std::fprintf(f, "$Nodes\n%d\n", np);
    for (int i = 1; i <= np; ++i) {
        double x[3] = {0.0, 0.0, 0.0};
        Ng_GetPoint(mesh, i, x);
        std::fprintf(f, "%d %.17g %.17g %.17g\n", i, x[0], x[1], x[2]);
    }
    std::fprintf(f, "$EndNodes\n$Elements\n%d\n", tets);
    int id = 0;
    double volume = 0.0;
    for (int i = 1; i <= ne; ++i) {
        int pi[NG_VOLUME_ELEMENT_MAXPOINTS] = {0};
        if (Ng_GetVolumeElement(mesh, i, pi) != NG_TET) {
            continue;
        }
        ++id;
        volume += std::fabs(TetVolume(mesh, pi));
        std::fprintf(f, "%d 4 2 1 1 %d %d %d %d\n", id, pi[0], pi[1], pi[2],
                     pi[3]);
    }
    std::fprintf(f, "$EndElements\n");
    std::fclose(f);
    std::fprintf(stderr,
                 "netgen: %d points, %d surface, %d tets, volume %.6f\n", np,
                 Ng_GetNSE(mesh), tets, volume / 6.0);
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr,
                     "usage: %s <input.stl> <output.msh> <maxh> "
                     "[fineness] [grading] [elementspercurve]\n",
                     argv[0]);
        return 2;
    }
    const double maxh = std::atof(argv[3]);
    if (!(maxh > 0.0)) {
        std::fprintf(stderr, "maxh must be positive\n");
        return 2;
    }
    const double fineness = argc > 4 ? std::atof(argv[4]) : 0.5;
    const double grading = argc > 5 ? std::atof(argv[5]) : 0.3;
    const double elementspercurve = argc > 6 ? std::atof(argv[6]) : 2.0;

    Ng_Init();
    Ng_STL_Geometry* geom = Ng_STL_LoadGeometry(argv[1], 0);
    if (geom == nullptr) {
        std::fprintf(stderr, "cannot load %s\n", argv[1]);
        Ng_Exit();
        return 1;
    }
    Ng_Mesh* mesh = Ng_NewMesh();
    Ng_Meshing_Parameters mp;
    mp.maxh = maxh;
    mp.fineness = fineness;
    mp.grading = grading;
    mp.elementspercurve = elementspercurve;
    mp.second_order = 0;
    mp.optsurfmeshenable = 1;
    mp.optvolmeshenable = 1;

    Ng_Result res = Ng_STL_InitSTLGeometry(geom);
    if (res == NG_OK) {
        res = Ng_STL_MakeEdges(geom, mesh, &mp);
    }
    if (res == NG_OK) {
        res = Ng_STL_GenerateSurfaceMesh(geom, mesh, &mp);
    }
    if (res == NG_OK) {
        res = Ng_GenerateVolumeMesh(mesh, &mp);
    }
    if (res != NG_OK) {
        std::fprintf(stderr, "netgen meshing failed: %d\n",
                     static_cast<int>(res));
        Ng_DeleteMesh(mesh);
        Ng_Exit();
        return 1;
    }

    const bool ok = WriteMsh(argv[2], mesh);
    Ng_DeleteMesh(mesh);
    Ng_Exit();
    if (!ok) {
        std::fprintf(stderr, "cannot write %s\n", argv[2]);
        return 1;
    }
    return 0;
}
