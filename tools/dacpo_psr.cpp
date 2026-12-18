// Standalone binary wrapping the DACPO-modified PoissonRecon.
// Reads oriented point cloud (+ optional per-vertex weights) from PLY,
// runs the DACPO-modified Poisson reconstruction, writes mesh PLY.
//
// Usage: dacpo_psr --in input.ply --out output.ply [--standalone] [--trim] [PoissonRecon flags...]
//
// The input PLY must have vertex properties: x y z nx ny nz
// Optionally: a "weight" double property per vertex (from sample_points).
//
// DEFAULT (no flag) is the pipeline contract: the main DACPO binary spawns this tool
// once per patch reconstruction via poisson_reconstruction_entrance, having already run
// sample_points. So the input is assumed to be in the unit cube with matching per-sample
// weights in the PLY, and the mesh is left in normalized coordinates for the caller to
// un-transform. Keeping this the default means an older DACPO that predates the flag
// still gets correct behavior.
//
// --standalone is for running this tool by hand on a raw world-coordinate point cloud.
// It runs sample_points first (normalizing into the unit cube and producing the weights)
// and maps the mesh back through the inverse transform, so input and output share a
// coordinate frame. The DACPO-modified Execute() has the normalizing GetPointXForm calls
// commented out, so without this every point falls outside the tree -- which shows up as
// a loud "[WARNING] Found out-of-bound points" rather than a silently wrong mesh.
//
// --trim applies the boundary trimming DACPO does to Neumann meshes during its iterations
// (shrink_boundary, K = 20 as in the default shrink_boundary_config). It only shrinks inward
// from open edges, and leaves unreferenced vertices in the output, as DACPO does.

#include "PoissonRecon.h"
#include "happly.h"
#include "mesh_trim.h"
#include <string>
#include <vector>
#include <cstdio>

int main(int argc, char* argv[]) {
    std::string in_path, out_path;
    bool standalone = false;
    bool trim = false;

    // PoissonRecon's cmdLineParse dumps the whole option list on an unknown flag, so
    // strip our own flags out of the argv we hand it. --presampled is accepted and
    // ignored for compatibility with a DACPO built before the default was settled.
    std::vector<char*> psr_argv;
    for (int i = 0; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--standalone") { standalone = true; continue; }
        if (arg == "--trim") { trim = true; continue; }
        if (arg == "--presampled") { continue; }
        if (arg == "--in" && i + 1 < argc) { in_path = argv[i + 1]; }
        else if (arg == "--out" && i + 1 < argc) { out_path = argv[i + 1]; }
        psr_argv.push_back(argv[i]);
    }
    int psr_argc = (int)psr_argv.size();

    if (in_path.empty() || out_path.empty()) {
        fprintf(stderr, "Usage: dacpo_psr --in <input.ply> --out <output.ply> [--standalone] [--trim] [PoissonRecon flags...]\n");
        return 1;
    }

    happly::PLYData ply_in(in_path);
    auto& verts = ply_in.getElement("vertex");

    std::vector<double> x = verts.getProperty<double>("x");
    std::vector<double> y = verts.getProperty<double>("y");
    std::vector<double> z = verts.getProperty<double>("z");
    std::vector<double> nx_v = verts.getProperty<double>("nx");
    std::vector<double> ny_v = verts.getProperty<double>("ny");
    std::vector<double> nz_v = verts.getProperty<double>("nz");

    std::vector<double> weights;
    if (verts.hasProperty("weight")) {
        weights = verts.getProperty<double>("weight");
    }

    size_t n = x.size();
    std::vector<std::pair<Point<double, 3>, Normal<double, 3>>> points_normals(n);
    for (size_t i = 0; i < n; i++) {
        points_normals[i].first[0] = x[i];
        points_normals[i].first[1] = y[i];
        points_normals[i].first[2] = z[i];
        points_normals[i].second.normal[0] = nx_v[i];
        points_normals[i].second.normal[1] = ny_v[i];
        points_normals[i].second.normal[2] = nz_v[i];
    }

    XForm<double, 4> iXForm = XForm<double, 4>::Identity();
    if (standalone) {
        // Normalize into the unit cube and splat onto the tree, replacing whatever
        // weights the PLY carried with the per-sample weights this produces.
        weights.clear();
        points_normals = sample_points<double, 3>(
            psr_argc, psr_argv.data(), points_normals, iXForm, &weights);
        if (points_normals.empty()) {
            fprintf(stderr, "dacpo_psr: sample_points produced no samples\n");
            return 1;
        }
    }

    auto mesh = poisson_reconstruction<double, 3>(
        psr_argc, psr_argv.data(), points_normals,
        weights.empty() ? nullptr : &weights);

    if (mesh.first.empty()) {
        fprintf(stderr, "dacpo_psr: reconstruction produced no vertices\n");
        return 1;
    }

    if (trim) {
        // Before the inverse transform: points_normals is in the mesh's current frame.
        std::vector<double> pmdist;
        mesh = shrink_boundary<double, 3>(mesh, points_normals, pmdist, 20);
    }

    if (standalone) {
        // Back to the input's coordinate frame.
        for (auto& v : mesh.first) v = iXForm * v;
    }

    size_t nv = mesh.first.size();
    std::vector<float> mx(nv), my(nv), mz(nv);
    for (size_t i = 0; i < nv; i++) {
        mx[i] = (float)mesh.first[i][0];
        my[i] = (float)mesh.first[i][1];
        mz[i] = (float)mesh.first[i][2];
    }

    std::vector<std::vector<int>> faces_out;
    faces_out.reserve(mesh.second.size());
    for (auto& f : mesh.second) {
        faces_out.push_back(f);
    }

    happly::PLYData ply_out;
    ply_out.addElement("vertex", nv);
    ply_out.getElement("vertex").addProperty<float>("x", mx);
    ply_out.getElement("vertex").addProperty<float>("y", my);
    ply_out.getElement("vertex").addProperty<float>("z", mz);
    ply_out.addElement("face", faces_out.size());
    ply_out.getElement("face").addListProperty<int>("vertex_indices", faces_out);
    ply_out.write(out_path, happly::DataFormat::Binary);

    return 0;
}
