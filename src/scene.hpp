#pragma once
#include <cmath>
#include <array>
#include <map>
#include <string>
#include <vector>
#include "bvh.hpp"

namespace rt {

struct Material {
    Vec3 albedo{0.7, 0.7, 0.7};
    double mirror = 0;     // probability-like blend of mirror reflection
    double rough = 0;      // mirror fuzz
    Vec3 emission{0, 0, 0};
};

struct Camera {
    Vec3 eye{0, 2, 8}, target{0, 0.5, 0};
    double vfov = 40;
};

struct Scene {
    std::vector<Prim> prims;
    std::vector<Material> materials;
    Camera camera;
    Bvh bvh;

    int add_material(const Material& m) { materials.push_back(m); return static_cast<int>(materials.size()) - 1; }
    void finalize() { bvh.build(prims); }
};

// Subdivided icosahedron projected on a sphere: 20 * 4^levels triangles.
inline void add_icosphere(Scene& s, Vec3 c, double radius, int levels, int mat) {
    const double t = (1 + std::sqrt(5.0)) / 2;
    std::vector<Vec3> v = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t},
                           {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
    for (auto& p : v) p = normalize(p);
    std::vector<std::array<int, 3>> f = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11},
        {1, 5, 9}, {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6},
        {3, 6, 8}, {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
    for (int l = 0; l < levels; ++l) {
        std::vector<std::array<int, 3>> nf;
        std::map<std::pair<int, int>, int> cache;
        auto mid = [&](int a, int b) {
            auto key = std::minmax(a, b);
            auto it = cache.find(key);
            if (it != cache.end()) return it->second;
            v.push_back(normalize((v[a] + v[b]) * 0.5));
            return cache[key] = static_cast<int>(v.size()) - 1;
        };
        for (auto& tri : f) {
            int a = mid(tri[0], tri[1]), b = mid(tri[1], tri[2]), d = mid(tri[2], tri[0]);
            nf.push_back({tri[0], a, d}); nf.push_back({tri[1], b, a});
            nf.push_back({tri[2], d, b}); nf.push_back({a, b, d});
        }
        f = std::move(nf);
    }
    for (auto& tri : f)
        s.prims.push_back(Prim::triangle(c + v[tri[0]] * radius, c + v[tri[1]] * radius, c + v[tri[2]] * radius, mat));
}

inline void add_quad(Scene& s, Vec3 a, Vec3 b, Vec3 c, Vec3 d, int mat) {
    s.prims.push_back(Prim::triangle(a, b, c, mat));
    s.prims.push_back(Prim::triangle(a, c, d, mat));
}

// Procedural showcase: a ground, a high-poly mesh, and a field of random spheres.
inline Scene make_demo_scene(int sphere_count, int mesh_levels, uint64_t seed) {
    Scene s;
    int ground = s.add_material({{0.55, 0.55, 0.6}, 0.15, 0.02, {}});
    int glass = s.add_material({{0.9, 0.9, 0.95}, 0.9, 0.0, {}});
    int clay = s.add_material({{0.85, 0.45, 0.3}, 0, 0, {}});
    add_quad(s, {-60, 0, -60}, {-60, 0, 60}, {60, 0, 60}, {60, 0, -60}, ground);
    // Normal of the above winding is irrelevant: shading flips toward the viewer.
    s.camera.eye = {0, 3.2, 11};
    s.camera.target = {0, 1, 0};
    add_icosphere(s, {0, 1.6, 0}, 1.6, mesh_levels, clay);
    s.prims.push_back(Prim::sphere({-4, 1.2, 1}, 1.2, glass));
    s.prims.push_back(Prim::sphere({4, 1.2, 1}, 1.2, glass));
    Rng rng(seed);
    for (int i = 0; i < sphere_count; ++i) {
        double x = rng.uniform(-14, 14), z = rng.uniform(-14, 8), r = rng.uniform(0.15, 0.45);
        if (std::fabs(x) < 3 && std::fabs(z) < 3) continue;
        Material m;
        m.albedo = {rng.uniform(0.1, 1), rng.uniform(0.1, 1), rng.uniform(0.1, 1)};
        m.mirror = rng.uniform() < 0.25 ? 0.8 : 0;
        s.prims.push_back(Prim::sphere({x, r, z}, r, s.add_material(m)));
    }
    s.finalize();
    return s;
}

}  // namespace rt
