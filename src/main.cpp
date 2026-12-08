#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include "render.hpp"

using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); }

static void usage() {
    std::puts("usage: rt [render|bench] [options]\n"
              "  --width N --height N --spp N --depth N --threads N\n"
              "  --spheres N     random spheres in scene (default 300)\n"
              "  --mesh-levels N icosphere subdivisions, 20*4^N triangles (default 4)\n"
              "  --seed N        scene/render seed\n"
              "  --out FILE      PPM output (default out.ppm)\n"
              "  --ascii         print ASCII preview\n"
              "  --brute         render without the BVH (slow)\n"
              "bench: compares BVH against brute force on random camera rays");
}

int main(int argc, char** argv) {
    std::string mode = "render", out = "out.ppm";
    rt::RenderOptions o;
    o.threads = std::max(1u, std::thread::hardware_concurrency());
    int spheres = 300, levels = 4;
    bool ascii = false;
    int i = 1;
    if (argc > 1 && argv[1][0] != '-') mode = argv[i++];
    for (; i < argc; ++i) {
        auto arg = [&](const char* n) { return !std::strcmp(argv[i], n); };
        auto val = [&]() { if (i + 1 >= argc) { usage(); std::exit(2); } return std::atoll(argv[++i]); };
        if (arg("--width")) o.width = val();
        else if (arg("--height")) o.height = val();
        else if (arg("--spp")) o.spp = val();
        else if (arg("--depth")) o.max_depth = val();
        else if (arg("--threads")) o.threads = val();
        else if (arg("--spheres")) spheres = val();
        else if (arg("--mesh-levels")) levels = val();
        else if (arg("--seed")) o.seed = val();
        else if (arg("--out")) { if (i + 1 >= argc) { usage(); return 2; } out = argv[++i]; }
        else if (arg("--ascii")) ascii = true;
        else if (arg("--brute")) o.use_bvh = false;
        else { usage(); return 2; }
    }
    if (o.width < 1 || o.height < 1 || o.spp < 1 || levels < 0 || levels > 7) { usage(); return 2; }

    auto t0 = Clock::now();
    rt::Scene sc = rt::make_demo_scene(spheres, levels, o.seed);
    std::printf("scene: %zu primitives, BVH %zu nodes, depth %zu, built in %.3fs\n", sc.prims.size(),
                sc.bvh.node_count(), sc.bvh.stats().max_depth, secs(t0));

    if (mode == "bench") {
        const int n = 200000;
        rt::Rng rng(o.seed + 7);
        std::vector<rt::Ray> rays(n);
        for (auto& r : rays) {
            rt::Vec3 target{rng.uniform(-12, 12), rng.uniform(0, 4), rng.uniform(-12, 6)};
            r = {sc.camera.eye, rt::normalize(target - sc.camera.eye)};
        }
        rt::TraceCounters tc;
        t0 = Clock::now();
        long hits_bvh = 0;
        for (auto& r : rays) hits_bvh += sc.bvh.closest(sc.prims, r, &tc).prim >= 0;
        double tb = secs(t0);
        const int nb = 5000;  // brute force is slow; sample a subset
        t0 = Clock::now();
        long hits_brute = 0, mismatches = 0;
        for (int k = 0; k < nb; ++k) {
            auto h = rt::closest_brute(sc.prims, rays[k]);
            hits_brute += h.prim >= 0;
            if (std::fabs(h.t - sc.bvh.closest(sc.prims, rays[k]).t) > 1e-9 && h.prim >= 0) ++mismatches;
        }
        double tbr = secs(t0);
        double bvh_us = tb / n * 1e6, brute_us = tbr / nb * 1e6;
        std::printf("BVH:         %.3f us/ray  (%.1f node visits, %.1f prim tests per ray)\n", bvh_us,
                    double(tc.node_visits) / n, double(tc.prim_tests) / n);
        std::printf("brute force: %.3f us/ray  (%zu prim tests per ray)\n", brute_us, sc.prims.size());
        std::printf("speedup:     %.0fx   mismatches on %d sampled rays: %ld\n", brute_us / bvh_us, nb, mismatches);
        (void)hits_bvh; (void)hits_brute;
        return mismatches ? 1 : 0;
    }
    if (mode != "render") { usage(); return 2; }

    t0 = Clock::now();
    auto res = rt::render(sc, o);
    double t = secs(t0);
    double rays = double(o.width) * o.height * o.spp;
    std::printf("rendered %dx%d @ %d spp on %d threads in %.2fs (%.2f Mpaths/s)\n", o.width, o.height, o.spp,
                o.threads, t, rays / t / 1e6);
    if (o.use_bvh)
        std::printf("avg per path: %.1f node visits, %.1f primitive tests\n", res.counters.node_visits / rays,
                    res.counters.prim_tests / rays);
    if (!rt::write_ppm(res.image, out)) { std::fprintf(stderr, "cannot write %s\n", out.c_str()); return 1; }
    std::printf("wrote %s\n", out.c_str());
    if (ascii) std::cout << rt::ascii_preview(res.image);
    return 0;
}
