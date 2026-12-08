#pragma once
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <string>
#include <thread>
#include "scene.hpp"

namespace rt {

struct RenderOptions {
    int width = 320, height = 180, spp = 16, max_depth = 5, threads = 4;
    bool use_bvh = true;
    uint64_t seed = 1;
};

inline Vec3 sky(const Vec3& d) {
    double t = 0.5 * (d.y + 1);
    return Vec3{1, 1, 1} * (1 - t) + Vec3{0.45, 0.65, 1.0} * t;
}

inline Vec3 random_unit(Rng& rng) {
    for (;;) {
        Vec3 p{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)};
        double l = dot(p, p);
        if (l > 1e-8 && l <= 1) return p / std::sqrt(l);
    }
}

inline Vec3 trace(const Scene& sc, Ray ray, int max_depth, Rng& rng, bool use_bvh, TraceCounters* tc) {
    Vec3 radiance{0, 0, 0}, throughput{1, 1, 1};
    const Vec3 sun = normalize(Vec3{0.5, 0.8, 0.4});
    for (int depth = 0; depth < max_depth; ++depth) {
        Hit h = use_bvh ? sc.bvh.closest(sc.prims, ray, tc) : closest_brute(sc.prims, ray);
        if (h.prim < 0) { radiance += throughput * sky(ray.d); break; }
        const Prim& p = sc.prims[h.prim];
        const Material& m = sc.materials[p.material];
        Vec3 pos = ray.o + ray.d * h.t;
        Vec3 n = p.normal_at(pos);
        if (dot(n, ray.d) > 0) n = -n;
        radiance += throughput * m.emission;
        pos = pos + n * 1e-6;
        // Next-event estimation for a directional sun.
        if (m.mirror < 1) {
            double ndl = dot(n, sun);
            if (ndl > 0) {
                Hit sh = use_bvh ? sc.bvh.closest(sc.prims, {pos, sun}, tc) : closest_brute(sc.prims, {pos, sun});
                if (sh.prim < 0) radiance += throughput * m.albedo * (ndl * 1.6 * (1 - m.mirror));
            }
        }
        throughput = throughput * m.albedo;
        if (rng.uniform() < m.mirror) {
            Vec3 r = reflect(ray.d, n) + random_unit(rng) * m.rough;
            if (dot(r, n) <= 0) break;
            ray = {pos, normalize(r)};
        } else {
            ray = {pos, normalize(n + random_unit(rng))};
        }
    }
    return radiance;
}

struct Image {
    int w = 0, h = 0;
    std::vector<Vec3> px;
};

struct RenderResult {
    Image image;
    TraceCounters counters;
};

inline RenderResult render(const Scene& sc, const RenderOptions& o) {
    RenderResult res;
    res.image.w = o.width; res.image.h = o.height;
    res.image.px.resize(static_cast<size_t>(o.width) * o.height);
    const Camera& cam = sc.camera;
    Vec3 w = normalize(cam.eye - cam.target);
    Vec3 u = normalize(cross({0, 1, 0}, w)), v = cross(w, u);
    double hh = std::tan(cam.vfov * M_PI / 360.0), hw = hh * o.width / o.height;
    std::atomic<int> next_row{0};
    std::atomic<uint64_t> nv{0}, pt{0};
    auto worker = [&]() {
        TraceCounters tc;
        for (int y; (y = next_row.fetch_add(1)) < o.height;) {
            Rng rng(o.seed, static_cast<uint64_t>(y));  // per-row stream => thread-count independent
            for (int x = 0; x < o.width; ++x) {
                Vec3 sum;
                for (int s = 0; s < o.spp; ++s) {
                    double px = (x + rng.uniform()) / o.width * 2 - 1, py = 1 - (y + rng.uniform()) / o.height * 2;
                    Vec3 d = normalize(u * (px * hw) + v * (py * hh) - w);
                    sum += trace(sc, {cam.eye, d}, o.max_depth, rng, o.use_bvh, &tc);
                }
                res.image.px[static_cast<size_t>(y) * o.width + x] = sum / o.spp;
            }
        }
        nv += tc.node_visits; pt += tc.prim_tests;
    };
    std::vector<std::thread> pool;
    for (int i = 0; i < std::max(1, o.threads); ++i) pool.emplace_back(worker);
    for (auto& t : pool) t.join();
    res.counters = {nv, pt};
    return res;
}

inline unsigned char to_byte(double c) {
    c = std::pow(std::clamp(c / (1 + 0.5 * c), 0.0, 1.0), 1 / 2.2);  // Reinhard-style tonemap + gamma
    return static_cast<unsigned char>(c * 255 + 0.5);
}

inline bool write_ppm(const Image& img, const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) return false;
    std::fprintf(f, "P6\n%d %d\n255\n", img.w, img.h);
    for (const Vec3& p : img.px) {
        unsigned char rgb[3] = {to_byte(p.x), to_byte(p.y), to_byte(p.z)};
        std::fwrite(rgb, 1, 3, f);
    }
    std::fclose(f);
    return true;
}

inline std::string ascii_preview(const Image& img, int cols = 80) {
    static const char ramp[] = " .:-=+*#%@";
    int rows = std::max(1, img.h * cols / img.w / 2);
    std::string out;
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            const Vec3& p = img.px[static_cast<size_t>(r * img.h / rows) * img.w + c * img.w / cols];
            double lum = 0.2126 * p.x + 0.7152 * p.y + 0.0722 * p.z;
            double l = std::pow(std::clamp(lum / (1 + 0.5 * lum), 0.0, 1.0), 1 / 2.2);
            out += ramp[std::min(9, static_cast<int>(l * 10))];
        }
        out += '\n';
    }
    return out;
}

}  // namespace rt
