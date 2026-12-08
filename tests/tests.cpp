#include <cstdio>
#include <functional>
#include "../src/render.hpp"

using namespace rt;
static int failures = 0, checks = 0;
#define CHECK(c) do { ++checks; if (!(c)) { ++failures; std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #c); } } while (0)
#define TEST(name) static void name(); static Reg reg_##name(#name, name); static void name()
struct Reg { Reg(const char* n, void (*f)()); };
static std::vector<std::pair<const char*, void (*)()>>& tests() { static std::vector<std::pair<const char*, void (*)()>> t; return t; }
Reg::Reg(const char* n, void (*f)()) { tests().push_back({n, f}); }

TEST(sphere_intersection) {
    Prim s = Prim::sphere({0, 0, -5}, 1, 0);
    CHECK(std::fabs(s.intersect({{0, 0, 0}, {0, 0, -1}}, 0, kInf) - 4) < 1e-12);
    CHECK(s.intersect({{0, 2, 0}, {0, 0, -1}}, 0, kInf) < 0);
    CHECK(s.intersect({{0, 0, 0}, {0, 0, 1}}, 0, kInf) < 0);           // behind
    CHECK(std::fabs(s.intersect({{0, 0, -5}, {0, 0, -1}}, 0, kInf) - 1) < 1e-12);  // from inside
    CHECK(s.intersect({{0, 0, 0}, {0, 0, -1}}, 0, 3) < 0);             // beyond tmax
}

TEST(triangle_intersection) {
    Prim t = Prim::triangle({-1, -1, -2}, {1, -1, -2}, {0, 1, -2}, 0);
    CHECK(std::fabs(t.intersect({{0, 0, 0}, {0, 0, -1}}, 0, kInf) - 2) < 1e-12);
    CHECK(t.intersect({{2, 0, 0}, {0, 0, -1}}, 0, kInf) < 0);
    CHECK(t.intersect({{0, 0, 0}, {1, 0, 0}}, 0, kInf) < 0);           // parallel
    CHECK(t.intersect({{0, 0, 0}, {0, 0, 1}}, 0, kInf) < 0);
    CHECK(std::fabs(t.normal_at({0, 0, -2}).z) > 0.999);
}

TEST(aabb_slab) {
    Aabb b; b.grow({-1, -1, -1}); b.grow({1, 1, 1});
    Ray r{{0, 0, -5}, {0, 0, 1}};
    CHECK(b.hit(r.o, r.inv(), kInf));
    CHECK(!b.hit(r.o, r.inv(), 3));
    Ray miss{{3, 0, -5}, {0, 0, 1}};   // axis-parallel, zero components -> inf handling
    CHECK(!b.hit(miss.o, miss.inv(), kInf));
    Ray inside{{0, 0, 0}, {1, 0, 0}};
    CHECK(b.hit(inside.o, inside.inv(), kInf));
    CHECK(std::fabs(b.area() - 24) < 1e-12);
}

TEST(rng_deterministic_and_uniform) {
    Rng a(5, 1), b(5, 1), c(5, 2);
    bool same = true, diff = false;
    double mean = 0;
    for (int i = 0; i < 10000; ++i) {
        double x = a.uniform(), y = b.uniform(), z = c.uniform();
        same &= x == y; diff |= x != z; mean += x;
        CHECK(x >= 0 && x < 1);
    }
    CHECK(same); CHECK(diff);
    CHECK(std::fabs(mean / 10000 - 0.5) < 0.02);
}

TEST(icosphere_counts_and_radius) {
    Scene s;
    add_icosphere(s, {1, 2, 3}, 2.0, 2, 0);
    CHECK(s.prims.size() == 20 * 16);
    for (auto& p : s.prims) CHECK(std::fabs(length(p.a - Vec3{1, 2, 3}) - 2.0) < 1e-9);
}

static std::vector<Ray> random_rays(int n, uint64_t seed) {
    Rng rng(seed);
    std::vector<Ray> rays;
    for (int i = 0; i < n; ++i) {
        Vec3 o{rng.uniform(-15, 15), rng.uniform(0.1, 8), rng.uniform(-15, 15)};
        Vec3 d = normalize(Vec3{rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)});
        if (i % 10 == 0) d = {0, 0, -1};          // axis aligned
        if (i % 10 == 1) d = {0, -1, 0};
        rays.push_back({o, d});
    }
    return rays;
}

TEST(bvh_matches_brute_force) {
    Scene s = make_demo_scene(200, 2, 42);
    int hits = 0;
    for (auto& r : random_rays(20000, 9)) {
        Hit a = s.bvh.closest(s.prims, r), b = closest_brute(s.prims, r);
        CHECK((a.prim < 0) == (b.prim < 0));
        if (b.prim >= 0) { ++hits; CHECK(std::fabs(a.t - b.t) < 1e-9); }
    }
    CHECK(hits > 1000);
}

TEST(bvh_edge_cases) {
    std::vector<Prim> none;
    Bvh e; e.build(none);
    CHECK(e.closest(none, {{0, 0, 0}, {0, 0, 1}}).prim < 0);

    std::vector<Prim> one = {Prim::sphere({0, 0, 5}, 1, 0)};
    Bvh o; o.build(one);
    CHECK(o.closest(one, {{0, 0, 0}, {0, 0, 1}}).prim == 0);

    // 100 identical primitives: degenerate centroids must not recurse forever.
    std::vector<Prim> same(100, Prim::sphere({0, 0, 5}, 1, 0));
    Bvh d; d.build(same);
    CHECK(d.closest(same, {{0, 0, 0}, {0, 0, 1}}).prim >= 0);
    CHECK(d.stats().max_depth < 64);
}

TEST(bvh_structure_invariants) {
    Scene s = make_demo_scene(100, 3, 1);
    const BvhStats& st = s.bvh.stats();
    CHECK(st.leaves > 0 && st.nodes == 2 * st.leaves - 1);   // full binary tree
    CHECK(st.max_depth < 40);
    // Node visits must be far below primitive count.
    TraceCounters tc;
    auto rays = random_rays(2000, 3);
    for (auto& r : rays) s.bvh.closest(s.prims, r, &tc);
    CHECK(tc.prim_tests / rays.size() < s.prims.size() / 20);
}

TEST(render_is_thread_count_independent) {
    Scene s = make_demo_scene(30, 1, 3);
    RenderOptions o; o.width = 32; o.height = 18; o.spp = 4; o.threads = 1;
    auto a = render(s, o);
    o.threads = 4;
    auto b = render(s, o);
    bool eq = true;
    for (size_t i = 0; i < a.image.px.size(); ++i)
        eq &= a.image.px[i].x == b.image.px[i].x && a.image.px[i].y == b.image.px[i].y && a.image.px[i].z == b.image.px[i].z;
    CHECK(eq);
    o.use_bvh = false;
    auto c = render(s, o);
    double maxd = 0;
    for (size_t i = 0; i < a.image.px.size(); ++i) maxd = std::max(maxd, std::fabs(a.image.px[i].x - c.image.px[i].x));
    CHECK(maxd < 1e-9);   // brute force and BVH produce identical pictures
}

TEST(render_sanity) {
    Scene s;
    int m = s.add_material({{0, 0, 0}, 0, 0, {2, 2, 2}});
    s.prims.push_back(Prim::sphere({0, 0, 0}, 1, m));
    s.camera = {{0, 0, 5}, {0, 0, 0}, 40};
    s.finalize();
    RenderOptions o; o.width = 9; o.height = 9; o.spp = 1; o.threads = 1; o.max_depth = 1;
    auto r = render(s, o);
    const Vec3& centre = r.image.px[4 * 9 + 4];
    CHECK(std::fabs(centre.x - 2) < 1e-9);          // emissive hit
    const Vec3& corner = r.image.px[0];
    CHECK(corner.z > corner.x);                      // bluish sky
    CHECK(ascii_preview(r.image, 9).size() > 9);
}

int main() {
    for (auto& [name, fn] : tests()) {
        int before = failures;
        fn();
        std::printf("[%s] %s\n", failures == before ? " ok " : "FAIL", name);
    }
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
