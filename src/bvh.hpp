#pragma once
#include <algorithm>
#include <limits>
#include <vector>
#include "vec.hpp"

namespace rt {

constexpr double kInf = std::numeric_limits<double>::infinity();

struct Ray {
    Vec3 o, d;
    Vec3 inv() const { return {1.0 / d.x, 1.0 / d.y, 1.0 / d.z}; }
};

struct Aabb {
    Vec3 lo{kInf, kInf, kInf}, hi{-kInf, -kInf, -kInf};
    void grow(const Vec3& p) {
        for (int i = 0; i < 3; ++i) { lo[i] = std::min(lo[i], p[i]); hi[i] = std::max(hi[i], p[i]); }
    }
    void grow(const Aabb& b) { grow(b.lo); grow(b.hi); }
    Vec3 centroid() const { return (lo + hi) * 0.5; }
    double area() const {
        if (lo.x > hi.x) return 0;
        Vec3 e = hi - lo;
        return 2 * (e.x * e.y + e.y * e.z + e.z * e.x);
    }
    // Slab test with precomputed inverse direction. NaNs (0 * inf) are handled
    // by std::min/max argument order, which discards the NaN operand.
    bool hit(const Vec3& o, const Vec3& inv, double tmax) const {
        double t0 = 0, t1 = tmax;
        for (int i = 0; i < 3; ++i) {
            double a = (lo[i] - o[i]) * inv[i], b = (hi[i] - o[i]) * inv[i];
            if (a > b) std::swap(a, b);
            t0 = a > t0 ? a : t0;
            t1 = b < t1 ? b : t1;
            if (t0 > t1) return false;
        }
        return true;
    }
};

struct Hit {
    double t = kInf;
    int prim = -1;
};

// Primitive: sphere (r > 0) or triangle (r < 0 means triangle).
struct Prim {
    Vec3 a, e1, e2;   // triangle: vertex + edges. sphere: a = centre
    double r = -1;    // sphere radius, or -1 for triangle
    int material = 0;

    static Prim sphere(Vec3 c, double radius, int mat) { Prim p; p.a = c; p.r = radius; p.material = mat; return p; }
    static Prim triangle(Vec3 v0, Vec3 v1, Vec3 v2, int mat) {
        Prim p; p.a = v0; p.e1 = v1 - v0; p.e2 = v2 - v0; p.r = -1; p.material = mat; return p;
    }
    bool is_sphere() const { return r > 0; }

    Aabb bounds() const {
        Aabb b;
        if (is_sphere()) { Vec3 e{r, r, r}; b.grow(a - e); b.grow(a + e); }
        else { b.grow(a); b.grow(a + e1); b.grow(a + e2); }
        return b;
    }
    Vec3 normal_at(const Vec3& p) const {
        if (is_sphere()) return (p - a) / r;
        return normalize(cross(e1, e2));
    }
    // Returns t in (tmin, tmax) or -1.
    double intersect(const Ray& ray, double tmin, double tmax) const {
        if (is_sphere()) {
            Vec3 oc = ray.o - a;
            double A = dot(ray.d, ray.d), hb = dot(oc, ray.d), C = dot(oc, oc) - r * r;
            double disc = hb * hb - A * C;
            if (disc < 0) return -1;
            double s = std::sqrt(disc);
            double t = (-hb - s) / A;
            if (t <= tmin || t >= tmax) { t = (-hb + s) / A; if (t <= tmin || t >= tmax) return -1; }
            return t;
        }
        // Moller-Trumbore
        Vec3 p = cross(ray.d, e2);
        double det = dot(e1, p);
        if (std::fabs(det) < 1e-14) return -1;
        double id = 1.0 / det;
        Vec3 s = ray.o - a;
        double u = dot(s, p) * id;
        if (u < 0 || u > 1) return -1;
        Vec3 q = cross(s, e1);
        double v = dot(ray.d, q) * id;
        if (v < 0 || u + v > 1) return -1;
        double t = dot(e2, q) * id;
        return (t > tmin && t < tmax) ? t : -1;
    }
};

struct BvhStats {
    size_t nodes = 0, leaves = 0, max_depth = 0;
    double sah_cost = 0;  // expected traversal cost (relative to root area)
};

struct TraceCounters { uint64_t node_visits = 0, prim_tests = 0; };

class Bvh {
public:
    struct Node {
        Aabb box;
        int a = 0;      // leaf: first index into order_; inner: right child index
        int count = 0;  // >0 for leaf
        int axis = 0;
    };

    void build(const std::vector<Prim>& prims, int max_leaf = 4) {
        max_leaf_ = max_leaf;
        nodes_.clear();
        order_.resize(prims.size());
        std::vector<Aabb> boxes(prims.size());
        std::vector<Vec3> cents(prims.size());
        for (size_t i = 0; i < prims.size(); ++i) {
            order_[i] = static_cast<int>(i);
            boxes[i] = prims[i].bounds();
            cents[i] = boxes[i].centroid();
        }
        stats_ = {};
        if (prims.empty()) return;
        nodes_.reserve(prims.size() * 2);
        build_rec(0, static_cast<int>(prims.size()), boxes, cents, 1);
        stats_.nodes = nodes_.size();
        double root = nodes_[0].box.area();
        for (const Node& n : nodes_) {
            double rel = root > 0 ? n.box.area() / root : 0;
            stats_.sah_cost += n.count > 0 ? rel * n.count * 1.0 : rel * 1.0;
        }
    }

    Hit closest(const std::vector<Prim>& prims, const Ray& ray, TraceCounters* tc = nullptr) const {
        Hit best;
        if (nodes_.empty()) return best;
        Vec3 inv = ray.inv();
        int stack[128], sp = 0;
        stack[sp++] = 0;
        while (sp) {
            const Node& n = nodes_[stack[--sp]];
            if (tc) ++tc->node_visits;
            if (!n.box.hit(ray.o, inv, best.t)) continue;
            if (n.count > 0) {
                for (int i = 0; i < n.count; ++i) {
                    int pi = order_[n.a + i];
                    if (tc) ++tc->prim_tests;
                    double t = prims[pi].intersect(ray, 1e-9, best.t);
                    if (t > 0) { best.t = t; best.prim = pi; }
                }
            } else {
                // Visit the near child first so the far one is more often culled.
                int self = static_cast<int>(&n - nodes_.data());
                int l = self + 1, r = n.a;
                if (ray.d[n.axis] < 0) std::swap(l, r);
                stack[sp++] = r;
                stack[sp++] = l;
            }
        }
        return best;
    }

    const BvhStats& stats() const { return stats_; }
    size_t node_count() const { return nodes_.size(); }

private:
    static constexpr int kBins = 16;

    int build_rec(int begin, int end, const std::vector<Aabb>& boxes, const std::vector<Vec3>& cents, size_t depth) {
        int idx = static_cast<int>(nodes_.size());
        nodes_.emplace_back();
        stats_.max_depth = std::max(stats_.max_depth, depth);
        Aabb box, cb;
        for (int i = begin; i < end; ++i) { box.grow(boxes[order_[i]]); cb.grow(cents[order_[i]]); }
        nodes_[idx].box = box;
        int n = end - begin;

        auto make_leaf = [&]() {
            nodes_[idx].a = begin; nodes_[idx].count = n; ++stats_.leaves; return idx;
        };
        int axis = 0;
        Vec3 ext = cb.hi - cb.lo;
        if (ext.y > ext[axis]) axis = 1;
        if (ext.z > ext[axis]) axis = 2;
        if (n <= 1 || ext[axis] <= 0) {
            if (n <= 1 || n <= max_leaf_ * 4) return make_leaf();
        }

        int mid = begin;
        bool split_ok = false;
        if (ext[axis] > 0) {
            // Binned surface area heuristic.
            struct Bin { Aabb b; int n = 0; } bins[kBins];
            double k = kBins / ext[axis];
            auto bin_of = [&](int p) {
                return std::min(kBins - 1, static_cast<int>((cents[p][axis] - cb.lo[axis]) * k));
            };
            for (int i = begin; i < end; ++i) { Bin& b = bins[bin_of(order_[i])]; b.b.grow(boxes[order_[i]]); ++b.n; }
            double left_area[kBins - 1]; int left_n[kBins - 1];
            Aabb acc; int cnt = 0;
            for (int i = 0; i < kBins - 1; ++i) { acc.grow(bins[i].b); cnt += bins[i].n; left_area[i] = acc.area(); left_n[i] = cnt; }
            acc = Aabb(); cnt = 0;
            double best = kInf; int best_i = -1;
            for (int i = kBins - 1; i >= 1; --i) {
                acc.grow(bins[i].b); cnt += bins[i].n;
                double cost = left_area[i - 1] * left_n[i - 1] + acc.area() * cnt;
                if (left_n[i - 1] > 0 && cnt > 0 && cost < best) { best = cost; best_i = i - 1; }
            }
            double leaf_cost = box.area() * n;
            double split_cost = 0.5 * box.area() + best;  // relative traversal cost 0.5
            if (best_i >= 0 && (n > max_leaf_ || split_cost < leaf_cost)) {
                auto it = std::partition(order_.begin() + begin, order_.begin() + end,
                                         [&](int p) { return bin_of(p) <= best_i; });
                mid = static_cast<int>(it - order_.begin());
                split_ok = mid > begin && mid < end;
            }
        }
        if (!split_ok) {
            if (n <= max_leaf_) return make_leaf();
            // Fallback: median split on the widest axis.
            mid = begin + n / 2;
            std::nth_element(order_.begin() + begin, order_.begin() + mid, order_.begin() + end,
                             [&](int a, int b) { return cents[a][axis] < cents[b][axis]; });
        }
        nodes_[idx].axis = axis;
        build_rec(begin, mid, boxes, cents, depth + 1);
        int right = build_rec(mid, end, boxes, cents, depth + 1);
        nodes_[idx].a = right;
        nodes_[idx].count = 0;
        return idx;
    }

    std::vector<Node> nodes_;
    std::vector<int> order_;
    int max_leaf_ = 4;
    BvhStats stats_;
};

// Reference implementation used by tests and the benchmark.
inline Hit closest_brute(const std::vector<Prim>& prims, const Ray& ray) {
    Hit best;
    for (size_t i = 0; i < prims.size(); ++i) {
        double t = prims[i].intersect(ray, 1e-9, best.t);
        if (t > 0) { best.t = t; best.prim = static_cast<int>(i); }
    }
    return best;
}

}  // namespace rt
