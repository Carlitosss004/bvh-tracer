# bvh-tracer

A small multi-threaded C++17 path tracer built around a **binned-SAH bounding volume hierarchy**. It renders a procedural scene of about 5,400 primitives (a 5,120-triangle icosphere mesh, a ground plane and random spheres) with no dependencies beyond the standard library.

The BVH is the interesting part. Intersecting a ray against every primitive costs O(n). The tree cuts that to roughly O(log n). The project includes the tools to check that claim: a brute-force reference, a randomized equivalence test, and a benchmark that counts node visits and primitive tests.

## Build and run

```sh
cmake -S . -B build && cmake --build build
./build/rt --width 480 --height 270 --spp 24 --out demo.ppm --ascii
./build/rt bench
```

Options: `--width --height --spp --depth --threads --spheres --mesh-levels --seed --out --ascii --brute`. `--brute` renders without the BVH, so you can compare the two images and the timings.

### Example output

```
$ ./build/rt bench
scene: 5405 primitives, BVH 3503 nodes, depth 14, built in 0.003s
BVH:         0.319 us/ray  (39.3 node visits, 6.7 prim tests per ray)
brute force: 27.412 us/ray  (5405 prim tests per ray)
speedup:     86x   mismatches on 5000 sampled rays: 0

$ ./build/rt --width 480 --height 270 --spp 24 --out demo.ppm
rendered 480x270 @ 24 spp on 2 threads in 2.14s (1.45 Mpaths/s)
avg per path: 135.1 node visits, 26.0 primitive tests
wrote demo.ppm
```

The output is a binary PPM, which most image viewers can open.

## Tests

```sh
./build/rt_tests      # or: cd build && ctest
```

The suite has about 40,000 checks:
- Sphere, triangle and AABB intersection edge cases: rays that start inside a shape, rays parallel to a surface, and `tmax` clipping.
- BVH results compared with brute force on 20,000 random and axis-aligned rays.
- Degenerate inputs: an empty scene, a single primitive, and 100 identical primitives.
- Tree invariants: the tree is a full binary tree, depth is bounded, and few primitives are tested per ray.
- The rendered image is identical for 1 and 4 threads, and identical with and without the BVH.

## Design

- **Build** (`src/bvh.hpp`): top-down. Each node bins primitive centroids into 16 bins along the widest axis and picks the split that minimizes the surface area heuristic, `cost = C_trav*A(node) + A(L)*N(L) + A(R)*N(R)`. A node becomes a leaf when splitting does not beat the leaf cost. If SAH cannot split a large node, as with coincident centroids, it falls back to a median split.
- **Layout**: nodes are flattened in depth-first order, so the left child is always the next node. Only the right child index is stored.
- **Traversal**: iterative, with an explicit stack. It visits the child on the ray's near side first, and prunes with the closest hit found so far. The slab test uses precomputed inverse directions and handles zero direction components.
- **Rendering**: Monte Carlo path tracing with diffuse and fuzzy-mirror materials, plus a directional sun sampled by shadow rays. Rows are distributed to threads, and each row has its own PCG32 stream, so the image does not depend on the thread count.


---
<sub>Part of my daily project series, built autonomously with Ponos and Claude Code.</sub>
