# SoA examples

Examples of using the `quadints` SoA interface.

## Overview

- **Point type** (`vec2.hpp`): `example::Vec2` has `x`/`y` fields and specializes
  `quadints::soa_traits<example::Vec2>` (`scalar_type`, `dim`, `get`). Types with
  a `.coords` container use the built-in trait automatically.
- **Domain** (`vec2.hpp`): `example::Triangle` satisfies the `is_triangle` concept,
  so `to_domain_soa` from `quads_triangle.hpp` works out of the box. Custom
  domains can provide their own `to_domain_soa` overload.
- **Integrand**: a scalar `operator()` is required by the integration interface.
  The SoA-batch overload takes `SoApoints<Vec2, N>` and returns `std::array` for
  the regular SoA path or `quadints::common::vectorized_array` for the aligned
  SoA path. For `integrate2`, take two `SoApoints` and fill the result in
  `j * N + i` order. Both domains must support `to_domain_soa`.

The integrator picks the best available path: aligned SoA → SoA → aligned AoS
→ AoS → scalar.

## Required interfaces

| Purpose | Requirement |
| --- | --- |
| Point | `has_soa_traits<Vec2>`, `soa_traits<Vec2>::{scalar_type, dim, get}` |
| Domain | `is_triangle<Triangle, double>` |
| Domain conversion | `has_batch_to_domain_soa<Domain, QuadRule::point_type, Vec2, N>` |
| 1D integrand | `has_soa_batch_func<Func, Vec2, N>` |
| Aligned 1D integrand | `has_aligned_soa_batch_func<Func, Vec2, N, simd_alignment>` |
| 2D integrand | `has_soa_batch_func2<Func, Vec2, Vec2, N, M>` |

## Build and run

```bash
cmake -S . -B build -DQUADINTS_BUILD_EXAMPLES=ON
cmake --build build --target soa_integrate_1d soa_integrate_2d
./build/examples/soa/soa_integrate_1d
./build/examples/soa/soa_integrate_2d
```

- `integrate_1d.cpp` integrates `f(p) = p.x - p.y` over a triangle (regular and,
  with AVX-512, aligned SoA paths).
- `integrate_2d.cpp` integrates `f(p1, p2) = ||p1 - p2||^2` over a product of
  two triangles.
