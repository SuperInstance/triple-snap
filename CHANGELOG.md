# Changelog

## [0.1.0] - 2026-12-24

### Added

- `Manifold::new(max_c)` — build snap space from all primitive triples with c ≤ max_c
- `Manifold::from_triples(&[Triple])` — build from explicit triple list
- `Manifold::snap(&[f64; 2])` — validated nearest-triple lookup via KD-tree
- `Manifold::snap_unchecked(&[f64; 2])` — fast path, skips input validation
- `Manifold::snap_batch(&[[f64; 2]])` — all-or-nothing batch snap
- `Manifold::snap_batch_partial(&[[f64; 2]])` — per-item Result batch snap
- `Manifold::validate(&[f64; 2])` — input validation only
- `Manifold::recommended_noise_threshold(domain)` — domain-specific tolerance
- `Manifold::max_angular_error()` — statistical arc bound (π/N)
- `Triple` — exact Pythagorean triple with u64 legs, validity checking
- `Ratio` — exact rational in lowest terms
- `generate_primitives(max_c)` — enumerate all primitive triples to hypotenuse bound
- `SnapError` / `SnapOutput` — error taxonomy and result metadata
- Examples: `validate` (noise robustness suite), `survey` (surveying workflow)
- 100 tests (72 unit + 22 integration + 6 doctests)

### Fixed

- Axis directions use correct triples: (1,0,1) for ±x, (0,1,1) for ±y
