# Changelog

## [0.1.3] - 2026-12-25

### Documentation

- README: one install section pointing at the current version, and a version history.

## [0.1.2] - 2026-12-25

### Documentation

- README: install instructions, the latest version, and a version history.

## [0.1.1] - unreleased

### Fixed

- `max_angular_error` returned π/N, which is not a bound (0.69° claimed at
  `max_c = 200`; the worst case is 3.01°). It now returns half the widest gap.
- `snap` returned an arbitrary direction for components around 1e154 and
  above (the length overflowed).
- `from_triples` accepted (0, 0, 0) and stored NaN vectors.
- README: accuracy table, surveying claim, error variants, `no_std` claim.
- Clippy on the 1.75 toolchain (CI was red).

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
