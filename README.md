# triple-snap

**Snap noisy continuous measurements to exact Pythagorean coordinates.**

## Install

```sh
cargo add triple-snap
```

or in Cargo.toml:

```toml
[dependencies]
triple-snap = "0.1.2"
```

Latest release: **0.1.2** — [docs.rs](https://docs.rs/triple-snap) · [source](https://github.com/SuperInstance/triple-snap) · [CHANGELOG](CHANGELOG.md)

## Version history

| Version | Released | What changed |
|---|---|---|
| 0.1.2 | 2026-12-25 | Released 2026-12-25. |
| 0.1.1 | 2026-12-25 | `max_angular_error` returned π/N, which is not a bound (0.69° claimed at `max_c = 200`; the worst case is 3.01°). It now returns half the wi |
| 0.1.0 | 2026-12-24 | `Manifold::new(max_c)` — build snap space from all primitive triples with c ≤ max_c `Manifold::from_triples(&[Triple])` — build from explici |


Maps a 2-D direction vector to the nearest primitive Pythagorean triple via
O(log n) KD-tree lookup on a precomputed manifold. Designed for surveying,
CAD, metrology, robotics, and any domain where measured bearings should
correspond to exact rational directions.

## Why

Construction crews lay out right angles with 3-4-5 triangles. Surveyors
measure bearings to arc-second precision. But the moment a measurement enters
floating-point, the exact rational relationship is lost — `0.6, 0.8` is not
`3/5, 4/5`, it's `0.59999999999999997779...`.

`triple-snap` closes that gap. It precomputes every primitive
Pythagorean triple up to a given hypotenuse, indexes all sign/swap variants
in a KD-tree, and answers the question:

> "What exact rational direction is this noisy measurement closest to, and
> how confident should I be in that snap?"

## Quick start

```rust
use triple_snap::Manifold;

let manifold = Manifold::new(200); // all triples with c ≤ 200

// Noisy measurement of a 3-4-5 diagonal
let result = manifold.snap(&[0.6012, 0.7991]).unwrap();

assert_eq!(result.triple.to_string(), "(3, 4, 5)");
assert!(result.noise < 0.001);

// Exact rational output — no floating-point ambiguity
println!("a/c = {}", result.ratio_a()); // 3/5
println!("b/c = {}", result.ratio_b()); // 4/5
```

## API overview

| Type | Purpose |
|------|---------|
| `Manifold` | Precomputed snap space — build once, query many |
| `Triple` | Exact Pythagorean triple (a, b, c) with u64 legs |
| `Ratio` | Exact rational a/c in lowest terms |
| `SnapOutput` | Result of a snap: triple, noise, angular error |
| `SnapError` | Why a snap failed (NaN, infinity, zero vector) |

### Construction

```rust
use triple_snap::{Manifold, generate_primitives};

// From all primitives with c ≤ max_c
let m = Manifold::new(200);

// From an explicit triple list
let triples = generate_primitives(100);
let m = Manifold::from_triples(&triples);
```

### Snapping

```rust
use triple_snap::Manifold;

let m = Manifold::new(200);

// Single snap — validates input
let r = m.snap(&[0.6, 0.8]).unwrap();

// Batch snap — all-or-nothing (fails on any invalid input)
let results = m.snap_batch(&[[0.6, 0.8], [1.0, 0.0]]).unwrap();

// Batch snap — partial success (per-item Result)
let results = m.snap_batch_partial(&[[0.6, 0.8], [f64::NAN, 0.5]]);

// Validation only — no output needed
m.validate(&[0.6, 0.8]).unwrap();

// Unchecked snap — skips NaN/inf validation (for inputs you already checked)
let (vector, noise) = m.snap_unchecked(&[0.6, 0.8]);
```

### Thresholds

```rust
use triple_snap::Manifold;

// Coarse noise filters, in units of 1 − cos θ (0.005 is already 5.7°)
let survey_tol = Manifold::recommended_noise_threshold("surveying");  // 0.005
let cad_tol = Manifold::recommended_noise_threshold("cad");           // 0.01
let game_tol = Manifold::recommended_noise_threshold("game");         // 0.05

// Worst case over all directions: half the widest gap between states
let m = Manifold::new(200);
let max_err = m.max_angular_error(); // radians
```

## Error model

| Error | Cause |
|-------|-------|
| `SnapError::NaNInput` | Input contains NaN |
| `SnapError::InfinityInput` | Input contains ±∞ |
| `SnapError::ZeroVector` | Input is shorter than 1e-15 — no direction |

An empty batch is not an error: it returns an empty result.

The triple and its ratios are magnitudes. The quadrant is in `vector`.

## Manifold density and accuracy

The manifold density controls both coverage and memory:

| `max_c` | Primitive triples | States | Worst error | Mean error |
|---------|-------------------|--------|-------------|------------|
| 50      | 7       | 60     | 6.34° | 1.95° |
| 100     | 16      | 132    | 4.40° | 1.01° |
| 200     | 32      | 260    | 3.01° | 0.54° |
| 500     | 80      | 644    | 1.85° | 0.23° |
| 1000    | 158     | 1268   | 1.33° | 0.13° |
| 10000   | 1593    | 12748  | 0.41° | 0.015° |
| 100000  | 15919   | 127356 | 0.13° | 0.0018° |

Errors are measured over evenly spaced input directions. The worst case sits
next to the axes, where Pythagorean directions are sparsest, and shrinks only
about as fast as 1/√`max_c`. `Manifold::max_angular_error` returns it exactly.

This matters for precision work: a 0.5 arc-minute (0.0083°) tolerance is
**not** met in the worst case by any density in this table.

A denser manifold also forgives less noise, because a nearer, larger triple is
available: in `examples/validate.rs` (`max_c = 500`), 30 of 40 noisy
measurements recover the triple they came from.

## Examples

```bash
# Validation suite — noise robustness, batch ops, edge cases
cargo run --example validate

# Surveying workflow — bearing validation with domain thresholds
cargo run --example survey
```

## Design guarantees

- **Deterministic:** Same input always produces the same triple. No randomness.
- **Exact arithmetic:** Triples use u64 legs; ratios are exact rationals.
  Floating-point appears only at the query interface.
- **O(log n) lookup:** KD-tree nearest-neighbour on the unit circle.
- **No dependencies:** pure safe Rust on `std`.
- **Thread-safe:** All types are `Send + Sync`.

## License

MIT
