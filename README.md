# triple-snap

**Snap noisy continuous measurements to exact Pythagorean coordinates.**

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
let r = m.snap(&[0.6, 0.8])?;

// Batch snap — all-or-nothing (fails on any invalid input)
let results = m.snap_batch(&[[0.6, 0.8], [1.0, 0.0]])?;

// Batch snap — partial success (per-item Result)
let results = m.snap_batch_partial(&[[0.6, 0.8], [f64::NAN, 0.5]]);

// Validation only — no output needed
m.validate(&[0.6, 0.8])?;

// Unchecked snap — skips NaN/inf/zero validation (faster, unsafe input)
let (vector, noise) = m.snap_unchecked(&[0.6, 0.8]);
```

### Thresholds

```rust
use triple_snap::Manifold;

// Domain-specific noise thresholds
let survey_tol = Manifold::recommended_noise_threshold("surveying");  // 0.005
let cad_tol = Manifold::recommended_noise_threshold("cad");           // 0.01
let game_tol = Manifold::recommended_noise_threshold("game");         // 0.05

// Statistical bound on angular error (π/N for N-point manifold)
let m = Manifold::new(200);
let max_err = m.max_angular_error(); // radians
```

## Error model

| Error | Cause |
|-------|-------|
| `SnapError::NanInput` | Input contains NaN |
| `SnapError::InfinityInput` | Input contains ±∞ |
| `SnapError::ZeroVector` | Input is [0, 0] — no direction |
| `SnapError::EmptyBatch` | `snap_batch` called with empty slice |

## Manifold density and accuracy

The manifold density controls both coverage and speed:

| `max_c` | Triples | States (×8 variants) | Max angular error |
|---------|---------|---------------------|-------------------|
| 50      | 7       | 60                  | 2.51° |
| 100     | 16      | 132                 | 1.36° |
| 200     | 36      | 296                 | 0.69° |
| 500     | 84      | 680                 | 0.31° |
| 1000    | 158     | 1272                | 0.16° |

The angular error bound is π/N where N is the number of states — a
statistical guarantee that a uniformly random direction is within that arc
of some Pythagorean direction.

For context, legal boundary surveys in the US require 0.5 arc-minute
(0.0083°) accuracy. A density-200 manifold covers this comfortably.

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
- **`no_std`-ready:** The core has no external dependencies. `std` is used
  only for error formatting.
- **Thread-safe:** All types are `Send + Sync`.

## License

MIT
