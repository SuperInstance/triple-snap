//! # triple-snap
//!
//! Snap noisy continuous 2-D measurements to **exact** Pythagorean coordinates.
//!
//! When a sensor, survey instrument, or floating-point computation gives you
//! `[0.6012, 0.7991]`, this crate tells you the measurement almost certainly
//! means **(3, 4, 5)** — the smallest integer triple whose legs match that
//! direction. The result is exact, auditable, and reproducible.
//!
//! # Problem statement
//!
//! Physical and computational measurements produce real-valued direction
//! vectors that are almost always approximations of underlying *exact*
//! geometric relationships. A surveyor measuring a right angle, a CAD system
//! normalizing an edge, a robotics IMU reporting orientation — all produce
//! noisy floats that would be better expressed as exact rational coordinates.
//!
//! This crate solves the inverse problem: given a noisy direction vector, find
//! the closest exact Pythagorean triple `(a, b, c)` with `a² + b² = c²` whose
//! normalized direction `(a/c, b/c)` best matches the input.
//!
//! # Quick start
//!
//! ```
//! use triple_snap::Manifold;
//!
//! // Build a manifold of all primitive triples with c ≤ 200
//! let manifold = Manifold::new(200);
//!
//! // Snap a noisy measurement
//! let result = manifold.snap(&[0.6012, 0.7991]).unwrap();
//!
//! println!("Exact triple: {}", result.triple);   // (3, 4, 5)
//! println!("Residual noise: {:.6}", result.noise);
//! println!("Angular error:  {:.4}°", result.angular_error.to_degrees());
//!
//! // Exact rational coordinates (auditable)
//! assert_eq!(result.ratio_a().to_string(), "3/5");
//! assert_eq!(result.ratio_b().to_string(), "4/5");
//! ```
//!
//! # Architecture
//!
//! ```text
//! ┌─────────────────────────────────────────────────┐
//! │                   Manifold                       │
//! │                                                  │
//! │  ┌──────────────┐    ┌──────────────────┐      │
//! │  │  Primitive   │    │    KD-tree       │      │
//! │  │  Triple Gen  │───►│   (O(log N)      │      │
//! │  │(Euclid's f.) │    │   nearest-nbr)   │      │
//! │  └──────────────┘    └──────────────────┘      │
//! │         │                    │                   │
//! │         ▼                    ▼                   │
//! │  ┌──────────────────────────────────┐          │
//! │  │         snap(input)               │          │
//! │  │  normalize → KD-tree → refine     │          │
//! │  │  → SnapOutput { triple, noise }   │          │
//! │  └──────────────────────────────────┘          │
//! └─────────────────────────────────────────────────┘
//! ```
//!
//! # Use cases
//!
//! | Domain      | Application                               |
//! |-------------|-------------------------------------------|
//! | Surveying   | Snap bearing observations to exact ratios |
//! | CAD / CAM   | Constrain angles to rational directions   |
//! | Metrology   | Verify orthogonality of measured parts    |
//! | Robotics    | Snap IMU readings to known orientations   |
//! | Game dev    | Deterministic angle snapping              |
//! | Consensus   | Reproducible floating-point agreement     |
//!
//! # Design principles
//!
//! - **Exact integer arithmetic** for all triple operations (no float drift)
//! - **Deterministic** output across platforms (no SIMD tie-breaking issues)
//! - **Zero dependencies** — pure safe Rust
//! - **Fail-fast** error handling with explicit [`SnapError`] variants
//! - **Auditable** — every snap result includes the exact rational ratio

#![forbid(unsafe_code)]
#![warn(missing_docs)]
#![warn(clippy::all)]
#![warn(clippy::pedantic)]
// Fires on `SnapError` and `PrimitiveTriple` with the clippy of our MSRV.
#![allow(clippy::module_name_repetitions)]

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

mod error;
mod kdtree;
mod manifold;
mod triple;

pub use error::{SnapError, SnapResult};
pub use manifold::{Manifold, SnapOutput};
pub use triple::{generate_primitives, PrimitiveTriple, Ratio, Triple};
