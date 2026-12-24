//! The Pythagorean manifold: a pre-computed lattice of exact direction vectors.
//!
//! A [`Manifold`] enumerates all primitive Pythagorean triples up to a
//! configurable density bound and indexes their normalized unit vectors in a
//! KD-tree for O(log N) nearest-neighbour lookup. This turns the continuous
//! problem *"which direction is closest to my noisy measurement?"* into the
//! discrete problem *"which exact rational ratio best represents it?"* — with
//! an auditable, reproducible answer.
//!
//! # Quick start
//!
//! ```
//! use triple_snap::Manifold;
//!
//! let manifold = Manifold::new(100);
//! let result = manifold.snap(&[0.6, 0.8]).unwrap();
//! assert!(result.noise < 0.001);
//! assert_eq!(result.triple.a(), 3);
//! assert_eq!(result.triple.b(), 4);
//! assert_eq!(result.triple.c(), 5);
//! ```

use crate::error::{SnapError, SnapResult};
use crate::kdtree::KdTree;
use crate::triple::{generate_primitives, Triple};

/// Result of a successful snap operation.
///
/// Contains both the exact integer triple and the derived floating-point
/// vector so callers can choose the representation that suits their use case.
#[derive(Clone, Debug, PartialEq)]
pub struct SnapOutput {
    /// The exact Pythagorean triple that the input was snapped to.
    pub triple: Triple,
    /// The normalized unit vector `[a/c, b/c]` as floating-point.
    pub vector: [f64; 2],
    /// Residual noise: `1 − cos(θ)` where θ is the angle between the input and
    /// the snapped direction. Always in `[0, 2]`.
    pub noise: f64,
    /// Angular error in radians: `acos(dot(input, snapped))`.
    pub angular_error: f64,
}

impl SnapOutput {
    /// Exact rational `a/c` in lowest terms.
    #[must_use]
    pub fn ratio_a(&self) -> crate::triple::Ratio {
        self.triple.ratio_a()
    }

    /// Exact rational `b/c` in lowest terms.
    #[must_use]
    pub fn ratio_b(&self) -> crate::triple::Ratio {
        self.triple.ratio_b()
    }
}

/// Unit vector along `input`, or `None` if it is shorter than 1e-15.
fn normalize(input: &[f64; 2]) -> Option<[f64; 2]> {
    // Divide by the larger component first so that the length cannot overflow.
    let largest = input[0].abs().max(input[1].abs());
    let scale = if largest > 1.0 { largest } else { 1.0 };
    let (x, y) = (input[0] / scale, input[1] / scale);
    let norm = (x * x + y * y).sqrt();
    (norm >= 1e-15).then_some([x / norm, y / norm])
}

/// A pre-computed manifold of Pythagorean direction vectors.
///
/// See the [module-level documentation](self) for an overview.
pub struct Manifold {
    /// All valid direction vectors (normalized to unit length).
    vectors: Vec<[f64; 2]>,
    /// The triple corresponding to each vector (parallel arrays).
    triples: Vec<Triple>,
    /// Spatial index for fast nearest-neighbour queries.
    tree: KdTree,
    /// Maximum `c` value among stored triples (i.e. the density bound).
    max_c: u64,
    /// Half the widest angular gap between neighbouring states, in radians.
    max_angular_error: f64,
}

impl core::fmt::Debug for Manifold {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Manifold")
            .field("states", &self.vectors.len())
            .field("max_c", &self.max_c)
            .finish_non_exhaustive()
    }
}

impl Manifold {
    /// Build a manifold from all primitive Pythagorean triples with hypotenuse
    /// `≤ max_c`.
    ///
    /// Larger `max_c` gives finer angular resolution at the cost of more
    /// memory and slightly slower build time. Lookup time grows as
    /// O(log N) so even very dense manifolds remain fast.
    ///
    /// # Panics
    ///
    /// Panics if `max_c < 5` (not enough triples to build a meaningful
    /// manifold).
    #[must_use]
    pub fn new(max_c: u64) -> Self {
        assert!(max_c >= 5, "max_c must be at least 5 (got {max_c})");
        let triples = generate_primitives(max_c);
        Self::from_triples(&triples)
    }

    /// Build a manifold from an explicit list of triples.
    ///
    /// Invalid triples are silently dropped. If no valid triples remain the
    /// function panics.
    ///
    /// # Panics
    ///
    /// Panics if `triples` contains no valid entries.
    #[allow(clippy::cast_precision_loss)] // small u64 values convert exactly
    #[must_use]
    pub fn from_triples(triples: &[Triple]) -> Self {
        let mut vectors = Vec::with_capacity(triples.len() * 4);
        let mut valid_triples = Vec::with_capacity(triples.len() * 4);

        for t in triples {
            // (0, 0, 0) satisfies a² + b² = c² but has no direction.
            if !t.is_valid() || t.c() == 0 {
                continue;
            }
            let (a, b, c) = (t.a(), t.b(), t.c());
            let base = [a as f64 / c as f64, b as f64 / c as f64];
            let variants: [[f64; 2]; 4] = [
                [base[0], base[1]],
                [-base[0], base[1]],
                [base[0], -base[1]],
                [-base[0], -base[1]],
            ];
            let swap = [b as f64 / c as f64, a as f64 / c as f64];
            let swap_variants: [[f64; 2]; 4] = [
                [swap[0], swap[1]],
                [-swap[0], swap[1]],
                [swap[0], -swap[1]],
                [-swap[0], -swap[1]],
            ];
            // Swapped triple has legs exchanged so ratio_a/b stay consistent
            let t_swap = Triple::new(b, a, c);

            for v in &variants {
                vectors.push(*v);
                valid_triples.push(*t);
            }
            for v in &swap_variants {
                vectors.push(*v);
                valid_triples.push(t_swap);
            }
        }

        assert!(
            !vectors.is_empty(),
            "Manifold::from_triples: no valid triples provided"
        );

        let axes: [([f64; 2], Triple); 4] = [
            ([1.0, 0.0], Triple::new(1, 0, 1)),
            ([0.0, 1.0], Triple::new(0, 1, 1)),
            ([-1.0, 0.0], Triple::new(1, 0, 1)),
            ([0.0, -1.0], Triple::new(0, 1, 1)),
        ];
        for (v, t) in &axes {
            vectors.push(*v);
            valid_triples.push(*t);
        }

        let max_c = valid_triples.iter().map(Triple::c).max().unwrap_or(1);

        let tree = KdTree::build(&vectors).expect("non-empty vectors");

        let mut angles: Vec<f64> = vectors.iter().map(|v| v[1].atan2(v[0])).collect();
        angles.sort_by(f64::total_cmp);
        let wrap = std::f64::consts::TAU + angles[0] - angles[angles.len() - 1];
        let max_gap = angles.windows(2).map(|w| w[1] - w[0]).fold(wrap, f64::max);

        Self {
            vectors,
            triples: valid_triples,
            tree,
            max_c,
            max_angular_error: max_gap / 2.0,
        }
    }

    /// Number of direction states in the manifold.
    #[must_use]
    pub fn state_count(&self) -> usize {
        self.vectors.len()
    }

    /// Maximum hypotenuse among stored triples.
    #[must_use]
    pub fn max_c(&self) -> u64 {
        self.max_c
    }

    /// The worst-case angular error (radians) over all input directions:
    /// half the widest gap between neighbouring states.
    ///
    /// The widest gaps sit next to the axes, so this is several times the
    /// typical error.
    #[must_use]
    pub fn max_angular_error(&self) -> f64 {
        self.max_angular_error
    }

    /// Snap a 2-D vector to the nearest Pythagorean direction.
    ///
    /// The input is normalized to unit length and the direction with maximum
    /// dot product (minimum angular distance) is returned as an exact
    /// [`Triple`].
    ///
    /// # Errors
    ///
    /// - [`SnapError::NaNInput`] — input contains `NaN`
    /// - [`SnapError::InfinityInput`] — input contains `±∞`
    /// - [`SnapError::ZeroVector`] — input is `[0, 0]`
    #[allow(clippy::float_cmp)] // exact f64 equality is intentional for deterministic tie-break
    pub fn snap(&self, input: &[f64; 2]) -> SnapResult<SnapOutput> {
        if input[0].is_nan() || input[1].is_nan() {
            return Err(SnapError::NaNInput);
        }
        if input[0].is_infinite() || input[1].is_infinite() {
            return Err(SnapError::InfinityInput);
        }

        let Some(v) = normalize(input) else {
            return Err(SnapError::ZeroVector);
        };

        let candidates = self.tree.nearest_k(&v, 8);
        let mut best: Option<(usize, f64)> = None;
        for &idx in &candidates {
            let s = self.vectors[idx];
            let dot = s[0] * v[0] + s[1] * v[1];
            best = match best {
                Some((bi, bd)) if dot < bd || (dot == bd && idx >= bi) => Some((bi, bd)),
                _ => Some((idx, dot)),
            };
        }

        let (best_idx, best_dot) = best.ok_or(SnapError::EmptyManifold)?;
        let triple = self.triples[best_idx];
        let snapped = self.vectors[best_idx];
        let clamped_dot = best_dot.clamp(-1.0, 1.0);
        let noise = 1.0 - clamped_dot;
        let angular_error = clamped_dot.acos();

        Ok(SnapOutput {
            triple,
            vector: snapped,
            noise,
            angular_error,
        })
    }

    /// Snap without validation — returns the raw snapped vector and noise.
    ///
    /// This is a fast path for hot loops where the caller has already validated
    /// inputs. Invalid inputs produce unspecified (but never UB) results.
    #[allow(clippy::float_cmp)] // exact f64 equality is intentional for deterministic tie-break
    #[must_use]
    pub fn snap_unchecked(&self, input: &[f64; 2]) -> ([f64; 2], f64) {
        let Some(v) = normalize(input) else {
            return ([1.0, 0.0], 0.0);
        };
        let candidates = self.tree.nearest_k(&v, 8);
        let mut best_idx = 0usize;
        let mut best_dot = f64::NEG_INFINITY;
        for &idx in &candidates {
            let s = self.vectors[idx];
            let dot = s[0] * v[0] + s[1] * v[1];
            if dot > best_dot || (dot == best_dot && idx < best_idx) {
                best_dot = dot;
                best_idx = idx;
            }
        }
        (self.vectors[best_idx], 1.0 - best_dot.clamp(-1.0, 1.0))
    }

    /// Batch snap a slice of vectors.
    ///
    /// Each vector is snapped independently. The first validation error
    /// aborts the batch; use [`Manifold::snap_batch_partial`] for
    /// fault-tolerant batch processing.
    ///
    /// # Errors
    ///
    /// Returns the first [`SnapError`] encountered.
    pub fn snap_batch(&self, inputs: &[[f64; 2]]) -> SnapResult<Vec<SnapOutput>> {
        inputs.iter().map(|v| self.snap(v)).collect()
    }

    /// Batch snap with per-item error reporting.
    ///
    /// Processes all items; invalid inputs produce `Err(SnapError)` at their
    /// position in the output. Never aborts early.
    #[must_use]
    pub fn snap_batch_partial(&self, inputs: &[[f64; 2]]) -> Vec<SnapResult<SnapOutput>> {
        inputs.iter().map(|v| self.snap(v)).collect()
    }

    /// Whether the input vector is valid for snapping.
    ///
    /// Returns `Ok(())` if the input would snap successfully, or the
    /// specific error that would be returned.
    ///
    /// # Errors
    ///
    /// Same error variants as [`Manifold::snap`].
    pub fn validate(&self, input: &[f64; 2]) -> SnapResult<()> {
        if input[0].is_nan() || input[1].is_nan() {
            return Err(SnapError::NaNInput);
        }
        if input[0].is_infinite() || input[1].is_infinite() {
            return Err(SnapError::InfinityInput);
        }
        let norm_sq = input[0] * input[0] + input[1] * input[1];
        if norm_sq < 1e-30 {
            return Err(SnapError::ZeroVector);
        }
        Ok(())
    }

    /// Recommended maximum noise threshold for a given use case.
    ///
    /// The threshold is compared with [`SnapOutput::noise`], which is
    /// `1 − cos θ`, not an angle:
    ///
    /// | Use case    | Threshold | θ at the threshold |
    /// |-------------|-----------|--------------------|
    /// | surveying   | 0.005     | 5.7°               |
    /// | robotics    | 0.01      | 8.1°               |
    /// | animation   | 0.02      | 11.5°              |
    /// | ml          | 0.03      | 14.1°              |
    /// | game        | 0.05      | 18.2°              |
    /// | consensus   | 0.10      | 25.8°              |
    ///
    /// These are coarse sanity filters. None of them certifies a survey;
    /// compare [`SnapOutput::angular_error`] with your own tolerance.
    ///
    /// Unknown use cases fall back to the `"game"` threshold (0.05).
    #[must_use]
    pub fn recommended_noise_threshold(use_case: &str) -> f64 {
        match use_case {
            "animation" => 0.02,
            "robotics" => 0.01,
            "ml" => 0.03,
            "consensus" => 0.10,
            "surveying" => 0.005,
            _ => 0.05, // "game" and unknown
        }
    }

    /// Iterate over all direction vectors (for inspection / testing).
    pub fn iter_vectors(&self) -> impl Iterator<Item = &[f64; 2]> {
        self.vectors.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_manifold_new() {
        let m = Manifold::new(100);
        assert!(m.state_count() > 0);
        assert!(m.max_c() <= 100);
    }

    #[test]
    #[should_panic(expected = "at least 5")]
    fn test_manifold_too_small() {
        let _ = Manifold::new(4);
    }

    #[test]
    fn test_snap_345() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.6, 0.8]).unwrap();
        assert_eq!(r.triple.a(), 3);
        assert_eq!(r.triple.b(), 4);
        assert_eq!(r.triple.c(), 5);
        assert!(r.noise < 0.001);
    }

    #[test]
    fn test_snap_345_scaled() {
        let m = Manifold::new(100);
        let r = m.snap(&[6.0, 8.0]).unwrap();
        assert_eq!(r.triple.a(), 3);
        assert_eq!(r.triple.b(), 4);
        assert_eq!(r.triple.c(), 5);
    }

    #[test]
    fn test_snap_345_negative() {
        let m = Manifold::new(100);
        let r = m.snap(&[-0.6, 0.8]).unwrap();
        assert!(r.vector[0] < 0.0);
        assert!(r.vector[1] > 0.0);
        assert!(r.triple.is_valid());
    }

    #[test]
    fn test_snap_345_mirrored() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.8, 0.6]).unwrap();
        assert_eq!(r.triple.a(), 4);
        assert_eq!(r.triple.b(), 3);
        assert_eq!(r.triple.c(), 5);
    }

    #[test]
    fn test_snap_51213() {
        let m = Manifold::new(200);
        let r = m.snap(&[5.0 / 13.0, 12.0 / 13.0]).unwrap();
        assert_eq!(r.triple.a(), 5);
        assert_eq!(r.triple.b(), 12);
        assert_eq!(r.triple.c(), 13);
    }

    #[test]
    fn test_snap_81517() {
        let m = Manifold::new(200);
        let r = m.snap(&[8.0 / 17.0, 15.0 / 17.0]).unwrap();
        assert_eq!(r.triple.a(), 8);
        assert_eq!(r.triple.b(), 15);
        assert_eq!(r.triple.c(), 17);
    }

    #[test]
    fn test_snap_nan() {
        let m = Manifold::new(100);
        assert_eq!(m.snap(&[f64::NAN, 0.5]), Err(SnapError::NaNInput));
    }

    #[test]
    fn test_snap_infinity() {
        let m = Manifold::new(100);
        assert_eq!(m.snap(&[f64::INFINITY, 0.5]), Err(SnapError::InfinityInput));
        assert_eq!(
            m.snap(&[0.5, f64::NEG_INFINITY]),
            Err(SnapError::InfinityInput)
        );
    }

    #[test]
    fn test_snap_zero_vector() {
        let m = Manifold::new(100);
        assert_eq!(m.snap(&[0.0, 0.0]), Err(SnapError::ZeroVector));
    }

    #[test]
    fn test_snap_near_zero() {
        let m = Manifold::new(100);
        let r = m.snap(&[1e-16, 0.0]);
        assert_eq!(r, Err(SnapError::ZeroVector));
    }

    #[test]
    fn test_snap_axis_x() {
        let m = Manifold::new(100);
        let r = m.snap(&[1.0, 0.0]).unwrap();
        assert!((r.vector[0] - 1.0).abs() < 1e-15);
        assert!(r.noise < 0.001);
    }

    #[test]
    fn test_snap_axis_y() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.0, 1.0]).unwrap();
        assert!((r.vector[1] - 1.0).abs() < 1e-15);
        assert!(r.noise < 0.001);
    }

    #[test]
    fn test_snap_axis_neg_x() {
        let m = Manifold::new(100);
        let r = m.snap(&[-1.0, 0.0]).unwrap();
        assert!((r.vector[0] + 1.0).abs() < 1e-15);
    }

    #[test]
    fn test_snap_axis_neg_y() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.0, -1.0]).unwrap();
        assert!((r.vector[1] + 1.0).abs() < 1e-15);
    }

    #[test]
    fn test_snap_noisy() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.601, 0.799]).unwrap();
        assert_eq!(r.triple.a(), 3);
        assert_eq!(r.triple.b(), 4);
        assert_eq!(r.triple.c(), 5);
        assert!(r.noise > 0.0);
        assert!(r.noise < 0.001);
    }

    #[test]
    fn test_snap_output_ratios() {
        let m = Manifold::new(100);
        let r = m.snap(&[0.6, 0.8]).unwrap();
        let ra = r.ratio_a();
        let rb = r.ratio_b();
        assert_eq!(ra.numerator(), 3);
        assert_eq!(ra.denominator(), 5);
        assert_eq!(rb.numerator(), 4);
        assert_eq!(rb.denominator(), 5);
    }

    #[test]
    fn test_snap_unchecked_basic() {
        let m = Manifold::new(100);
        let (vec_out, noise) = m.snap_unchecked(&[0.6, 0.8]);
        assert!((vec_out[0] - 0.6).abs() < 0.01);
        assert!((vec_out[1] - 0.8).abs() < 0.01);
        assert!(noise < 0.001);
    }

    #[test]
    fn test_snap_batch() {
        let m = Manifold::new(100);
        let inputs = vec![[0.6, 0.8], [0.8, 0.6], [1.0, 0.0], [0.0, 1.0]];
        let results = m.snap_batch(&inputs).unwrap();
        assert_eq!(results.len(), 4);
        assert_eq!(results[0].triple.a(), 3);
        assert_eq!(results[1].triple.a(), 4);
    }

    #[test]
    fn test_snap_batch_with_error() {
        let m = Manifold::new(100);
        let inputs = vec![[0.6, 0.8], [f64::NAN, 0.5], [1.0, 0.0]];
        let result = m.snap_batch(&inputs);
        assert!(result.is_err());
    }

    #[test]
    fn test_snap_batch_partial() {
        let m = Manifold::new(100);
        let inputs = vec![[0.6, 0.8], [f64::NAN, 0.5], [1.0, 0.0]];
        let results = m.snap_batch_partial(&inputs);
        assert_eq!(results.len(), 3);
        assert!(results[0].is_ok());
        assert_eq!(results[1], Err(SnapError::NaNInput));
        assert!(results[2].is_ok());
    }

    #[test]
    fn test_validate_ok() {
        let m = Manifold::new(100);
        assert!(m.validate(&[0.5, 0.5]).is_ok());
    }

    #[test]
    fn test_validate_nan() {
        let m = Manifold::new(100);
        assert_eq!(m.validate(&[f64::NAN, 0.0]), Err(SnapError::NaNInput));
    }

    #[test]
    fn test_validate_zero() {
        let m = Manifold::new(100);
        assert_eq!(m.validate(&[0.0, 0.0]), Err(SnapError::ZeroVector));
    }

    #[test]
    fn test_recommended_thresholds() {
        assert!(
            Manifold::recommended_noise_threshold("surveying")
                < Manifold::recommended_noise_threshold("game")
        );
        assert!((Manifold::recommended_noise_threshold("unknown") - 0.05).abs() < 1e-15);
    }

    #[test]
    fn test_state_count_scales_with_density() {
        let m_small = Manifold::new(50);
        let m_large = Manifold::new(500);
        assert!(m_large.state_count() > m_small.state_count());
    }

    #[test]
    fn test_max_angular_error_decreases_with_density() {
        let m_small = Manifold::new(50);
        let m_large = Manifold::new(500);
        assert!(m_large.max_angular_error() < m_small.max_angular_error());
    }

    #[test]
    fn test_from_triples_empty_panics() {
        let result = std::panic::catch_unwind(|| Manifold::from_triples(&[]));
        assert!(result.is_err());
    }

    #[test]
    fn test_from_triples_custom() {
        let t = Triple::new(3, 4, 5);
        let m = Manifold::from_triples(&[t]);
        let r = m.snap(&[0.6, 0.8]).unwrap();
        assert_eq!(r.triple.a(), 3);
        assert_eq!(r.triple.b(), 4);
    }

    #[test]
    fn test_snap_determinism() {
        let m = Manifold::new(200);
        let v = [0.723, 0.691];
        let r1 = m.snap(&v).unwrap();
        let r2 = m.snap(&v).unwrap();
        assert_eq!(r1, r2);
    }

    #[test]
    fn test_all_quadrants() {
        let m = Manifold::new(200);
        let base = [0.6, 0.8];
        let r1 = m.snap(&base).unwrap();
        assert!(r1.vector[0] > 0.0 && r1.vector[1] > 0.0);

        let r2 = m.snap(&[-base[0], base[1]]).unwrap();
        assert!(r2.vector[0] < 0.0 && r2.vector[1] > 0.0);

        let r3 = m.snap(&[base[0], -base[1]]).unwrap();
        assert!(r3.vector[0] > 0.0 && r3.vector[1] < 0.0);

        let r4 = m.snap(&[-base[0], -base[1]]).unwrap();
        assert!(r4.vector[0] < 0.0 && r4.vector[1] < 0.0);
    }

    #[test]
    fn test_angular_error_small() {
        let m = Manifold::new(500);
        let r = m.snap(&[0.6001, 0.7999]).unwrap();
        assert!(r.angular_error < 0.001);
    }

    #[test]
    fn test_debug_impl() {
        let m = Manifold::new(100);
        let dbg = format!("{m:?}");
        assert!(dbg.contains("Manifold"));
        assert!(dbg.contains("states"));
    }

    #[test]
    fn test_snap_noise_is_positive() {
        let m = Manifold::new(200);
        let r = m.snap(&[0.7, 0.7]).unwrap();
        assert!(r.noise >= 0.0);
        assert!(r.angular_error >= 0.0);
        assert!(r.angular_error <= std::f64::consts::PI);
    }
}
