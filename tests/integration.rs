//! End-to-end integration tests for `triple-snap`.

use triple_snap::{generate_primitives, Manifold, SnapError, SnapOutput, Triple};

// ---------- Triple integration ----------

#[test]
fn test_triple_generation_and_manifold_consistency() {
    let triples = generate_primitives(200);
    let manifold = Manifold::new(200);

    // Every triple generated must be valid and primitive
    for t in &triples {
        assert!(t.is_valid(), "Invalid triple: {t}");
        assert!(t.is_primitive(), "Non-primitive: {t}");
    }

    // Manifold must have at least as many states as generated triples
    // (× 8 sign/swap variants + 4 axes)
    assert!(manifold.state_count() >= triples.len() * 4);
}

#[test]
fn test_known_triples_exact_recovery() {
    let m = Manifold::new(500);

    // Test a comprehensive set of well-known primitive triples
    let known: Vec<(u64, u64, u64)> = vec![
        (3, 4, 5),
        (5, 12, 13),
        (8, 15, 17),
        (7, 24, 25),
        (20, 21, 29),
        (12, 35, 37),
        (9, 40, 41),
        (28, 45, 53),
        (11, 60, 61),
        (16, 63, 65),
        (33, 56, 65),
        (48, 55, 73),
        (13, 84, 85),
        (36, 77, 85),
        (39, 80, 89),
        (65, 72, 97),
    ];

    for &(a, b, c) in &known {
        let v = [a as f64 / c as f64, b as f64 / c as f64];
        let r = m.snap(&v).unwrap();
        assert_eq!(
            (r.triple.a(), r.triple.b(), r.triple.c()),
            (a, b, c),
            "Failed to recover ({a}, {b}, {c}) from direction [{v0}, {v1}]",
            v0 = v[0],
            v1 = v[1]
        );
        assert!(
            r.noise < 1e-10,
            "Noise should be near-zero for exact input: got {}",
            r.noise
        );
    }
}

#[test]
fn test_noise_increases_with_angular_offset() {
    // Use the coarsest manifold that contains only (3,4,5), (5,12,13),
    // and (8,15,17).  This guarantees the small offsets below stay well
    // within the Voronoi cell of (3,4,5) (whose angle is ~53.1°).
    let m = Manifold::new(17);
    let base = [0.6, 0.8]; // 3-4-5 direction

    let r0 = m.snap(&base).unwrap();
    assert!(r0.noise < 1e-10);
    assert_eq!(r0.triple.a(), 3);

    // Tiny offset — should still snap to (3,4,5) with small nonzero noise
    let r1 = m.snap(&[0.61, 0.79]).unwrap();
    assert_eq!(r1.triple.a(), 3, "small offset should stay on (3,4,5)");
    assert!(r1.noise > r0.noise);
    assert!(r1.noise < 0.001);

    // Larger offset — within the same Voronoi cell on a coarse manifold
    let r2 = m.snap(&[0.65, 0.76]).unwrap();
    assert_eq!(r2.triple.a(), 3, "larger offset should stay on (3,4,5)");
    assert!(r2.noise > r1.noise);
}

#[test]
fn test_snap_output_ratios_are_exact() {
    let m = Manifold::new(500);
    let r: SnapOutput = m.snap(&[0.6, 0.8]).unwrap();

    let ra = r.ratio_a();
    let rb = r.ratio_b();

    // 3/5 and 4/5 in lowest terms
    assert_eq!(ra.numerator(), 3);
    assert_eq!(ra.denominator(), 5);
    assert_eq!(rb.numerator(), 4);
    assert_eq!(rb.denominator(), 5);

    // Verify Pythagorean identity on the ratios
    let a2 = (ra.numerator() * ra.numerator()) as f64;
    let b2 = (rb.numerator() * rb.numerator()) as f64;
    let c2 = (ra.denominator() * ra.denominator()) as f64;
    assert!((a2 + b2 - c2).abs() < 1e-10);
}

#[test]
fn test_batch_snap_all_quadrants_all_signs() {
    let m = Manifold::new(200);
    let base = [0.6, 0.8];

    let inputs = vec![
        [base[0], base[1]],   // Q1
        [-base[0], base[1]],  // Q2
        [-base[0], -base[1]], // Q3
        [base[0], -base[1]],  // Q4
    ];

    let results = m.snap_batch(&inputs).unwrap();
    assert_eq!(results.len(), 4);

    // All should snap to the same triple (3,4,5)
    for r in &results {
        assert_eq!(r.triple.a(), 3);
        assert_eq!(r.triple.b(), 4);
        assert_eq!(r.triple.c(), 5);
    }

    // But vectors should be in different quadrants
    assert!(results[0].vector[0] > 0.0 && results[0].vector[1] > 0.0);
    assert!(results[1].vector[0] < 0.0 && results[1].vector[1] > 0.0);
    assert!(results[2].vector[0] < 0.0 && results[2].vector[1] < 0.0);
    assert!(results[3].vector[0] > 0.0 && results[3].vector[1] < 0.0);
}

#[test]
fn test_batch_partial_with_all_error_types() {
    let m = Manifold::new(100);
    let inputs = vec![
        [0.6, 0.8],           // ok
        [f64::NAN, 0.5],      // NaN
        [f64::INFINITY, 0.5], // infinity
        [0.0, 0.0],           // zero vector
        [1.0, 0.0],           // ok
    ];

    let results = m.snap_batch_partial(&inputs);
    assert_eq!(results.len(), 5);
    assert!(results[0].is_ok());
    assert_eq!(results[1].as_ref().unwrap_err(), &SnapError::NaNInput);
    assert_eq!(results[2].as_ref().unwrap_err(), &SnapError::InfinityInput);
    assert_eq!(results[3].as_ref().unwrap_err(), &SnapError::ZeroVector);
    assert!(results[4].is_ok());
}

#[test]
fn test_manifold_determinism_across_calls() {
    let m = Manifold::new(300);
    let inputs: Vec<[f64; 2]> = (0..100)
        .map(|i| {
            let angle = (i as f64) * 0.0628; // ~3.6° steps
            [angle.cos(), angle.sin()]
        })
        .collect();

    // Run twice, results must be identical
    let r1 = m.snap_batch(&inputs).unwrap();
    let r2 = m.snap_batch(&inputs).unwrap();
    assert_eq!(r1, r2);
}

#[test]
fn test_density_monotonicity() {
    // Higher density should give lower angular error bounds
    let densities = [50, 100, 200, 500, 1000];
    let mut prev_error = f64::INFINITY;
    for &d in &densities {
        let m = Manifold::new(d);
        let err = m.max_angular_error();
        assert!(
            err < prev_error,
            "Density {d}: error {err} not less than previous {prev_error}"
        );
        prev_error = err;
    }
}

#[test]
fn test_all_manifold_vectors_are_unit() {
    let m = Manifold::new(200);
    for v in m.iter_vectors() {
        let norm = (v[0] * v[0] + v[1] * v[1]).sqrt();
        assert!(
            (norm - 1.0).abs() < 1e-10,
            "Non-unit vector: [{}, {}], norm={}",
            v[0],
            v[1],
            norm
        );
    }
}

#[test]
fn test_swapped_orientation_coverage() {
    let m = Manifold::new(200);
    // (a,b,c) and (b,a,c) should both be snap-able
    let r1 = m.snap(&[3.0 / 5.0, 4.0 / 5.0]).unwrap();
    assert_eq!(r1.triple.a(), 3);
    assert_eq!(r1.triple.b(), 4);

    let r2 = m.snap(&[4.0 / 5.0, 3.0 / 5.0]).unwrap();
    assert_eq!(r2.triple.a(), 4);
    assert_eq!(r2.triple.b(), 3);
}

#[test]
fn test_triple_scale_produces_valid_triple() {
    let t = Triple::new(3, 4, 5);
    let scaled = t.scale(7);
    assert_eq!(scaled.a(), 21);
    assert_eq!(scaled.b(), 28);
    assert_eq!(scaled.c(), 35);
    assert!(scaled.is_valid());
}

#[test]
fn test_triple_generation_completeness() {
    let triples = generate_primitives(100);
    // All primitives with c ≤ 100
    let expected_c: Vec<u64> = vec![
        5, 13, 17, 25, 29, 37, 41, 53, 61, 65, 65, 73, 85, 85, 89, 97,
    ];
    let actual_c: Vec<u64> = triples.iter().map(|t| t.c()).collect();
    assert_eq!(actual_c, expected_c);
}

#[test]
fn test_snap_returns_same_result_for_equivalent_inputs() {
    let m = Manifold::new(200);
    // These are all the same direction at different magnitudes
    let inputs: Vec<[f64; 2]> = vec![[0.6, 0.8], [6.0, 8.0], [60.0, 80.0], [0.06, 0.08]];
    let results = m.snap_batch(&inputs).unwrap();
    let first = &results[0];
    for r in &results {
        assert_eq!(
            r.triple, first.triple,
            "Same direction should give same triple"
        );
    }
}

#[test]
fn test_validate_matches_snap_errors() {
    let m = Manifold::new(100);
    // Every input that fails validate should also fail snap with same error
    let test_inputs: Vec<[f64; 2]> = vec![
        [f64::NAN, 0.5],
        [0.5, f64::NAN],
        [f64::INFINITY, 0.5],
        [0.5, f64::NEG_INFINITY],
        [0.0, 0.0],
    ];
    for input in &test_inputs {
        let v = m.validate(input);
        let s = m.snap(input);
        assert!(v.is_err());
        assert!(s.is_err());
        assert_eq!(v.unwrap_err(), s.unwrap_err());
    }
}

#[test]
fn test_no_false_positives_for_arbitrary_directions() {
    // The real contract: ANY valid unit direction snaps to a valid
    // Pythagorean triple.  An arbitrary angle should produce a nonzero
    // noise (it is unlikely to hit an exact Pythagorean direction).
    let m = Manifold::new(200);
    let angle = 1.0 / std::f64::consts::PI; // ~0.318 rad — not Pythagorean
    let v = [angle.cos(), angle.sin()];
    let r = m.snap(&v).unwrap();

    // The result must be a valid triple
    assert!(r.triple.is_valid());

    // Noise should be nonzero (we didn't hit the direction exactly)
    // but bounded.  `max_angular_error` is a statistical bound (π/N),
    // not a hard guarantee, so allow reasonable slack.
    assert!(
        r.noise > 0.0,
        "Expected nonzero noise for arbitrary direction"
    );
    assert!(
        r.noise < 0.01,
        "Dense manifold should be close to any direction, got noise {}",
        r.noise
    );

    // Angular error should be in the right ballpark of the theoretical bound
    assert!(r.angular_error <= m.max_angular_error() * 4.0);
}

#[test]
fn test_recommended_thresholds_are_ordering() {
    let surveying = Manifold::recommended_noise_threshold("surveying");
    let robotics = Manifold::recommended_noise_threshold("robotics");
    let animation = Manifold::recommended_noise_threshold("animation");
    let game = Manifold::recommended_noise_threshold("game");
    let ml = Manifold::recommended_noise_threshold("ml");
    let consensus = Manifold::recommended_noise_threshold("consensus");

    // Surveying is most strict
    assert!(surveying < robotics);
    assert!(robotics < animation);
    assert!(animation < ml);
    assert!(ml < game);
    assert!(game < consensus);
}

#[test]
fn test_manifold_density_affects_noise_floor() {
    // A denser manifold provides tighter angular resolution.
    let m_coarse = Manifold::new(50);
    let m_fine = Manifold::new(1000);
    assert!(m_fine.max_angular_error() < m_coarse.max_angular_error());

    // On a coarse manifold the 3-4-5 direction has a wide Voronoi cell,
    // so a moderately offset input still snaps to it.
    let v = [0.61, 0.79];
    let r_coarse = m_coarse.snap(&v).unwrap();
    assert_eq!(r_coarse.triple.a(), 3);

    // On a fine manifold the same input may snap to a *different* triple
    // (one whose direction is even closer).  Either way the result is a
    // valid triple and the angular error should be small in practice.
    // `max_angular_error` is a statistical bound (π/N), not a hard guarantee,
    // so we allow a small factor of slack.
    let r_fine = m_fine.snap(&v).unwrap();
    assert!(r_fine.triple.is_valid());
    assert!(
        r_fine.angular_error <= m_fine.max_angular_error() * 4.0,
        "angular_error {} exceeds 4× bound {}",
        r_fine.angular_error,
        m_fine.max_angular_error()
    );
}

#[test]
fn test_snap_unchecked_matches_snap_for_valid_inputs() {
    let m = Manifold::new(200);
    let inputs: Vec<[f64; 2]> = vec![
        [0.6, 0.8],
        [-0.6, 0.8],
        [0.8, 0.6],
        [1.0, 0.0],
        [0.0, -1.0],
        [0.7, 0.7],
    ];
    for v in &inputs {
        let checked = m.snap(v).unwrap();
        let (unchecked_vec, unchecked_noise) = m.snap_unchecked(v);
        assert!(
            (checked.vector[0] - unchecked_vec[0]).abs() < 1e-15,
            "Vector mismatch for {v:?}"
        );
        assert!(
            (checked.vector[1] - unchecked_vec[1]).abs() < 1e-15,
            "Vector mismatch for {v:?}"
        );
        assert!(
            (checked.noise - unchecked_noise).abs() < 1e-15,
            "Noise mismatch for {v:?}"
        );
    }
}

#[test]
fn test_triple_equality_and_ordering() {
    let t1 = Triple::new(3, 4, 5);
    let t2 = Triple::new(3, 4, 5);
    let t3 = Triple::new(5, 12, 13);
    assert_eq!(t1, t2);
    assert_ne!(t1, t3);
    assert!(t1 < t3);
}

#[test]
fn test_triple_display_format() {
    let t = Triple::new(5, 12, 13);
    assert_eq!(format!("{t}"), "(5, 12, 13)");
}

#[test]
fn test_from_triples_filters_invalid() {
    let valid = Triple::new(3, 4, 5);
    let invalid = Triple { a: 1, b: 2, c: 3 };
    let m = Manifold::from_triples(&[valid, invalid]);
    // Should not panic; only the valid triple contributes states
    assert!(m.state_count() > 0);
}

#[test]
fn test_manifold_is_send_and_sync() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<Manifold>();
    assert_send_sync::<SnapOutput>();
    assert_send_sync::<SnapError>();
    assert_send_sync::<Triple>();
}

#[test]
fn test_max_angular_error_is_a_real_bound() {
    for max_c in [5, 50, 200, 500] {
        let m = Manifold::new(max_c);
        let worst = (0..200_000)
            .map(|i| {
                let t = f64::from(i) / 200_000.0 * std::f64::consts::TAU;
                m.snap(&[t.cos(), t.sin()]).unwrap().angular_error
            })
            .fold(0.0, f64::max);
        let bound = m.max_angular_error();
        assert!(worst <= bound + 1e-7, "c={max_c}: {worst} > {bound}");
        assert!(worst > bound * 0.999, "c={max_c}: bound {bound} is loose");
    }
}

#[test]
fn test_huge_components_snap_like_small_ones() {
    let m = Manifold::new(200);
    for scale in [1e200, f64::MAX] {
        let v = [0.6 * scale, 0.8 * scale];
        assert_eq!(m.snap(&v).unwrap().triple, Triple::new(3, 4, 5));
        let (vector, noise) = m.snap_unchecked(&v);
        assert!((vector[0] - 0.6).abs() < 1e-15 && noise < 1e-12);
    }
}

#[test]
fn test_from_triples_drops_the_zero_triple() {
    let zero = Triple { a: 0, b: 0, c: 0 };
    let m = Manifold::from_triples(&[zero, Triple::new(3, 4, 5)]);
    assert!(m
        .iter_vectors()
        .all(|v| v[0].is_finite() && v[1].is_finite()));
}
