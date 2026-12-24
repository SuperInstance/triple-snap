//! Real-world validation example.
//!
//! Simulates a surveying scenario where a total-station instrument measures
//! bearing vectors that are nominally along exact Pythagorean directions but
//! are corrupted by instrument noise. The manifold recovers the exact triples.
//!
//! Run with:
//! ```bash
//! cargo run --example validate
//! ```

use triple_snap::Manifold;

/// Simulate a noisy measurement of a known direction.
fn simulate_measurement(true_direction: [f64; 2], noise_stddev: f64, seed: u64) -> [f64; 2] {
    // Simple deterministic pseudo-noise (xorshift64*)
    let mut s = seed;
    let mut noise = move || {
        s ^= s >> 12;
        s ^= s << 25;
        s ^= s >> 27;
        let r = (s.wrapping_mul(0x2545F4914F6CDD1D) >> 11) as f64 / (1u64 << 53) as f64;
        (r - 0.5) * 2.0 // [-1, 1]
    };

    [
        true_direction[0] + noise() * noise_stddev,
        true_direction[1] + noise() * noise_stddev,
    ]
}

fn main() {
    println!("=== Pythagorean Quantize — Validation ===\n");

    let manifold = Manifold::new(500);
    println!(
        "Manifold: {} states, max_c = {}, max angular error = {:.6}°\n",
        manifold.state_count(),
        manifold.max_c(),
        manifold.max_angular_error().to_degrees()
    );

    // Known Pythagorean directions to test
    let known_directions: Vec<(&str, [f64; 2], u64, u64, u64)> = vec![
        ("3-4-5", [3.0 / 5.0, 4.0 / 5.0], 3, 4, 5),
        ("5-12-13", [5.0 / 13.0, 12.0 / 13.0], 5, 12, 13),
        ("8-15-17", [8.0 / 17.0, 15.0 / 17.0], 8, 15, 17),
        ("7-24-25", [7.0 / 25.0, 24.0 / 25.0], 7, 24, 25),
        ("20-21-29", [20.0 / 29.0, 21.0 / 29.0], 20, 21, 29),
        ("9-40-41", [9.0 / 41.0, 40.0 / 41.0], 9, 40, 41),
        ("12-35-37", [12.0 / 37.0, 35.0 / 37.0], 12, 35, 37),
        ("11-60-61", [11.0 / 61.0, 60.0 / 61.0], 11, 60, 61),
    ];

    let noise_levels = [0.0, 0.001, 0.005, 0.01, 0.05];
    let mut total_tests = 0usize;
    let mut total_passed = 0usize;

    println!(
        "{:<12} {:>8}  {:>12}  {:>12}  {:>8}  Max Residual",
        "Triple", "Noise", "Recovered", "Expected", "Status"
    );
    println!("{}", "─".repeat(72));

    for &(name, direction, ea, eb, ec) in &known_directions {
        for &noise in &noise_levels {
            let measured =
                simulate_measurement(direction, noise, 0xDEAD_BEEF + (noise * 1e6) as u64);
            match manifold.snap(&measured) {
                Ok(result) => {
                    let expected = format!("({ea}, {eb}, {ec})");
                    let recovered = format!(
                        "({}, {}, {})",
                        result.triple.a(),
                        result.triple.b(),
                        result.triple.c()
                    );
                    let status = if result.triple.a() == ea
                        && result.triple.b() == eb
                        && result.triple.c() == ec
                    {
                        "✓"
                    } else {
                        "✗"
                    };
                    if status == "✓" {
                        total_passed += 1;
                    }
                    total_tests += 1;
                    println!(
                        "{:<12} {:>8.4}  {:>12}  {:>12}  {:>6}  {:.6}°",
                        name,
                        noise,
                        recovered,
                        expected,
                        status,
                        result.angular_error.to_degrees()
                    );
                }
                Err(e) => {
                    total_tests += 1;
                    println!(
                        "{:<12} {:>8.4}  {:>12}  {:>12}  {:>6}",
                        name, noise, "ERROR", e, "✗"
                    );
                }
            }
        }
    }

    println!("{}", "─".repeat(72));
    println!(
        "\nResults: {}/{} correct recoveries ({:.1}%)",
        total_passed,
        total_tests,
        100.0 * total_passed as f64 / total_tests as f64
    );

    // Demonstrate rational output
    println!("\n--- Exact Rational Output ---");
    let r = manifold.snap(&[0.6012, 0.7991]).unwrap();
    println!("Noisy input:   [0.6012, 0.7991]");
    println!("Exact triple:  {}", r.triple);
    println!("Ratio a/c:     {}", r.ratio_a());
    println!("Ratio b/c:     {}", r.ratio_b());
    println!(
        "Verified:      {}² + {}² = {}² → {} + {} = {}",
        r.triple.a(),
        r.triple.b(),
        r.triple.c(),
        r.triple.a() * r.triple.a(),
        r.triple.b() * r.triple.b(),
        r.triple.c() * r.triple.c(),
    );

    // Show the surveying use case
    println!("\n--- Surveying Use Case ---");
    let threshold = Manifold::recommended_noise_threshold("surveying");
    println!("Surveying threshold: noise < {threshold}");
    let readings: Vec<(&str, [f64; 2])> = vec![
        ("East wall", [0.9998, 0.0201]),
        ("North wall", [0.0198, 0.9997]),
        ("Diagonal", [0.7068, 0.7075]),
    ];
    for (label, reading) in &readings {
        match manifold.snap(reading) {
            Ok(result) => {
                let pass = result.noise < threshold;
                println!(
                    "  {:<12} → triple {:>12},  noise={:.6},  angular_error={:.4}°  {}",
                    label,
                    format!("{}", result.triple),
                    result.noise,
                    result.angular_error.to_degrees(),
                    if pass {
                        "✓ within tolerance"
                    } else {
                        "⚠ exceeds tolerance"
                    }
                );
            }
            Err(e) => println!("  {label:<12} → ERROR: {e}"),
        }
    }

    println!("\n=== Validation complete ===");
}
