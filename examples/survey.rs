//! Surveying workflow example.
//!
//! Demonstrates how a land surveyor can use the manifold to verify that
//! measured bearings correspond to exact Pythagorean directions — which is
//! common in construction where 3-4-5 triangles are used for layout.
//!
//! Run with:
//! ```bash
//! cargo run --example survey
//! ```

use triple_snap::Manifold;

fn main() {
    println!("=== Survey Bearing Validation ===\n");

    let manifold = Manifold::new(200);
    let threshold = Manifold::recommended_noise_threshold("surveying");

    // A construction site uses 3-4-5 triangles to lay out right angles.
    // The surveyor measures bearings from a total station.
    struct BearingMeasurement {
        label: &'static str,
        measured: [f64; 2],
        expected_ratio: &'static str, // what the layout calls for
    }

    let measurements = vec![
        BearingMeasurement {
            label: "Baseline east",
            measured: [0.99989, 0.01485],
            expected_ratio: "1/1 (axis-aligned)",
        },
        BearingMeasurement {
            label: "North wall",
            measured: [0.01204, 0.99993],
            expected_ratio: "axis-aligned",
        },
        BearingMeasurement {
            label: "3-4-5 diagonal",
            measured: [0.59987, 0.80011],
            expected_ratio: "3/5, 4/5",
        },
        BearingMeasurement {
            label: "5-12-13 brace",
            measured: [0.38452, 0.92308],
            expected_ratio: "5/13, 12/13",
        },
        BearingMeasurement {
            label: "Suspect reading",
            measured: [0.72111, 0.69282],
            expected_ratio: "unknown",
        },
    ];

    println!(
        "{:<20} {:>18} {:>18} {:>10}  {:<18}  Verdict",
        "Measurement", "Snapped (a/c, b/c)", "Exact Triple", "Noise", "Expected"
    );
    println!("{}", "─".repeat(100));

    for m in &measurements {
        match manifold.snap(&m.measured) {
            Ok(result) => {
                let pass = result.noise < threshold;
                let verdict = if pass {
                    "✓ plausible"
                } else {
                    "✗ investigate"
                };
                println!(
                    "{:<20} {:>7}/{:<10} {:>18} {:>10.6}  {:<18}  {}",
                    m.label,
                    format!("{}", result.ratio_a()),
                    format!("{}", result.ratio_b()),
                    format!("{}", result.triple),
                    result.noise,
                    m.expected_ratio,
                    verdict,
                );
            }
            Err(e) => {
                println!("{:<20}  ERROR: {}", m.label, e);
            }
        }
    }

    println!("\n--- Legal Survey Check ---");
    println!(
        "Worst-case angular error for density 200: {:.4}°",
        manifold.max_angular_error().to_degrees()
    );
    println!("That is far coarser than the 0.5 arc-minute (0.0083°) of precision work:");
    println!("use the snap to name a layout direction, not to replace the measurement.");
}
