// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use triple_snap::Manifold;
    let manifold = Manifold::new(200);
    let result = manifold.snap(&[0.6012, 0.7991]).unwrap();
    assert_eq!(result.ratio_a().to_string(), "3/5");
    assert_eq!(result.ratio_b().to_string(), "4/5");
}
