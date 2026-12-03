use statrs::distribution::{ChiSquared, ContinuousCDF, Normal};
mod geometry;

fn main() {
    // Creating 2 distributions to extract stat values from
    let chi: ChiSquared = ChiSquared::new(2.0).unwrap();
    let normal: Normal = Normal::new(0.0, 1.0).unwrap();

    // 95% confidence ellipse scaling factor
    let chi95: f64 = chi.inverse_cdf(0.95).sqrt();

    // MDB scaling factor components
    let z_alpha: f64 = normal.inverse_cdf(0.975);
    let z_beta: f64 = normal.inverse_cdf(0.80);

    // MDB scaling factor
    let delta_0: f64 = z_alpha + z_beta;

    println!("Chi95: {:.8}", chi95);
    println!("Delta0: {:.8}", delta_0);
}
