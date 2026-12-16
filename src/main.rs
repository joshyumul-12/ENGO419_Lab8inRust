use statrs::distribution::{ChiSquared, ContinuousCDF, Normal};

mod geometry;
mod input;
mod network;
mod quality;
mod types;

use geo::{Point, Polygon};
use geometry::{TANK_CENTER, TANK_RADIUS, create_building};
use nalgebra::Vector2;
use types::Station;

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

    let tank = TANK_CENTER;
    let building = create_building();

    let a = Station {
        name: String::from("A"),
        position: Vector2::new(800.0, 600.0),
        fixed: true,
    };

    let b = Station {
        name: String::from("B"),
        position: Vector2::new(1200.0, 500.0),
        fixed: true,
    };

    let p1 = Station {
        name: String::from("P1"),
        position: Vector2::new(1220.0, 1100.0),
        fixed: false,
    };

    let p2 = Station {
        name: String::from("P2"),
        position: Vector2::new(820.0, 880.0),
        fixed: false,
    };

    let stations: Vec<Station> = vec![a, b, p1, p2];

    let analysis = match network::analyze(&stations, &building, 1) {
        Ok(result) => result,
        Err(error) => {
            eprintln!("Network analysis failed: {error}");
            return;
        }
    };

    println!("Number of observations: {}", analysis.observations.len());
    println!("Design matrix:\n{}", analysis.design_matrix);
    println!("Weight matrix:\n{}", analysis.weight_matrix);
    println!("Covariance matrix:\n{}", analysis.covariance);
    // Preliminary network analysis

    for i in 2..stations.len() {
        let covariance = quality::point_covariance(&analysis.covariance, i)
            .expect("Failed to extract point covariance");

        let ellipse = quality::confidence_ellipse(&covariance, chi95)
            .expect("Failed to compute confidence ellipse");

        println!("\nStation: {}", stations[i].name);
        println!("\nSemi-major: {:.3} mm", ellipse.semi_major * 1000.0);
        println!("\nSemi-minor: {:.3}", ellipse.semi_minor * 1000.0);
        println!("\nAzimuth: {:.3} degrees", ellipse.azimuth_deg);
    }

    let residual_covariance = quality::residual_covariance(&analysis);
    let redundancy = quality::redundancy_numbers(&analysis, &residual_covariance);

    println!("Redundancy numbers: {}", redundancy);
    println!("Total redundancy: {}", redundancy.sum());

    let mdb = quality::minimum_detectable_blunders(&analysis, &redundancy, delta_0)
        .expect("Failed to compute MDBs");

    println!("MDBs: {}", mdb);

    let p1_covariance = quality::point_covariance(&analysis.covariance, 2)
        .expect("Failed to extract P1 covariance");
    let p2_covariance =
        quality::point_covariance(&analysis.covariance, 3).expect("Failed to expect P2 covariance");

    println!("P1 covariance:\n{}", p1_covariance);
    println!("P2 covariance:\n{}", p2_covariance);
}
