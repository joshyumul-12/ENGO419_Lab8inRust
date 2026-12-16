use statrs::distribution::{ChiSquared, ContinuousCDF, Normal};

mod geometry;
mod input;
mod types;
mod network;

use geo::{Point, Polygon};
use geometry::{TANK_RADIUS, create_building, TANK_CENTER};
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

    let observations = match network::build_observation(&stations, &building){
        Ok(observation) => observation,
        Err(error) => {
            eprintln!("Failed to build observations: {error}");
            return;
        }
    };

    println!("Number of observations: {}", observations.len());

    // Preliminary network has been created




}
