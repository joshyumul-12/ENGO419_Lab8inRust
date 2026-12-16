use crate::geometry::visible;
use crate::types::{Observation, ObservationKind, Station};
use geo::{Point, Polygon};
use nalgebra::{DMatrix, DVector, Vector2};
use std::f64::consts::PI;

const SIGMA_DISTANCE: f64 = 0.002;
const SIGMA_ANGLE: f64 = 2.0 * PI / 648_000.0;

pub struct Network_Analysis {
    pub observations: Vec<Observation>,
    pub design_matrix: DMatrix<f64>,
    pub weight_matrix: DMatrix<f64>,
    pub covariance: DMatrix<f64>,
    pub measurement_sets: usize,
}

// computes the design rows for the design matrix
// takes into account observation kind
fn design_row(
    stations: &[Station],
    occupied: usize,
    target: usize,
    is_azimuth: bool,
) -> Result<DVector<f64>, String> {
    let station_count = stations.len();

    if station_count < 2 || occupied >= station_count || target >= station_count {
        return Err(String::from("Invalid station index"));
    }

    let unknown_count: usize = 2 * (station_count - 2);

    let mut row: DVector<f64> = DVector::zeros(unknown_count);

    let delta: Vector2<f64> = stations[target].position - stations[occupied].position;

    let dist_squared: f64 = delta.norm_squared();

    if !dist_squared.is_finite() || dist_squared <= 0.0 {
        return Err(String::from("Invalid distance between stations"));
    }

    let derivative: Vector2<f64> = if is_azimuth {
        Vector2::new(delta.y / dist_squared, -delta.x / dist_squared)
    } else {
        delta / dist_squared.sqrt()
    };

    if occupied >= 2 {
        let column: usize = 2 * (occupied - 2);

        row[column] = -derivative.x;
        row[column + 1] = -derivative.y;
    }

    if target >= 2 {
        let column: usize = 2 * (target - 2);

        row[column] = derivative.x;
        row[column + 1] = derivative.y;
    }

    Ok(row)
}

pub fn build_observation(
    stations: &[Station],
    building: &Polygon<f64>,
) -> Result<Vec<Observation>, String> {
    let mut observations: Vec<Observation> = Vec::new();
    let station_count: usize = stations.len();

    // This is essentially a function that will be used in for loops later
    let is_visible = |i: usize, j: usize| -> bool {
        let a = Point::new(stations[i].position.x, stations[i].position.y);

        let b = Point::new(stations[j].position.x, stations[j].position.y);

        visible(a, b, building)
    };

    // Generates distance observations
    for i in 0..station_count {
        for j in (i + 1).max(2)..station_count {
            if !is_visible(i, j) {
                continue;
            }

            let row = design_row(stations, i, j, false)?;

            observations.push(Observation {
                kind: ObservationKind::Distance,
                design_row: row,
                sigma: SIGMA_DISTANCE,
            });
        }
    }

    // Generates angle observations
    for i in 0..station_count {
        for j in 0..station_count {
            if j == i {
                continue;
            }

            for k in (j + 1)..station_count {
                if k == i {
                    continue;
                }

                if !is_visible(i, j) || !is_visible(i, k) {
                    continue;
                }

                // ? try operator allows for the Result<T, E> from design_row() to propagate to build_observation()
                let azimuth_ij = design_row(stations, i, j, true)?;
                let azimuth_ik = design_row(stations, i, k, true)?;

                let row = azimuth_ik - azimuth_ij;

                observations.push(Observation {
                    kind: ObservationKind::Angle,
                    design_row: row,
                    sigma: SIGMA_ANGLE,
                });
            }
        }
    }

    Ok(observations)
}

pub fn analyze(
    stations: &[Station],
    building: &Polygon<f64>,
    measurement_sets: usize,
) -> Result<Network_Analysis, String> {
    if stations.len() < 4 {
        return Err(String::from("The network requires A, B, P1, and P2."));
    }

    if !stations[0].fixed || !stations[1].fixed {
        return Err(String::from("A and B must be fixed stations"));
    }

    if stations[2..].iter().any(|station| station.fixed) {
        return Err(String::from("Stations after A and B must be unknown."));
    }

    if measurement_sets == 0 {
        return Err(String::from("Measurement sets must be greater than zero."));
    }

    // Construct observation vector, initialize dof and unknowns
    let observations: Vec<Observation> = build_observation(stations, building)?;
    let observation_count: usize = observations.len();
    let unknown_count: usize = 2 * (stations.len() - 2);

    let mut design_matrix: DMatrix<f64> = DMatrix::zeros(observation_count, unknown_count);

    // construct design matrix
    for (i, observation) in observations.iter().enumerate() {
        for j in 0..unknown_count {
            design_matrix[(i, j)] = observation.design_row[j];
        }
    }

    let mut weight_matrix: DMatrix<f64> = DMatrix::zeros(observation_count, observation_count);

    let set_scale: f64 = (measurement_sets as f64).sqrt();

    for (i, observation) in observations.iter().enumerate() {
        let sigma: f64 = observation.sigma / set_scale;
        let weight: f64 = 1.0 / sigma.powi(2);

        if !sigma.is_finite() || sigma <= 0.0 {
            return Err(String::from("Invalid observation standard deviation"));
        }

        if !weight.is_finite() || weight <= 0.0 {
            return Err(String::from("Invalid observation weight"));
        }

        weight_matrix[(i, i)] = weight;
    }

    let normal_matrix: DMatrix<f64> = &design_matrix.transpose() * &weight_matrix * &design_matrix;

    let covariance: DMatrix<f64> = match normal_matrix.try_inverse() {
        Some(inverse) => inverse,
        None => {
            return Err(String::from("Normal matrix is singular"));
        }
    };

    Ok(Network_Analysis {
        observations,
        design_matrix,
        weight_matrix,
        covariance,
        measurement_sets,
    })
}
