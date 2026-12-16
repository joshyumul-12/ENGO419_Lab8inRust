use crate::network::Network_Analysis;
use nalgebra::{DMatrix, DVector, Matrix2};

#[derive(Debug)]
pub struct Confidence_Ellipse {
    pub semi_major: f64,
    pub semi_minor: f64,
    pub azimuth_deg: f64,
}

pub fn point_covariance(
    covariance: &DMatrix<f64>,
    station_index: usize,
) -> Result<Matrix2<f64>, String> {
    if station_index < 2 {
        return Err(String::from("Fixed stations have no estimated covariance"));
    }

    let index: usize = 2 * (station_index - 2);

    if index + 1 >= covariance.nrows() || index + 1 >= covariance.ncols() {
        return Err(String::from("Invalid station index."));
    }

    let point_covariance: Matrix2<f64> = Matrix2::new(
        covariance[(index, index)],
        covariance[(index, index + 1)],
        covariance[(index + 1, index)],
        covariance[(index + 1, index + 1)],
    );

    Ok(point_covariance)
}

pub fn confidence_ellipse(
    covariance: &Matrix2<f64>,
    chi95: f64,
) -> Result<Confidence_Ellipse, String> {
    let eigen = covariance.symmetric_eigen();
    let major_index: usize = if eigen.eigenvalues[0] >= eigen.eigenvalues[1] {
        0
    } else {
        1
    };

    let minor_index: usize = 1 - major_index;

    let lambda_major: f64 = eigen.eigenvalues[major_index];
    let lambda_minor: f64 = eigen.eigenvalues[minor_index];

    if lambda_minor <= 0.0 || !lambda_major.is_finite() || !lambda_minor.is_finite() {
        return Err(String::from("Invalid covariance eigenvalues."));
    }

    let semi_major: f64 = chi95 * lambda_major.sqrt();
    let semi_minor: f64 = chi95 * lambda_minor.sqrt();
    let direction = eigen.eigenvectors.column(major_index);

    let azimuth_deg: f64 = direction[0]
        .atan2(direction[1])
        .to_degrees()
        .rem_euclid(180.0);

    Ok(Confidence_Ellipse {
        semi_major,
        semi_minor,
        azimuth_deg,
    })
}

pub fn residual_covariance(analysis: &Network_Analysis) -> DMatrix<f64> {
    let n: usize = analysis.observations.len();
    let mut observation_covariance: DMatrix<f64> = DMatrix::zeros(n, n);

    for i in 0..n {
        observation_covariance[(i, i)] = 1.0 / analysis.weight_matrix[(i, i)];
    }

    let adjusted_covariance: DMatrix<f64> =
        &analysis.design_matrix * &analysis.covariance * analysis.design_matrix.transpose();

    observation_covariance - adjusted_covariance
}

pub fn redundancy_numbers(
    analysis: &Network_Analysis,
    residual_covariance: &DMatrix<f64>,
) -> DVector<f64> {
    let redundancy_matrix: DMatrix<f64> = residual_covariance * &analysis.weight_matrix;

    redundancy_matrix.diagonal()
}

pub fn minimum_detectable_blunders(
    analysis: &Network_Analysis,
    redundancy: &DVector<f64>,
    delta_0: f64,
) -> Result<DVector<f64>, String> {
    let n: usize = analysis.observations.len();
    let mut mdb: DVector<f64> = DVector::zeros(n);

    for i in 0..n {
        let r: f64 = redundancy[i];
        let weight: f64 = analysis.weight_matrix[(i, i)];

        if !r.is_finite() || r <= 1e-12 {
            return Err(String::from("Observation has insufficient redundancy."));
        }

        mdb[i] = delta_0 / (weight * r).sqrt();
    }

    Ok(mdb)
}

pub fn external_reliability(analysis: &Network_Analysis, mdb: &DVector<f64>) -> DMatrix<f64> {
    let mdb_matrix: DMatrix<f64> = DMatrix::from_diagonal(mdb);
    let external: DMatrix<f64> = &analysis.covariance
        * analysis.design_matrix.transpose()
        * &analysis.weight_matrix
        * mdb_matrix;

    external
}

pub fn max_external_displacement(
    external: &DMatrix<f64>,
    stations_index: usize,
) -> Result<f64, String> {
    if station_index < 2 {
        return Err(String::from("Station is fixed."));
    }

    let index: usize = 2 * (station_index - 2);

    if index + 1 >= external.nrows() {
        return Err(String::from("Invalid station index."));
    }

    let mut maximum: f64 = 0.0;

    for j in 0..external.ncols() {
        let dx: f64 = external[(index, j)];
        let dy: f64 = external[(index + 1, j)];

        let displacement: f64 = dx.hypot(dy);
        maximum = maximum.max(displacement);
    }

    Ok(maximum)
}
