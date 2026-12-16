use nalgebra::{DVector, Vector2};

pub struct Station {
    pub name: String,
    pub position: Vector2<f64>,
    pub fixed: bool,
}

#[derive(Debug)]
pub enum ObservationKind {
    Distance,
    Angle,
}

#[derive(Debug)]
pub struct Observation {
    pub kind: ObservationKind,
    pub design_row: DVector<f64>,
    pub sigma: f64,
}

