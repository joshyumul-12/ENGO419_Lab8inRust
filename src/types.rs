use nalgebra::Vector2;

pub struct Station {
    pub name: String,
    pub position: Vector2<f64>,
    pub fixed: bool,
}
