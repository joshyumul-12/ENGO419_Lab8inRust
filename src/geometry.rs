use geo::{Point, Polygon, polygon};

pub const TANK_RADIUS: f64 = 120.0;

pub fn tank_center() -> Point<f64> {
    Point::new(1050.0, 750.0)
}

pub fn create_building() -> Polygon<f64> {
    polygon![
        (x: 1300.0, y: 980.0),
        (x: 1300.0, y: 740.0),
        (x: 1630.0, y: 740.0),
        (x: 1630.0, y: 820.0),
        (x: 1500.0, y: 820.0),
        (x: 1500.0, y: 980.0),
        (x: 1300.0, y: 980.0),
    ]
}

// TODO: implement visible() function from lab
