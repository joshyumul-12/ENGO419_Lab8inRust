use geo::{Point, Polygon, Coord, polygon, Line, Relate, Euclidean, Distance};

pub const TANK_RADIUS: f64 = 120.0;
pub const TANK_CENTER: Point<f64> = Point(Coord{x:1050.0, y: 750.0});

// pub fn tank_center() -> Point<f64> {
//     Point::new(1050.0, 750.0)
// }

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


pub fn visible(a: Point<f64>, b: Point<f64>, building: &Polygon<f64>) -> bool {
    // creates a finite line segment from start: a and end: b
    let sightline: Line = Line::new(a, b);

    // computes min distance of sightline from TANK_CENTER 
    let tank_distance = Euclidean.distance(&TANK_CENTER, &sightline);

    // checks if sightline crosses building polygon
    let crosses_building = sightline.relate(building).is_crosses();

    // no ; means this function returns whatever this last line is
    tank_distance >= TANK_RADIUS && !crosses_building

}
