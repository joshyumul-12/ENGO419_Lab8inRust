use nalgebra::Vector2;
use std::io::{self, Write};

pub fn read_coordinates() -> Option<Vector2<f64>> {
    loop {
        // Prompts user for coordinates
        print!("Enter coordinates (x y), or 'quit': ");

        io::stdout().flush().expect("Failed to flush stdout");

        // variable to hold user input
        let mut input: String = String::new();

        // .read_line() returns Result<usize, std::io::Error>
        // it stores the number of bytes read
        // .read_line(&mut input) mutably accesses input, and appends the terminal input to it
        let bytes_read: usize = match io::stdin().read_line(&mut input) {
            Ok(bytes) => bytes, // bytes == bytes_read which is of usize type
            Err(error) => {
                eprintln!("Input error: {}", error);
                return None;
            }
        };

        let input: &str = input.trim();

        // Exit condition
        if bytes_read == 0 || input == "quit" || input == "q" {
            return None;
        }

        // Split input by whitespace
        let values: Vec<&str> = input.split_whitespace().collect();

        if values.len() != 2 {
            println!("Please enter exactly two coordinates");
            continue;
        }

        // Convert strings into f64
        // let x: f64 = match values[0].parse::<f64>() {
        //     Ok(value) => value,
        //     Err(_) => {
        //         println!("Invalid X-coordinate");
        //         continue;
        //     }
        // };
        let x: f64 = match values[0].parse::<f64>() {
            Ok(value) if (750.0..=1700.0).contains(&value) => value,
            Ok(_) => {
                println!("X-coordinate is outside permitted range.");
                continue;
            }
            Err(_) => {
                println!("Invalid X-coordinate.");
                continue;
            }
        };

        // let y: f64 = match values[1].parse::<f64>() {
        //     Ok(value) => value,
        //     Err(_) => {
        //         println!("Invalid Y-coordinate");
        //         continue;
        //     }
        // };
        let y: f64 = match values[1].parse::<f64>() {
            Ok(value) if (300.0..=1200.0).contains(&value) => value,
            Ok(_) => {
                println!("X-coordinate is outside permitted range.");
                continue;
            }
            Err(_) => {
                println!("Invalid X-coordinate.");
                continue;
            }
        };

        if !x.is_finite() || !y.is_finite() {
            println!("Coordinates must be finite numbers");
            continue;
        };

        return Some(Vector2::new(x, y));
    }
}
