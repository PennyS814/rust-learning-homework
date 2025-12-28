use serde::Deserialize;
use std::collections::HashMap;
use plotly::{Plot, Scatter};
use plotly::common::Mode;

#[derive(Debug, Deserialize, PartialEq, Clone)]
enum AirModel {
    Isothermal,
    Adiabatic,
}

#[derive(Debug, Deserialize, Clone)]
struct Cannon {
    x0: f64,
    y0: f64,
    theta: f64,
    v0: f64,
    T: f64,  
    resistance_type: AirModel,
    style: String,
}

fn read_config(config_path: &str) -> HashMap<String, Cannon> {
    let config = std::fs::read_to_string(config_path)
        .expect("reading json files fail");
    serde_json::from_str(&config)
        .expect("analysis fail")
}

#[derive(Debug)]
struct CannonState {
    x: f64,
    y: f64,
    t: f64,
    vx: f64,
    vy: f64,
    resistance_type: AirModel,
    base_b2m: f64,
    t_true: f64, 
}

const G: f64 = 9.8;
const B2M0: f64 = 4e-5;  
const DT: f64 = 0.5;
const Y0: f64 = 1e4;
const ALPHA: f64 = 2.5;
const A: f64 = 6.5 * 1e-3;
const T0: f64 = 300.0;

impl CannonState {
    fn new(cannon: &Cannon) -> Self {
        let theta_rad = cannon.theta.to_radians();
        let vx = cannon.v0 * theta_rad.cos();
        let vy = cannon.v0 * theta_rad.sin();
        
        // 
        let base_b2m = B2M0 * (cannon.T / T0).powf(ALPHA);
        let t_true = cannon.T;
        Self {
            x: cannon.x0,
            y: cannon.y0,
            t: 0.0,
            vx,
            vy,
            resistance_type: cannon.resistance_type.clone(),
            base_b2m,  
            t_true,
        }
    }
    
    fn next(&self) -> Result<Self, Self> {
        let v = (self.vx.powi(2) + self.vy.powi(2)).sqrt();
        
        // 
        let adjusted_b2m = match self.resistance_type {
            AirModel::Isothermal => {
                // Isothermal
                self.base_b2m * (-self.y / Y0).exp()
            }
            AirModel::Adiabatic => {
                // Adiabatic
                self.base_b2m * (1.0 - A * self.y / self.t_true).powf(ALPHA)
            }
        };
        
        let next_x = self.x + self.vx * DT;
        let next_vx = self.vx - adjusted_b2m * v * self.vx * DT;
        let next_y = self.y + self.vy * DT;
        let next_vy = self.vy - G * DT - adjusted_b2m * v * self.vy * DT;
        let next_t = self.t + DT;

        let mut result = Self {
            x: next_x,
            y: next_y,
            t: next_t,
            vx: next_vx,
            vy: next_vy,
            resistance_type: self.resistance_type.clone(),
            base_b2m: self.base_b2m,  
            t_true: self.t_true,
        };

        if next_y < 0.0 {
            let r = -self.y / next_y;
            result.x = (self.x + r * next_x) / (r + 1.0);
            result.y = 0.0;
            return Err(result);
        }
        Ok(result)
    }
}

#[derive(Debug)]
struct CannonTrace {
    path: Vec<CannonState>,
}

impl CannonTrace {
    fn new(initial_state: CannonState) -> Self {
        Self {
            path: vec![initial_state],
        }
    }
    
    fn calculate_trace(mut self) -> Self {
        loop {
            match self.path.last().unwrap().next() {
                Ok(next_state) => {
                    self.path.push(next_state);
                }
                Err(final_state) => {
                    self.path.push(final_state);
                    break;
                }
            }
        }
        self
    }
}

fn plot_traces(cannon_traces: &HashMap<String, CannonTrace>) {
    let mut plot = Plot::new();
    
    // scatter figs
    for (name, trace) in cannon_traces {
        let x_coords: Vec<f64> = trace.path.iter().map(|state| state.x).collect();
        let y_coords: Vec<f64> = trace.path.iter().map(|state| state.y).collect();
        
        // 
        let scatter = Scatter::new(x_coords, y_coords)
            .name(name.clone())
            .mode(Mode::Lines);
        
        // 
        plot.add_trace(scatter);
    }
    
    // 
    plot.set_layout(plotly::Layout::new()
        .title(plotly::common::Title::new("cannon traces"))
        .x_axis(plotly::layout::Axis::new().title(plotly::common::Title::new("distance (m)")))
        .y_axis(plotly::layout::Axis::new().title(plotly::common::Title::new("Height (m)"))));
    
    // Save as HTML 
    plot.write_html("cannon_traces.html");
    println!("Saved to cannon_traces.html");
    
    // try to open in browser
    #[cfg(target_os = "macos")]
    { std::process::Command::new("open").arg("cannon_traces.html").spawn().ok(); }
    #[cfg(target_os = "windows")]
    { std::process::Command::new("cmd").args(["/C", "start", "cannon_traces.html"]).spawn().ok(); }
    #[cfg(target_os = "linux")]
    { std::process::Command::new("xdg-open").arg("cannon_traces.html").spawn().ok(); }
}

fn main() {
    let config = read_config("cannon_config_new.json");
    println!("{:?}", config);

    let mut cannon_traces: HashMap<String, CannonTrace> = HashMap::new();

    for (name, cannon) in config.iter() {
        println!("Name:{}", name);
        println!("temperature T: {}", cannon.T);
        
        let state = CannonState::new(cannon);
        println!("initial state: {:?}", state);
        println!("basic B2M: {}", state.base_b2m);

        let trace = CannonTrace::new(state).calculate_trace();

        cannon_traces.insert(name.clone(), trace);

        println!("total distance: {}", cannon_traces[name].path.len());
        println!("================================");
    }
    
    // draw
    plot_traces(&cannon_traces);
}