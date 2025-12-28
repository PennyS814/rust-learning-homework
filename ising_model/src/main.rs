use rand::Rng;
use rand::rngs::ThreadRng;
use std::f64;
use std::fs::File;
use std::io::Write;
use csv::Writer;
use serde::Serialize;

const L: usize = 32;                  
const J: f64 = 1.0;                   
const K_B: f64 = 1.0;                 
const T: f64 = 5.0;                 

const H_MIN: f64 = -5.0;
const H_MAX: f64 = 5.0;
const N_HPOINTS: usize = 41;          

const N_EQUIL_SWEEPS: usize = 500;
const N_MEAS_SWEEPS: usize = 2000;

#[derive(Serialize)]
struct Row {
    H: f64,
    M_mean: f64,
    M_std_err: f64,
}

fn index(x: isize, y: isize, l: usize) -> usize {
    let xi = ((x % l as isize) + l as isize) % l as isize;
    let yi = ((y % l as isize) + l as isize) % l as isize;
    (xi as usize) * l + (yi as usize)
}

fn neighbor_sum(lattice: &Vec<i8>, x: usize, y: usize, l: usize) -> i32 {
    let x_i = x as isize;
    let y_i = y as isize;
    let coords = [
        (x_i - 1, y_i),
        (x_i + 1, y_i),
        (x_i, y_i - 1),
        (x_i, y_i + 1),
    ];
    let mut s = 0;
    for &(nx, ny) in coords.iter() {
        s += lattice[index(nx, ny, l)] as i32;
    }
    s
}

fn metropolis_step(lattice: &mut Vec<i8>, l: usize, t: f64, h: f64, rng: &mut ThreadRng) {
    let n = l * l;
    for _ in 0..n {
        let x = rng.gen_range(0..l);
        let y = rng.gen_range(0..l);
        let idx = x * l + y;

        let s_i = lattice[idx] as f64;
        let nb_sum = neighbor_sum(lattice, x, y, l) as f64;

        // ΔE = 2*s_i*(J sum_nn + H)
        let delta_e = 2.0 * s_i * (J * nb_sum + h);

        if delta_e <= 0.0 {
            lattice[idx] = -lattice[idx];
        } else if rng.gen::<f64>() < (-delta_e / (K_B * t)).exp() {
            lattice[idx] = -lattice[idx];
        }
    }
}

fn magnetization(lattice: &Vec<i8>) -> f64 {
    let sum: i32 = lattice.iter().map(|&s| s as i32).sum();
    (sum as f64) / (lattice.len() as f64)
}

fn run_at_field(h: f64, rng: &mut ThreadRng) -> (f64, f64) {
    let n = L * L;
    let mut lattice = vec![1i8; n];

    for _ in 0..N_EQUIL_SWEEPS {
        metropolis_step(&mut lattice, L, T, h, rng);
    }

    let mut mags = Vec::with_capacity(N_MEAS_SWEEPS);

    for _ in 0..N_MEAS_SWEEPS {
        metropolis_step(&mut lattice, L, T, h, rng);
        mags.push(magnetization(&lattice));
    }

    let mean = mags.iter().sum::<f64>() / mags.len() as f64;
    let var = mags.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (mags.len() - 1) as f64;
    let stderr = (var / mags.len() as f64).sqrt();

    (mean, stderr)
}

fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n == 1 {
        return vec![(a + b) / 2.0];
    }
    let step = (b - a) / (n as f64 - 1.0);
    (0..n).map(|i| a + i as f64 * step).collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut rng = rand::thread_rng();

    let fields = linspace(H_MIN, H_MAX, N_HPOINTS);
    let mut wtr = Writer::from_path("ising_M_vs_H.csv")?;
    wtr.write_record(&["H", "M_mean", "M_std_err"])?;

    println!("run model：T = {}, scan H from {} to {}", T, H_MIN, H_MAX);

    for h in fields {
        let (m, err) = run_at_field(h, &mut rng);
        println!("H = {:+.3}, M = {:+.5} ± {:.5}", h, m, err);
        wtr.serialize(Row { H: h, M_mean: m, M_std_err: err })?;
    }

    wtr.flush()?;
    println!("result saved to ising_M_vs_H.csv");

    Ok(())
}
