use rand::Rng;
use rand::rngs::ThreadRng;
use std::f64;
use std::fs::File;
use std::io::Write;
use csv::Writer;
use serde::Serialize;

/// parameter
const L: usize = 32;                  
const J: f64 = 1.0;                   
const H: f64 = 0.0;                   
const K_B: f64 = 1.0;                 
const T_MIN: f64 = 1.0;
const T_MAX: f64 = 3.5;
const N_TEMPS: usize = 25;            
const N_EQUIL_SWEEPS: usize = 500;    
const N_MEAS_SWEEPS: usize = 2000;    
const RNG_SEED: Option<u64> = None;   

#[derive(Serialize)]
struct Row {
    T: f64,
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
    let mut s: i32 = 0;
    let coords = [
        (x_i - 1, y_i),
        (x_i + 1, y_i),
        (x_i, y_i - 1),
        (x_i, y_i + 1),
    ];
    for &(nx, ny) in coords.iter() {
        let idx = index(nx, ny, l);
        s += lattice[idx] as i32;
    }
    s
}

fn metropolis_step(lattice: &mut Vec<i8>, l: usize, t: f64, rng: &mut ThreadRng) {
    let n = (l * l) as usize;
    
    for _ in 0..n {
        let x = rng.gen_range(0..l);
        let y = rng.gen_range(0..l);
        let idx = x * l + y;
        let s_i = lattice[idx] as i32;
        let nb_sum = neighbor_sum(lattice, x, y, l) as f64;
        // ΔE = 2 * s_i * (J * sum_neighbors + H)
        let delta_e = 2.0 * (s_i as f64) * (J * nb_sum + H);
        if delta_e <= 0.0 {
            
            lattice[idx] = -lattice[idx];
        } else {
            let prob = (-delta_e / (K_B * t)).exp();
            let r: f64 = rng.gen();
            if r < prob {
                lattice[idx] = -lattice[idx];
            }
        }
    }
}

fn magnetization_per_spin(lattice: &Vec<i8>) -> f64 {
    let sum: i32 = lattice.iter().map(|&s| s as i32).sum();
    let n = lattice.len() as f64;
    (sum as f64) / n
}

fn run_at_temperature(t: f64, rng: &mut ThreadRng) -> (f64, f64) {
    
    let n = L * L;
    let mut lattice: Vec<i8> = vec![1; n];

    for _ in 0..N_EQUIL_SWEEPS {
        metropolis_step(&mut lattice, L, t, rng);
    }

    
    let mut mags: Vec<f64> = Vec::with_capacity(N_MEAS_SWEEPS);
    for _ in 0..N_MEAS_SWEEPS {
        metropolis_step(&mut lattice, L, t, rng);
        let m = magnetization_per_spin(&lattice);
        
        mags.push(m.abs());
    }

    let mean = mags.iter().copied().sum::<f64>() / (mags.len() as f64);
    let var = mags.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / ((mags.len() - 1) as f64);
    let std_err = (var / (mags.len() as f64)).sqrt();

    (mean, std_err)
}

fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n == 1 {
        return vec![(a + b) / 2.0];
    }
    let mut v = Vec::with_capacity(n);
    let step = (b - a) / ((n - 1) as f64);
    for i in 0..n {
        v.push(a + (i as f64) * step);
    }
    v
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut rng: ThreadRng = match RNG_SEED {
        Some(seed) => {
            rand::thread_rng()
        },
        None => rand::thread_rng(),
    };

    let temps = linspace(T_MIN, T_MAX, N_TEMPS);
    let mut wtr = Writer::from_path("ising_magnetization.csv")?;
    wtr.write_record(&["T", "M_mean", "M_std_err"])?;

    println!("L = {}, J = {}, H = {}", L, J, H);
    println!("Temps {} -> {}, {} points", T_MIN, T_MAX, N_TEMPS);

    for &t in temps.iter() {
        print!("T = {:>6.3} ... ", t);
        std::io::stdout().flush().ok();
        let (m_mean, m_err) = run_at_temperature(t, &mut rng);
        println!("M = {:+.5} ± {:.5}", m_mean, m_err);
        let row = Row { T: t, M_mean: m_mean, M_std_err: m_err };
        wtr.serialize(row)?;
    }

    wtr.flush()?;

    Ok(())
}
