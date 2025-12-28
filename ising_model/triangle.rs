use rand::prelude::*;
use std::fs::File;
use std::io::Write;

const L: usize = 40;               
const STEPS: usize = 50_000;       // Monte Carlo steps
const EQUIL: usize = 10_000;       
const J: f64 = 1.0;

fn pbc(x: isize, l: usize) -> usize {
    ((x % l as isize) + l as isize) as usize % l
}

fn neighbor_sum(spins: &Vec<Vec<i32>>, i: usize, j: usize) -> i32 {
    let l = L as isize;
    let i = i as isize;
    let j = j as isize;

    let neighbors = [
        (i + 1, j),
        (i - 1, j),
        (i, j + 1),
        (i, j - 1),
        (i + 1, j + 1),
        (i - 1, j - 1),
    ];

    let mut sum = 0;
    for &(x, y) in &neighbors {
        sum += spins[pbc(x, L)][pbc(y, L)];
    }
    sum
}
// -----------------------------------------------------------

fn main() {
    let mut rng = rand::thread_rng();

    // 
    let mut file = File::create("ising_magnetization.csv").unwrap();
    writeln!(file, "T,M_mean,M_std_err").unwrap();

    for t in (150..550).step_by(25).map(|x| x as f64 / 100.0) {
        let beta = 1.0 / t;
        let mut spins = vec![vec![1_i32; L]; L];

        // Monte Carlo
        let mut mags = Vec::new();

        for step in 0..STEPS {
            for _ in 0..(L * L) {
                let i = rng.gen_range(0..L);
                let j = rng.gen_range(0..L);

                let s = spins[i][j];
                let sum_n = neighbor_sum(&spins, i, j);
                let dE = 2.0 * J * s as f64 * sum_n as f64;

                if dE <= 0.0 {
                    spins[i][j] = -s;
                } else {
                    let r: f64 = rng.gen();
                    if r < (-dE * beta).exp() {
                        spins[i][j] = -s;
                    }
                }
            }

            if step > EQUIL {
                let mut m = 0_i32;
                for i in 0..L {
                    for j in 0..L {
                        m += spins[i][j];
                    }
                }
                mags.push((m as f64 / (L * L) as f64).abs());
            }
        }

        let mean: f64 = mags.iter().sum::<f64>() / mags.len() as f64;
        let var: f64 = mags.iter().map(|m| (m - mean).powi(2)).sum::<f64>() / mags.len() as f64;
        let err = (var / mags.len() as f64).sqrt();

        writeln!(file, "{:.4},{:.6},{:.6}", t, mean, err).unwrap();
        println!("T={:.3}  M={:.5}", t, mean);
    }
}
