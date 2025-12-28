// wave_sim.rs
// Compile: rustc wave_sim.rs -O
// Run: ./wave_sim

use std::fs::File;
use std::io::{BufWriter, Write};

fn main() -> std::io::Result<()> {
    // physical & discretization parameters
    let l: f64 = 1.0;             // string length (m)
    let dx: f64 = 0.01;           // spatial step (m)
    let m_points: usize = (l / dx).round() as usize; // number of intervals
    let m_points = if m_points == 0 { 1 } else { m_points };
    let m_nodes: usize = m_points + 1; // nodes i = 0..M
    let c: f64 = 300.0;           // wave speed (m/s)

    // r values to try (choose <= 1 for stability; r = c*dt/dx)
    let r_values = vec![1.1_f64, 1.15_f64, 1.3_f64];

    // simulation time settings (number of time steps)
    let n_steps: usize = 600; // adjust for longer/shorter runs

    // initial displacement: Gaussian centered at L/2
    let x: Vec<f64> = (0..m_nodes).map(|i| i as f64 * dx).collect();
    let x0 = l / 2.0;
    let sigma = 0.06; // width of bump
    let amplitude = 2.0;

    for &r in &r_values {
        // compute dt from r
        let dt = r * dx / c;
        println!("Simulating r = {:.3}, dt = {:.6e}, nodes = {}, steps = {}", r, dt, m_nodes, n_steps);

        // initial arrays
        let mut y_prev = vec![0.0_f64; m_nodes]; // y^{n-1} (at t - dt)
        let mut y_curr = vec![0.0_f64; m_nodes]; // y^{n}   (at t)
        let mut y_next = vec![0.0_f64; m_nodes]; // y^{n+1}

        // set initial displacement y_curr (t=0)
        for i in 0..m_nodes {
            let xi = x[i];
            y_curr[i] = amplitude * (-((xi - x0).powi(2) / (2.0 * sigma * sigma))).exp();
        }

        let mut y1 = y_curr.clone();
        for i in 1..(m_nodes - 1) {
            let laplace = y_curr[i + 1] - 2.0 * y_curr[i] + y_curr[i - 1];
            y1[i] = y_curr[i] + 0.5 * r * r * laplace;
        }
        // boundaries fixed
        y1[0] = 0.0;
        y1[m_nodes - 1] = 0.0;

        for i in 0..m_nodes {
            y_prev[i] = 2.0 * y_curr[i] - y1[i];
        }

        // open CSV file
        let fname = format!("wave_r_{:.2}.csv", r);
        let f = File::create(&fname)?;
        let mut writer = BufWriter::new(f);

        // write header comment with metadata
        writeln!(writer, "# r = {:.6}, c = {:.6}, dx = {:.6}, dt = {:.12}, nodes = {}, steps = {}", r, c, dx, dt, m_nodes, n_steps)?;
        // write x positions line (so Python can read)
        let x_line: Vec<String> = x.iter().map(|v| format!("{:.8}", v)).collect();
        writeln!(writer, "x,{}", x_line.join(","))?;

        // write initial time row (t=0)
        {
            let row: Vec<String> = y_curr.iter().map(|v| format!("{:.8}", v)).collect();
            writeln!(writer, "t0,{}", row.join(","))?;
        }

        // write second row (t=dt) using y1
        {
            let row: Vec<String> = y1.iter().map(|v| format!("{:.8}", v)).collect();
            writeln!(writer, "t1,{}", row.join(","))?;
        }

        y_prev.copy_from_slice(&y_curr);
        y_curr.copy_from_slice(&y1);

        for step in 2..n_steps {
            // compute y_next for interior points
            for i in 1..(m_nodes - 1) {
                let laplace = y_curr[i + 1] + y_curr[i - 1];
                y_next[i] = 2.0 * (1.0 - r * r) * y_curr[i] - y_prev[i] + r * r * laplace;
            }
            // boundaries fixed
            y_next[0] = 0.0;
            y_next[m_nodes - 1] = 0.0;

            // write row
            let row: Vec<String> = y_next.iter().map(|v| format!("{:.8}", v)).collect();
            writeln!(writer, "t{},{}", step, row.join(","))?;

            // rotate arrays: y_prev <= y_curr, y_curr <= y_next
            std::mem::swap(&mut y_prev, &mut y_curr);
            std::mem::swap(&mut y_curr, &mut y_next);
        }

        writer.flush()?;
        println!("Saved {}", fname);
    }

    Ok(())
}
