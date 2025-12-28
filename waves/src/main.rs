use std::fs::File;
use std::io::{Write, BufWriter};

fn main() {
    // ----------------------------------------
    // Parameters
    // ----------------------------------------
    let c = 300.0;           // wave speed (m/s)
    let length = 1.0;        // length of string (m)
    let dx = 0.01;           // spatial step
    let m_nodes = (length / dx) as usize + 1;

    let r = 1.0;             // r = c*dt/dx  (must satisfy r ≤ 1)
    let dt = r * dx / c;     // time step

    let steps = 1500;        // total time steps to simulate

    // ----------------------------------------
    // allocate arrays
    // ----------------------------------------
    let mut y_prev = vec![0.0; m_nodes];
    let mut y_curr = vec![0.0; m_nodes];
    let mut y_next = vec![0.0; m_nodes];

    // spatial grid
    let mut x = vec![0.0; m_nodes];
    for i in 0..m_nodes {
        x[i] = i as f64 * dx;
    }

    let amplitude = 1.0;
    let x0 = 0.3;       // center of Gaussian
    let sigma = 0.03;   // width

    let f = |x: f64| -> f64 {
        amplitude * ( -((x - x0).powi(2)) / (2.0 * sigma * sigma) ).exp()
    };

    // y(x,0)
    for i in 0..m_nodes {
        y_curr[i] = f(x[i]);
    }

    // y(x,dt) = f(x - c*dt)
    let mut y1 = vec![0.0; m_nodes];
    for i in 0..m_nodes {
        y1[i] = f(x[i] - c * dt);
    }

    // boundary conditions
    y_curr[0] = 0.0;  y_curr[m_nodes-1] = 0.0;
    y1[0] = 0.0;      y1[m_nodes-1] = 0.0;

    // y(x,-dt) = 2*y1 - y_curr
    for i in 0..m_nodes {
        y_prev[i] = 2.0 * y1[i] - y_curr[i];
    }
    y_prev[0] = 0.0; y_prev[m_nodes-1] = 0.0;

    // ----------------------------------------
    // open CSV file
    // ----------------------------------------
    let file = File::create("string_sim.csv").unwrap();
    let mut writer = BufWriter::new(file);

    writeln!(writer, "time,x,y").unwrap();

    // save initial state
    for i in 0..m_nodes {
        writeln!(writer, "{:.6},{:.6},{:.6}", 0.0, x[i], y_curr[i]).unwrap();
    }

    // ----------------------------------------
    // Time stepping loop
    // ----------------------------------------
    for n in 1..steps {
        // interior update
        for i in 1..m_nodes-1 {
            y_next[i] = 2.0*(1.0 - r*r)*y_curr[i]
                - y_prev[i]
                + r*r*(y_curr[i+1] + y_curr[i-1]);
        }

        // fixed boundaries
        y_next[0] = 0.0;
        y_next[m_nodes-1] = 0.0;

        // write to CSV
        let t = n as f64 * dt;
        for i in 0..m_nodes {
            writeln!(writer, "{:.6},{:.6},{:.6}", t, x[i], y_next[i]).unwrap();
        }

        // rotate buffers
        y_prev.clone_from(&y_curr);
        y_curr.clone_from(&y_next);
    }

    println!("Simulation finished. Output saved to string_sim.csv");
}
