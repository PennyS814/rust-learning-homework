use std::f64::consts::PI;
use std::fs::File;
use std::io::{BufWriter, Write};

/// Fourth-order Runge–Kutta method for solving the driven damped pendulum chaotic system
fn main() -> std::io::Result<()> {
    // ---------- System Parameters ----------
    let q = 0.5;               // Damping coefficient  0.5
    let omega_d = 2.0 / 3.0;   // Driving force angular frequency 2.0
    let f_d = 1.2;             // Driving force amplitude

    // ---------- Time Settings ----------
    let dt = 0.04;             // Time step (s)
    let total_time = 3000.0;   // Total simulation time (s)
    let steps = (total_time / dt) as usize;

    // ---------- State Variables ----------
    let mut theta = 0.2;       // Initial angle (rad) 0.2
    let mut omega = 0.0;       // Initial angular velocity (rad/s)
    let mut t = 0.0;

    // ---------- Sampling Settings ----------
    let drive_period = 2.0 * PI / omega_d; // Driving force period
    let samples_per_period: usize = 20;    // Samples per period (integer)
    // <-- Critical fix: convert samples_per_period to f64 before division -->
    let sample_interval = drive_period / (samples_per_period as f64);
    let mut next_sample = sample_interval;

    // ---------- Output File (using BufWriter) ----------
    let file = File::create("chaotic_attractor_theta_gt2.csv")?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "theta,omega")?;

    // ---------- Main Loop ----------
    for _ in 0..steps {
        // ---- Fourth-order Runge–Kutta Integration ----
        let (k1_theta, k1_omega) = derivatives(theta, omega, t, q, f_d, omega_d);
        let (k2_theta, k2_omega) = derivatives(
            theta + 0.5 * dt * k1_theta,
            omega + 0.5 * dt * k1_omega,
            t + 0.5 * dt,
            q,
            f_d,
            omega_d,
        );
        let (k3_theta, k3_omega) = derivatives(
            theta + 0.5 * dt * k2_theta,
            omega + 0.5 * dt * k2_omega,
            t + 0.5 * dt,
            q,
            f_d,
            omega_d,
        );
        let (k4_theta, k4_omega) = derivatives(
            theta + dt * k3_theta,
            omega + dt * k3_omega,
            t + dt,
            q,
            f_d,
            omega_d,
        );

        theta += dt / 6.0 * (k1_theta + 2.0 * k2_theta + 2.0 * k3_theta + k4_theta);
        omega += dt / 6.0 * (k1_omega + 2.0 * k2_omega + 2.0 * k3_omega + k4_omega);
        t += dt;

        // ---- Restrict θ to [-π, π] ----
        if theta > PI {
            theta -= 2.0 * PI;
        } else if theta < -PI {
            theta += 2.0 * PI;
        }

        // ---- Sample multiple times per period ----
        //if t >= next_sample {
            // Avoid accumulation error: skip multiple intervals (if dt is large)
            // Use while to ensure next_sample advances beyond current t
            //while t >= next_sample {
                //next_sample += sample_interval;
            //}

            // Output only data where θ > 2 rad
        //if theta > 2.0 {
            writeln!(writer, "{:.6},{:.6}", theta, omega)?;
        //}
        //}
    }

    // Ensure buffer is flushed to disk
    writer.flush()?;

    println!("✅ Computation completed: Data saved to chaotic_attractor_theta_gt2.csv");
    println!("👉 Use Python or Gnuplot to plot scatter plot of θ vs ω");
    Ok(())
}

/// System differential equations
fn derivatives(theta: f64, omega: f64, t: f64, q: f64, f_d: f64, omega_d: f64) -> (f64, f64) {
    let dtheta_dt = omega;
    let domega_dt = -q * omega - theta.sin() + f_d * (omega_d * t).sin();
    (dtheta_dt, domega_dt)
}