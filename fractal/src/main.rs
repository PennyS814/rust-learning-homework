use image::{ImageBuffer, Rgb};
use num_complex::Complex;
use std::time::Instant;

fn main() {
    
    // fig size
    let width = 3840;  
    let height = 2160; 
    
    // region
    let center_x = -0.743643887037151;
    let center_y = 0.131825904205330;
    let zoom = 20000000.0;  
    
    // boundary
    let aspect_ratio = width as f64 / height as f64;
    let scale = 2.0 / zoom;
    let min_x = center_x - scale * aspect_ratio;
    let max_x = center_x + scale * aspect_ratio;
    let min_y = center_y - scale;
    let max_y = center_y + scale;
    
    // steps
    let max_iterations = 2000;
    
    // buffer
    let mut img = ImageBuffer::new(width, height);
    
    let start_time = Instant::now();
    
    
    for (x, y, pixel) in img.enumerate_pixels_mut() {
        
        let cx = min_x + (x as f64 / width as f64) * (max_x - min_x);
        let cy = min_y + (y as f64 / height as f64) * (max_y - min_y);
        
        let c = Complex::new(cx, cy);
        let mut z = Complex::new(0.0, 0.0);
        
        
        let mut iteration = 0;
        while iteration < max_iterations && z.norm_sqr() <= 4.0 {
            z = z * z + c;
            iteration += 1;
        }
        
        
        let color = if iteration == max_iterations {
            
            Rgb([0, 0, 0])
        } else {
            
            let smoothed_iter = iteration as f64 + 1.0 - z.norm_sqr().ln().ln() / 2.0_f64.ln();
            let t = smoothed_iter / max_iterations as f64;
            
            let r = (9.0 * (1.0 - t) * t * t * t * 255.0) as u8;
            let g = (15.0 * (1.0 - t) * (1.0 - t) * t * t * 255.0) as u8;
            let b = (8.5 * (1.0 - t) * (1.0 - t) * (1.0 - t) * t * 255.0) as u8;
            
            Rgb([r, g, b])
        };
        
        *pixel = color;
    }
    
    let _elapsed = start_time.elapsed();
    
    // 保存图像
    let filename = "mandelbrot_deep_zoom.png";
    img.save(filename).expect("save failed");
    
}