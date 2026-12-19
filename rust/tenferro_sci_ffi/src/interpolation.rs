use rustcall_julia_macros::julia;
use tsci_interpolate::{Aaa, AaaConfig};

#[julia]
pub struct AaaFit {
    fit: Aaa<f64>,
}

#[julia]
impl AaaFit {
    #[julia]
    pub fn fit_samples(
        x: &[f64],
        y: &[f64],
        rtol: f64,
        max_terms: usize,
        clean_up: bool,
        clean_up_tol: f64,
    ) -> Result<Self, String> {
        let config = AaaConfig {
            rtol: Some(rtol),
            max_terms,
            clean_up,
            clean_up_tol,
        };
        Aaa::fit_best_effort(x, y, &config)
            .map(|fit| Self { fit })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn eval_one(&self, x: f64) -> f64 {
        self.fit.eval_one(x)
    }

    #[julia]
    pub fn evaluate(&self, x: &[f64], result: &mut [f64]) {
        result.copy_from_slice(&self.fit.eval(x));
    }

    #[julia]
    pub fn converged(&self) -> bool {
        self.fit.report().converged
    }

    #[julia]
    pub fn max_error(&self) -> f64 {
        self.fit.report().max_error
    }
}
