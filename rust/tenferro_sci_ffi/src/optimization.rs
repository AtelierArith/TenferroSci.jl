use rustcall_julia_macros::julia;
use tsci_optimize::{bfgs, lbfgs};

enum State {
    Bfgs(bfgs::BfgsConfig, Box<bfgs::BfgsState<Vec<f64>>>),
    Lbfgs(lbfgs::LbfgsConfig, Box<lbfgs::LbfgsState<Vec<f64>>>),
}

#[julia]
pub struct Minimizer {
    state: State,
    gradient: Vec<f64>,
}

#[julia]
impl Minimizer {
    #[julia]
    pub fn new(x: &[f64], limited_memory: bool) -> Self {
        let state = if limited_memory {
            let config = lbfgs::LbfgsConfig::scipy_default();
            State::Lbfgs(
                config,
                Box::new(lbfgs::LbfgsState::new(&config, &mut (), x.to_vec())),
            )
        } else {
            let config = bfgs::BfgsConfig::scipy_default(x.len());
            State::Bfgs(
                config,
                Box::new(bfgs::BfgsState::new(&config, &mut (), x.to_vec())),
            )
        };
        Self {
            state,
            gradient: vec![0.0; x.len()],
        }
    }

    // Returns an empty status while another objective evaluation is needed.
    #[julia]
    pub fn next_point(&self, point: &mut [f64]) -> String {
        let x = match &self.state {
            State::Bfgs(_, state) => match state.ask() {
                bfgs::Step::Evaluate { x } => x,
                bfgs::Step::Converged(reason) => return format!("{reason:?}"),
            },
            State::Lbfgs(_, state) => match state.ask() {
                lbfgs::Step::Evaluate { x } => x,
                lbfgs::Step::Converged(reason) => return format!("{reason:?}"),
            },
        };
        point.copy_from_slice(x);
        String::new()
    }

    #[julia]
    pub fn tell(&mut self, value: f64, gradient: &[f64]) {
        self.gradient.copy_from_slice(gradient);
        match &mut self.state {
            State::Bfgs(config, state) => state.tell(config, &mut (), value, &self.gradient),
            State::Lbfgs(config, state) => state.tell(config, &mut (), value, &self.gradient),
        }
    }

    #[julia]
    #[rustcall_owned_return(Minimum)]
    pub fn result(&self) -> Minimum {
        let (x, value, gradient, iterations, evaluations) = match &self.state {
            State::Bfgs(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
            State::Lbfgs(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
        };
        Minimum {
            x: x.clone(),
            gradient: gradient.clone(),
            value,
            iterations,
            evaluations,
        }
    }
}

#[julia]
pub struct Minimum {
    x: Vec<f64>,
    gradient: Vec<f64>,
    pub value: f64,
    pub iterations: usize,
    pub evaluations: usize,
}

#[julia]
impl Minimum {
    #[julia]
    pub fn copy_result(&self, x: &mut [f64], gradient: &mut [f64]) {
        x.copy_from_slice(&self.x);
        gradient.copy_from_slice(&self.gradient);
    }
}
