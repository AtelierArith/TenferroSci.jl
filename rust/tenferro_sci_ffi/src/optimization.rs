use rustcall_julia_macros::julia;
use tsci_optimize::{
    bfgs, cg, curve_fit, lbfgs, lbfgsb, least_squares, linear_sum_assignment, minimize_scalar,
    nelder_mead, root, root_scalar,
};

// ---------------------------------------------------------------------------
// Gradient-based minimization: BFGS, L-BFGS, L-BFGS-B, CG
// ---------------------------------------------------------------------------

enum State {
    Bfgs(bfgs::BfgsConfig, Box<bfgs::BfgsState<Vec<f64>>>),
    Lbfgs(lbfgs::LbfgsConfig, Box<lbfgs::LbfgsState<Vec<f64>>>),
    Lbfgsb(lbfgsb::LbfgsbConfig, Box<lbfgsb::LbfgsbState<Vec<f64>>>),
    Cg(cg::CgConfig, Box<cg::CgState<Vec<f64>>>),
}

type BoundPairs = Vec<(Option<f64>, Option<f64>)>;

fn parse_optional_bounds(
    n: usize,
    has_bounds: bool,
    lower: &[f64],
    upper: &[f64],
) -> Result<Option<BoundPairs>, String> {
    if !has_bounds {
        return Ok(None);
    }
    if lower.len() != n || upper.len() != n {
        return Err(format!(
            "bounds length ({}, {}) must match x0 length {n}",
            lower.len(),
            upper.len()
        ));
    }
    let mut pairs = Vec::with_capacity(n);
    for (&lo, &hi) in lower.iter().zip(upper.iter()) {
        if lo.is_nan() || hi.is_nan() {
            return Err("bounds must not contain NaN".to_string());
        }
        let lo_opt = if lo == f64::NEG_INFINITY {
            None
        } else {
            Some(lo)
        };
        let hi_opt = if hi == f64::INFINITY { None } else { Some(hi) };
        pairs.push((lo_opt, hi_opt));
    }
    Ok(Some(pairs))
}

#[julia]
pub struct Minimizer {
    state: State,
    gradient: Vec<f64>,
}

#[julia]
impl Minimizer {
    /// method_code: 0 = BFGS, 1 = L-BFGS, 2 = L-BFGS-B, 3 = CG
    #[julia]
    pub fn build(
        x: &[f64],
        method_code: i32,
        has_bounds: bool,
        lower: &[f64],
        upper: &[f64],
    ) -> Result<Self, String> {
        let state = match method_code {
            0 => {
                let config = bfgs::BfgsConfig::scipy_default(x.len());
                State::Bfgs(
                    config,
                    Box::new(bfgs::BfgsState::new(&config, &mut (), x.to_vec())),
                )
            }
            1 => {
                let config = lbfgs::LbfgsConfig::scipy_default();
                State::Lbfgs(
                    config,
                    Box::new(lbfgs::LbfgsState::new(&config, &mut (), x.to_vec())),
                )
            }
            2 => {
                let bounds = match parse_optional_bounds(x.len(), has_bounds, lower, upper)? {
                    Some(pairs) => lbfgsb::Bounds::new(pairs).map_err(|error| error.to_string())?,
                    None => lbfgsb::Bounds::unbounded(x.len()),
                };
                let config = lbfgsb::LbfgsbConfig::scipy_default(bounds);
                let st = lbfgsb::LbfgsbState::new(&config, &mut (), x.to_vec())
                    .map_err(|error| error.to_string())?;
                State::Lbfgsb(config, Box::new(st))
            }
            3 => {
                let config = cg::CgConfig::scipy_default(x.len());
                State::Cg(
                    config,
                    Box::new(cg::CgState::new(&config, &mut (), x.to_vec())),
                )
            }
            _ => return Err(format!("unsupported minimizer method code: {method_code}")),
        };
        Ok(Self {
            state,
            gradient: vec![0.0; x.len()],
        })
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
            State::Lbfgsb(_, state) => match state.ask() {
                lbfgsb::Step::Evaluate { x } => x,
                lbfgsb::Step::Converged(reason) => return format!("{reason:?}"),
            },
            State::Cg(_, state) => match state.ask() {
                cg::Step::Evaluate { x } => x,
                cg::Step::Converged(reason) => return format!("{reason:?}"),
            },
        };
        point.copy_from_slice(x);
        String::new()
    }

    #[julia]
    pub fn tell(&mut self, value: f64, gradient: &[f64]) -> Result<bool, String> {
        self.gradient.copy_from_slice(gradient);
        match &mut self.state {
            State::Bfgs(config, state) => state.tell(config, &mut (), value, &self.gradient),
            State::Lbfgs(config, state) => state.tell(config, &mut (), value, &self.gradient),
            State::Lbfgsb(config, state) => state
                .tell(config, &mut (), value, &self.gradient)
                .map_err(|error| error.to_string())?,
            State::Cg(config, state) => state.tell(config, &mut (), value, &self.gradient),
        }
        Ok(true)
    }

    #[julia]
    #[rustcall_owned_return(Minimum)]
    pub fn result(&self) -> Minimum {
        let (x, value, gradient, iterations, evaluations) = match &self.state {
            State::Bfgs(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
            State::Lbfgs(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
            State::Lbfgsb(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
            State::Cg(_, s) => (s.x(), s.f(), s.grad(), s.iterations(), s.evaluations()),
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

// ---------------------------------------------------------------------------
// Derivative-free minimization: Nelder-Mead
// ---------------------------------------------------------------------------

#[julia]
pub struct NelderMeadMinimizer {
    config: nelder_mead::NelderMeadConfig,
    state: nelder_mead::NelderMeadState<Vec<f64>>,
}

#[julia]
impl NelderMeadMinimizer {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        x: &[f64],
        xatol: f64,
        fatol: f64,
        has_maxiter: bool,
        maxiter: usize,
        has_maxfev: bool,
        maxfev: usize,
        adaptive: bool,
        has_bounds: bool,
        lower: &[f64],
        upper: &[f64],
    ) -> Result<Self, String> {
        let bounds = parse_optional_bounds(x.len(), has_bounds, lower, upper)?;
        let options = nelder_mead::NelderMeadOptions {
            xatol,
            fatol,
            maxiter: has_maxiter.then_some(maxiter),
            maxfev: has_maxfev.then_some(maxfev),
            adaptive,
            bounds,
            initial_simplex: None,
            return_all: false,
        };
        let config =
            nelder_mead::NelderMeadConfig::new(options).map_err(|error| error.to_string())?;
        let state = nelder_mead::NelderMeadState::new(&config, &mut (), x.to_vec())
            .map_err(|error| error.to_string())?;
        Ok(Self { config, state })
    }

    #[julia]
    pub fn next_point(&self, point: &mut [f64]) -> String {
        match self.state.ask() {
            nelder_mead::Step::Evaluate { x } => {
                point.copy_from_slice(x);
                String::new()
            }
            nelder_mead::Step::Converged(reason) => format!("{reason:?}"),
        }
    }

    #[julia]
    pub fn tell(&mut self, value: f64) {
        self.state.tell(&self.config, &mut (), value);
    }

    #[julia]
    pub fn copy_x(&self, x: &mut [f64]) {
        x.copy_from_slice(self.state.x());
    }

    #[julia]
    pub fn value(&self) -> f64 {
        self.state.fun()
    }

    #[julia]
    pub fn iterations(&self) -> usize {
        self.state.iterations()
    }

    #[julia]
    pub fn evaluations(&self) -> usize {
        self.state.evaluations()
    }
}

// ---------------------------------------------------------------------------
// Scalar minimization: Brent, Golden, Bounded
// ---------------------------------------------------------------------------

#[julia]
pub struct ScalarMinimizer {
    state: minimize_scalar::MinimizeScalarState,
}

#[julia]
impl ScalarMinimizer {
    /// method_code: 0 = Brent, 1 = Golden, 2 = Bounded
    /// input_code: 0 = Bracket(a, b), 1 = Bracket3(a, b, c), 2 = Bounds(a, b)
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        method_code: i32,
        input_code: i32,
        a: f64,
        b: f64,
        c: f64,
        has_tol: bool,
        tol: f64,
        has_maxiter: bool,
        maxiter: usize,
    ) -> Result<Self, String> {
        let method = match method_code {
            0 => minimize_scalar::ScalarMethod::Brent,
            1 => minimize_scalar::ScalarMethod::Golden,
            2 => minimize_scalar::ScalarMethod::Bounded,
            _ => {
                return Err(format!(
                    "unsupported scalar minimization method code: {method_code}"
                ))
            }
        };
        let input = match input_code {
            0 => minimize_scalar::ScalarInput::Bracket(a, b),
            1 => minimize_scalar::ScalarInput::Bracket3(a, b, c),
            2 => minimize_scalar::ScalarInput::Bounds(a, b),
            _ => return Err(format!("unsupported scalar input code: {input_code}")),
        };
        let mut cfg = minimize_scalar::MinimizeScalarConfig::new(method, input);
        if has_tol {
            cfg = cfg.with_xtol(tol);
        }
        if has_maxiter {
            cfg = cfg.with_maxiter(maxiter);
        }
        let state =
            minimize_scalar::MinimizeScalarState::new(&cfg).map_err(|error| error.to_string())?;
        Ok(Self { state })
    }

    #[julia]
    pub fn is_done(&self) -> bool {
        matches!(self.state.ask(), minimize_scalar::ScalarStep::Done(_))
    }

    #[julia]
    pub fn next_x(&self) -> f64 {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Evaluate(req) => req.x,
            minimize_scalar::ScalarStep::Done(rep) => rep.x,
        }
    }

    #[julia]
    pub fn tell(&mut self, value: f64) -> Result<bool, String> {
        self.state
            .tell(value)
            .map(|_| true)
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn x(&self) -> f64 {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => rep.x,
            minimize_scalar::ScalarStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn fun(&self) -> f64 {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => rep.fun,
            minimize_scalar::ScalarStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn iterations(&self) -> usize {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => rep.iterations,
            minimize_scalar::ScalarStep::Evaluate(_) => 0,
        }
    }

    #[julia]
    pub fn function_calls(&self) -> usize {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => rep.function_calls,
            minimize_scalar::ScalarStep::Evaluate(_) => 0,
        }
    }

    #[julia]
    pub fn termination_name(&self) -> String {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => format!("{:?}", rep.termination),
            minimize_scalar::ScalarStep::Evaluate(_) => String::new(),
        }
    }

    #[julia]
    pub fn success(&self) -> bool {
        match self.state.ask() {
            minimize_scalar::ScalarStep::Done(rep) => rep.success(),
            minimize_scalar::ScalarStep::Evaluate(_) => false,
        }
    }
}

// ---------------------------------------------------------------------------
// Scalar root finding
// ---------------------------------------------------------------------------

#[julia]
pub struct ScalarRootSolver {
    config: root_scalar::RootScalarConfig,
    state: root_scalar::RootScalarState,
}

#[julia]
impl ScalarRootSolver {
    /// method_code: 0=Bisect, 1=Brentq, 2=Brenth, 3=Ridder, 4=Toms748, 5=Newton, 6=Secant, 7=Halley
    /// input_code: 0=Bracket(a, b), 1=Initial(x0, None), 2=Initial(x0, Some(x1))
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        method_code: i32,
        input_code: i32,
        a: f64,
        b: f64,
        has_xtol: bool,
        xtol: f64,
        has_rtol: bool,
        rtol: f64,
        has_maxiter: bool,
        maxiter: usize,
    ) -> Result<Self, String> {
        let method = match method_code {
            0 => root_scalar::RootMethod::Bisect,
            1 => root_scalar::RootMethod::Brentq,
            2 => root_scalar::RootMethod::Brenth,
            3 => root_scalar::RootMethod::Ridder,
            4 => root_scalar::RootMethod::Toms748,
            5 => root_scalar::RootMethod::Newton,
            6 => root_scalar::RootMethod::Secant,
            7 => root_scalar::RootMethod::Halley,
            _ => {
                return Err(format!(
                    "unsupported root_scalar method code: {method_code}"
                ))
            }
        };
        let input = match input_code {
            0 => root_scalar::RootInput::Bracket(a, b),
            1 => root_scalar::RootInput::Initial { x0: a, x1: None },
            2 => root_scalar::RootInput::Initial { x0: a, x1: Some(b) },
            _ => return Err(format!("unsupported root_scalar input code: {input_code}")),
        };
        let mut config = root_scalar::RootScalarConfig::new(method, input);
        if has_xtol {
            config = config.with_xtol(xtol);
        }
        if has_rtol {
            config = config.with_rtol(rtol);
        }
        if has_maxiter {
            config = config.with_maxiter(maxiter);
        }
        let state =
            root_scalar::RootScalarState::new(&config).map_err(|error| error.to_string())?;
        Ok(Self { config, state })
    }

    /// Returns -1 when done, 0 for f(x), 1 for f'(x), 2 for f''(x).
    #[julia]
    pub fn next_kind(&self) -> i32 {
        match self.state.ask() {
            root_scalar::RootStep::Done(_) => -1,
            root_scalar::RootStep::Evaluate(req) => match req.kind {
                root_scalar::EvaluationKind::Function => 0,
                root_scalar::EvaluationKind::Derivative => 1,
                root_scalar::EvaluationKind::SecondDerivative => 2,
            },
        }
    }

    #[julia]
    pub fn next_x(&self) -> f64 {
        match self.state.ask() {
            root_scalar::RootStep::Evaluate(req) => req.x,
            root_scalar::RootStep::Done(rep) => rep.root,
        }
    }

    #[julia]
    pub fn tell(&mut self, value: f64) -> Result<bool, String> {
        self.state
            .tell(&self.config, root_scalar::EvaluationValue::Scalar(value))
            .map(|_| true)
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn root(&self) -> f64 {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.root,
            root_scalar::RootStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn has_function_value(&self) -> bool {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.function_value.is_some(),
            root_scalar::RootStep::Evaluate(_) => false,
        }
    }

    #[julia]
    pub fn function_value(&self) -> f64 {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.function_value.unwrap_or(f64::NAN),
            root_scalar::RootStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn iterations(&self) -> usize {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.iterations,
            root_scalar::RootStep::Evaluate(_) => 0,
        }
    }

    #[julia]
    pub fn function_calls(&self) -> usize {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.function_calls,
            root_scalar::RootStep::Evaluate(_) => 0,
        }
    }

    #[julia]
    pub fn termination_name(&self) -> String {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => format!("{:?}", rep.termination),
            root_scalar::RootStep::Evaluate(_) => String::new(),
        }
    }

    #[julia]
    pub fn converged(&self) -> bool {
        match self.state.ask() {
            root_scalar::RootStep::Done(rep) => rep.termination.is_converged(),
            root_scalar::RootStep::Evaluate(_) => false,
        }
    }
}

// ---------------------------------------------------------------------------
// Vector root finding (MINPACK hybr / lm)
// ---------------------------------------------------------------------------

#[julia]
pub struct VectorRootOutput {
    report: root::Report,
}

#[julia]
impl VectorRootOutput {
    /// method_code: 0 = Hybrid, 1 = LevenbergMarquardt
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        f: extern "C" fn(*const f64, usize, *mut f64, usize) -> i32,
        x0: &[f64],
        m: usize,
        method_code: i32,
        xtol: f64,
        ftol: f64,
        gtol: f64,
        has_max_nfev: bool,
        max_nfev: usize,
    ) -> Result<Self, String> {
        let method = match method_code {
            0 => root::Method::Hybrid,
            1 => root::Method::LevenbergMarquardt,
            _ => return Err(format!("unsupported root method code: {method_code}")),
        };
        let options = root::Options {
            xtol,
            ftol,
            gtol,
            max_nfev: has_max_nfev.then_some(max_nfev),
            ..root::Options::default()
        };
        let mut callback_failed = false;
        let report = root::root(
            |x: &[f64]| {
                let mut out = vec![0.0_f64; m];
                if f(x.as_ptr(), x.len(), out.as_mut_ptr(), m) != 1 {
                    callback_failed = true;
                    out.fill(f64::NAN);
                }
                out
            },
            x0,
            method,
            &options,
        )
        .map_err(|error| error.to_string())?;
        if callback_failed {
            return Err("residual callback failed".to_string());
        }
        Ok(Self { report })
    }

    #[julia]
    pub fn x_len(&self) -> usize {
        self.report.x.len()
    }

    #[julia]
    pub fn fun_len(&self) -> usize {
        self.report.fun.len()
    }

    #[julia]
    pub fn copy_result(&self, x: &mut [f64], fun: &mut [f64]) {
        x.copy_from_slice(&self.report.x);
        fun.copy_from_slice(&self.report.fun);
    }

    #[julia]
    pub fn success(&self) -> bool {
        self.report.success
    }

    #[julia]
    pub fn status_name(&self) -> String {
        format!("{:?}", self.report.status)
    }

    #[julia]
    pub fn status_code(&self) -> i32 {
        self.report.status.code()
    }

    #[julia]
    pub fn nfev(&self) -> usize {
        self.report.nfev
    }

    #[julia]
    pub fn function_evaluations(&self) -> usize {
        self.report.function_evaluations
    }
}

// ---------------------------------------------------------------------------
// Nonlinear least squares (MINPACK LM)
// ---------------------------------------------------------------------------

#[julia]
pub struct LeastSquaresOutput {
    report: least_squares::Report,
}

#[julia]
impl LeastSquaresOutput {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        f: extern "C" fn(*const f64, usize, *mut f64, usize) -> i32,
        x0: &[f64],
        m: usize,
        ftol: f64,
        xtol: f64,
        gtol: f64,
        has_max_nfev: bool,
        max_nfev: usize,
    ) -> Result<Self, String> {
        let options = least_squares::Options {
            ftol,
            xtol,
            gtol,
            max_nfev: has_max_nfev.then_some(max_nfev),
            ..least_squares::Options::default()
        };
        let mut callback_failed = false;
        let report = least_squares::least_squares(
            |x: &[f64]| {
                let mut out = vec![0.0_f64; m];
                if f(x.as_ptr(), x.len(), out.as_mut_ptr(), m) != 1 {
                    callback_failed = true;
                    out.fill(f64::NAN);
                }
                out
            },
            x0,
            &options,
        )
        .map_err(|error| error.to_string())?;
        if callback_failed {
            return Err("residual callback failed".to_string());
        }
        Ok(Self { report })
    }

    #[julia]
    pub fn x_len(&self) -> usize {
        self.report.x.len()
    }

    #[julia]
    pub fn fun_len(&self) -> usize {
        self.report.fun.len()
    }

    #[julia]
    pub fn copy_result(&self, x: &mut [f64], fun: &mut [f64]) {
        x.copy_from_slice(&self.report.x);
        fun.copy_from_slice(&self.report.fun);
    }

    #[julia]
    pub fn cost(&self) -> f64 {
        self.report.cost
    }

    #[julia]
    pub fn optimality(&self) -> f64 {
        self.report.optimality
    }

    #[julia]
    pub fn success(&self) -> bool {
        self.report.status.is_success()
    }

    #[julia]
    pub fn status_name(&self) -> String {
        format!("{:?}", self.report.status)
    }

    #[julia]
    pub fn status_code(&self) -> i32 {
        self.report.status.code()
    }

    #[julia]
    pub fn nfev(&self) -> usize {
        self.report.nfev
    }

    #[julia]
    pub fn function_evaluations(&self) -> usize {
        self.report.function_evaluations
    }
}

// ---------------------------------------------------------------------------
// Nonlinear curve fitting (curve_fit)
// ---------------------------------------------------------------------------

#[julia]
pub struct CurveFitOutput {
    report: curve_fit::Report,
}

#[julia]
impl CurveFitOutput {
    /// sigma_kind: 0 = None, 1 = Scalar, 2 = StdDev, 3 = Covariance
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        f: extern "C" fn(*const f64, usize, *const f64, usize, *mut f64) -> i32,
        xdata: &[f64],
        ydata: &[f64],
        p0: &[f64],
        sigma_kind: i32,
        sigma_scalar: f64,
        sigma_buf: &[f64],
        absolute_sigma: bool,
        omit_nan: bool,
        ftol: f64,
        xtol: f64,
        gtol: f64,
        has_max_nfev: bool,
        max_nfev: usize,
    ) -> Result<Self, String> {
        let sigma = match sigma_kind {
            0 => None,
            1 => Some(curve_fit::Sigma::Scalar(sigma_scalar)),
            2 => Some(curve_fit::Sigma::StdDev(sigma_buf.to_vec())),
            3 => Some(curve_fit::Sigma::Covariance(sigma_buf.to_vec())),
            _ => return Err(format!("unsupported sigma kind: {sigma_kind}")),
        };
        let options = curve_fit::Options {
            sigma,
            absolute_sigma,
            nan_policy: if omit_nan {
                curve_fit::NanPolicy::Omit
            } else {
                curve_fit::NanPolicy::Raise
            },
            solver: least_squares::Options {
                method: Some(curve_fit::Method::LevenbergMarquardt),
                ftol,
                xtol,
                gtol,
                max_nfev: has_max_nfev.then_some(max_nfev),
                ..least_squares::Options::default()
            },
        };
        let mut callback_failed = false;
        let report = curve_fit::curve_fit(
            |xs: &[f64], p: &[f64]| {
                let mut out = vec![0.0_f64; xs.len()];
                if f(xs.as_ptr(), xs.len(), p.as_ptr(), p.len(), out.as_mut_ptr()) != 1 {
                    callback_failed = true;
                    out.fill(f64::NAN);
                }
                out
            },
            xdata,
            ydata,
            p0,
            &options,
        )
        .map_err(|error| error.to_string())?;
        if callback_failed {
            return Err("model callback failed".to_string());
        }
        Ok(Self { report })
    }

    #[julia]
    pub fn n_params(&self) -> usize {
        self.report.popt.len()
    }

    #[julia]
    pub fn n_observations(&self) -> usize {
        self.report.n_observations
    }

    #[julia]
    pub fn copy_result(&self, popt: &mut [f64], pcov: &mut [f64], fvec: &mut [f64]) {
        popt.copy_from_slice(&self.report.popt);
        pcov.copy_from_slice(&self.report.pcov);
        fvec.copy_from_slice(&self.report.fvec);
    }

    #[julia]
    pub fn covariance_indeterminate(&self) -> bool {
        self.report.covariance_indeterminate
    }

    #[julia]
    pub fn chisq(&self) -> f64 {
        self.report.chisq
    }

    #[julia]
    pub fn optimality(&self) -> f64 {
        self.report.optimality
    }

    #[julia]
    pub fn success(&self) -> bool {
        self.report.status.is_success()
    }

    #[julia]
    pub fn status_name(&self) -> String {
        format!("{:?}", self.report.status)
    }

    #[julia]
    pub fn nfev(&self) -> usize {
        self.report.nfev
    }

    #[julia]
    pub fn function_evaluations(&self) -> usize {
        self.report.function_evaluations
    }
}

// ---------------------------------------------------------------------------
// Linear sum assignment
// ---------------------------------------------------------------------------

#[julia]
pub struct LinearSumAssignmentOutput {
    assignment: linear_sum_assignment::Assignment,
}

#[julia]
impl LinearSumAssignmentOutput {
    #[julia]
    pub fn solve(cost: &[f64], nrows: usize, ncols: usize, maximize: bool) -> Result<Self, String> {
        linear_sum_assignment::linear_sum_assignment(cost, nrows, ncols, maximize)
            .map(|assignment| Self { assignment })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn len(&self) -> usize {
        self.assignment.row_ind.len()
    }

    #[julia]
    pub fn copy_indices(&self, row_ind: &mut [usize], col_ind: &mut [usize]) {
        row_ind.copy_from_slice(&self.assignment.row_ind);
        col_ind.copy_from_slice(&self.assignment.col_ind);
    }
}
