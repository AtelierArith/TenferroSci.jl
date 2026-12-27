use std::cell::Cell;
use std::rc::Rc;

use rustcall_julia_macros::julia;
use tsci_integrate::{
    cumulative_simpson, cumulative_trapezoid, fixed_quad, kronrod, newton_cotes, nquad, pointwise,
    quad, romb, simpson, trapezoid, GaussKronrodRule, NQuadLevel, NQuadResult, NSumConfig,
    NSumState, NSumStep, NewtonCotes, NewtonCotesNodes, QuadOptions, QuadResult, SampleSpacing,
    TanhSinhConfig, TanhSinhState, TanhSinhStep,
};

fn copy_output(res: &[f64], out: &mut [f64]) -> Result<usize, String> {
    if out.len() != res.len() {
        return Err(format!(
            "output buffer length {} does not match result length {}",
            out.len(),
            res.len()
        ));
    }
    out.copy_from_slice(res);
    Ok(res.len())
}

// ---------------------------------------------------------------------------
// Sampled-data integration
// ---------------------------------------------------------------------------

#[julia]
pub fn integrate_trapezoid_uniform(y: &[f64], dx: f64) -> Result<f64, String> {
    trapezoid(y, SampleSpacing::Uniform(dx)).map_err(|error| error.to_string())
}

#[julia]
pub fn integrate_trapezoid_points(y: &[f64], x: &[f64]) -> Result<f64, String> {
    trapezoid(y, SampleSpacing::Points(x)).map_err(|error| error.to_string())
}

#[julia]
pub fn integrate_cumulative_trapezoid_uniform(
    y: &[f64],
    dx: f64,
    has_initial: bool,
    initial: f64,
    out: &mut [f64],
) -> Result<usize, String> {
    let init = has_initial.then_some(initial);
    let res = cumulative_trapezoid(y, SampleSpacing::Uniform(dx), init)
        .map_err(|error| error.to_string())?;
    copy_output(&res, out)
}

#[julia]
pub fn integrate_cumulative_trapezoid_points(
    y: &[f64],
    x: &[f64],
    has_initial: bool,
    initial: f64,
    out: &mut [f64],
) -> Result<usize, String> {
    let init = has_initial.then_some(initial);
    let res = cumulative_trapezoid(y, SampleSpacing::Points(x), init)
        .map_err(|error| error.to_string())?;
    copy_output(&res, out)
}

#[julia]
pub fn integrate_simpson_uniform(y: &[f64], dx: f64) -> Result<f64, String> {
    simpson(y, SampleSpacing::Uniform(dx)).map_err(|error| error.to_string())
}

#[julia]
pub fn integrate_simpson_points(y: &[f64], x: &[f64]) -> Result<f64, String> {
    simpson(y, SampleSpacing::Points(x)).map_err(|error| error.to_string())
}

#[julia]
pub fn integrate_cumulative_simpson_uniform(
    y: &[f64],
    dx: f64,
    has_initial: bool,
    initial: f64,
    out: &mut [f64],
) -> Result<usize, String> {
    let init = has_initial.then_some(initial);
    let res = cumulative_simpson(y, SampleSpacing::Uniform(dx), init)
        .map_err(|error| error.to_string())?;
    copy_output(&res, out)
}

#[julia]
pub fn integrate_cumulative_simpson_points(
    y: &[f64],
    x: &[f64],
    has_initial: bool,
    initial: f64,
    out: &mut [f64],
) -> Result<usize, String> {
    let init = has_initial.then_some(initial);
    let res =
        cumulative_simpson(y, SampleSpacing::Points(x), init).map_err(|error| error.to_string())?;
    copy_output(&res, out)
}

#[julia]
pub fn integrate_romb(y: &[f64], dx: f64) -> Result<f64, String> {
    romb(y, dx).map_err(|error| error.to_string())
}

// ---------------------------------------------------------------------------
// Quadrature rules
// ---------------------------------------------------------------------------

#[julia]
pub struct KronrodRule {
    rule: GaussKronrodRule,
}

#[julia]
impl KronrodRule {
    #[julia]
    pub fn build(n: usize) -> Result<Self, String> {
        kronrod(n)
            .map(|rule| Self { rule })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn kronrod_len(&self) -> usize {
        self.rule.kronrod_nodes().len()
    }

    #[julia]
    pub fn gauss_len(&self) -> usize {
        self.rule.gauss_nodes().len()
    }

    #[julia]
    pub fn copy_rule(
        &self,
        kronrod_nodes: &mut [f64],
        kronrod_weights: &mut [f64],
        gauss_nodes: &mut [f64],
        gauss_weights: &mut [f64],
    ) {
        kronrod_nodes.copy_from_slice(self.rule.kronrod_nodes());
        kronrod_weights.copy_from_slice(self.rule.kronrod_weights());
        gauss_nodes.copy_from_slice(self.rule.gauss_nodes());
        gauss_weights.copy_from_slice(self.rule.gauss_weights());
    }
}

#[julia]
pub struct NewtonCotesRule {
    rule: NewtonCotes,
}

#[julia]
impl NewtonCotesRule {
    #[julia]
    pub fn build(
        order: usize,
        positions: &[f64],
        use_positions: bool,
        equal: bool,
    ) -> Result<Self, String> {
        let nodes = if use_positions {
            NewtonCotesNodes::Positions(positions)
        } else {
            NewtonCotesNodes::Order(order)
        };
        newton_cotes(nodes, equal)
            .map(|rule| Self { rule })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn weights_len(&self) -> usize {
        self.rule.weights.len()
    }

    #[julia]
    pub fn error_coefficient(&self) -> f64 {
        self.rule.error_coefficient
    }

    #[julia]
    pub fn copy_weights(&self, weights: &mut [f64]) {
        weights.copy_from_slice(&self.rule.weights);
    }
}

// ---------------------------------------------------------------------------
// Fixed-order and adaptive quadrature (callback-driven)
// ---------------------------------------------------------------------------

// On Rust 1.96, extern "C" function pointers do not implement FnMut.
#[allow(clippy::redundant_closure)]
fn as_rust_callback(f: extern "C" fn(f64) -> f64) -> impl FnMut(f64) -> f64 {
    move |x| f(x)
}

#[julia]
pub fn integrate_fixed_quad(
    f: extern "C" fn(f64) -> f64,
    a: f64,
    b: f64,
    n: usize,
) -> Result<f64, String> {
    let mut integrand = pointwise(as_rust_callback(f));
    fixed_quad(&mut integrand, a, b, n).map_err(|error| error.to_string())
}

#[julia]
pub struct QuadOutput {
    result: QuadResult,
}

#[julia]
impl QuadOutput {
    #[julia]
    pub fn run(
        f: extern "C" fn(f64) -> f64,
        a: f64,
        b: f64,
        epsabs: f64,
        epsrel: f64,
        limit: usize,
        points: &[f64],
    ) -> Result<Self, String> {
        let options = QuadOptions {
            epsabs,
            epsrel,
            limit,
            points: points.to_vec(),
        };
        let mut integrand = pointwise(as_rust_callback(f));
        quad(&mut integrand, a, b, &options)
            .map(|result| Self { result })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn value(&self) -> f64 {
        self.result.value
    }

    #[julia]
    pub fn abserr(&self) -> f64 {
        self.result.abserr
    }

    #[julia]
    pub fn neval(&self) -> usize {
        self.result.neval
    }

    #[julia]
    pub fn last(&self) -> usize {
        self.result.last
    }

    #[julia]
    pub fn ier_code(&self) -> i32 {
        self.result.ier.code()
    }

    #[julia]
    pub fn ier_name(&self) -> String {
        format!("{:?}", self.result.ier)
    }

    #[julia]
    pub fn copy_subintervals(
        &self,
        alist: &mut [f64],
        blist: &mut [f64],
        rlist: &mut [f64],
        elist: &mut [f64],
        iord: &mut [usize],
    ) {
        alist.copy_from_slice(&self.result.alist);
        blist.copy_from_slice(&self.result.blist);
        rlist.copy_from_slice(&self.result.rlist);
        elist.copy_from_slice(&self.result.elist);
        iord.copy_from_slice(&self.result.iord);
    }
}

// ---------------------------------------------------------------------------
// Double-exponential quadrature (tanhsinh) and series summation (nsum)
// ---------------------------------------------------------------------------

#[julia]
pub struct TanhSinhSolver {
    state: TanhSinhState<f64>,
}

#[julia]
impl TanhSinhSolver {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        a: f64,
        b: f64,
        log: bool,
        maxlevel: usize,
        minlevel: usize,
        has_atol: bool,
        atol: f64,
        has_rtol: bool,
        rtol: f64,
    ) -> Result<Self, String> {
        let config = TanhSinhConfig {
            log,
            maxlevel,
            minlevel,
            atol: has_atol.then_some(atol),
            rtol: has_rtol.then_some(rtol),
        };
        TanhSinhState::<f64>::new(a, b, &config)
            .map(|state| Self { state })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn is_done(&self) -> bool {
        matches!(self.state.ask(), TanhSinhStep::Done(_))
    }

    #[julia]
    pub fn next_len(&self) -> usize {
        match self.state.ask() {
            TanhSinhStep::Evaluate(xs) => xs.len(),
            TanhSinhStep::Done(_) => 0,
        }
    }

    #[julia]
    pub fn copy_points(&self, out: &mut [f64]) {
        if let TanhSinhStep::Evaluate(xs) = self.state.ask() {
            out.copy_from_slice(xs);
        }
    }

    #[julia]
    pub fn tell(&mut self, values: &[f64]) -> Result<bool, String> {
        self.state
            .tell(values)
            .map(|()| true)
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn integral(&self) -> f64 {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.integral,
            TanhSinhStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn error(&self) -> f64 {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.error,
            TanhSinhStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn status_name(&self) -> String {
        match self.state.ask() {
            TanhSinhStep::Done(res) => format!("{:?}", res.status),
            TanhSinhStep::Evaluate(_) => String::new(),
        }
    }

    #[julia]
    pub fn success(&self) -> bool {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.success,
            TanhSinhStep::Evaluate(_) => false,
        }
    }

    #[julia]
    pub fn has_maxlevel(&self) -> bool {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.maxlevel.is_some(),
            TanhSinhStep::Evaluate(_) => false,
        }
    }

    #[julia]
    pub fn maxlevel(&self) -> usize {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.maxlevel.unwrap_or(0),
            TanhSinhStep::Evaluate(_) => 0,
        }
    }

    #[julia]
    pub fn nfev(&self) -> usize {
        match self.state.ask() {
            TanhSinhStep::Done(res) => res.nfev,
            TanhSinhStep::Evaluate(_) => 0,
        }
    }
}

#[julia]
pub struct NSumSolver {
    state: NSumState,
}

#[julia]
impl NSumSolver {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        a: f64,
        b: f64,
        step: f64,
        log: bool,
        maxterms: usize,
        has_atol: bool,
        atol: f64,
        has_rtol: bool,
        rtol: f64,
    ) -> Result<Self, String> {
        let config = NSumConfig {
            step,
            log,
            maxterms,
            atol: has_atol.then_some(atol),
            rtol: has_rtol.then_some(rtol),
        };
        NSumState::new(a, b, &config)
            .map(|state| Self { state })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn is_done(&self) -> bool {
        matches!(self.state.ask(), NSumStep::Done(_))
    }

    #[julia]
    pub fn next_len(&self) -> usize {
        match self.state.ask() {
            NSumStep::Evaluate(xs) => xs.len(),
            NSumStep::Done(_) => 0,
        }
    }

    #[julia]
    pub fn copy_points(&self, out: &mut [f64]) {
        if let NSumStep::Evaluate(xs) = self.state.ask() {
            out.copy_from_slice(xs);
        }
    }

    #[julia]
    pub fn tell(&mut self, values: &[f64]) -> Result<bool, String> {
        self.state
            .tell(values)
            .map(|()| true)
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn sum(&self) -> f64 {
        match self.state.ask() {
            NSumStep::Done(res) => res.sum,
            NSumStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn error(&self) -> f64 {
        match self.state.ask() {
            NSumStep::Done(res) => res.error,
            NSumStep::Evaluate(_) => f64::NAN,
        }
    }

    #[julia]
    pub fn status_name(&self) -> String {
        match self.state.ask() {
            NSumStep::Done(res) => format!("{:?}", res.status),
            NSumStep::Evaluate(_) => String::new(),
        }
    }

    #[julia]
    pub fn success(&self) -> bool {
        match self.state.ask() {
            NSumStep::Done(res) => res.success,
            NSumStep::Evaluate(_) => false,
        }
    }

    #[julia]
    pub fn nfev(&self) -> usize {
        match self.state.ask() {
            NSumStep::Done(res) => res.nfev,
            NSumStep::Evaluate(_) => 0,
        }
    }
}

// ---------------------------------------------------------------------------
// Iterated adaptive quadrature (nquad / dblquad / tplquad)
// ---------------------------------------------------------------------------

#[julia]
pub struct NQuadOutput {
    result: NQuadResult,
}

#[julia]
impl NQuadOutput {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        f: extern "C" fn(*const f64, usize, *const f64, usize, *mut f64) -> i32,
        range_fn: extern "C" fn(usize, *const f64, usize, *mut f64, *mut f64) -> i32,
        n_levels: usize,
        epsabs: f64,
        epsrel: f64,
        limit: usize,
    ) -> Result<Self, String> {
        let failed = Rc::new(Cell::new(false));
        let options = QuadOptions {
            epsabs,
            epsrel,
            limit,
            points: Vec::new(),
        };
        let mut levels: Vec<NQuadLevel<'_>> = (0..n_levels)
            .map(|level_idx| {
                let failed_range = Rc::clone(&failed);
                NQuadLevel::dependent(move |outer: &[f64]| {
                    let mut low = f64::NAN;
                    let mut high = f64::NAN;
                    if range_fn(level_idx, outer.as_ptr(), outer.len(), &mut low, &mut high) != 1 {
                        failed_range.set(true);
                        return (f64::NAN, f64::NAN);
                    }
                    (low, high)
                })
                .options(options.clone())
            })
            .collect();

        let failed_eval = Rc::clone(&failed);
        let mut integrand = |x0: &[f64], outer: &[f64], out: &mut [f64]| {
            if f(
                x0.as_ptr(),
                x0.len(),
                outer.as_ptr(),
                outer.len(),
                out.as_mut_ptr(),
            ) != 1
            {
                failed_eval.set(true);
                out.fill(f64::NAN);
            }
        };

        let result = nquad(&mut integrand, &mut levels).map_err(|error| error.to_string())?;
        if failed.get() {
            return Err("nquad callback failed".to_string());
        }
        Ok(Self { result })
    }

    #[julia]
    pub fn value(&self) -> f64 {
        self.result.value
    }

    #[julia]
    pub fn abserr(&self) -> f64 {
        self.result.abserr
    }

    #[julia]
    pub fn neval(&self) -> usize {
        self.result.neval
    }

    #[julia]
    pub fn success(&self) -> bool {
        self.result.success()
    }

    #[julia]
    pub fn n_levels(&self) -> usize {
        self.result.levels.len()
    }

    #[julia]
    pub fn copy_level_stats(&self, calls: &mut [usize], nevals: &mut [usize]) {
        for (i, rep) in self.result.levels.iter().enumerate() {
            calls[i] = rep.calls;
            nevals[i] = rep.neval;
        }
    }
}
