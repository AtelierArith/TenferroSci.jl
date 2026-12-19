use rustcall_julia_macros::julia;
use tsci_interpolate::{
    make_interp_spline, make_lsq_spline, make_smoothing_spline, Aaa, AaaConfig,
    Akima1DInterpolator, AkimaMethod, BSpline, BarycentricInterpolator, BcType, BoundaryCondition,
    CubicSpline, Extrapolate, FloaterHormannInterpolator, GridInterpolationMethod,
    GridInterpolationOptions, InterpBc, LsqMethod, PPoly, PchipInterpolator,
    RegularGridInterpolator,
};

fn parse_extrapolate(code: i32) -> Result<Option<Extrapolate>, String> {
    match code {
        -1 => Ok(None),
        0 => Ok(Some(Extrapolate::Disabled)),
        1 => Ok(Some(Extrapolate::Enabled)),
        2 => Ok(Some(Extrapolate::Periodic)),
        _ => Err(format!("invalid extrapolate code: {code}")),
    }
}

fn parse_cubic_bc(code: i32) -> Result<BcType<f64>, String> {
    match code {
        0 => Ok(BcType::Ends {
            start: BoundaryCondition::NotAKnot,
            end: BoundaryCondition::NotAKnot,
        }),
        1 => Ok(BcType::Ends {
            start: BoundaryCondition::Clamped,
            end: BoundaryCondition::Clamped,
        }),
        2 => Ok(BcType::Ends {
            start: BoundaryCondition::Natural,
            end: BoundaryCondition::Natural,
        }),
        3 => Ok(BcType::Periodic),
        _ => Err(format!("invalid cubic spline bc_type code: {code}")),
    }
}

fn parse_interp_bc(code: i32) -> Result<InterpBc<f64>, String> {
    match code {
        0 => Ok(InterpBc::NotAKnot),
        1 => Ok(InterpBc::clamped()),
        2 => Ok(InterpBc::natural()),
        3 => Ok(InterpBc::Periodic),
        _ => Err(format!("invalid B-spline bc_type code: {code}")),
    }
}

// ---------------------------------------------------------------------------
// AAA rational approximation
// ---------------------------------------------------------------------------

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

// ---------------------------------------------------------------------------
// Piecewise polynomials: CubicSpline, PCHIP, Akima / Makima
// ---------------------------------------------------------------------------

#[julia]
pub struct PPolyFit {
    ppoly: PPoly<f64>,
}

#[julia]
impl PPolyFit {
    /// kind: 0 = CubicSpline, 1 = Pchip, 2 = Akima, 3 = Makima
    /// bc_code (CubicSpline): 0=NotAKnot, 1=Clamped, 2=Natural, 3=Periodic
    /// extrapolate_code: -1=default, 0=Disabled, 1=Enabled, 2=Periodic
    #[julia]
    pub fn build(
        kind: i32,
        x: &[f64],
        y: &[f64],
        bc_code: i32,
        extrapolate_code: i32,
    ) -> Result<Self, String> {
        let extrap = parse_extrapolate(extrapolate_code)?;
        let ppoly = match kind {
            0 => {
                let bc = parse_cubic_bc(bc_code)?;
                CubicSpline::with_options(x, y, &[], &bc, extrap)
                    .map(CubicSpline::into_ppoly)
                    .map_err(|error| error.to_string())?
            }
            1 => {
                let extrapolate = extrap.map(|e| e == Extrapolate::Enabled).unwrap_or(true);
                PchipInterpolator::with_options(x, y, &[], extrapolate)
                    .map(|p| p.as_ppoly().clone())
                    .map_err(|error| error.to_string())?
            }
            2 | 3 => {
                let method = if kind == 2 {
                    AkimaMethod::Akima
                } else {
                    AkimaMethod::Makima
                };
                let extrapolate = extrap.map(|e| e == Extrapolate::Enabled).unwrap_or(false);
                Akima1DInterpolator::with_options(x, y, &[], method, extrapolate)
                    .map(|p| p.as_ppoly().clone())
                    .map_err(|error| error.to_string())?
            }
            _ => return Err(format!("unsupported piecewise interpolator kind: {kind}")),
        };
        Ok(Self { ppoly })
    }

    #[julia]
    pub fn eval_one(&self, x: f64) -> f64 {
        self.ppoly.eval(&[x])[0]
    }

    #[julia]
    pub fn evaluate(&self, x: &[f64], result: &mut [f64]) {
        result.copy_from_slice(&self.ppoly.eval(x));
    }

    #[julia]
    #[rustcall_owned_return(PPolyFit)]
    pub fn derivative(&self, order: usize) -> PPolyFit {
        PPolyFit {
            ppoly: self.ppoly.derivative(order),
        }
    }

    #[julia]
    pub fn antiderivative(&self) -> Result<PPolyFit, String> {
        self.ppoly
            .antiderivative()
            .map(|ppoly| PPolyFit { ppoly })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn integrate(&self, a: f64, b: f64) -> f64 {
        self.ppoly.integrate(a, b)[0]
    }
}

// ---------------------------------------------------------------------------
// Floater-Hormann rational & Barycentric polynomial interpolation
// ---------------------------------------------------------------------------

#[julia]
pub struct FloaterHormannFit {
    interp: FloaterHormannInterpolator<f64>,
}

#[julia]
impl FloaterHormannFit {
    #[julia]
    pub fn build(x: &[f64], y: &[f64], degree: usize) -> Result<Self, String> {
        FloaterHormannInterpolator::with_degree(x.to_vec(), y.to_vec(), degree, &[])
            .map(|interp| Self { interp })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn eval_one(&self, x: f64) -> Result<f64, String> {
        self.interp
            .eval(&[x])
            .map(|v| v[0])
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn evaluate(&self, x: &[f64], result: &mut [f64]) -> Result<bool, String> {
        let vals = self.interp.eval(x).map_err(|error| error.to_string())?;
        result.copy_from_slice(&vals);
        Ok(true)
    }
}

#[julia]
pub struct BarycentricFit {
    interp: BarycentricInterpolator<f64>,
}

#[julia]
impl BarycentricFit {
    #[julia]
    pub fn build(x: &[f64], y: &[f64]) -> Result<Self, String> {
        BarycentricInterpolator::new(x.to_vec(), Some(y.to_vec()), &[])
            .map(|interp| Self { interp })
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn eval_one(&self, x: f64) -> Result<f64, String> {
        self.interp
            .eval(&[x])
            .map(|v| v[0])
            .map_err(|error| error.to_string())
    }

    #[julia]
    pub fn evaluate(&self, x: &[f64], result: &mut [f64]) -> Result<bool, String> {
        let vals = self.interp.eval(x).map_err(|error| error.to_string())?;
        result.copy_from_slice(&vals);
        Ok(true)
    }

    #[julia]
    pub fn derivative_eval(
        &self,
        x: &[f64],
        order: usize,
        result: &mut [f64],
    ) -> Result<bool, String> {
        let vals = self
            .interp
            .derivative(x, order)
            .map_err(|error| error.to_string())?;
        result.copy_from_slice(&vals);
        Ok(true)
    }
}

// ---------------------------------------------------------------------------
// B-splines: BSpline, make_interp_spline, make_lsq_spline, make_smoothing_spline
// ---------------------------------------------------------------------------

#[julia]
pub struct BSplineFit {
    spline: BSpline<f64>,
}

#[julia]
impl BSplineFit {
    /// mode: 0 = direct BSpline(t, c, k), 1 = make_interp_spline, 2 = make_lsq_spline, 3 = make_smoothing_spline
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        mode: i32,
        x: &[f64],
        y: &[f64],
        t: &[f64],
        k: usize,
        has_w: bool,
        w: &[f64],
        has_lam: bool,
        lam: f64,
        bc_code: i32,
        extrapolate_code: i32,
    ) -> Result<Self, String> {
        let spline = match mode {
            0 => {
                let extrap = parse_extrapolate(extrapolate_code)?.unwrap_or(Extrapolate::Enabled);
                BSpline::<f64>::new(t, y, &[], k, extrap).map_err(|error| error.to_string())?
            }
            1 => {
                let bc = parse_interp_bc(bc_code)?;
                let user_t = if t.is_empty() { None } else { Some(t) };
                make_interp_spline(x, y, &[], k, user_t, &bc).map_err(|error| error.to_string())?
            }
            2 => {
                let weights = has_w.then_some(w);
                make_lsq_spline(x, y, &[], t, k, weights, LsqMethod::NormalEquations)
                    .map_err(|error| error.to_string())?
            }
            3 => {
                let weights = has_w.then_some(w);
                let lambda = has_lam.then_some(lam);
                make_smoothing_spline(x, y, &[], weights, lambda)
                    .map_err(|error| error.to_string())?
            }
            _ => return Err(format!("unsupported B-spline mode: {mode}")),
        };
        Ok(Self { spline })
    }

    #[julia]
    pub fn eval_one(&self, x: f64, nu: usize) -> f64 {
        self.spline.eval_derivative(&[x], nu)[0]
    }

    #[julia]
    pub fn evaluate(&self, x: &[f64], nu: usize, result: &mut [f64]) {
        result.copy_from_slice(&self.spline.eval_derivative(x, nu));
    }

    #[julia]
    pub fn integrate(&self, a: f64, b: f64) -> f64 {
        self.spline.integrate(a, b, None)[0]
    }

    #[julia]
    pub fn degree(&self) -> usize {
        self.spline.degree()
    }

    #[julia]
    pub fn knots_len(&self) -> usize {
        self.spline.knots().len()
    }

    #[julia]
    pub fn coeffs_len(&self) -> usize {
        self.spline.coefficients().len()
    }

    #[julia]
    pub fn copy_parts(&self, knots: &mut [f64], coeffs: &mut [f64]) {
        knots.copy_from_slice(self.spline.knots());
        coeffs.copy_from_slice(self.spline.coefficients());
    }
}

// ---------------------------------------------------------------------------
// Rectilinear-grid interpolation: RegularGridInterpolator / interpn
// ---------------------------------------------------------------------------

#[julia]
pub struct RegularGridFit {
    interp: RegularGridInterpolator<f64>,
    ndim: usize,
}

#[julia]
impl RegularGridFit {
    /// method_code: 0 = Linear, 1 = Nearest, 2 = Slinear
    /// axes_flat concatenates all axis vectors; axis_lens holds each axis length.
    /// values is stored in flat row-major (C) order matching `axis_lens`.
    #[julia]
    pub fn build(
        axes_flat: &[f64],
        axis_lens: &[usize],
        values: &[f64],
        method_code: i32,
        bounds_error: bool,
        has_fill_value: bool,
        fill_value: f64,
    ) -> Result<Self, String> {
        let method = match method_code {
            0 => GridInterpolationMethod::Linear,
            1 => GridInterpolationMethod::Nearest,
            2 => GridInterpolationMethod::Slinear,
            _ => {
                return Err(format!(
                    "unsupported grid interpolation method: {method_code}"
                ))
            }
        };
        let total_axis_elems: usize = axis_lens.iter().sum();
        if total_axis_elems != axes_flat.len() {
            return Err(format!(
                "axes_flat length {} does not match sum of axis_lens {total_axis_elems}",
                axes_flat.len()
            ));
        }
        let mut points: Vec<&[f64]> = Vec::with_capacity(axis_lens.len());
        let mut offset = 0;
        for &len in axis_lens {
            points.push(&axes_flat[offset..offset + len]);
            offset += len;
        }
        let options = GridInterpolationOptions {
            method,
            bounds_error,
            fill_value: has_fill_value.then_some(fill_value),
        };
        let interp = RegularGridInterpolator::new(&points, values, axis_lens, options)
            .map_err(|error| error.to_string())?;
        Ok(Self {
            interp,
            ndim: axis_lens.len(),
        })
    }

    #[julia]
    pub fn ndim(&self) -> usize {
        self.ndim
    }

    /// Evaluates `n_points` points packed consecutively as `n_points * ndim` coordinates.
    #[julia]
    pub fn evaluate_points(
        &self,
        coords_flat: &[f64],
        n_points: usize,
        result: &mut [f64],
    ) -> Result<bool, String> {
        if coords_flat.len() != n_points * self.ndim {
            return Err(format!(
                "coordinate buffer length {} does not match {n_points} * {}",
                coords_flat.len(),
                self.ndim
            ));
        }
        let query_refs: Vec<&[f64]> = (0..n_points)
            .map(|i| &coords_flat[i * self.ndim..(i + 1) * self.ndim])
            .collect();
        let vals = self
            .interp
            .evaluate(&query_refs)
            .map_err(|error| error.to_string())?;
        result.copy_from_slice(&vals);
        Ok(true)
    }
}
