use rustcall_julia_macros::julia;
use tenferro_ad::AdContext;
use tenferro_cpu::CpuEngine;
use tenferro_runtime::{ExecutionEngine, GraphCompiler, Runtime, TraceContext, TracedTensor};
use tenferro_special::{semantic_ad_rules, SpecialOp, SpecialOps, TracedSpecialOps};
use tenferro_tensor::Tensor;

fn parse_op(op_code: i32, order: usize) -> Result<SpecialOp, String> {
    match op_code {
        0 => Ok(SpecialOp::Lgamma),
        1 => Ok(SpecialOp::Digamma),
        2 => Ok(SpecialOp::Polygamma(order)),
        3 => Ok(SpecialOp::I0e),
        4 => Ok(SpecialOp::I1e),
        _ => Err(format!("unsupported tenferro-special op code: {op_code}")),
    }
}

fn check_shape(shape: &[usize], len: usize) -> Result<Vec<usize>, String> {
    let total = shape
        .iter()
        .try_fold(1usize, |acc, &d| acc.checked_mul(d))
        .ok_or_else(|| "shape product overflows usize".to_string())?;
    if total != len {
        return Err(format!(
            "shape {shape:?} has {total} elements, expected {len}"
        ));
    }
    Ok(shape.to_vec())
}

fn apply_concrete(op: SpecialOp, x: &Tensor, engine: &mut CpuEngine) -> Result<Tensor, String> {
    match op {
        SpecialOp::Lgamma => x.lgamma(engine),
        SpecialOp::Digamma => x.digamma(engine),
        SpecialOp::Polygamma(n) => x.polygamma(n, engine),
        SpecialOp::I0e => x.i0e(engine),
        SpecialOp::I1e => x.i1e(engine),
    }
    .map_err(|error| error.to_string())
}

fn apply_traced(op: SpecialOp, x: &TracedTensor) -> Result<TracedTensor, String> {
    match op {
        SpecialOp::Lgamma => x.lgamma(),
        SpecialOp::Digamma => x.digamma(),
        SpecialOp::Polygamma(n) => x.polygamma(n),
        SpecialOp::I0e => x.i0e(),
        SpecialOp::I1e => x.i1e(),
    }
    .map_err(|error| error.to_string())
}

fn run_traced_output(output: &TracedTensor) -> Result<Tensor, String> {
    let program = GraphCompiler::new()
        .compile(&[output], &[])
        .map_err(|error| error.to_string())?;
    let mut engine = CpuEngine::serial();
    let mut builder = Runtime::builder();
    builder
        .register_engine(
            tenferro_cpu::runtime_engine_registration(&engine)
                .map_err(|error| error.to_string())?,
        )
        .map_err(|error| error.to_string())?;
    builder
        .install_extension_module(
            tenferro_special::extension_module::<CpuEngine>(
                tenferro_cpu::runtime_engine_id().map_err(|error| error.to_string())?,
            )
            .map_err(|error| error.to_string())?,
        )
        .map_err(|error| error.to_string())?;
    let runtime = builder.build().map_err(|error| error.to_string())?;
    let prepared = runtime
        .prepare(&program, &[], &[engine.target()])
        .map_err(|error| error.to_string())?;
    let out = runtime
        .run(
            &mut [&mut engine as &mut dyn ExecutionEngine],
            &prepared,
            &[],
        )
        .map_err(|error| error.to_string())?
        .pop()
        .ok_or_else(|| "traced execution produced no output".to_string())?;
    out.into_tensor(&mut engine)
        .map_err(|error| error.to_string())
}

fn build_ad_context() -> Result<AdContext, String> {
    let rules = semantic_ad_rules().map_err(|error| error.to_string())?;
    let Ok(ctx) = AdContext::builder()
        .with_semantic_extension_rules(rules)
        .map_err(|error| error.to_string())?
        .build();
    Ok(ctx)
}

/// Evaluate a `tenferro-special` elementwise op on a `Float64` tensor.
/// op_code: 0=Lgamma, 1=Digamma, 2=Polygamma(order), 3=I0e, 4=I1e
#[julia]
pub fn tenferro_special_eval_f64(
    op_code: i32,
    order: usize,
    x: &[f64],
    shape: &[usize],
    out: &mut [f64],
) -> Result<bool, String> {
    let op = parse_op(op_code, order)?;
    let shape_vec = check_shape(shape, x.len())?;
    if out.len() != x.len() {
        return Err(format!(
            "output buffer length {} does not match input length {}",
            out.len(),
            x.len()
        ));
    }
    let tensor =
        Tensor::from_vec_col_major(shape_vec, x.to_vec()).map_err(|error| error.to_string())?;
    let mut engine = CpuEngine::serial();
    let y = apply_concrete(op, &tensor, &mut engine)?;
    let slice = y.as_slice::<f64>().map_err(|error| error.to_string())?;
    out.copy_from_slice(slice);
    Ok(true)
}

/// Evaluate a `tenferro-special` elementwise op on a `Float32` tensor.
#[julia]
pub fn tenferro_special_eval_f32(
    op_code: i32,
    order: usize,
    x: &[f32],
    shape: &[usize],
    out: &mut [f32],
) -> Result<bool, String> {
    let op = parse_op(op_code, order)?;
    let shape_vec = check_shape(shape, x.len())?;
    if out.len() != x.len() {
        return Err(format!(
            "output buffer length {} does not match input length {}",
            out.len(),
            x.len()
        ));
    }
    let tensor =
        Tensor::from_vec_col_major(shape_vec, x.to_vec()).map_err(|error| error.to_string())?;
    let mut engine = CpuEngine::serial();
    let y = apply_concrete(op, &tensor, &mut engine)?;
    let slice = y.as_slice::<f32>().map_err(|error| error.to_string())?;
    out.copy_from_slice(slice);
    Ok(true)
}

/// Evaluate JVP (`is_vjp = false`) or VJP (`is_vjp = true`) through `tenferro-special` AD rules on `Float64`.
#[julia]
#[allow(clippy::too_many_arguments)]
pub fn tenferro_special_ad_f64(
    op_code: i32,
    order: usize,
    is_vjp: bool,
    x: &[f64],
    direction: &[f64],
    shape: &[usize],
    out: &mut [f64],
) -> Result<bool, String> {
    let op = parse_op(op_code, order)?;
    let shape_vec = check_shape(shape, x.len())?;
    if direction.len() != x.len() || out.len() != x.len() {
        return Err(format!(
            "direction ({}) and output ({}) lengths must match input ({})",
            direction.len(),
            out.len(),
            x.len()
        ));
    }
    let ad = build_ad_context()?;
    let trace = TraceContext::new();
    let xt = trace
        .from_vec_col_major(shape_vec.clone(), x.to_vec())
        .map_err(|error| error.to_string())?;
    let dt = trace
        .from_vec_col_major(shape_vec, direction.to_vec())
        .map_err(|error| error.to_string())?;
    let yt = apply_traced(op, &xt)?;
    let deriv = if is_vjp {
        ad.vjp(&yt, &xt, &dt)
    } else {
        ad.jvp(&yt, &xt, &dt)
    }
    .map_err(|error| error.to_string())?;
    let result = run_traced_output(&deriv)?;
    let slice = result
        .as_slice::<f64>()
        .map_err(|error| error.to_string())?;
    out.copy_from_slice(slice);
    Ok(true)
}

/// Evaluate JVP (`is_vjp = false`) or VJP (`is_vjp = true`) through `tenferro-special` AD rules on `Float32`.
#[julia]
#[allow(clippy::too_many_arguments)]
pub fn tenferro_special_ad_f32(
    op_code: i32,
    order: usize,
    is_vjp: bool,
    x: &[f32],
    direction: &[f32],
    shape: &[usize],
    out: &mut [f32],
) -> Result<bool, String> {
    let op = parse_op(op_code, order)?;
    let shape_vec = check_shape(shape, x.len())?;
    if direction.len() != x.len() || out.len() != x.len() {
        return Err(format!(
            "direction ({}) and output ({}) lengths must match input ({})",
            direction.len(),
            out.len(),
            x.len()
        ));
    }
    let ad = build_ad_context()?;
    let trace = TraceContext::new();
    let xt = trace
        .from_vec_col_major(shape_vec.clone(), x.to_vec())
        .map_err(|error| error.to_string())?;
    let dt = trace
        .from_vec_col_major(shape_vec, direction.to_vec())
        .map_err(|error| error.to_string())?;
    let yt = apply_traced(op, &xt)?;
    let deriv = if is_vjp {
        ad.vjp(&yt, &xt, &dt)
    } else {
        ad.jvp(&yt, &xt, &dt)
    }
    .map_err(|error| error.to_string())?;
    let result = run_traced_output(&deriv)?;
    let slice = result
        .as_slice::<f32>()
        .map_err(|error| error.to_string())?;
    out.copy_from_slice(slice);
    Ok(true)
}
