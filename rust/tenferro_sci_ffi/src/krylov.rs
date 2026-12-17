use num_complex::Complex64;
use rustcall_julia_macros::julia;
use tenferro_cpu::CpuEngine;
use tenferro_krylov::{
    eigsolve, linsolve, Cg, Context, Gmres, Lanczos, TensorBasis, TensorVec, Which, Workspace,
};
use tenferro_tensor::{Tensor, TensorRead};

const _: () = {
    assert!(std::mem::size_of::<Complex64>() == 2 * std::mem::size_of::<f64>());
    assert!(std::mem::align_of::<Complex64>() == std::mem::align_of::<f64>());
};

fn parse_which(code: i32) -> Result<Which, String> {
    match code {
        0 => Ok(Which::LargestMagnitude),
        1 => Ok(Which::LargestReal),
        2 => Ok(Which::SmallestReal),
        3 => Ok(Which::LargestImag),
        4 => Ok(Which::SmallestImag),
        _ => Err(format!("invalid eigenvalue target code: {code}")),
    }
}

fn check_shape(shape: &[usize], expected_elems: usize) -> Result<usize, String> {
    let total = shape
        .iter()
        .try_fold(1usize, |acc, &d| acc.checked_mul(d))
        .ok_or_else(|| "shape product overflows usize".to_string())?;
    if total != expected_elems {
        return Err(format!(
            "shape {shape:?} has {total} elements, expected {expected_elems}"
        ));
    }
    Ok(total)
}

fn interleaved_to_c64(data: &[f64]) -> Result<Vec<Complex64>, String> {
    let (chunks, rem) = data.as_chunks::<2>();
    if !rem.is_empty() {
        return Err(format!("complex buffer length {} must be even", data.len()));
    }
    Ok(chunks
        .iter()
        .map(|&[re, im]| Complex64::new(re, im))
        .collect())
}

fn append_c64_interleaved(src: &[Complex64], dst: &mut Vec<f64>) {
    for z in src {
        dst.push(z.re);
        dst.push(z.im);
    }
}

fn make_f64_map(
    op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
    shape: Vec<usize>,
    vec_len: usize,
) -> impl FnMut(&mut Context, &TensorVec<f64>, &mut TensorVec<f64>) -> Result<(), tenferro_krylov::Error>
{
    move |cx: &mut Context, x: &TensorVec<f64>, y: &mut TensorVec<f64>| {
        let x_host = cx.download_to_host(x.read())?;
        let x_slice = x_host.as_slice::<f64>()?;
        let mut y_buf = vec![0.0_f64; vec_len];
        if op(x_slice.as_ptr(), y_buf.as_mut_ptr(), vec_len) != 1 {
            return Err(tenferro_krylov::Error::Basis(
                "linear operator callback failed",
            ));
        }
        let y_tensor = Tensor::from_vec_col_major(shape.clone(), y_buf)?;
        cx.copy_read_into(TensorRead::from_tensor(&y_tensor), y.write())?;
        Ok(())
    }
}

fn make_c64_map(
    op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
    shape: Vec<usize>,
    vec_len: usize,
) -> impl FnMut(
    &mut Context,
    &TensorVec<Complex64>,
    &mut TensorVec<Complex64>,
) -> Result<(), tenferro_krylov::Error> {
    move |cx: &mut Context, x: &TensorVec<Complex64>, y: &mut TensorVec<Complex64>| {
        let x_host = cx.download_to_host(x.read())?;
        let x_slice = x_host.as_slice::<Complex64>()?;
        let mut y_buf = vec![Complex64::new(0.0, 0.0); vec_len];
        if op(
            x_slice.as_ptr().cast::<f64>(),
            y_buf.as_mut_ptr().cast::<f64>(),
            vec_len,
        ) != 1
        {
            return Err(tenferro_krylov::Error::Basis(
                "linear operator callback failed",
            ));
        }
        let y_tensor = Tensor::from_vec_col_major(shape.clone(), y_buf)?;
        cx.copy_read_into(TensorRead::from_tensor(&y_tensor), y.write())?;
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Hermitian eigsolve (thick-restart Lanczos)
// ---------------------------------------------------------------------------

#[julia]
pub struct KrylovEigResultF64 {
    values: Vec<f64>,
    vectors: Vec<f64>,
    normres: Vec<f64>,
    vec_len: usize,
    converged: usize,
    numiter: usize,
    numops: usize,
    max_imag: f64,
}

#[julia]
impl KrylovEigResultF64 {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
        x0: &[f64],
        shape: &[usize],
        howmany: usize,
        which_code: i32,
        krylovdim: usize,
        maxiter: usize,
        tol: f64,
    ) -> Result<Self, String> {
        let which = parse_which(which_code)?;
        let vec_len = check_shape(shape, x0.len())?;
        let x0_tensor = Tensor::from_vec_col_major(shape.to_vec(), x0.to_vec())
            .map_err(|error| error.to_string())?;
        let x0_vec = TensorVec::<f64>::new(x0_tensor).map_err(|error| error.to_string())?;

        // Use the serial CPU engine so Julia callbacks always run on the calling thread.
        let mut engine = CpuEngine::serial();
        let cx: &mut Context = &mut engine;
        let basis = TensorBasis::with_capacity(cx, &x0_vec, krylovdim.max(1))
            .map_err(|error| error.to_string())?;
        let mut ws = Workspace::new(cx, basis, &x0_vec).map_err(|error| error.to_string())?;
        let alg = Lanczos::new(krylovdim, maxiter, tol);
        let mut linear_map = make_f64_map(op, shape.to_vec(), vec_len);

        let (values, vectors_t, info) =
            eigsolve(cx, &mut linear_map, &x0_vec, howmany, which, &alg, &mut ws)
                .map_err(|error| error.to_string())?;

        let mut vectors = Vec::with_capacity(vectors_t.len() * vec_len);
        for v in &vectors_t {
            let host = cx
                .download_to_host(v.read())
                .map_err(|error| error.to_string())?;
            let slice = host.as_slice::<f64>().map_err(|error| error.to_string())?;
            vectors.extend_from_slice(slice);
        }

        Ok(Self {
            values,
            vectors,
            normres: info.normres,
            vec_len,
            converged: info.converged,
            numiter: info.numiter,
            numops: info.numops,
            max_imag: info.max_imag,
        })
    }

    #[julia]
    pub fn n_pairs(&self) -> usize {
        self.values.len()
    }

    #[julia]
    pub fn vec_len(&self) -> usize {
        self.vec_len
    }

    #[julia]
    pub fn converged(&self) -> usize {
        self.converged
    }

    #[julia]
    pub fn numiter(&self) -> usize {
        self.numiter
    }

    #[julia]
    pub fn numops(&self) -> usize {
        self.numops
    }

    #[julia]
    pub fn max_imag(&self) -> f64 {
        self.max_imag
    }

    #[julia]
    pub fn copy_values(&self, values: &mut [f64], normres: &mut [f64]) {
        values.copy_from_slice(&self.values);
        normres.copy_from_slice(&self.normres);
    }

    #[julia]
    pub fn copy_vectors(&self, vectors: &mut [f64]) {
        vectors.copy_from_slice(&self.vectors);
    }
}

#[julia]
pub struct KrylovEigResultC64 {
    values: Vec<f64>,
    vectors: Vec<f64>,
    normres: Vec<f64>,
    vec_len: usize,
    converged: usize,
    numiter: usize,
    numops: usize,
    max_imag: f64,
}

#[julia]
impl KrylovEigResultC64 {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
        x0: &[f64],
        shape: &[usize],
        howmany: usize,
        which_code: i32,
        krylovdim: usize,
        maxiter: usize,
        tol: f64,
    ) -> Result<Self, String> {
        let which = parse_which(which_code)?;
        let x0_c64 = interleaved_to_c64(x0)?;
        let vec_len = check_shape(shape, x0_c64.len())?;
        let x0_tensor = Tensor::from_vec_col_major(shape.to_vec(), x0_c64)
            .map_err(|error| error.to_string())?;
        let x0_vec = TensorVec::<Complex64>::new(x0_tensor).map_err(|error| error.to_string())?;

        // Use the serial CPU engine so Julia callbacks always run on the calling thread.
        let mut engine = CpuEngine::serial();
        let cx: &mut Context = &mut engine;
        let basis = TensorBasis::with_capacity(cx, &x0_vec, krylovdim.max(1))
            .map_err(|error| error.to_string())?;
        let mut ws = Workspace::new(cx, basis, &x0_vec).map_err(|error| error.to_string())?;
        let alg = Lanczos::new(krylovdim, maxiter, tol);
        let mut linear_map = make_c64_map(op, shape.to_vec(), vec_len);

        let (values, vectors_t, info) =
            eigsolve(cx, &mut linear_map, &x0_vec, howmany, which, &alg, &mut ws)
                .map_err(|error| error.to_string())?;

        let mut vectors = Vec::with_capacity(vectors_t.len() * vec_len * 2);
        for v in &vectors_t {
            let host = cx
                .download_to_host(v.read())
                .map_err(|error| error.to_string())?;
            let slice = host
                .as_slice::<Complex64>()
                .map_err(|error| error.to_string())?;
            append_c64_interleaved(slice, &mut vectors);
        }

        Ok(Self {
            values,
            vectors,
            normres: info.normres,
            vec_len,
            converged: info.converged,
            numiter: info.numiter,
            numops: info.numops,
            max_imag: info.max_imag,
        })
    }

    #[julia]
    pub fn n_pairs(&self) -> usize {
        self.values.len()
    }

    #[julia]
    pub fn vec_len(&self) -> usize {
        self.vec_len
    }

    #[julia]
    pub fn converged(&self) -> usize {
        self.converged
    }

    #[julia]
    pub fn numiter(&self) -> usize {
        self.numiter
    }

    #[julia]
    pub fn numops(&self) -> usize {
        self.numops
    }

    #[julia]
    pub fn max_imag(&self) -> f64 {
        self.max_imag
    }

    #[julia]
    pub fn copy_values(&self, values: &mut [f64], normres: &mut [f64]) {
        values.copy_from_slice(&self.values);
        normres.copy_from_slice(&self.normres);
    }

    #[julia]
    pub fn copy_vectors(&self, vectors: &mut [f64]) {
        vectors.copy_from_slice(&self.vectors);
    }
}

// ---------------------------------------------------------------------------
// Linear systems: linsolve (CG and restarted GMRES)
// ---------------------------------------------------------------------------

#[julia]
pub struct KrylovLinResultF64 {
    x: Vec<f64>,
    residual: Vec<f64>,
    converged: usize,
    normres: f64,
    numiter: usize,
    numops: usize,
}

#[julia]
impl KrylovLinResultF64 {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
        b: &[f64],
        x0: &[f64],
        shape: &[usize],
        use_gmres: bool,
        a0: f64,
        a1: f64,
        krylovdim: usize,
        maxiter: usize,
        tol: f64,
    ) -> Result<Self, String> {
        let vec_len = check_shape(shape, b.len())?;
        if x0.len() != vec_len {
            return Err(format!(
                "initial guess length {} does not match rhs length {vec_len}",
                x0.len()
            ));
        }

        let b_tensor = Tensor::from_vec_col_major(shape.to_vec(), b.to_vec())
            .map_err(|error| error.to_string())?;
        let x0_tensor = Tensor::from_vec_col_major(shape.to_vec(), x0.to_vec())
            .map_err(|error| error.to_string())?;
        let b_vec = TensorVec::<f64>::new(b_tensor).map_err(|error| error.to_string())?;
        let x0_vec = TensorVec::<f64>::new(x0_tensor).map_err(|error| error.to_string())?;

        // Use the serial CPU engine so Julia callbacks always run on the calling thread.
        let mut engine = CpuEngine::serial();
        let cx: &mut Context = &mut engine;
        let cap = if use_gmres { krylovdim.max(1) } else { 1 };
        let basis =
            TensorBasis::with_capacity(cx, &b_vec, cap).map_err(|error| error.to_string())?;
        let mut ws = Workspace::new(cx, basis, &b_vec).map_err(|error| error.to_string())?;
        let mut linear_map = make_f64_map(op, shape.to_vec(), vec_len);

        let (sol, info) = if use_gmres {
            let alg = Gmres::new(krylovdim, maxiter, tol);
            linsolve(cx, &mut linear_map, &b_vec, &x0_vec, &alg, a0, a1, &mut ws)
        } else {
            let alg = Cg::new(maxiter, tol);
            linsolve(cx, &mut linear_map, &b_vec, &x0_vec, &alg, a0, a1, &mut ws)
        }
        .map_err(|error| error.to_string())?;

        let x_host = cx
            .download_to_host(sol.read())
            .map_err(|error| error.to_string())?;
        let r_host = cx
            .download_to_host(info.residual.read())
            .map_err(|error| error.to_string())?;
        let x = x_host
            .as_slice::<f64>()
            .map_err(|error| error.to_string())?
            .to_vec();
        let residual = r_host
            .as_slice::<f64>()
            .map_err(|error| error.to_string())?
            .to_vec();

        Ok(Self {
            x,
            residual,
            converged: info.converged,
            normres: info.normres,
            numiter: info.numiter,
            numops: info.numops,
        })
    }

    #[julia]
    pub fn converged(&self) -> usize {
        self.converged
    }

    #[julia]
    pub fn normres(&self) -> f64 {
        self.normres
    }

    #[julia]
    pub fn numiter(&self) -> usize {
        self.numiter
    }

    #[julia]
    pub fn numops(&self) -> usize {
        self.numops
    }

    #[julia]
    pub fn copy_solution(&self, x: &mut [f64], residual: &mut [f64]) {
        x.copy_from_slice(&self.x);
        residual.copy_from_slice(&self.residual);
    }
}

#[julia]
pub struct KrylovLinResultC64 {
    x: Vec<f64>,
    residual: Vec<f64>,
    converged: usize,
    normres: f64,
    numiter: usize,
    numops: usize,
}

#[julia]
impl KrylovLinResultC64 {
    #[julia]
    #[allow(clippy::too_many_arguments)]
    pub fn run(
        op: extern "C" fn(*const f64, *mut f64, usize) -> i32,
        b: &[f64],
        x0: &[f64],
        shape: &[usize],
        use_gmres: bool,
        a0_re: f64,
        a0_im: f64,
        a1_re: f64,
        a1_im: f64,
        krylovdim: usize,
        maxiter: usize,
        tol: f64,
    ) -> Result<Self, String> {
        let b_c64 = interleaved_to_c64(b)?;
        let x0_c64 = interleaved_to_c64(x0)?;
        let vec_len = check_shape(shape, b_c64.len())?;
        if x0_c64.len() != vec_len {
            return Err(format!(
                "initial guess length {} does not match rhs length {vec_len}",
                x0_c64.len()
            ));
        }

        let b_tensor =
            Tensor::from_vec_col_major(shape.to_vec(), b_c64).map_err(|error| error.to_string())?;
        let x0_tensor = Tensor::from_vec_col_major(shape.to_vec(), x0_c64)
            .map_err(|error| error.to_string())?;
        let b_vec = TensorVec::<Complex64>::new(b_tensor).map_err(|error| error.to_string())?;
        let x0_vec = TensorVec::<Complex64>::new(x0_tensor).map_err(|error| error.to_string())?;

        // Use the serial CPU engine so Julia callbacks always run on the calling thread.
        let mut engine = CpuEngine::serial();
        let cx: &mut Context = &mut engine;
        let cap = if use_gmres { krylovdim.max(1) } else { 1 };
        let basis =
            TensorBasis::with_capacity(cx, &b_vec, cap).map_err(|error| error.to_string())?;
        let mut ws = Workspace::new(cx, basis, &b_vec).map_err(|error| error.to_string())?;
        let mut linear_map = make_c64_map(op, shape.to_vec(), vec_len);
        let a0 = Complex64::new(a0_re, a0_im);
        let a1 = Complex64::new(a1_re, a1_im);

        let (sol, info) = if use_gmres {
            let alg = Gmres::new(krylovdim, maxiter, tol);
            linsolve(cx, &mut linear_map, &b_vec, &x0_vec, &alg, a0, a1, &mut ws)
        } else {
            let alg = Cg::new(maxiter, tol);
            linsolve(cx, &mut linear_map, &b_vec, &x0_vec, &alg, a0, a1, &mut ws)
        }
        .map_err(|error| error.to_string())?;

        let x_host = cx
            .download_to_host(sol.read())
            .map_err(|error| error.to_string())?;
        let r_host = cx
            .download_to_host(info.residual.read())
            .map_err(|error| error.to_string())?;
        let mut x = Vec::with_capacity(vec_len * 2);
        append_c64_interleaved(
            x_host
                .as_slice::<Complex64>()
                .map_err(|error| error.to_string())?,
            &mut x,
        );
        let mut residual = Vec::with_capacity(vec_len * 2);
        append_c64_interleaved(
            r_host
                .as_slice::<Complex64>()
                .map_err(|error| error.to_string())?,
            &mut residual,
        );

        Ok(Self {
            x,
            residual,
            converged: info.converged,
            normres: info.normres,
            numiter: info.numiter,
            numops: info.numops,
        })
    }

    #[julia]
    pub fn converged(&self) -> usize {
        self.converged
    }

    #[julia]
    pub fn normres(&self) -> f64 {
        self.normres
    }

    #[julia]
    pub fn numiter(&self) -> usize {
        self.numiter
    }

    #[julia]
    pub fn numops(&self) -> usize {
        self.numops
    }

    #[julia]
    pub fn copy_solution(&self, x: &mut [f64], residual: &mut [f64]) {
        x.copy_from_slice(&self.x);
        residual.copy_from_slice(&self.residual);
    }
}
