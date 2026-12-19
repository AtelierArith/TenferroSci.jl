use rustcall_julia_macros::julia;
use tsci_specials::GaussRule;

use crate::{df64, Dd};

#[julia]
pub struct PairF64 {
    pub first: f64,
    pub second: f64,
}

#[julia]
pub struct PairDd {
    pub first_hi: f64,
    pub first_lo: f64,
    pub second_hi: f64,
    pub second_lo: f64,
}

#[julia]
pub struct QuadF64 {
    pub sn: f64,
    pub cn: f64,
    pub dn: f64,
    pub ph: f64,
}

#[julia]
pub struct QuadDd {
    pub sn_hi: f64,
    pub sn_lo: f64,
    pub cn_hi: f64,
    pub cn_lo: f64,
    pub dn_hi: f64,
    pub dn_lo: f64,
    pub ph_hi: f64,
    pub ph_lo: f64,
}

#[julia]
pub fn ellipk(x: f64) -> f64 {
    tsci_specials::ellipk(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ellipk_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ellipk(df64(hi, lo)))
}

#[julia]
pub fn ellipkm1(x: f64) -> f64 {
    tsci_specials::ellipkm1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ellipkm1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ellipkm1(df64(hi, lo)))
}

#[julia]
pub fn ellipe(x: f64) -> f64 {
    tsci_specials::ellipe(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ellipe_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ellipe(df64(hi, lo)))
}

#[julia]
pub fn cosm1(x: f64) -> f64 {
    tsci_specials::cosm1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn cosm1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::cosm1(df64(hi, lo)))
}

#[julia]
pub fn log1pmx(x: f64) -> f64 {
    tsci_specials::log1pmx(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn log1pmx_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::log1pmx(df64(hi, lo)))
}

#[julia]
pub fn exprel(x: f64) -> f64 {
    tsci_specials::exprel(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn exprel_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::exprel(df64(hi, lo)))
}

#[julia]
pub fn exp1(x: f64) -> f64 {
    tsci_specials::exp1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn exp1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::exp1(df64(hi, lo)))
}

#[julia]
pub fn expi(x: f64) -> f64 {
    tsci_specials::expi(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn expi_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::expi(df64(hi, lo)))
}

#[julia]
pub fn scaled_exp1(x: f64) -> f64 {
    tsci_specials::scaled_exp1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn scaled_exp1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::scaled_exp1(df64(hi, lo)))
}

#[julia]
pub fn spence(x: f64) -> f64 {
    tsci_specials::spence(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn spence_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::spence(df64(hi, lo)))
}

#[julia]
pub fn logit(x: f64) -> f64 {
    tsci_specials::logit(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn logit_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::logit(df64(hi, lo)))
}

#[julia]
pub fn expit(x: f64) -> f64 {
    tsci_specials::expit(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn expit_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::expit(df64(hi, lo)))
}

#[julia]
pub fn log_expit(x: f64) -> f64 {
    tsci_specials::log_expit(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn log_expit_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::log_expit(df64(hi, lo)))
}

#[julia]
pub fn sinpi(x: f64) -> f64 {
    tsci_specials::sinpi(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn sinpi_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::sinpi(df64(hi, lo)))
}

#[julia]
pub fn cospi(x: f64) -> f64 {
    tsci_specials::cospi(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn cospi_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::cospi(df64(hi, lo)))
}

#[julia]
pub fn sindg(x: f64) -> f64 {
    tsci_specials::sindg(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn sindg_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::sindg(df64(hi, lo)))
}

#[julia]
pub fn cosdg(x: f64) -> f64 {
    tsci_specials::cosdg(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn cosdg_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::cosdg(df64(hi, lo)))
}

#[julia]
pub fn tandg(x: f64) -> f64 {
    tsci_specials::tandg(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn tandg_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::tandg(df64(hi, lo)))
}

#[julia]
pub fn cotdg(x: f64) -> f64 {
    tsci_specials::cotdg(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn cotdg_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::cotdg(df64(hi, lo)))
}

#[julia]
pub fn exp2(x: f64) -> f64 {
    tsci_specials::exp2(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn exp2_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::exp2(df64(hi, lo)))
}

#[julia]
pub fn exp10(x: f64) -> f64 {
    tsci_specials::exp10(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn exp10_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::exp10(df64(hi, lo)))
}

#[julia]
pub fn cbrt(x: f64) -> f64 {
    tsci_specials::cbrt(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn cbrt_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::cbrt(df64(hi, lo)))
}

#[julia]
pub fn expm1(x: f64) -> f64 {
    tsci_specials::expm1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn expm1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::expm1(df64(hi, lo)))
}

#[julia]
pub fn log1p(x: f64) -> f64 {
    tsci_specials::log1p(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn log1p_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::log1p(df64(hi, lo)))
}

#[julia]
pub fn erf(x: f64) -> f64 {
    tsci_specials::erf(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erf_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erf(df64(hi, lo)))
}

#[julia]
pub fn erfc(x: f64) -> f64 {
    tsci_specials::erfc(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erfc_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erfc(df64(hi, lo)))
}

#[julia]
pub fn erfcx(x: f64) -> f64 {
    tsci_specials::erfcx(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erfcx_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erfcx(df64(hi, lo)))
}

#[julia]
pub fn erfi(x: f64) -> f64 {
    tsci_specials::erfi(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erfi_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erfi(df64(hi, lo)))
}

#[julia]
pub fn dawsn(x: f64) -> f64 {
    tsci_specials::dawsn(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn dawsn_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::dawsn(df64(hi, lo)))
}

#[julia]
pub fn erfinv(x: f64) -> f64 {
    tsci_specials::erfinv(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erfinv_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erfinv(df64(hi, lo)))
}

#[julia]
pub fn erfcinv(x: f64) -> f64 {
    tsci_specials::erfcinv(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn erfcinv_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::erfcinv(df64(hi, lo)))
}

#[julia]
pub fn ndtr(x: f64) -> f64 {
    tsci_specials::ndtr(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ndtr_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ndtr(df64(hi, lo)))
}

#[julia]
pub fn log_ndtr(x: f64) -> f64 {
    tsci_specials::log_ndtr(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn log_ndtr_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::log_ndtr(df64(hi, lo)))
}

#[julia]
pub fn ndtri(x: f64) -> f64 {
    tsci_specials::ndtri(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ndtri_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ndtri(df64(hi, lo)))
}

#[julia]
pub fn ndtri_exp(x: f64) -> f64 {
    tsci_specials::ndtri_exp(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ndtri_exp_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ndtri_exp(df64(hi, lo)))
}

#[julia]
pub fn ber(x: f64) -> f64 {
    tsci_specials::ber(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ber_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ber(df64(hi, lo)))
}

#[julia]
pub fn bei(x: f64) -> f64 {
    tsci_specials::bei(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn bei_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::bei(df64(hi, lo)))
}

#[julia]
pub fn ker(x: f64) -> f64 {
    tsci_specials::ker(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ker_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ker(df64(hi, lo)))
}

#[julia]
pub fn kei(x: f64) -> f64 {
    tsci_specials::kei(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn kei_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::kei(df64(hi, lo)))
}

#[julia]
pub fn berp(x: f64) -> f64 {
    tsci_specials::berp(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn berp_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::berp(df64(hi, lo)))
}

#[julia]
pub fn beip(x: f64) -> f64 {
    tsci_specials::beip(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn beip_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::beip(df64(hi, lo)))
}

#[julia]
pub fn kerp(x: f64) -> f64 {
    tsci_specials::kerp(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn kerp_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::kerp(df64(hi, lo)))
}

#[julia]
pub fn keip(x: f64) -> f64 {
    tsci_specials::keip(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn keip_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::keip(df64(hi, lo)))
}

#[julia]
pub fn j0(x: f64) -> f64 {
    tsci_specials::j0(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn j0_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::j0(df64(hi, lo)))
}

#[julia]
pub fn j1(x: f64) -> f64 {
    tsci_specials::j1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn j1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::j1(df64(hi, lo)))
}

#[julia]
pub fn y0(x: f64) -> f64 {
    tsci_specials::y0(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn y0_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::y0(df64(hi, lo)))
}

#[julia]
pub fn y1(x: f64) -> f64 {
    tsci_specials::y1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn y1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::y1(df64(hi, lo)))
}

#[julia]
pub fn i0(x: f64) -> f64 {
    tsci_specials::i0(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn i0_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::i0(df64(hi, lo)))
}

#[julia]
pub fn i0e(x: f64) -> f64 {
    tsci_specials::i0e(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn i0e_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::i0e(df64(hi, lo)))
}

#[julia]
pub fn i1(x: f64) -> f64 {
    tsci_specials::i1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn i1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::i1(df64(hi, lo)))
}

#[julia]
pub fn i1e(x: f64) -> f64 {
    tsci_specials::i1e(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn i1e_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::i1e(df64(hi, lo)))
}

#[julia]
pub fn k0(x: f64) -> f64 {
    tsci_specials::k0(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn k0_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::k0(df64(hi, lo)))
}

#[julia]
pub fn k0e(x: f64) -> f64 {
    tsci_specials::k0e(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn k0e_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::k0e(df64(hi, lo)))
}

#[julia]
pub fn k1(x: f64) -> f64 {
    tsci_specials::k1(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn k1_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::k1(df64(hi, lo)))
}

#[julia]
pub fn k1e(x: f64) -> f64 {
    tsci_specials::k1e(x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn k1e_dd(hi: f64, lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::k1e(df64(hi, lo)))
}

#[julia]
pub fn ellipkinc(a: f64, b: f64) -> f64 {
    tsci_specials::ellipkinc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ellipkinc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ellipkinc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn ellipeinc(a: f64, b: f64) -> f64 {
    tsci_specials::ellipeinc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn ellipeinc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::ellipeinc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn elliprc(a: f64, b: f64) -> f64 {
    tsci_specials::elliprc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn elliprc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::elliprc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn agm(a: f64, b: f64) -> f64 {
    tsci_specials::agm(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn agm_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::agm(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn xlogy(a: f64, b: f64) -> f64 {
    tsci_specials::xlogy(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn xlogy_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::xlogy(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn xlog1py(a: f64, b: f64) -> f64 {
    tsci_specials::xlog1py(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn xlog1py_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::xlog1py(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn gammainc(a: f64, b: f64) -> f64 {
    tsci_specials::gammainc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gammainc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gammainc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn gammaincc(a: f64, b: f64) -> f64 {
    tsci_specials::gammaincc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gammaincc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gammaincc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn gammaincinv(a: f64, b: f64) -> f64 {
    tsci_specials::gammaincinv(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gammaincinv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gammaincinv(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn gammainccinv(a: f64, b: f64) -> f64 {
    tsci_specials::gammainccinv(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gammainccinv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gammainccinv(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn jv(a: f64, b: f64) -> f64 {
    tsci_specials::jv(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn jv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::jv(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn jve(a: f64, b: f64) -> f64 {
    tsci_specials::jve(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn jve_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::jve(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn iv_ratio(a: f64, b: f64) -> f64 {
    tsci_specials::iv_ratio(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn iv_ratio_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::iv_ratio(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn iv_ratio_c(a: f64, b: f64) -> f64 {
    tsci_specials::iv_ratio_c(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn iv_ratio_c_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::iv_ratio_c(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn hyp0f1(a: f64, b: f64) -> f64 {
    tsci_specials::hyp0f1(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn hyp0f1_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::hyp0f1(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn chdtr(a: f64, b: f64) -> f64 {
    tsci_specials::chdtr(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn chdtr_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::chdtr(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn chdtrc(a: f64, b: f64) -> f64 {
    tsci_specials::chdtrc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn chdtrc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::chdtrc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn chdtri(a: f64, b: f64) -> f64 {
    tsci_specials::chdtri(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn chdtri_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::chdtri(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn pdtr(a: f64, b: f64) -> f64 {
    tsci_specials::pdtr(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn pdtr_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::pdtr(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn pdtrc(a: f64, b: f64) -> f64 {
    tsci_specials::pdtrc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn pdtrc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::pdtrc(df64(a_hi, a_lo), df64(b_hi, b_lo)))
}

#[julia]
pub fn eval_chebyt(a: f64, b: f64) -> f64 {
    tsci_specials::eval_chebyt(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_chebyt_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_chebyt(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_chebyu(a: f64, b: f64) -> f64 {
    tsci_specials::eval_chebyu(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_chebyu_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_chebyu(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_chebyc(a: f64, b: f64) -> f64 {
    tsci_specials::eval_chebyc(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_chebyc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_chebyc(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_chebys(a: f64, b: f64) -> f64 {
    tsci_specials::eval_chebys(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_chebys_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_chebys(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_sh_chebyt(a: f64, b: f64) -> f64 {
    tsci_specials::eval_sh_chebyt(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_sh_chebyt_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_sh_chebyt(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_sh_chebyu(a: f64, b: f64) -> f64 {
    tsci_specials::eval_sh_chebyu(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_sh_chebyu_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_sh_chebyu(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_legendre(a: f64, b: f64) -> f64 {
    tsci_specials::eval_legendre(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_legendre_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_legendre(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_sh_legendre(a: f64, b: f64) -> f64 {
    tsci_specials::eval_sh_legendre(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_sh_legendre_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_sh_legendre(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn eval_laguerre(a: f64, b: f64) -> f64 {
    tsci_specials::eval_laguerre(a, b)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_laguerre_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_laguerre(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
    ))
}

#[julia]
pub fn elliprd(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::elliprd(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn elliprd_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::elliprd(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn elliprf(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::elliprf(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn elliprf_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::elliprf(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn elliprg(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::elliprg(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn elliprg_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::elliprg(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn radian(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::radian(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn radian_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::radian(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn besselpoly(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::besselpoly(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn besselpoly_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::besselpoly(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn hyp1f1(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::hyp1f1(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn hyp1f1_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::hyp1f1(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn hyperu(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::hyperu(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn hyperu_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::hyperu(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn betainc(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::betainc(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn betainc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::betainc(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn betaincc(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::betaincc(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn betaincc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::betaincc(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn betaincinv(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::betaincinv(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn betaincinv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::betaincinv(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn betainccinv(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::betainccinv(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn betainccinv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::betainccinv(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn eval_gegenbauer(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::eval_gegenbauer(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_gegenbauer_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_gegenbauer(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn eval_genlaguerre(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::eval_genlaguerre(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_genlaguerre_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_genlaguerre(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn pmv(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::pmv(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn pmv_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::pmv(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn fdtr(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::fdtr(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn fdtr_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::fdtr(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn fdtrc(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::fdtrc(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn fdtrc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::fdtrc(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn fdtri(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::fdtri(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn fdtri_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::fdtri(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn gdtr(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::gdtr(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gdtr_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gdtr(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn gdtrc(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::gdtrc(a, b, c)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn gdtrc_dd(a_hi: f64, a_lo: f64, b_hi: f64, b_lo: f64, c_hi: f64, c_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::gdtrc(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
    ))
}

#[julia]
pub fn elliprj(a: f64, b: f64, c: f64, d: f64) -> f64 {
    tsci_specials::elliprj(a, b, c, d)
}

#[julia]
#[allow(clippy::too_many_arguments)]
#[rustcall_owned_return(Dd)]
pub fn elliprj_dd(
    a_hi: f64,
    a_lo: f64,
    b_hi: f64,
    b_lo: f64,
    c_hi: f64,
    c_lo: f64,
    d_hi: f64,
    d_lo: f64,
) -> Dd {
    Dd::from_df64(tsci_specials::elliprj(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
        df64(d_hi, d_lo),
    ))
}

#[julia]
pub fn eval_jacobi(a: f64, b: f64, c: f64, d: f64) -> f64 {
    tsci_specials::eval_jacobi(a, b, c, d)
}

#[julia]
#[allow(clippy::too_many_arguments)]
#[rustcall_owned_return(Dd)]
pub fn eval_jacobi_dd(
    a_hi: f64,
    a_lo: f64,
    b_hi: f64,
    b_lo: f64,
    c_hi: f64,
    c_lo: f64,
    d_hi: f64,
    d_lo: f64,
) -> Dd {
    Dd::from_df64(tsci_specials::eval_jacobi(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
        df64(d_hi, d_lo),
    ))
}

#[julia]
pub fn eval_sh_jacobi(a: f64, b: f64, c: f64, d: f64) -> f64 {
    tsci_specials::eval_sh_jacobi(a, b, c, d)
}

#[julia]
#[allow(clippy::too_many_arguments)]
#[rustcall_owned_return(Dd)]
pub fn eval_sh_jacobi_dd(
    a_hi: f64,
    a_lo: f64,
    b_hi: f64,
    b_lo: f64,
    c_hi: f64,
    c_lo: f64,
    d_hi: f64,
    d_lo: f64,
) -> Dd {
    Dd::from_df64(tsci_specials::eval_sh_jacobi(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
        df64(d_hi, d_lo),
    ))
}

#[julia]
pub fn hyp2f1(a: f64, b: f64, c: f64, d: f64) -> f64 {
    tsci_specials::hyp2f1(a, b, c, d)
}

#[julia]
#[allow(clippy::too_many_arguments)]
#[rustcall_owned_return(Dd)]
pub fn hyp2f1_dd(
    a_hi: f64,
    a_lo: f64,
    b_hi: f64,
    b_lo: f64,
    c_hi: f64,
    c_lo: f64,
    d_hi: f64,
    d_lo: f64,
) -> Dd {
    Dd::from_df64(tsci_specials::hyp2f1(
        df64(a_hi, a_lo),
        df64(b_hi, b_lo),
        df64(c_hi, c_lo),
        df64(d_hi, d_lo),
    ))
}

#[julia]
pub fn expn(n: i64, x: f64) -> f64 {
    tsci_specials::expn(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn expn_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::expn(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn kn(n: i64, x: f64) -> f64 {
    tsci_specials::kn(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn kn_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::kn(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn yn(n: i64, x: f64) -> f64 {
    tsci_specials::yn(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn yn_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::yn(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn eval_hermite(n: i64, x: f64) -> f64 {
    tsci_specials::eval_hermite(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_hermite_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_hermite(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn eval_hermitenorm(n: i64, x: f64) -> f64 {
    tsci_specials::eval_hermitenorm(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn eval_hermitenorm_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::eval_hermitenorm(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn pdtri(n: i64, x: f64) -> f64 {
    tsci_specials::pdtri(n, x)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn pdtri_dd(n: i64, x_hi: f64, x_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::pdtri(n, df64(x_hi, x_lo)))
}

#[julia]
pub fn lambertw(x: f64, k: i64) -> f64 {
    tsci_specials::lambertw(x, k)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn lambertw_dd(x_hi: f64, x_lo: f64, k: i64) -> Dd {
    Dd::from_df64(tsci_specials::lambertw(df64(x_hi, x_lo), k))
}

#[julia]
pub fn bdtr(k: f64, n: i64, p: f64) -> f64 {
    tsci_specials::bdtr(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn bdtr_dd(k_hi: f64, k_lo: f64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::bdtr(df64(k_hi, k_lo), n, df64(p_hi, p_lo)))
}

#[julia]
pub fn bdtrc(k: f64, n: i64, p: f64) -> f64 {
    tsci_specials::bdtrc(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn bdtrc_dd(k_hi: f64, k_lo: f64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::bdtrc(df64(k_hi, k_lo), n, df64(p_hi, p_lo)))
}

#[julia]
pub fn bdtri(k: f64, n: i64, p: f64) -> f64 {
    tsci_specials::bdtri(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn bdtri_dd(k_hi: f64, k_lo: f64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::bdtri(df64(k_hi, k_lo), n, df64(p_hi, p_lo)))
}

#[julia]
pub fn nbdtr(k: i64, n: i64, p: f64) -> f64 {
    tsci_specials::nbdtr(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn nbdtr_dd(k: i64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::nbdtr(k, n, df64(p_hi, p_lo)))
}

#[julia]
pub fn nbdtrc(k: i64, n: i64, p: f64) -> f64 {
    tsci_specials::nbdtrc(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn nbdtrc_dd(k: i64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::nbdtrc(k, n, df64(p_hi, p_lo)))
}

#[julia]
pub fn nbdtri(k: i64, n: i64, p: f64) -> f64 {
    tsci_specials::nbdtri(k, n, p)
}

#[julia]
#[rustcall_owned_return(Dd)]
pub fn nbdtri_dd(k: i64, n: i64, p_hi: f64, p_lo: f64) -> Dd {
    Dd::from_df64(tsci_specials::nbdtri(k, n, df64(p_hi, p_lo)))
}

#[julia]
#[rustcall_owned_return(PairF64)]
pub fn sici(x: f64) -> PairF64 {
    let (first, second) = tsci_specials::sici(x);
    PairF64 { first, second }
}

#[julia]
#[rustcall_owned_return(PairDd)]
pub fn sici_dd(hi: f64, lo: f64) -> PairDd {
    let (a, b) = tsci_specials::sici(df64(hi, lo));
    PairDd {
        first_hi: a.hi(),
        first_lo: a.lo(),
        second_hi: b.hi(),
        second_lo: b.lo(),
    }
}

#[julia]
#[rustcall_owned_return(PairF64)]
pub fn shichi(x: f64) -> PairF64 {
    let (first, second) = tsci_specials::shichi(x);
    PairF64 { first, second }
}

#[julia]
#[rustcall_owned_return(PairDd)]
pub fn shichi_dd(hi: f64, lo: f64) -> PairDd {
    let (a, b) = tsci_specials::shichi(df64(hi, lo));
    PairDd {
        first_hi: a.hi(),
        first_lo: a.lo(),
        second_hi: b.hi(),
        second_lo: b.lo(),
    }
}

#[julia]
#[rustcall_owned_return(PairF64)]
pub fn fresnel(x: f64) -> PairF64 {
    let (first, second) = tsci_specials::fresnel(x);
    PairF64 { first, second }
}

#[julia]
#[rustcall_owned_return(PairDd)]
pub fn fresnel_dd(hi: f64, lo: f64) -> PairDd {
    let (a, b) = tsci_specials::fresnel(df64(hi, lo));
    PairDd {
        first_hi: a.hi(),
        first_lo: a.lo(),
        second_hi: b.hi(),
        second_lo: b.lo(),
    }
}

#[julia]
#[rustcall_owned_return(QuadF64)]
pub fn ellipj(u: f64, m: f64) -> QuadF64 {
    let (sn, cn, dn, ph) = tsci_specials::ellipj(u, m);
    QuadF64 { sn, cn, dn, ph }
}

#[julia]
#[rustcall_owned_return(QuadDd)]
pub fn ellipj_dd(u_hi: f64, u_lo: f64, m_hi: f64, m_lo: f64) -> QuadDd {
    let (sn, cn, dn, ph) = tsci_specials::ellipj(df64(u_hi, u_lo), df64(m_hi, m_lo));
    QuadDd {
        sn_hi: sn.hi(),
        sn_lo: sn.lo(),
        cn_hi: cn.hi(),
        cn_lo: cn.lo(),
        dn_hi: dn.hi(),
        dn_lo: dn.lo(),
        ph_hi: ph.hi(),
        ph_lo: ph.lo(),
    }
}

#[julia]
pub fn wrightomega(x: f64) -> f64 {
    tsci_specials::wrightomega(x)
}

#[julia]
pub fn kolmogorov(x: f64) -> f64 {
    tsci_specials::kolmogorov(x)
}

#[julia]
pub fn kolmogc(x: f64) -> f64 {
    tsci_specials::kolmogc(x)
}

#[julia]
pub fn kolmogp(x: f64) -> f64 {
    tsci_specials::kolmogp(x)
}

#[julia]
pub fn kolmogi(x: f64) -> f64 {
    tsci_specials::kolmogi(x)
}

#[julia]
pub fn kolmogci(x: f64) -> f64 {
    tsci_specials::kolmogci(x)
}

#[julia]
pub fn softplus(x: f64) -> f64 {
    tsci_specials::softplus(x)
}

#[julia]
pub fn entr(x: f64) -> f64 {
    tsci_specials::entr(x)
}

#[julia]
pub fn factorial(x: f64) -> f64 {
    tsci_specials::factorial(x)
}

#[julia]
pub fn owens_t(a: f64, b: f64) -> f64 {
    tsci_specials::owens_t(a, b)
}

#[julia]
pub fn powm1(a: f64, b: f64) -> f64 {
    tsci_specials::powm1(a, b)
}

#[julia]
pub fn stdtr(a: f64, b: f64) -> f64 {
    tsci_specials::stdtr(a, b)
}

#[julia]
pub fn stdtrit(a: f64, b: f64) -> f64 {
    tsci_specials::stdtrit(a, b)
}

#[julia]
pub fn stdtridf(a: f64, b: f64) -> f64 {
    tsci_specials::stdtridf(a, b)
}

#[julia]
pub fn perm(a: f64, b: f64) -> f64 {
    tsci_specials::perm(a, b)
}

#[julia]
pub fn rel_entr(a: f64, b: f64) -> f64 {
    tsci_specials::rel_entr(a, b)
}

#[julia]
pub fn kl_div(a: f64, b: f64) -> f64 {
    tsci_specials::kl_div(a, b)
}

#[julia]
pub fn huber(a: f64, b: f64) -> f64 {
    tsci_specials::huber(a, b)
}

#[julia]
pub fn pseudo_huber(a: f64, b: f64) -> f64 {
    tsci_specials::pseudo_huber(a, b)
}

#[julia]
pub fn diric(a: f64, b: f64) -> f64 {
    tsci_specials::diric(a, b)
}

#[julia]
pub fn voigt_profile(a: f64, b: f64, c: f64) -> f64 {
    tsci_specials::voigt_profile(a, b, c)
}

#[julia]
pub fn smirnov(n: i64, x: f64) -> f64 {
    tsci_specials::smirnov(n, x)
}

#[julia]
pub fn smirnovc(n: i64, x: f64) -> f64 {
    tsci_specials::smirnovc(n, x)
}

#[julia]
pub fn smirnovp(n: i64, x: f64) -> f64 {
    tsci_specials::smirnovp(n, x)
}

#[julia]
pub fn smirnovi(n: i64, x: f64) -> f64 {
    tsci_specials::smirnovi(n, x)
}

#[julia]
pub fn smirnovci(n: i64, x: f64) -> f64 {
    tsci_specials::smirnovci(n, x)
}

#[julia]
pub fn polygamma(n: usize, x: f64) -> f64 {
    tsci_specials::polygamma(n, x)
}

#[julia]
pub fn multigammaln(a: f64, d: usize) -> Result<f64, String> {
    tsci_specials::multigammaln(a, d).map_err(|error| error.to_string())
}

#[julia]
pub fn comb(n: f64, k: f64, repetition: bool) -> f64 {
    tsci_specials::comb(n, k, repetition)
}

#[julia]
pub fn factorial2(n: f64) -> Result<f64, String> {
    tsci_specials::factorial2(n).map_err(|error| error.to_string())
}

#[julia]
pub fn factorialk(n: f64, k: i64) -> Result<f64, String> {
    tsci_specials::factorialk(n, k).map_err(|error| error.to_string())
}

#[julia]
pub fn logsumexp(values: &[f64]) -> f64 {
    tsci_specials::logsumexp(values)
}

#[julia]
pub fn specials_softmax(values: &[f64], out: &mut [f64]) -> Result<bool, String> {
    let res = tsci_specials::softmax(values);
    if out.len() != res.len() {
        return Err(format!(
            "output buffer length {} does not match {}",
            out.len(),
            res.len()
        ));
    }
    out.copy_from_slice(&res);
    Ok(true)
}

#[julia]
pub fn specials_log_softmax(values: &[f64], out: &mut [f64]) -> Result<bool, String> {
    let res = tsci_specials::log_softmax(values);
    if out.len() != res.len() {
        return Err(format!(
            "output buffer length {} does not match {}",
            out.len(),
            res.len()
        ));
    }
    out.copy_from_slice(&res);
    Ok(true)
}

#[julia]
pub struct GaussRuleOutput {
    rule: GaussRule,
}

#[julia]
impl GaussRuleOutput {
    /// family_code: 0=legendre, 1=chebyt, 2=chebyu, 3=hermite, 4=hermitenorm,
    /// 5=laguerre, 6=genlaguerre(alpha), 7=jacobi(alpha, beta), 8=gegenbauer(alpha)
    #[julia]
    pub fn build(family_code: i32, n: usize, alpha: f64, beta: f64) -> Result<Self, String> {
        let rule = match family_code {
            0 => tsci_specials::roots_legendre(n),
            1 => tsci_specials::roots_chebyt(n),
            2 => tsci_specials::roots_chebyu(n),
            3 => tsci_specials::roots_hermite(n),
            4 => tsci_specials::roots_hermitenorm(n),
            5 => tsci_specials::roots_laguerre(n),
            6 => tsci_specials::roots_genlaguerre(n, alpha),
            7 => tsci_specials::roots_jacobi(n, alpha, beta),
            8 => tsci_specials::roots_gegenbauer(n, alpha),
            _ => return Err(format!("unsupported Gauss rule family code: {family_code}")),
        }
        .map_err(|error| error.to_string())?;
        Ok(Self { rule })
    }

    #[julia]
    pub fn len(&self) -> usize {
        self.rule.nodes().len()
    }

    #[julia]
    pub fn mu(&self) -> f64 {
        self.rule.mu()
    }

    #[julia]
    pub fn copy_rule(&self, nodes: &mut [f64], weights: &mut [f64]) {
        nodes.copy_from_slice(self.rule.nodes());
        weights.copy_from_slice(self.rule.weights());
    }
}
