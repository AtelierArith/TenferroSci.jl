module Specials

using MultiFloats: Float64x2
using ..TenferroSci: Bindings

# Functions exported by `TenferroSci.Specials` (and re-exported by `TenferroSci`).
# Functions whose names collide with `Base` (`sinpi`, `cospi`, `exp2`, `exp10`,
# `cbrt`, `expm1`, `log1p`, `factorial`) are marked `public` below instead.
export gamma, lgamma, gammasgn, rgamma, digamma, zeta, beta, lbeta, poch,
    lgam1p, binom, zetac, trigamma, digammainv, gen_harmonic, stirling2,
    Float64x2,
    ellipk, ellipkm1, ellipe, ellipkinc, ellipeinc, ellipj,
    elliprc, elliprd, elliprf, elliprg, elliprj, agm,
    cosm1, log1pmx, exprel, exp1, expi, scaled_exp1, expn, sici, shichi,
    spence, lambertw, xlogy, xlog1py, logit, expit, log_expit,
    sindg, cosdg, tandg, cotdg, radian, powm1,
    erf, erfc, erfcx, erfi, dawsn, voigt_profile, erfinv, erfcinv,
    ndtr, log_ndtr, ndtri, ndtri_exp, owens_t, fresnel,
    ber, bei, ker, kei, berp, beip, kerp, keip,
    j0, j1, y0, y1, i0, i0e, i1, i1e, k0, k0e, k1, k1e, kn, yn,
    jv, jve, iv_ratio, iv_ratio_c, besselpoly,
    hyp0f1, hyp1f1, hyperu, hyp2f1,
    gammainc, gammaincc, gammaincinv, gammainccinv,
    betainc, betaincc, betaincinv, betainccinv,
    polygamma, multigammaln, wrightomega,
    eval_jacobi, eval_sh_jacobi, eval_gegenbauer, eval_chebyt, eval_chebyu,
    eval_chebyc, eval_chebys, eval_sh_chebyt, eval_sh_chebyu,
    eval_legendre, eval_sh_legendre, eval_laguerre, eval_genlaguerre,
    eval_hermite, eval_hermitenorm, pmv,
    chdtr, chdtrc, chdtri, pdtr, pdtrc, pdtri,
    bdtr, bdtrc, bdtri, nbdtr, nbdtrc, nbdtri,
    fdtr, fdtrc, fdtri, gdtr, gdtrc, stdtr, stdtrit, stdtridf,
    kolmogorov, kolmogc, kolmogp, kolmogi, kolmogci,
    smirnov, smirnovc, smirnovp, smirnovi, smirnovci,
    logsumexp, softmax, log_softmax, softplus,
    comb, perm, factorial2, factorialk,
    entr, rel_entr, kl_div, huber, pseudo_huber, diric,
    roots_legendre, roots_chebyt, roots_chebyu, roots_hermite,
    roots_hermitenorm, roots_laguerre, roots_genlaguerre,
    roots_jacobi, roots_gegenbauer

public Df64, sinpi, cospi, exp2, exp10, cbrt, expm1, log1p, factorial

include("Specials/df64.jl")
include("Specials/functions.jl")
include("Specials/multifloats.jl")
include("Specials/extra.jl")

end # module Specials
