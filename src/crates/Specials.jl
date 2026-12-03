module Specials

using MultiFloats: Float64x2
using ..TenferroSci: Bindings

export gamma, lgamma, gammasgn, rgamma, digamma, zeta, beta, lbeta, poch,
    lgam1p, binom, zetac, trigamma, digammainv, gen_harmonic, stirling2,
    Float64x2

public Df64

include("Specials/df64.jl")
include("Specials/functions.jl")
include("Specials/multifloats.jl")

end # module Specials
