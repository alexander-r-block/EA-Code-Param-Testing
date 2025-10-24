#=
# ### This code is to check the EA code parameters from https://eprint.iacr.org/2024/1871
#
### Here, we check the consistency between Equations (7) (page 15) and (11) (page 18) and the parameters
### generated in Section 6. Parameters are listed in these comments and in the variables below.
###
### Params:
###     n = 2^10 (message length)
###     rate = 1/2
###     N = n/R = 2^11 (codeword length)
###     delta = 1/10 (distance)
###     eps = 0.1 (constant for the expander graph) < 1/2
###     beta = 2 (constant for the expander graph)
###     gamma = 18 (taken from the rust code artifact)
###     t = gamma*log2(N)
###     c = (1-2*eps) (constant representing expansion factor; weight r -> weight r*c*t under expander; see page 14 above Equation (5))
=#

using MutableArithmetics
const MA = MutableArithmetics

using Transducers

const n::BigInt = 2^10 # message length
const delta::Rational{BigInt} = 1//10 # distance
const rate::Rational{BigInt} = 1/2 # rate
const beta::Rational{BigInt} = 2//1 # constant for expander
const gamma::BigInt = 18 # constant for exapnder
const eps::Rational{BigInt} = 1//10 # constant for expander

const N::BigInt = ceil(BigInt,n // rate) # codeword length
const t::BigInt = floor(BigInt, gamma*log2(N)) # expander parameter
const dN::BigInt = floor(BigInt, N * delta) # output weight upper bound delta*N
const twodN::BigInt = floor(BigInt, 2*N*delta) # summation over w: upper bound of 2*delta*N
const ct::BigInt = floor(BigInt, (1-2*eps)*t) # expansion factor for expander matrix E1
const beta_n_t::BigInt = floor(BigInt, beta*n / t) # upper bound on input weights for matrix E1

## This function represents the numerator of the innermost summation of Equations (7) and (11).
## Note that the denominator of the innermost summation term does not depend on the summation
## over i.
function weight_num_i(w::BigInt, h::BigInt, i::BigInt)::BigInt
    return MA.mul(binomial(big(N-h),floor(BigInt, (w-i)/2)),binomial(big(h-1), ceil(BigInt, (w-i)/2)-1),binomial(big(h-ceil(BigInt, (w-i)/2)), big(i)))
end

function weight_num_sum(w::BigInt, h::BigInt)::BigInt
    if(h == 0 && w == 0)
        return one(BigInt)
    end
    if(h < 0 || w < 0 || h < ceil(BigInt, w/2))
        return zero(BigInt)
    end
    return foldl(+, [weight_num_i(w,h,i) for i in zero(BigInt):(w-1)]; init=zero(BigInt))
end

function h_sum(w::BigInt)::Rational{BigInt}
    denom::BigInt = binomial(N,w)
    ## summation from h = ceil(w/2) to delta*N
    return foldl(+, [weight_num_sum(w,h) for h in ceil(BigInt, w/2):dN]; init=zero(BigInt))//denom
end

function w_sum(r::BigInt)::Rational{BigInt}
    coeff::BigInt = binomial(n,r)
    ## {n \choose r} * sum over w = rct to 2*delta*N
    return MA.mul(coeff,foldl(+, [h_sum(w) for w in ct*r:twodN]; init=zero(BigInt)))
end

## This is the full representation of Equation (7) using the equations above.
# sum over r = 1 to beta*n / t
function calc_prob_1()::BigFloat
    return BigFloat(foldl(+, [w_sum(r) for r in big(1):beta_n_t]; init=zero(BigInt)))
end

## This is the full representation of Equation (1) using the equations above.
# sum over r = beta*n / t to n
function calc_prob_2()::BigFloat
    return BigFloat(foldl(+, [w_sum(r) for r in beta_n_t:n]; init=zero(BigInt)))
end
