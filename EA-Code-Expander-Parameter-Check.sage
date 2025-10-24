### This code is to check the EA code parameters from https://eprint.iacr.org/2024/1871

### Here, we check the consistency between Equations (7) (page 15) and (11) (page 18) and the parameters
### generated in Section 6. Parameters are listed in these comments and in the variables below.
###
### Params:
###     n = 2^10 (message length)
###     R = 1/2 (rate)
###     N = n/R = 2^11 (codeword length)
###     delta = 1/10 (distance)
###     eps = 0.1 (constant for the expander graph) < 1/2
###     beta = 2 (constant for the expander graph)
###     gamma = 18 (taken from the rust code artifact)
###     t = gamma*log2(N)
###     c = (1-2*eps) (constant representing expansion factor; weight r -> weight r*c*t under expander; see page 14 above Equation (5))

RR = RealField(1000) ## sets the precision of floating point to be 1000 bits

def log2(x): return log(x,2) ## binary log

n = 2^10 # message length
delta = 1/10 # distance
R = 1/2 # rate
beta = 2 # constant for expander
gamma = 18 # constant for expander
eps = 0.1 # constant for expander < 1/2

N = n/R # codeword length
t = floor(gamma*log2(N)) # expander parameter
ct = floor((1-2*eps)*t) # expansion factor for expander matrix E1
beta_n_t = floor(beta * n / t) # upper bound on input weights for matrix E1

dN = floor(delta * N) # output weight upper bound delta*N
twodN = floor(2*delta*N) # summation over w: upper bound of 2*delta*N

## This function represents the numerator of the innermost summation of Equations (7) and (11).
## Note that the denominator of the innermost summation term does not depend on the summation
## over i.
@parallel
def weight_num_i(w,h,i):
    return binomial(N-h, floor((w-i)/2))*binomial(h-1, ceil((w-i)/2)-1)*binomial(h-ceil((w-i)/2), i)
    
@parallel
def weight_num(w, h):
    if(h == 0 and w == 0):
        return 1
    if(h < ceil(w/2) or h < 0 or w < 0):
        return 0
    return reduce(lambda x,i: x+weight_num_i(w,h,i), range(0,w), 0)

@parallel
def h_sum(w):
    denom = binomial(N,w)
    ## summation from h = ceil(w/2) to delta*N
    return reduce(lambda x,h: x+weight_num(w,h), range(ceil(w/2), min(dN, N)+1), 0)/denom

@parallel
def w_sum(r):
    coeff = binomial(n,r)
    ## {n \choose r} * sum over w = rct to 2*delta*N
    return coeff*reduce(lambda x,w: x+h_sum(w), range(ct*r, min(twodN, N)+1), 0)


## This is the full representation of Equation (7) using the equations above.
# sum over r = 1 to beta*n / t
S1 = reduce(lambda x,r: x+w_sum(r), range(1,beta_n_t+1), 0)

## This is the full representation of Equation (1) using the equations above.
# sum over r = beta*n / t to n
S2 = reduce(lambda x,r: x+w_sum(r), range(beta_n_t, n+1), 0)

print(RR(S1).str(base=2,digits=11)) # print S1 in base 2 scientific notation with 11 decimal points
print(RR(S2).str(base=2,digits=11)) # print S2 in base 2 scentific notation with 11 decimal points

## Uncomment below to see values in base 10 scientific notation (i.e., standard scientific notation)
# print(RR(S1))
# print(RR(S2))
