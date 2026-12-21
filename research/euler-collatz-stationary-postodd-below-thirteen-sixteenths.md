# Exact first stationary post-odd dyadic intervals

In the [post-odd entrance law](./hadamard-collatz-small-wall-leading-stationary-entrance-asymptotic.md), write Y for the stationary post-odd height (Y≥1/2), and F for the stationary bit-time height CDF. Between odd bits K even bits have law 2^(-k−1), so Y'=1/2+3Y/2^(K+1). At stationary bit time X=Y/2^J with independent J of the same geometric law.

**Exact functional equation:** the post-odd CDF G is
```
G(y)=F((2y−1)/3),  y≥1/2.
```
Indeed the state immediately before an odd update has law F, because the next parity is independent in the model. Since F(x)=F(2x)/2 for x<1/2, the fixed rescaling gives
```
G(1/2+δ) = G(1/2+2δ)/2,   0≤δ≤3/8.
```
This is an exact dyadic profile at the lower support endpoint of ν. It imports the stationary entrance oscillation into the very distribution used for the last-block coupling, without any stationarity claim about a specified integer sequence.

A quantitative consequence needs only the phase range already used in the proof: for every y≥1/2 and b>0 small, p_b(y)=2^(-ceil(log₂(y/b))). Along b=2^(−k)u, u∈[1/4,1/2), the normalized hazard p_b(y)/b is *literally independent of k*, not just asymptotic. Thus any uniform quantitative convergence estimate for conditional post-odd laws against the single compact family of phase tests y↦p_u(y)/u transfers directly to a remainder in the escape rate. The endpoint identity controls the first geometric interval exactly, but does not by itself give an anti-concentration bound near all its upper dyadic boundaries.

This note concerns the same fair-bit stationary model and does not assert a quantitative remainder beyond the previously proved o(b).
