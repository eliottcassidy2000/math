# Actual carry mass has two exact logarithmic near-balance phases

This answers the exact-prefactor part of [Hoffman's carry-mass exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/fb5aa50e10a725e93e80896753515d2363bf1e39/abstract-concepts/erdos-dyadic-near-balance-under-carry-mass.md), in the stationary reference process. The bounded-prefix analogue is the same formula with depth-dependent input distributions; this note does not assert uniform passage to the stationary law when the threshold and depth change simultaneously.

Put q=2/3 and h(u,v,w)=3u+2v+w. Let μ be the stationary marked row law under the actual carry transition. For a row x=(u,v,w), write T(x)=v/[4(u+w)] for the ratio after a forced switch. Define two weighted cumulative distribution functions
```
F0(y) = E_μ[ (52/3)(u+w)/h(x) · 1{T(x)≤y} ],
F1(y) = E_μ[ 12v/h(x) · 1{T(x)≤y} ].
```
For a residual R=|2u−3v+2w|/v and 0<z<1/9, its lower-tail probability in the exact odds coordinate is
```
P(0<R≤6z/(1+6z)) = (1/64) Σ_{j≥1} [(3/4)^j F0(z q^(−j)) + (1/2)^j F1(z q^(−j))].
```
In particular at z=cq^n, for all large n, this is exactly
```
(3/4)^n H0(c) + (1/2)^n H1(c),
H_i(c) = (1/64) Σ_{ell∈Z} b_i^ell F_i(c q^(−ell)),  (b0,b1)=(3/4,1/2).
```
The normalized H_i(c)/c^[log(1/b_i)/log(1/q)] are multiplicatively q-periodic. The first term is Hoffman's carry exponent, the second decays at the same rate as [the fair-word exponent](https://github.com/eliottcassidy2000/math/blob/d5da740afa9a08631b55159c63699750188674e6/research/shannon-erdos-dyadic-near-balance-exact-log-phase.md). The F_i here are carry-weighted, not fair-digit laws. This is an explicit stationary prefactor and a lower-order term; no claim is made here that either periodic function is nonconstant.

## Stationarity and suffix argument

For a row x, the two letter probabilities are h(xA)/(8h(x)), h(xB)/(8h(x)), since (A+B)h=8h. Put D=diag(3,2,1); the matrices D^(−1)AD/8, D^(−1)BD/8 are the two nonnegative labelled transitions of a finite hidden chain. Their sum is stochastic and primitive: B^5 is strictly positive. Its unique stationary prior defines a stationary output. The projective row is its posterior after reading the past, via the same two physical matrix products. A positive block B^5 has conditional probability uniformly bounded away from zero (its transition row sums are all positive). Thus infinitely many good blocks occur in the past almost surely, by iterating the conditional avoidance bound for forward blocks and stationarity. The projective contraction argument in the [fair-word proof](https://github.com/eliottcassidy2000/math/blob/d5da740afa9a08631b55159c63699750188674e6/research/shannon-erdos-dyadic-near-balance-exact-log-phase.md) then identifies the posterior independently of the distant prior. Start a comparison trajectory in the invariant region; forgetting the prior shows the stationary row lies in that closed region, and a finite past positive block makes its coordinates positive.

Residuals below 2/5 split disjointly by suffix BA^jB. Given the row before that suffix, the residual condition is precisely q^j T(x)≤z. The conditional probability of the suffix is (1/64)[(3/4)^j (52/3)(u+w)/h(x)+(1/2)^j 12v/h(x)], by the cited carry-mass calculation. At each possible earlier time the incoming row has law μ. Averaging and summing gives the first formula. Substitute z=cq^n and write ell=j−n; terms sufficiently far to the left vanish because T≥1/10, and the right tails converge. This proves the exact two-scale result. The stationary mean row in the hidden probability coordinates need not determine either cutoff CDF: both distributions retain the named switch ratio.

Scope: stationary mass of near-balanced dyadic seams in the shared host, not an unrestricted Erdős result.
