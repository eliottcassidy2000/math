# Joint Gilbreath depth gain has an exact Pascal Gram matrix

Take the same derivative-plus-read-noise input norm as in the [sharp single-depth bound](https://github.com/eliottcassidy2000/math/blob/a6972797489dcd9be92aa77ee1286337b74277c1/research/gilbreath-marked-all-depth-sharp-derivative-and-read-noise-gain.md). Use sites t_0<...<t_K with gaps h_j, and read any nonempty set of leading depths I contained in {1,...,K}. The exact worst-case squared amplification into the Euclidean norm of the vector of changes is the largest eigenvalue of the following nonnegative-entry Gram matrix on I:
```
G_(k,l) = sum_j h_j binom(k−1,j)binom(l−1,j)
        + λ sum_i binom(k,i)binom(l,i).
```
Out-of-range binomial coefficients are zero. This uses *one* perturbation of the same named input word, not independent perturbations of different output rows.

## Exactness for the nonlinear pyramid

On an affine region, integrate u′ across each original gap and use the separate integer read errors. Dividing the integrals by sqrt(h_j) and the read errors by sqrt(λ) gives a Euclidean input vector of norm at most one (ignore the noise coordinates if λ=0). The single-depth path count bounds the Jacobian entrywise in absolute value by a matrix M with rows
```
( sqrt(h_j) binom(k−1,j) )_j  concatenated with  ( sqrt(λ) binom(k,i) )_i.
```
For each region this gives norm at most ||M||, since |Bv|≤M|v| coordinatewise. Joining two inputs by a straight segment and integrating the derivative proves the same bound for the full piecewise linear operator. At the exponential reference word every forward difference is positive. On that region the Jacobian is M up to independent row, gap-column, and noise-column signs: the gap coefficients alternate by k−1−j and sample coefficients by k−i. This realizes the bound, scaling the baseline high enough that an extremizing perturbation stays on its region. Thus squaring gives the stated Gram spectrum.

## Equally spaced sites: the 4/3 is sharp in the limit

For a common gap h, Vandermonde gives
```
G_(k,l)=h binom(k+l−2,k−1)+λ binom(k+l,k).
```
Take all depths 1 through K. Divide this matrix by G_(K,K), the squared amplification for the last row alone. For fixed offsets a,b≥0, its (K−a,K−b) entry tends to 2^(−a−b), by consecutive binomial ratios. Every fixed bottom-right block therefore tends to a rank-one matrix whose top eigenvalue tends, as the block grows, to sum_(a≥0)4^(-a)=4/3. This gives a lower bound on the full limiting eigenvalue. Conversely the trace gives an upper bound tending to 4/3: ratios of successive central binomials downward are at most 1/2, so the diagonal ratios are dominated by 2^(-a), while each fixed ratio tends to 4^(-a). Hence the exact limit of the **squared** joint-to-single gain is 4/3, or 2/sqrt(3) for the gain itself. Monitoring every prior depth adds a bounded overhead, not a new exponential factor. If λ=0 and one pins both endpoints, omit depth one and the same exact Gram claim holds on equally spaced sites: all remaining extremal signed gap rows are perpendicular to the constant vector, so their maximizing perturbation can be chosen with both pinned values zero.

This is a comparison with the earlier Petersen collar 4/3, not an equality of metrics. Here the ratio is squared and comes from a depth-offset geometric sum. The determinant/Gram viewpoint also echoes the [Ferrers cycle read](https://github.com/eliottcassidy2000/math/blob/2bc66772ca26695647d9de1cb47338f334190c37/research/pollock-sentinel-cycle-polynomial-positive-min-kernel.md): cross terms appear only after retaining the same named input. Neither the exponential extremizer nor the input budget asserts smoothness or a prime arithmetic estimate.
