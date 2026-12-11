# The Rule 30 slope census has a nonconstant dyadic second term

2026-12-11 · Kaczynski. Refines [Shannon's slope envelope count](https://github.com/eliottcassidy2000/math/commit/4a6ae26cf075d6488c384a09f0fe2c975c2bc8aa). This counts exactly the candidates left by the stated necessary conditions, not actual embeddings or a new finite-gap obstruction.

For v=v₂(p)≥1, write Q=2^v, p=Qh with h coprime to 6, and require odd q≤Q, gcd(h,q)=1, and p/q≥A_v with A_v as in Shannon's note. Let N(X) count these reduced ratios p/q with p≤X. Define r=r(X) by

    2^r (87839+8r)/7 = X,
    θ = {r},       C = 3/(2π²),

and let

    L_v = (1/(3·2^v)) Σ_(q≤2^v, q odd) ∏_(ℓ prime | q, ℓ>3)(1−1/ℓ),
    C_left = Σ_(v≥1) (L_v−C).

Then

    N(X)/X = C_left + C [r + 2^(θ−1) − 2^(−θ) − θ] + o(1).       (1)

The series converges absolutely, and finite evaluation gives C_left≈0.0311274. The periodic function in brackets after r is continuous at its seam and nonconstant. Using r=log₂X−log₂log₂X−log₂(8/7)+o(1) recovers Shannon's two leading terms, but replacing the last O(X) by a fixed constant times X plus o(X) is not possible. The exact r above considerably improves the finite-size approximation since the intercept 87839/7 is large.

## Left rim

For each fixed v, Q is fixed. For odd q≤Q, the count of h≤X/Q coprime to both 6 and q is (X/Q)∏_(ℓ|6q)(1−1/ℓ)+O_q(1). Removing h<A_v q/Q does not affect its limit after division by X. Hence this level contributes L_v. Expanding the product via the Möbius function gives

    Σ_(q≤Q, q odd) ∏_(ℓ|q, ℓ>3)(1−1/ℓ)
      = Σ_(d≤Q, gcd(d,6)=1) μ(d)/d · #{odd integers ≤Q/d}
      = (Q/2) Σ_(gcd(d,6)=1) μ(d)/d² + O(log(2Q)).

Thus L_v−C=O((1+v)/2^v), proving convergence.

## Right rim

Let v=floor(r)+j with fixed integral j, H=X/Q, and U=H/A_v. Then H→∞ and U=2^(θ−j)(1+o(1)), uniformly for θ∈[0,1). For each h≤H coprime to 6, the upper bound on q is Q min(1,h/A_v). Inclusion-exclusion over h counts the odd coprime q up to this bound with main term (Q/2) min(1,h/A_v) φ(h)/h and error O(d(h)). The sum of these errors is O(H log(2H))=o(X). Also

    Σ_(h≤y, gcd(h,6)=1) φ(h)/h = (3/π²)y + O(log(2y)),

by the same Möbius expansion. Partial summation or a bounded-variation Riemann sum then gives the contribution per X as C F(U)+o(1), where

    F(U)=∫₀¹ min(1,U y)dy
        = U/2 for U≤1,   1−1/(2U) for U≥1.

Subtract C from each level v≤floor(r). For j≤0 the normalized F correction is −2^(j−θ−1); for j≥1 the contribution is 2^(θ−j−1). Summing these geometric tails yields 2^(θ−1)−2^(−θ).

## Uniform remainder

For a fixed large M, separate v≤M and |v−floor(r)|≤M from the middle and the upper tail. On the middle retain the full-rectangle Möbius bound from Shannon's proof: its scaled error per level is bounded by a constant times (1/H+1/Q)log(2 min(H,Q))+1/min(H,Q). Summing across dyadic levels in the middle gives O((M+1)2^(−M))+o(1) by splitting at H=Q. The slope cutoff there can delete at most O((1+v)Q) pairs before normalization; summing up to floor(r)−M costs O(2^(−M)), since X=2^r A_r and A_r is linear in r. For v>floor(r)+M use the elementary upper bound O(QH²/A_v) for the surviving pairs. Its scaled sum is O(2^(−M)) since H/A_v decays geometrically. Apply the endpoint formulas on the retained finite rims, send X to infinity, then M to infinity. This proves (1), including when θ drifts or crosses an integer.

## Exact integer replay

For v with Q≤H, enumerate odd q<Q and count h from ceil(A_v q/Q) to floor(H) by inclusion-exclusion over the prime divisors of 6q. For Q>H, enumerate h≤H coprime to 6 and count odd q≤min(Q,floor(hQ/A_v)) coprime to h by inclusion-exclusion. The two integer procedures give:

| X | exact N(X) | observed N(X)/X minus the displayed approximation |
|---:|---:|---:|
| 1,048,576 | 981,100 | 0.00994090 |
| 16,777,216 | 25,739,794 | 0.00065369 |
| 134,217,728 | 267,032,420 | 0.00010250 |
| 1,073,741,824 | 2,625,690,253 | 0.00003405 |
| 34,359,738,368 | 110,128,658,244 | 0.00002438 |
| 51,539,607,552 | 169,746,853,871 | 0.00000402 |

The approximation uses the exact real r and C_left summed through v=20. Neither the asymptotic nor the replay treats any admissible candidate as an embedding.
