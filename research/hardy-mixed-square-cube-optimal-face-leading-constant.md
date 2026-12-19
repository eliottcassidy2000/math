# Exact leading constants for mixed square/cube powerful-part tests

The [mixed-layer fractional-cover theorem](https://github.com/eliottcassidy2000/math/blob/04e91de7ba9ffcad5d9129945316bf0a3c011220/research/erdos-powerful-pattern-mixed-square-cube-cover.md) gives the power exponent. The [forced-zero face argument](https://github.com/eliottcassidy2000/math/blob/136ce82abb45bd90c8899dd282650f72c5dd7b63/research/hardy-powerful-tests-forced-zero-face-discrete-constant.md) also gives the full leading constant and conditional geometry, including when one layer's optimal log share is zero.

Split each site's powerful part into an exact-square register S (keep only p² with valuation exactly two) and a cubic-core register C (keep full p^a with a>=3). A square-powerful test reads both, a cubic-powerful test reads C. Use the incidence matrix A across these site/register pairs and thresholds b. Assign r_j=2 to S and r_j=3 to C, and cost c_j=1−1/r_j. Put

    τ=min{c·x : x≥0, Ax≥b},  F={x≥0 : Ax≥b, c·x=τ}.

Write G for coordinates positive somewhere on F, Z for coordinates forced to zero, d=dim F, W=span(F−F) in R^G, and J for the rows tight on all of F. For discrete zero-share registers V define

    K(V)={v∈W^⊥ : (A_G v)_J >= −(A_Z log V)_J},
    I(V)=∫_(K(V)) exp(−c_G·v) dv.

Extract carriers only on G by multiplying the local moment by ∏_(j∈G)(1−p^(−r_j+r_j z_j)). Evaluate its Euler product at c_G with zero exponents on Z to get H_G. Let Q be the primewise Haar law on Z tilted by the powered moment ∏_(j∈G) X_(j,p)^(c_j), normalized prime by prime. The exact natural-density equivalent is

    T^(−τ) (log T)^d · Vol_d(F) H_G (∏_(j∈G)1/r_j) E_Q I(V).

The scaled log shares converge to uniform volume on F, independently of the discrete Z and normal marks. The latter have the Q-law biased by I, then the normalized exponential on K(V). No independence across layers at the same prime is assumed.

## Why different carriers still work together

At a prime larger than the offset diameter, at most one site has a retained valuation and that contribution is in exactly one layer. Its leading monomial has exponent r_j and coefficient (1−1/p)p^(−r_j). At the critical cost c_j, removing that monomial cancels the term of size 1/p. The leftover cubic-register valuation four, for example, is O(p^(-4/3)) there. All higher terms and products are summable with a sufficiently small increase of each extracted exponent beyond c_j. For unextracted registers the exponent is chosen strictly below c_j; their leading terms are already summable. Fixed small primes have at most one unbounded site valuation and all the chosen exponents remain below 1. This gives the same absolute signed correction as in the square-only proof.

The continuous form of a carrier b^(−r_j) at register value u b^(r_j) is (1/r_j) u^(c_j) exp(−c_j y)dy for y=log(u b^(r_j)). The rectangular cell bounds and dominated-convergence proof are unchanged. To get a uniform moment margin on Z, lower every Z cost slightly without changing the optimal face's minimum. Complementary slackness yields a dual vector with a strict margin against each original Z cost. Blending that resulting bound with coercivity of the normal cone gives c_G·v>=ε′||v||−∑_(j∈Z)(c_j−δ)log V_j, where δ>0. This supplies exactly the absolute moment used above, and justifies summing the signed correction and taking the marked limits.

## Example: the two-log regime with one shared window

For k sites, require the square-powerful product >=T and its cubic product >=T^λ, where 0<λ<1. The minimum cost is 1/2+λ/6. Both layer budgets are positive: they sum to 1−λ and λ. On the cover face their allocations are independently uniform on their respective k-coordinate simplices. The exact constant multiplying T^(−1/2−λ/6) (log T)^(2k−2) is

    12 H_G (1−λ)^(k−1) λ^(k−1) / [6^k ((k−1)!)²].

Indeed use layer sums x and y in log units and excesses U=x+y−log T, V=y−λ log T. Their Jacobian is one and their extra cost is U/2+V/6. The layer simplex measures contribute (1−λ)^(k−1)λ^(k−1)/((k−1)!)² and carrier factors 6^(-k). The two overshoots therefore tend to independent exponentials of rates 1/2 and 1/6, independent of both allocations. This matches the known two-log scalar tail but also specifies the full split and overshoot law. The endpoint regimes λ=0,1 are different faces; the general mixed formula above keeps the corresponding layer discrete where appropriate.

This is natural density with fixed tests and exact integer marks, not a pointwise bound for Erdős #367/#935.
