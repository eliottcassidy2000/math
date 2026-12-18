# How many algebraic evaluations can conceal a fractional density?

For the single monomial phase q(x)=x^d, d≥2, on [0,1], write
I_l(z)=∫_0^1 exp(z x^d) d(x^l) for l≥1. Work over the algebraic numbers. An endpoint correction at a sample ξ≠0 is an arbitrary linear combination of 1 and exp(ξ), with algebraic coefficients allowed to depend on ξ. This last qualification matters: this note does not require one common correction at every sample.

## Exact rank and first fractional escape

Let ξ_1,…,ξ_k be distinct nonzero algebraic numbers, and allow primitives A of degree ≤L, modulo constants. For r=1,…,d−1 put c_r=max(0,1+floor((L−r)/d)). The space of primitives whose integrals can be canceled by endpoint corrections at all k samples has dimension

    floor(L/d) + Σ_(r=1)^(d−1) max(0,c_r−k).

The floor(L/d) summand consists of polynomial densities in the variable t=x^d. The first degree permitting a genuinely nonpolynomial pushed-forward density is **kd+1**, uniformly in the sample locations. At that degree there is only one fractional direction up to scale and addition of the polynomial densities. In particular the endpoint-only first boundary L=d cannot be extended even to L=d+1 at one sample.

For example, when d=2 and ξ=1, the primitive A=x+(2/3)x³ gives an integral equal to e at z=1, because d(e^(x²)x)=e^(x²)dA. Its pushed-forward density is (1/2)t^(−1/2)+t^(1/2), not constant or polynomial. The full function is not an endpoint exponential sum divided by z: multiplying by z would force the density to be constant by uniqueness of the Laplace transform on [0,1] (or by integration by parts on every interior subinterval in the distributional transform). More directly it has a nonzero half-integer power at z→−∞.

## Proof

Put w=−1/z and α=r/d. Integration by parts yields

    I_d=(e^z−1)/z,
    I_l=(l/d)(e^z−I_(l−d))/z               (l>d).

The coefficient of I_r in I_(r+jd), after discarding endpoint terms over the rational-function field, is w^j (α+1)…(α+j), with the empty product equal to 1. The discarded terms really specialize at every nonzero algebraic ξ to algebraic combinations of 1 and exp(ξ). Thus the coefficients in the r-th channel form an arbitrary polynomial P_r(w) of degree <c_r; different r have disjoint input coefficients. The l divisible by d form the polynomial-density sector and have no such fractional coefficients.

The functions 1,e^z,I_1,…,I_(d−1) are linearly independent over the rational-function field. After clearing denominators, let z=−X tend to negative infinity. For 0<α<1, the gamma integral on the positive real axis gives I_r(−X)=Γ(1+α)X^(−α)+O(e^(−X)/X); the fractional exponents modulo integers are pairwise distinct and also distinct from the powers of a polynomial multiplying 1. The largest remaining power cannot cancel. Removing the polynomial multipliers successively leaves only the multiplier of e^z, which must also vanish.

These functions are E-functions: the exponential Taylor coefficients of I_r are r/(r+dm), which have geometric common-denominator bounds by lcm(1,…,r+dM), and are bounded in every embedding. They satisfy a first-order rational system with no finite singularity outside 0; explicitly z I'_r=(r/d)(e^z−I_r). The [Siegel–Shidlovskii lifting theorem in Beukers’s formulation](https://annals.math.princeton.edu/2006/163-1/p08) therefore transfers the linear independence to each ξ_i. In particular there is no additional evaluated relation after specialization, even though endpoint corrections can have new coefficients at each ξ_i.

The exact requirement is therefore P_r(−1/ξ_i)=0 for each r and i. Distinct sample positions give a Vandermonde system of rank min(c_r,k), proving the dimension formula. At L=kd+1 take P_1(w)=∏_i(w+1/ξ_i) and all other fractional channels zero. The nonzero density remains a sum of genuinely fractional monomials. Since each exponential function under consideration is entire, all rational intermediate decompositions are used only away from zero.

## What the earlier mechanisms retain

- [First critical pole order](https://github.com/eliottcassidy2000/abstract-structures/blob/4816f97dad29b93ff1d7a536b05dc661bebb5c89/abstract-concepts/exponential-integral-borel-pole-threshold-affine-residue.md) and [the many-pole extension](https://github.com/eliottcassidy2000/math/blob/86041e84d011d3a8b7f43d456c456e4571c2f922/research/exponential-integral-many-poles-exact-critical-boundary.md): degree d already gives the boundary correction. One extra degree introduces a new fractional channel, not a new physical endpoint.
- [Endpoint inertia](https://github.com/eliottcassidy2000/abstract-structures/blob/80c60a608b2f45dc71888a1893bdaff51465866a/abstract-concepts/exponential-platonic-endpoint-inertia-rank.md): a full rotation average erases each nontrivial character. The single real lift used here retains them by their distinct fractional exponents at the critical endpoint.
- [Chorded Young boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/b1d9b04f788c39786b7116abc80f325577d31d5d/abstract-concepts/chorded-young-gauss-octant-collatz-height.md): keeping a boundary count is different from keeping the state behind the boundary. Here the distinction is exact: named endpoint corrections remove only the two exponential coordinates; samples constrain the remaining channels by interpolation. This is not a descent result for Collatz or a run bound for actual prime differences.
