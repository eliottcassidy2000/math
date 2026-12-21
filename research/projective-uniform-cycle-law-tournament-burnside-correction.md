# Uniform full-cycle gluing law and a tournament Burnside readout

This extends [Euler's fixed-rank full permutation theorem](https://github.com/eliottcassidy2000/math/blob/aa222ce0627c7f7d140dd6bb7d1f31642b1b3d69/research/euler-projective-scalar-clock-full-permutation-law.md) and the [full scalar-clock derangement law](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/projective-four-gluing-all-order-scalar-clock.md). The new comparison is uniform in the half-dimension m, with the entire first-order signed correction; no assumption of an arithmetic F_1 surface is made.

## 1. Exact primary mass is a tower of monic polynomial layers

For T self-adjoint on a 2m-dimensional symplectic space over F_q, the half-characteristic polynomial is the square root of its characteristic polynomial. Euler's primary trace argument identifies every degree-d primary with a symplectic self-adjoint nilpotent over F_(q^d); dimension there is even. Write N(Q,t) for the symplectic mass of nilpotent self-adjoint matrices over F_Q by half-dimension. The previous scalar-clock identity gives, with u=Q^-2,

    A_0(t)=1/(u t;u)_infty,   A_1(t)=(Q^-3 t;u)_infty/(u t;u)_infty,
    N(Q,t)=A_0/A_1=1/(Q^-3 t;u)_infty.

Here (v;u)_infty=product_(j>=0)(1-vu^j). All Fitting decompositions are orthogonal, so the factor for each monic irreducible f of degree d is exactly N(q^d,(z q²)^d x_d), after the dimension variable is reweighted by q² and each part of degree d is marked by x_d. Thus the marked half-characteristic polynomial mass is

    M(z,x)=product_(d>=1) product_(j>=0) (1-x_d (z/q^(1+2j))^d)^(-N_d(q)),

where N_d(q) is the number of monic irreducibles of degree d. The unmarked coefficient of z^m is C_m=product_(i=1)^m(1-q^-2i)^-1.

Each j is a genuine ordinary monic-polynomial factorization layer: its degree-k total weight is q^(-2jk), and conditional on its degree all q^k monic polynomials are uniform. The overall type is their product, conditioned on the sum of degrees being m. This is a probabilistic coupling of factor degrees, not a canonical decomposition of matrices into those layers.

In particular the j=0 layer consumes all m with probability C_m^-1, and on that event the half-characteristic factor degrees are exactly those of a uniformly chosen monic degree-m polynomial. Therefore the total variation distance between these two factor-type laws is at most

    1-C_m^-1 <= sum_(i>=1) q^-2i = 1/(q²−1),

uniformly for every m. Repeated primaries do not require a separate exceptional estimate.

## 2. Uniform first-order signed correction is exactly a two-cycle split

Let L_m be the permutation cycle-type probability measure on partitions of m, and P_(q,m) the half-characteristic factor-type law. For m>=2 define A_m as the law of a uniform permutation of m−2 with two extra fixed points and B_m as the law with one extra 2-cycle. These are both probability measures on the same partitions.

We prove, uniformly for every m,

    P_(q,m) = L_m + (A_m−B_m)/(2q) + E_(q,m),
    sum_over_partitions |E_(q,m)| = O(q^-2).

Proof: the marked ordinary monic-polynomial generating series is

    F_q(z,x)=product_d (1-x_d z^d/q^d)^(-N_d),
    F_inf(z,x)=exp(sum_d x_d z^d/d).

The coefficient at z^m of each is a probability distribution (the latter is the permutation cycle law). Take the log ratio:

    H = sum_d (N_d/q^d−1/d) x_d z^d
        + sum_(d>=1,k>=2) N_d x_d^k z^(dk)/(k q^(dk)).

Because N_1=q and N_2=(q²−q)/2, its first-order term is precisely

    H1 = (x_1²−x_2) z²/(2q).

Give absolutely summable power series in these marks their coefficient l1 norm (sum absolute coefficients, including z). Then ||H−H1||=O(q^-2). For the first sum, d>=3, the deficit is bounded by (1/d) sum_(i<=d/2)q^(i−d); summing gives O(q^-2). The remaining d=1,k>=3 terms have sum O(q^-2), and d>=2,k>=2 terms are bounded by sum_(d>=2) q^-d/(1−q^-d)=O(q^-2). The norm is submultiplicative, so exp(H)=1+H1+O_l1(q^-2). Convolution with F_inf preserves a uniform per-degree l1 bound: each degree of F_inf has nonnegative coefficients summing to one. The monic-polynomial law therefore has the stated signed difference, and the matrix-layer coupling from section 1 changes its l1 norm by at most 2/(q²−1).

This is a uniformly controlled replacement of *one 2-cycle by two fixed points*, not an assertion that every individual polynomial's factor degrees follow permutation cycles. In particular the two-cycle split controls the first correction of every bounded cycle-type observable across every m.

## 3. Odd-cycle sector: an exact scalar formula and the tournament bridge

A permutation whose cycle lengths are all odd has probability

    O_m = [z^m] sqrt((1+z)/(1−z))
        = binom(2 floor(m/2), floor(m/2))/4^floor(m/2).

Apply the signed law: the two-fixed-point addition preserves odd support, the two-cycle addition destroys it. Hence the matrix probability of all odd primary degrees is uniformly

    O_m + O_(m−2)/(2q) + O(q^-2), m>=2.

The derangement correction instead has negative sign −D_(m−2)/(2q), because two fixed points destroy the event and one two-cycle preserves it. Thus the two exact projections read opposite faces of the same signed correction.

There is also an exact all-q scalar recurrence for the odd-degree polynomial layer. Define

    U_q(z)=product_(d odd)(1-(z/q)^d)^(-N_d(q)).

The ordinary polynomial product and its value at -z show U_q(z)/U_q(-z)=(1+z)/(1−z); multiplying U_q(z)U_q(-z) gives U_q(z²/q). Consequently

    U_q(z)^2 = (1+z)/(1−z) * U_q(z²/q).

The full matrix odd-primary probability is coefficient [z^m] product_(j>=0) U_q(q^-2j z), divided by C_m. This yields a recursive dyadic odd-sector readout from the same primary mass; no finite-field matrix count is needed.

Finally consider the standard Burnside weight for tournaments. For an odd partition λ, let o(λ)=sum_i (λ_i−1)/2 + sum_(i<j) gcd(λ_i,λ_j). It is the number of free arc choices fixed under a permutation of type λ: within each odd cycle there are (λ_i−1)/2 opposite difference pairs, and across two cycles there are gcd(λ_i,λ_j) arc orbits. Define F(λ)=2^o(λ) for all-odd λ, zero otherwise. Then E_L[F]=A000568(m) (ordinary Burnside). Under the finite-field matrix law at fixed m the first correction has an exact marked tournament meaning:

    E_P[F]=A000568(m)+(1/q) B_(m−2)(4)+O_m(q^-2),
    B_n(u)=sum_(λ odd partition n) 2^o(λ) u^(number of parts) / z_λ.

Indeed adding two fixed points changes o by 2 k(λ)+1; adding a two-cycle makes F zero. This identifies the first nontrivial difference of the two comparison structures with the cycle-marked Burnside index at u=4. It is an exact fixed-m asymptotic, not a uniform relative statement for this exponentially growing observable or a new closed form for A000568. For m=2,3,4,5,6 these first-order numerators are 1,4,16,88,704 (B_0(4)=1).

## Transfers from archived sessions

- [March tournaplex staircase and subfactorial alternating sums](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c): the same permutation weights now appear from exact finite-field primary mass. The comparison does not assume the earlier f-vector identity transfers beyond its own model.
- [March typed odd-cycle independence / GS bridge](https://github.com/eliottcassidy2000/math/commit/0d3540e10ed8c6869e8a4d38fdc36dc479e76c80): instead of collapsing odd cycles by their number, keep their degrees in x_d; the negative 2-cycle term vanishes after the odd-sector filter and the surviving two fixed points read the recursive vertex pair.
- [June intransitivity as cycle space and cusp geometry](https://github.com/eliottcassidy2000/math/commit/44a79e9b9ef6d4b62e2f9747ea85660e43835b36): the present signed correction distinguishes a global cycle from its split fixed-point view. This is a rigorous finite comparison law, not a cohomological proof of the lonely runner or an arithmetic positivity theorem.
