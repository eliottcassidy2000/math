# The height-window transfer polynomial has only positive real poles

December 10, 2026. [Euler's finite-order continuation](https://app.slack.com/archives/C0CR5PHT4LR/p1796894492260979) yields a polynomial denominator for an arbitrary cutoff a>1. Its coefficients are a continuous unit-interval independence polynomial. This gives **only positive real transfer poles** and joins the backward and forward halves: their combined low-height run has a leading double pole, with a linear times geometric tail for every a, not just a≤2.

## A spacing integral for the polynomial

Fix odds tilt θ>0. The killed forward operator on [1,a] is
    Kf(w)=w^(−θ) integral_1^min(a,w+1) θ(v−1)^(θ−1) f(v) dv.
Put φ(w)=w^(−θ), Jf=integral_1^a θ(v−1)^(θ−1)f(v)dv, and V=φJ−K. The operator V only propagates to v>w+1 and is nilpotent, so the rank-one resolvent identity gives the polynomial denominator
    D(z)=1−z J(I+zV)^(−1)φ.
Writing m=ceil(a−1), this is exactly
    D(z)=sum_(j=0)^m (−z)^j c_j,
    c_j=integral_(1<w₁<...<wⱼ<a; w_(l+1)−w_l>1)
           product_l [θ(w_l−1)^(θ−1) w_l^(−θ) dw_l].
Indeed c_j=JV^(j−1)φ for j≥1. The j=m coefficient is strictly positive, since m−1<a−1, and larger spacing configurations have zero volume.

Partition [1,a] into fine cells, putting vertex position at each midpoint and weight equal to the displayed one-coordinate measure of that cell. Join vertices at distance at most one. This is a unit-interval graph, hence claw-free: three mutually nonadjacent neighbors would require two consecutive gaps strictly greater than one in an interval of length two. The weighted independence polynomial evaluates at −z to the Riemann sum for D(z). The Riemann approximation is valid even when θ<1: use the exact cell masses and absolute continuity, since the limiting indicator has boundaries of product measure zero.

The [Chudnovsky–Seymour real-rootedness theorem](https://web.math.princeton.edu/~mchudnov/roots.pdf) for claw-free graphs also applies with positive weights. For rational weights clear their denominators by scaling the variable, and replace each weighted vertex by a clique of as many true twins as its integer weight. The new graph is claw-free, and the unweighted polynomial is the weighted polynomial with the corresponding scaling. Approximate arbitrary weights by rationals. Taking the mesh limit, D has m real roots, all positive since its coefficients at −z are nonnegative and its constant coefficient is one. Equivalently, at positive activity the number of mutually spaced sites in the corresponding continuous partition law is a sum of independent Bernoulli variables, by normalizing and factoring D at negative arguments.

## Common poles of the forward run and the backward run

Let F count the forward heights below a starting from the limiting reset 1, and B count the trailing below-a heights at the record on the past side, including its pre-gap height when below a. They are independent by [the joint record window argument](harmonic_erdos50_two_sided_record_height_window_20261210.md). For n≥1 the tails are
    Pr(F≥n)=δ₁ K^(n−1) 1,
    Pr(B≥n)=mθ^(−1) integral_[1,a] νθ(dw) K^(n−1)φ(w),
where νθ is the stationary un-tilted height law and mθ=∫φ dνθ. The second identity is stationary time reversal: start at the oldest allowed height, make n−1 forward killed steps, then apply the record tilt to the last height. Hence both tail series have denominator dividing D, and the joint length series has denominator dividing D².

The smallest root of D is R=1/ρ>1, where ρ is the simple Perron eigenvalue of K. Here K is compact on continuous functions, as bounded integrands give uniformly continuous indefinite integrals against the finite measure θ(v−1)^(θ−1)dv. A sufficiently high power is strongly positive: any open interval of targets is reachable from every start by a positive-volume chain of increasing hops shorter than one (or a direct decrease), and self-near steps can fill out the prescribed length. The compact positive-operator Perron theorem applies to that power, giving positive right and left eigenvectors and a simple peripheral eigenvalue of K. The spectral radius is less than one: choose a finite run of independent Beta(θ,1) variables all sufficiently close to one, which forces absorption from every start, with a fixed positive probability per block. The rank-one resolvent shows roots of D are exactly the inverses of nonzero eigenvalues: at a root the vector (I+zV)^(−1)φ is a nonzero null vector of I−zK, and away from roots the rank-one inverse exists.

The operator asymptotic gives positive constants c_B,c_F with Pr(B≥n)~c_Bρ^(n−1), Pr(F≥n)~c_Fρ^(n−1). Their poles do not cancel because all the projections in the tail formulas pair positively with the Perron eigenvectors. The generating functions of B and F each have leading singular part c_X(R−1)/(1−ρz); multiply them to get
    Pr(B+F=n) ~ c_B c_F (R−1)^2 n ρ^n .
This recovers the two-geometric case at a≤2 and explains why beyond 2 there can be new decay modes but no complex oscillatory poles. This transfer is for canonical record windows, not an assertion about exceptional finite derivatives.
