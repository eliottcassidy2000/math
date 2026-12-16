# Logarithmic first-hit choices still force a Collatz collar height to be flat

This extends [bounded variable skips](https://github.com/eliottcassidy2000/math/blob/db44b2846d05b54e543aace6fab40fac61df927e/research/collatz-flatness-bounded-skips-and-intrinsic-height.md) to unbounded skips and combines it with the [all-congruence topology](https://github.com/eliottcassidy2000/math/blob/6073fc750f2686ab037dc857633fdbeb2f5ed42a/research/collatz-profinite-reachability-topology-and-descent-barrier.md). It strengthens the [one-step mixed-collar obstruction](https://github.com/eliottcassidy2000/math/blob/7cdb2845d373ee9c6dc1017f0904dbe482be16a3/research/collatz-mixed-collar-flat-lyapunov-obstruction.md). The allowed time need not be uniform or chosen continuously.

**Theorem.** Use the marked points (r_n,n) with r_n=1/(n+1), and either the 2-adic base or the full profinite base X=Ẑ. Let V have jointly continuous radial derivatives of every order on a collar, V(0,x)=0, and V(r_n,n)≥0 on all sufficiently large integer marks. Suppose for each such n there is a positive integer j≤J(n) with V(r_{T^j n},T^j n)≥V(r_n,n). Assume

    log₂(3) log₂(n+1) − J(n) → +∞.

Then V is radially flat at every boundary point. In particular even an analytic collar which can choose a different shortcut at each seed fails to certify descent with a budget c log₂ n for any c<log₂ 3. No claim is made for unrestricted skips, the endpoint budget without a divergent saving, or other compactifications.

## Long forced odd tail from a named boundary point

Use shortcut T(n)=n/2 or (3n+1)/2. It extends to Ẑ: both affine branches have a well-defined division by 2 on their respective parity fibers, and away from 2 the denominator is a unit. Write x₂ for the dyadic coordinate. Suppose T^k(x₂)=−1 for some k. Prescribe the first L parity digits of x₂ for L≥k. There is one residue r mod 2^L, and the digits from k through L−1 are all odd. In the full profinite case also prescribe n≡x mod an odd modulus M. CRT gives one residue modulo M2^L. Choose a positive representative in [M2^L,2M2^L). For the dyadic case put M=1.

Choose M from a cofinal divisibility sequence of odd moduli, tending to infinity arbitrarily slowly with L (for the dyadic case keep M=1). We may arrange along a sequence L→∞ that

    g(n) − log₂(3) log₂(2M+1) → +∞,
    g(n)=log₂(3) log₂(n+1)−J(n).

For example, at stage i first fix Mᵢ, then choose Lᵢ so large that the inequality with right side i holds at *every* n≥Mᵢ2^Lᵢ. These marks converge to x at the boundary.

For j≥k with j≤L, every odd step multiplies the radial coordinate exactly by 2/3, while an even step multiplies it by at most 2. Thus

    r_{T^j(n)}/r_n ≤ 2^k (2/3)^(j−k).

For j>L, allow every further step the worst factor 2. The result is bounded by

    3^k 2^j / 3^L ≤ 3^k (2M+1)^log₂(3) · 2^(−g(n)).

Both bounds tend to zero along any subsequence with j→∞. In particular the unknown first-hit choice cannot escape merely by slowly growing its length. The constant log₂ 3 comes from following the full named odd prefix and then granting the fastest possible all-even cooling. It is a sufficient obstruction scale, not a proven sharp bound for actual orbits.

## Killing the radial jets

Induct on the order d≥1, assuming the lower coefficients vanish. Taylor expansion is uniform by compactness of X, so V(r,x)=a(x) r^d+o(r^d) with continuous a≥0 (take limits of positive integer marks). For a named x as above, take the CRT sequence and pass to a subsequence of its chosen j's.

* If j→∞, the radial ratio tends to zero by the two bounds. Dividing the Lyapunov inequality by r_n^d shows a(x)=0. It does not matter where the endpoints lie in the profinite base.
* If j is fixed, divide the inequality again and pass to the limit. Then a(x)≤C a(T^j x), where C is the positive d-th power of the product of the limiting radial factors (2 for even, 2/3 for odd).

First maximize a on the compact fiber x₂=−1. If that maximum is positive, the unbounded case is impossible. In the bounded case the endpoint remains on that fiber and C=(2/3)^(jd)<1, contradicting maximality. Hence a=0 on the entire fiber, not just on the integer −1. Induct on the first time that x₂ reaches −1; a fixed positive j takes a point of depth k to smaller depth. Thus a vanishes on every preimage fiber. These fibers are dense, since inverse branches from −1 give a point in every finite parity cylinder, and the odd coordinates are unrestricted. Continuity and the outer Taylor-order induction finish the proof.

## Why this is a proof restriction rather than a proof of descent

The [computable hitting value](https://github.com/eliottcassidy2000/math/blob/850ff264190847802507777671f4f45547807568/research/collatz-computable-target-height-exact-hitting-value.md) can be made flat smoothly without assuming Collatz: put exp(−2^h) on a size mark when it has hitting time h, and zero when it has no hit. The smooth bump construction in the one-step note continues to work, since the values are still bounded by exp(−n/2). This gives a nonnegative monotone height, but it is positive at precisely the already-convergent seeds. The missing statement is positivity on every mark. The logarithmic obstruction rules out trying to get that positivity from a nonzero transverse jet, even after adding every congruence and allowing a growing first-hit choice.
