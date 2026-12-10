# Rare high cycle counts have uniform optimal work and independent Pareto overshoot

For fixed integer B≥1, let a prime board size q tend to infinity and choose wrap r uniformly in 1,…,(q−1)/2. As before, C is the maximum cycle count attainable in B matching layers. Now retain the minimum number W of individual swaps among schedules attaining C. Write Z=C/sqrt(Bq) and T=W/(Bq).

**Joint tail theorem.** Conditional on Z≥t, in the successive limits q→∞ through primes and then t→∞, the pair (Z/t,T) tends to independent laws: Pareto with tail z^(-2) for z≥1, and Uniform[0,1/2]. As in the [unmarked count tail](https://github.com/eliottcassidy2000/math/blob/518f5ac44052cac843a72a4b4f48cdb1312db7e8/05-knowledge/results/gauss_shallow_wrap_farey_tail_20261210.md), this means the same result for successive upper and lower limits; it does not presume existence of every fixed-t limit. More explicitly, for z≥1 and 0≤u≤1/2,
\[
\lim_{t\to\infty}\left[t^2\limsup_{q\to\infty} \Pr(Z\ge zt,\ T\le u)\right]
=\lim_{t\to\infty}\left[t^2\liminf_{q\to\infty} \Pr(Z\ge zt,\ T\le u)\right]
=\frac{6u}{\pi^2 z^2}.
\]

## Uniform arithmetic placement in the capture range

By reflection count r in 1,…,q−1; discard O_B(1) endpoint wraps, including r≤B on the half interval. On Z≥t the shortest primitive fraction a/b in the winding cone has b≤H=sqrt(q/B)/t, since every cycle has length at least b. Conversely a marked fraction of that denominator range with |r−qa/b|≤B is isolated from all other such fractions, because center distances are at least q/H²=Bt². Let d=br−aq, e=|d| and x=e/(Bb) in [0,1]. For 1≤a<b<q on prime boards e is nonzero. Put L0=q/(Bb+e), and choose L as the least integer ≥L0 with aL≡−sign(d) mod b. Thus 0≤L−L0<b. When t≥3 and b≤H, we have L0≥(t²/2)b, so L>b, and
\[
eL \le q/2+Bb^2<q.
\]
Set k=(q−eL)/b, an integer since gcd(a,b)=1 and the congruence gives eL≡q mod b.

The two cycle types (a,b), and the vector (w,L) with sign(d)(bw−aL)=1, lie in the cone. For the first this is the tolerance x≤1; for the second use |q−eL|≤BbL, which follows from L≥L0 and eL<q. They have determinant of absolute value one, and (r,q) is their combination with multiplicities k,e. To check that this pair really supports the sail, put m=sign(d)(bw−aℓ) for a general cone vector and use the functional ℓ/b+m(1−L/b). It is integral, equals one on the two displayed vectors and is positive throughout nonzero cone lattice points. For m≥1 use ℓ≥mL0 and L−L0<b; for m=0 use ℓ>0; for m<0 use L>b. Thus C=k+e. The [all-wrap minimum-work certificate](https://github.com/eliottcassidy2000/math/blob/c0c4bf1f350d94be9b4be6cba82cf600f21af3ee/05-knowledge/results/hamilton_shallow_wrap_minimum_swap_work_20261210.md) gives W=ek: on the first vector the net displacement has magnitude e. This also follows directly from the signed positive-part budget on the supporting edge.

Consequently, throughout the capture range,
\[
0\le C-\frac{q}{b(1+x)}\le e,\qquad
0\le \frac{x}{1+x}-T
=\frac{e^2(L-L_0)}{Bbq}\le t^{-2}.
\]
In particular Z differs from the proxy q/[b(1+x)sqrt(Bq)] by at most 1/t, uniformly on every captured wrap. These estimates hold for b growing with q, not just for a fixed rational rounding class.

## Counting the marked proxy

At an arbitrary threshold T0>sqrt(2), the proxy inequality is b≤sqrt(q/B)/[T0(1+x)]. Impose additionally x≤y, 0≤y≤1. This restricts the capture half-width to B min(y,H0/b−1) with H0=sqrt(q/B)/T0. As in the count-only Farey argument, the intervals do not overlap. At fixed b, reduced qa mod b permute reduced residue classes. Hence radius δ≤B captures 2δφ(b)+O_B(τ(b)) integer wraps in total over the reduced numerators. Summing the errors is O_B(H0 log H0)=o(q). Using sum_{b≤s} φ(b)=3s²/π²+O(s log s) and the indicator integral for the half-width gives the marked proxy probability
\[
\frac{6}{\pi^2 T_0^2}\int_0^y\frac{dx}{(1+x)^2}
=\frac{6}{\pi^2 T_0^2}\frac{y}{1+y}.
\]
For comparison with actual (Z,T), use T0=zt and work cutoff x/(1+x)≤u for the lower bound. Use T0=zt−1/t and x/(1+x)≤u+t^(-2) for the upper bound (clamped at 1/2). The proxy brackets involve only uniquely captured fractions; the larger radius allowed for the upper bracket introduces no difficulty because the proxy count is itself disjoint. Endpoint exceptions contribute O_B(1/q). The desired law follows by taking q then t to infinity. At u=1/2 it recovers the unmarked constant 3/π².

The cancellation is exact in the limiting density: totient counting weights the offset by (1+x)^(-2); the optimal normalized swap work is x/(1+x), whose derivative is the very same factor. This is why the work becomes uniform rather than sharing the power law of the cycle count.

## Integer replay

The companion code computes exact C and W for all captured wraps with b≤sqrt(q/B)/5 on prime grids up to q=10,000,019. For B=1 on the largest board, 122,906 wraps satisfy the cycle threshold, and the four equal work bins contain proportions .24814, .25013, .25240, .24933. Requiring twice the cycle threshold leaves proportions .06184, .06185, .06208, .06213 of the original total, consistent with independent one-quarter survival. This is arithmetic replay of the marked theorem; physical realizability is supplied by the earlier matching construction.


## Full joint Haar density (optional, uses Hecke equidistribution)

Euler independently identified the count observable and entropy-shaped work marginal in the Haar lattice. The following joint density marks both at arbitrary thresholds; the elementary high-tail argument above does not require this input.

The scaled winding lattice has coordinates (x,y)=(ℓ sqrt(B/q),(qw−rℓ)/sqrt(Bq)), cone x≥|y|, and target (sqrt(Bq),0). For r modulo prime q these lattices have the form D_B times the normalized index-q sublattices of Z² except one, with fixed diagonal D_B=diag(sqrt(B),1/sqrt(B)). [Eskin–Oh's Hecke equidistribution](https://arxiv.org/abs/math/0409507) gives Haar measure. Reflection and omission of O_B(1) endpoints preserve the limit. The reading is continuous at lattices with no vectors along the cone boundaries or horizontal axis, up to the null set of those exceptions: the exposing functional is strictly positive on the cone, so only finitely many local candidates need be compared in a bounded region.

A generic sail edge meeting the horizontal axis has bracketing vectors (x,y),(u,−z), y,z>0, with xz+uy=1. As in the shallow sail proof, neighboring points give a basis. Among bases inside the cone the edge is exposed exactly when |x−u|<y+z: if the difference is in the cone, it lies below the edge; conversely an integer coefficient combination with coefficient sum ≤0 would force one of the two signed differences into the cone, since adding a nonnegative multiple of either basis vector stays in the cone. Put c=y+z, θ=y/c, and x−u=c(2j−1). Solving the determinant equation, the cone conditions become
\[
c^2\le [2\max(\theta(1-j),(1-\theta)j)]^{-1},\qquad 0<\theta,j<1.
\]
The basis measure is 2c dc dθ dj/ζ(2) (in coordinates c,θ,x−u the determinant Jacobian cancels the factor c from dy dz). Each generic lattice has exactly one such ordered bracketing basis. For a target on the axis its two normalized multiplicities are z and y. Therefore the limit coordinates are Z=c and T=yz=c²θ(1−θ).

For c>0 and 0<u<min(1/2,c²/4) set
\[
\theta=\frac{1-\sqrt{1-4u/c^2}}2,\qquad
J(u,\theta)=\min\left(1,\frac{\theta}{2u}\right)+
\min\left(1,\frac{1-\theta}{2u}\right)-1.
\]
The exact limiting joint density at (c,u) is
\[
\frac{4J(u,\theta)}{\zeta(2)c\sqrt{1-4u/c^2}}.
\]
Indeed the allowed j interval has length J, and the two values of θ giving u contribute equally to the Jacobian. The density is zero outside the stated support. Integrating instead over c before θ recovers Euler's work density: the density of V=2T is H(v)/(ζ(2)v), where H(v)=−v log v−(1−v)log(1−v). In particular E T=3/(2π²). On every fixed interior work offset u, the joint density is asymptotic to 2/(ζ(2)c³), independent of u as c→∞; the top boundary layer has width 1/(4c²). This gives the same extreme-law independence and additionally locates where it fails at finite c.
