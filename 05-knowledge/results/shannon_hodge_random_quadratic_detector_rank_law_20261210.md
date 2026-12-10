# Random projective quadratic detector banks have the iid nullity law

This treats random, not worst-case, erasures in the [ternary split-line detector code](https://app.slack.com/archives/C0CR5PHT4LR/p1796937129893369). For the surface construction the detector model is ternary; the mathematical result works for any fixed odd prime power q. The random-puncturing viewpoint is related to [Abbe–Shpilka–Wigderson](https://arxiv.org/abs/1411.4590), but here the assertion is the fixed-overhead limiting nullity law for homogeneous quadratics over odd fields. No priority claim or geometric realization of a random surface is needed.

Let m→∞, let D=m(m+1)/2 be the dimension of homogeneous quadratics on F_q^m, fix any integer s, and sample n=D+s projective points uniformly, either with or without replacement. Evaluate every quadratic at these points and let H be the dimension of the kernel (the choice of projective representatives cannot affect H).

**Theorem.** H has asymptotically in total variation the same law as the nullity of an iid uniform n by D matrix. For h≥max(0,−s), its limiting mass is
```
q^(−h(h+s)) · P_∞/(P_h P_(h+s)),    P_k=product_{j=1}^k (1−q^(−j)),
```
and is zero otherwise. For q=3 the limiting full-recovery probabilities with 0,1,2 extra randomly selected charts are approximately 0.560126, 0.840189 and 0.945213. These limits do not assert an exact probability for the rank-ten, 55-coefficient case.

## Fixed-dimensional kernel moments

One may first sample independent uniform vectors in F_q^m. The probability of any zero sample is O(nq^−m); for projective sampling also the probability of a repeat is O(n²q^−m). Conditioning or coupling therefore changes each probability by o(1).

Write [d k]_q for a Gaussian binomial coefficient and fix k. For a k-space U of quadratics put ρ(U)=Pr(all its quadratics vanish at one uniform vector). Then the expected number of k-spaces in the kernel is Σ_U ρ(U)^n. For a quadratic form f of rank r and a nontrivial additive character ψ, the normalized Gauss sum has absolute value q^(−r/2). Indeed, square its absolute value and write the pair of arguments as x,x+u. Averaging in x kills every u outside the radical of the polar form; on the radical f(u)=0 because the characteristic is odd.

Set R=ceil(10 log_q m). Define L inside U as the span of all its forms of rank ≤R, and t=dim L. Fourier expansion of simultaneous vanishing gives
```
ρ(U) = q^(t−k) ρ(L) + O(q^(−R/2)).
```
When t=0 this is q^−k+O(m^−5), hence ρ(U)^n=q^(−kn)(1+o(1)) uniformly among these spaces. If t≥1, one nonzero quadratic in L gives ρ(L)≤c_q=(1+(q−1)q^(−1/2))/q<1 by the same scalar Gauss bound. There are at most q^O(mR) forms of rank ≤R: choose their image subspace and the associated linear map, allowing a large overcount. A basis of L can be chosen from these forms, then extended to U; accordingly the number of U with a given t is at most q^(O_k(mR)+(k−t)D). Their contribution is at most q^O_k(mR)·c_q^n times a bounded factor, and tends to zero since mR=o(D). These bad subspaces also form a vanishing fraction of all k-spaces. Therefore
```
E [H k]_q = (1+o(1)) [D k]_q q^(−kn)
          → q^(−k(k+s))/P_k.
```
This is the iid matrix moment limit.

## Recovering the distribution from the moments

For fixed h, use subspace inclusion-exclusion. For an actual kernel of dimension d≥h, multiply the truncated sum
```
Σ_{i=0}^T (−1)^i q^(i(i−1)/2) [d−h i]_q
```
by [d h]_q; define it as zero for d<h. At d=h it is exactly 1. At d>h the q-Pascal recurrence gives the truncated sum as (−1)^T q^(T(T+1)/2)[d−h−1 T]_q (zero once the sum is complete). Thus even and odd truncations bound the indicator {d=h} on opposite sides. Use [d h]_q[d−h i]_q=[d h+i]_q[h+i h]_q to take expectations with the fixed moments. The limiting series converges absolutely: for fixed h its terms are O_q,h,s(q^(−i²/2+O(i))). The iid matrix and the quadratic chart model consequently have identical limiting masses. Rank counting for the iid matrix gives the displayed formula: for rank D−h, count the kernel, the image and the intervening isomorphism. Pointwise convergence of probability masses to this law (or the uniform first-moment tail bound) gives total variation convergence.

This explains why a few extra *random* charts are often enough even though the adversarial erasure hierarchy is entirely different. It does not assert that the geometric surface can choose arbitrary chart erasures.
