# A polylogarithmic common-scale bound for the six-slot Pollock pencil

The [one-scale composite pencil](https://github.com/eliottcassidy2000/abstract-structures/blob/2cc7e65208f10eb1a4293682c24b66237c24b0dd/abstract-concepts/pollock-single-scale-pencil-six-slot-composite-gluing.md) uses centers S/6+t(-3,-2,5). It chooses one physical scale at all prime powers, with a CRT height bound rad(M). We can replace rad(M) by a fixed power of log M, uniformly across prescribed modular moments and targets. The same result applies in a prescribed scale class.

**Claim.** There are absolute constants C,c>0 such that for any M all of whose prime factors exceed 7, any prescribed (S,W,N) modulo M, and any interval of at least C(2+omega(M))^c consecutive integers, a scale t in the interval realizes the three data in this pencil modulo M. If instead t must lie in a+QZ, the claim holds in every block of that many consecutive elements of a+QZ, provided the prescribed class a is a good scale at each p dividing both Q and M. In particular a positive scale of height O((2+omega(M))^c) always exists when no congruence is prescribed. A fixed batch of targets can use one common scale with an exponent depending on batch size, if every local prime admits a common good class for the batch.

This bounds the scale, not the positive integer sizes of the three paired offsets. The cited local chart proof supplies no such archimedean offset bound.

## A bounded number of forbidden classes, not a giant CRT representative

For each p|M choose the forbidden set R_p in F_p to contain zero and all residues that fail the *sufficient regular lift* test. At the ordinary primes away from 53 this set can be the union of zero and the roots of the three specified cubics in t. Thus nu(p)=|R_p|≤10. At p=11,13,17,19,23,53 use the exact regular classes in the cited pencil replay; they give the same bound and always leave a good class. A class outside R_p lifts at all required p-powers independently of the chosen integer representative t. This last fact is what makes the sieve operate on the radical, not on full prime powers.

Write t=a+Qj. For p|Q a compatible class is automatically good; for every other p the condition again forbids at most ten classes of j. It suffices to find a j in every interval of X consecutive integers avoiding all these sets.

## Proof with a fixed-dimension lower sieve

Put B=2+omega(M), z=max(100,B²), choose an absolute sufficiently large s, let D=z^s and take X=ceil(z^(3s)). For squarefree d composed of the active primes at most z, the simultaneous forbidden conditions pick nu(d)=product_(p|d) nu(p) classes modulo d. In the interval the count is Xg(d)+r_d with g(d)=nu(d)/d and |r_d|≤nu(d)≤d. This estimate is independent of the location of the interval and of all targets.

Product domination by 1−10/p at the allowed primes, and the prime reciprocal product estimate, give a uniform sieve dimension at most ten and
```
V(z) = product_(active p<=z) (1−nu(p)/p) >> 1/(log z)^10.
```
Use the [lower fundamental lemma of the combinatorial sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/), with fixed s large enough for half the main term. The sieve weights have absolute value at most one on squarefree d≤D, so the sum of the remainder bounds is O(D²). This leaves at least a constant times X/(log z)^10 survivors of the small primes, once B is large. For bounded B, choose z an absolute constant depending only on that bound and X an adequately larger absolute constant; the same large-prime removal argument applies, regardless of the sizes of the primes.

At most omega(M) primes dividing M exceed z. Each can remove at most 10(X/z+1) positions, even before conditioning on the small-prime sieve. Their total removal is therefore
```
O(omega(M) (X/z + 1)) = o(X/(log z)^10).
```
The comparison only needs a bounded forbidden-class count; the precise cubic root distributions at the large primes are not used beyond ten. A survivor solves every local regular test, and then offset-Hensel and CRT prove the assertion. The argument for a fixed number of simultaneous targets is unchanged with ten replaced by a constant depending on the batch size, provided each prime leaves at least one good class; any finite set of smaller primes affects only constants.

The arithmetic recording here distinguishes the real size of the **selector** from the real sizes of the **objects it selects**. There is also a quantitative count: for any fixed epsilon>0, increasing the exponent c gives, uniformly in targets, offsets of the interval, and the prescribed scale class, a count between (1−epsilon) and (1+epsilon) times
```
X product_(active p|M)(1−nu(p)/p)
```
for sufficiently large omega(M). Indeed the upper fundamental lemma gives the matching estimate before removing large primes, the removal is negligible compared with the product bound, and large-prime Euler factors have product 1+O(omega(M)/z). One may choose the forbidden sets to be the exact complements of the nonzero regularly liftable classes. The [independent unmarked polynomial bound](https://github.com/eliottcassidy2000/math/blob/4523638efd1d3ea0f542aaf503f57f62844c099b/research/weil-pollock-common-pencil-polylogarithmic-scale.md) also gives a lower obstruction; the present extensions are the marked scale, arbitrary interval, simultaneous batch, and local-product count.

It also strengthens [the same-scale marked lattice comparison](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md): forcing a class mod Q costs its stride Q in the outer height window, not a full radical-sized CRT representative. It does not remove the separate marked cubic-gap cost or prove a fixed Pollock bound.
