# A critical Buchstab band for the Hardy–Littlewood triangle deficit

This complements the [triangle tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md), the [signed minor-arc reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/49472b0f8aef86d704920885ef29d784c4bb3359/research/hardy-littlewood-triangle-deficit-signed-minor-arc-and-wheel-obstruction.md), and the [Möbius divisor switch](https://github.com/eliottcassidy2000/math/blob/f6f7f84292ef943cc1d94c66daf221c865441dcf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md). Here one needs neither a signed minor-arc estimate nor an estimate of each Möbius row. The replacement is a positive, purely divisibility-based count. The approximation at the square-root boundary is unconditional; the positive count's proposed asymptotic is not.

## Uniform comparison

Fix a finite set H of k distinct nonnegative shifts (translate its minimum to zero). Set Y=2X+max(H). Let A_H(X) count X<n<=2X for which every n+h is prime. Let R_H(X,z) count the same sites where every n+h has least prime factor strictly greater than z. For 0<=delta<=1/12 and z=Y^(1/2-delta), uniformly in delta,
```
0 <= R_H(X,z)-A_H(X)
   <<_H (delta + 1/log X) X/(log X)^k.                    (1)
```
In particular z=sqrt(Y)/(log Y)^B for any fixed B>0 costs only O_(H,B)(X log log X/(log X)^(k+1)). No lower bound for R_H is needed for (1).

Proof. For large X all genuine prime sites survive. Since z^3>Y, any composite surviving coordinate n+h_i is ab with primes z<a<=sqrt(Y) and b>=a. Assign the site to its first composite coordinate and use a as its uniquely determined least factor. With a fixed, b ranges over an interval of length X/a. All the k forms
```
b,     ab+h_j-h_i   (j != i)
```
avoid all prime divisors up to (X/a)^(1/20). This uses the survival assumption on the OTHER coordinates, not their primality. For primes outside the fixed divisors of the differences between shifts, and outside a, they forbid exactly k distinct residues. The exceptional prime a is larger than the sieve range for large X. If any small prime forbids every residue the sifted count is zero; otherwise the fixed exceptional factors are uniformly bounded in terms of H. The dimension-k Selberg upper bound therefore gives O_H((X/a)/(log X)^k): the interval has exact residue remainder O(1) per class, the product of local densities is O_H((log X)^(-k)), and its level and sieving cutoff can be fixed small powers of the interval length (decrease 1/20 in terms of k if needed). This is the same residue-density setup as in [Tao's sieve notes](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/). Summing over the named coordinates and using Mertens for primes,
```
sum_{z<a<=sqrt(Y), a prime} 1/a
    = -log(1-2delta) + O(1/log X)
    << delta + 1/log X.
```
This proves (1). Exactly the same majorization bounds R_H(X,z_low)-R_H(X,z_high) with the reciprocal-prime mass between the two cutoffs: charge the first coordinate whose smallest factor lies in that band. It is genuinely a joint bound; discarding the other k-1 tests would miss k-1 powers of log X.

## An open problem sufficient for the tournament bound

Write S_H for the singular series, the product over primes of (1-nu_H(p)/p)/(1-1/p)^k. A small interval of fixed-exponent joint Buchstab asymptotics would suffice. Specifically, for some sequence u_j>2 decreasing to 2, it is enough to prove
```
R_H(X,Y^(1/u_j)) ~ S_H (u_j omega(u_j))^k X/(log X)^k
```
for each fixed j, where omega is Buchstab's function. In fact any limiting normalized counts on these cutoffs converging to S_H suffice. No uniform convergence in j is assumed. Take the limsup in X in (1) first, then send j to infinity, using u omega(u)=1+log(u-1) on 2<=u<=3. Conversely Hardy–Littlewood implies the double-limit comparison to S_H, but not the fixed-u Buchstab asymptotic. For H={0,2}, S_H=2 C_2. Passing from dyadic increments to the cumulative asymptotic is valid by summing the dyadic intervals, using uniform tail control from the ordinary twin-prime upper sieve (or the usual telescoping argument for an asymptotic remainder).

For the weaker infinitude target, a lower bound on the normalized R_H at any one cutoff exceeds the composite budget if its constant is larger than the right-hand side of (1) in normalized units. In particular a positive lower constant independent of delta as delta tends to zero suffices. This sharpens what a near-square-root almost-prime result would have to deliver: not the full asymptotic if one only wants infinitely many genuine tuples.

In the twin tournament let A be the cumulative twin count and B the reference count. Its deficit is exactly binom(|A-B|+1,2) at order 2(A+B)+3. Thus the dyadic comparison above gives a route to the subquadratic deficit. Think of the least prime factor as a mark on a bad edge: the sum over possible witnesses has tiny prime-harmonic mass, while the other endpoint still imposes its own sieve restriction. This is why the replacement succeeds at the scale of the graph deficit even though the one-point marginal would not.

## Finite replay scope

The separate replay checks the disjoint first-bad-coordinate register on four shift menus at 80 cutoff/scale combinations (2,600,000 candidate sites with multiplicity). It verifies exact charging, not the analytic sieve estimate or the open Buchstab count.
