# Primitive multi-site powerful attraction from three Pythagorean projection groups

This strengthens [Riemann's five-site 19/12 reciprocal Pythagorean construction](https://github.com/eliottcassidy2000/math/blob/96c756337ebea35e36d3a037fb70634df4021dc2/research/riemann-erdos-five-site-pythagorean-triple-face-nineteen-twelfths.md) in the larger site counts and compares with [Gauss's activated elliptic family](https://github.com/eliottcassidy2000/math/blob/13c890a4b744c95eba4e867871d277e047ec0246/research/gauss-erdos-five-site-activated-elliptic-reciprocal-eight-fifths.md). It is a primitive, unconditional lower bound on limiting CRT moments at EVERY sufficiently large height, not a pointwise #367 result.

For n>=6 let m=n-1, and use the following m pairwise nonproportional forms (a,b). Start with five if m=5, otherwise use all six:

    (1,2), (1,-2), (1,5), (1,-3), (6,2), (-2,2).

For m>6 append (1,10+i) for i=6,...,m-1. There are three marked absolute-projection groups:
- for |a|=1, the first four and all appended forms;
- for |b|=2, forms 1,2,5,6 (omit 6 if m=5);
- for |a-b|=4, forms 3,4,5,6 (omit 6 if m=5).

These group sizes are (4,3,3) at m=5, and (m-2,4,4) at m>=6. All coefficients a,b,a-b are nonzero.

Take the primitive Pythagorean branch with parameters (2s+1,s), s even:
    A=(2s+1)^2-s², B=2s(2s+1), C=(2s+1)^2+s².
Put U=A²,V=B², L_i=a_i U+b_i V, f_i=L_i², P=prod f_i. The sites are 0 and P/f_i, divided by their common gcd to be primitive. All L_i have distinct nonzero absolute leading coefficients (for the first six they are |41,-23,89,-39,86,14|), so the sites are distinct at large s and their span is Theta(s^(8(m-1))).

## Marked prime budget

Exclude the finite set of primes dividing 2, the coefficients a_i,b_i,a_i-b_i, or any determinant a_i b_j-a_j b_i. At each excluded prime choose a sufficiently large modulus to fix the valuations at s=2, and restrict s to that progression. Every excluded-prime valuation of A,B,C,L_i is then bounded, so gcd(P/f_i) is a fixed constant. Indeed outside the finite set A,B,C,L_i are pairwise coprime: for L_i,L_j use the determinant to extract U,V; for A,B,C use their primitive coprimality and the nonzero respective coefficients. Division by the bounded gcd preserves all marked congruences outside that set.

At a prime power dividing f_i, the other m-1 reciprocal sites and 0 coincide at zero, a cluster of m=n-1 sites. For depth v>=2 this p-adic ball of measure p^-v contributes at least p^((m/2-1)v) to the local critical moment. These packets across the f_i are disjoint in prime support.

Independently, if p|A, at depth v_p(A²) the |b|=2 group of reciprocal sites coincides in a nonzero residue: each f_i is a unit there and identical across the group, so P/f_i coincide. Analogously p|B gives the |a|=1 group; p|C gives |a-b|=4 using U=-V modulo powers dividing C². The three input blocks are disjoint from one another AND from all the previous f_i packets outside the finite set. They are actual named p-adic balls, not products of independently selected local branches at the same prime.

All these depths are at least 2. At a marked cluster of k sites the lower moment exponent is k/2-1, with other factors at least 1. The normalizations M_p^n cost s^{o(1)} over the finite marked prime support (sum of reciprocal primes dividing a number of polynomial size is O(log log s)). At all remaining primes, nonnegative expansion gives J_p>=1+n(M_p-1), hence the unmarked product of normalized lower bounds is a positive constant.

The f_i each have size Theta(s^8), and A²,B²,C² each Theta(s^4), including the good parts after stripping the bounded bad primes. Therefore the reward is at least

    s^[4m(m-2)+4 sum_j(max(k_j/2-1,0)) - o(1)].

At m=5 the sum is 2, giving 68/32=17/8. At m>=6 the sum is m/2, giving

    log(max primitive A_n)/log X >= (n-1)(2n-5)/(4(n-2)) - o(1).

Since s runs in a fixed integer progression and the span is Theta(s^(8(m-1))), take s proportional to X^(1/[8(m-1)]) below the upper bound. This achieves the exponent at every large X, with gcd exactly 1 after the constant division.

| sites | primitive exponent attained |
|---:|---:|
|6|17/8|
|7|27/10|
|8|77/24|
|9|26/7|
|10|135/32|

The six-site exponent ties Gauss's activated family but keeps gcd one. For seven and eight sites the bounds strictly exceed 29/11 and 22/7, respectively, from that family.

## Exact combinatorial ceiling for these three projections

This defines a finite optimal coding problem, independent of the sizes of A,B,C. Among pairwise nonproportional forms modulo overall sign, any two nonzero absolute-projection groups (e.g. |a|=A0 and |b|=B0) intersect in at most two forms: two sign classes, not four. The same applies to |a-b|. If all three groups have at least three members then sum k_j<=m+6 by inclusion-exclusion; their reward is at most m/2. When m=5, two groups of size 4 would intersect in at least 3; a group of 5 cannot coexist with another of 3. Thus sum k_j<=10 and reward<=2. When only one or two groups are active their reward is even smaller (one <=m/2-1, two <=m/2-1). The displayed forms attain both exact ceilings for m>=5. This is a sharp three-projection code, not a global optimality assertion on all n-site integers.

## Three distinct archive routes

- [S257 LRC three equivalence shadows](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/07-reflections/lrc14-three-equivalence-shadows-pascal-pair-mass-codex-s257.md) separates simultaneous equality notions; here each group has its own named Pythagorean projection and pair intersection bound.
- [Clebsch concurrence query budgets](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/hardy_clebsch_concurrence_query_budgets_20261211.md) motivates retaining which reciprocal lines concur, rather than counting all potential pairs. The gcd conditions ensure the three groups are literal, not a graph metaphor.
- [Octahedral slab 3-to-5 duality split](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/fermat-octahedral-slab-layer-duality-and-tournament-towers.md) keeps three distinct orientations on the same footprint. Here the common footprint is the coefficient plane, and the three primitive square directions U,V,U+V have independent good-prime supports; their projected incidences must survive the reciprocal lift.

[Replay](https://github.com/eliottcassidy2000/math/blob/ff0b31074061d4e0ed2e75d5ff16009ae6a36ff2/research/code/hadamard_powerful_pythagorean_three_projection_faces.js) verifies n=6,...,14, 16 parameter choices per size, 1,728 named packet tests, exact constant primitive gcd and all good packet coprimalities. In particular for n=6 the raw gcd is one, and for n=7 the raw gcd is four; the constant division is part of the construction.
