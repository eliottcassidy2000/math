# The first non-equality cubic lane forces an unbounded factor split

**Theorem (fixed +1 Type II prefix only).** At the first positive cubic near-edge lane, write d=m−q and impose (d³−1)/m=1. Thus m=d³−1, q=d³−d−1, and the proposed terminal modulus is q³, with q prime. For d≥3, every successful terminal must split at least one of three explicit polynomial factors of Y into two pieces that both tend to infinity with d. Quantitatively: in *every* allocation of the factorizations to a primitive pair (a,c) and slack h=Y/(ac), the product P of the two nondominant shares per polynomial factor is ≥√d/4. In particular some polynomial factor has two shares each ≥(√d/4)^(1/6). No fixed rational functions of d can supply primitive witnesses along infinitely many values of this lane.

This complements the [cubic isolation and finite polynomial lanes](https://github.com/eliottcassidy2000/math/blob/f3c4daa895a60f31d5b1cc52b7eef832bc82f4d3/research/erdos_straus_isolated_cubic_cutoff_near_edge_polynomial_lanes_erdos_20261214.md): testing q for primality alone misses a forced factorization condition. The contrast is with the [adjacent triangular equality pair](https://github.com/eliottcassidy2000/math/blob/79a9d2d7d7d9852a4b172cc96596348d8466baaa/research/erdos_straus_fresh_power_cubic_cutoff_equality_vieta_20261214.md) and the [marked Lucas summand pair](https://github.com/eliottcassidy2000/abstract-structures/blob/5dfc170a82df742859fad6e2ecaf8bb3401aa5d5/abstract-concepts/lucas-summand-graph-fresh-square-type-ii.md), where whole named factors really do give the terminal pair.

## The terminal and its three whole factors

The row is Y=(q³+1)/m=q²−dq+d²−1. For d≥2 one has q<Y<q². The [reindexed prefix overlap](https://github.com/eliottcassidy2000/math/blob/8ea158c6390a49d667a430eb8957418519bde9fc/research/erdos_straus_fixed_row_numerator_periodicity_and_simultaneous_lifts_20261214.md) is therefore exactly q: the old modulus at the terminal is gcd(q³,lcm(1,…,Y−1)). The primitive pair criterion is ac|Y, gcd(a,c)=1, and q divides a+c. Indeed p≡−a/c mod q³ is the Type II residue for the ordered pair, and the frozen prefix requires precisely that this reduce to 1 mod q. Both labels are units since q is coprime to Y; CRT gives a reduced class.

The cubic factorization is
```
Y = d(d+1)F(d),       F(d)=d⁴−d³−2d²+3.
```
It arises by factoring q³+1 into q+1 and q²−q+1 and cancelling m. The quartic F is irreducible over Q: modulo 2 it is z⁴+z³+1, with no linear factor and nonzero remainder modulo z²+z+1.

## Every whole-factor assignment misses the terminal equation

Temporarily work in Q[z]/(z³−z−1). The remainders of F times each subset of z,z+1 are:
```
F             2−z²
zF            z−1
(z+1)F        1+z−z²
z(z+1)F       z²−1
```
If the quartic belongs to slack, both witness labels use only disjoint subsets of z,z+1, so their positive weighted sum has degree ≤2 and is nonzero. If one label carries F, check its row in the table: its remainder is never proportional to a product of the unused linear factors. For example zF leaves only 1 or z+1, and F alone leaves 1,z,z+1 or z(z+1). Thus for any disjoint whole-factor grouping into three named bins and any positive coefficients on the two witness bins, their weighted sum has nonzero remainder. This is stronger than merely checking the unweighted grouping.

## Small shares cannot repair the miss

At a successful integer d, distribute each of the three evaluated factors among the bins a,c,h so their shares multiply to that factor and each bin has its required value. Such a distribution exists by distributing each prime exponent. For factor i, let B_i be the product of its two shares outside a largest-share bin, and put P=B₁B₂B₃. Let A(z), C(z) be the whole-factor products assigned respectively to the largest-share bins a,c. Then
```
P a = u A(d),   P c = v C(d),      1 ≤ u,v ≤ P²,
```
where u,v are integers. To see the bounds, strip the B_i of factors whose largest share belongs to the given bin, and insert the shares it got from other factors. The product of all stripped denominators divides P, and the product of inserted shares is ≤P.

Reduce uA+vC by z³−z−1. Its nonzero remainder R has degree at most two and integer coefficients of magnitude ≤3P² by the table. If P²<d/16 and d≥3, then R(d) cannot be zero: the leading integer term dominates all lower terms. But |R(d)|≤3P²(d²+d+1)<q. Since q= d³−d−1 and q divides P(a+c), q must divide R(d), a contradiction. Hence P≥√d/4. One of the six nondominant shares is at least P^(1/6), and the corresponding dominant share is at least as large.

Separately, a rational function of z which is integer-valued at infinitely many unbounded integers agrees identically with its polynomial quotient over Q: the proper fraction tends to zero while the polynomial has bounded denominators. Applying this also to Y/(ac) and (a+c)/q would yield a polynomial factor grouping and an identically vanishing remainder, impossible by the table. Thus nonpolynomial factor splitting is essential, not a weakness of the search algorithm.

## Finite replay and limits

At d=2 we have (m,q,Y)=(7,5,18), with exactly two unordered pairs, (1,9) and (2,3). This lane is not empty. In the [integer replay](https://github.com/eliottcassidy2000/math/blob/781b8484f34d5a8ac1862e3b18183ff0646944cc/research/erdos_straus_nearest_cube_factor_split_replay_20261214.js) there are 55 eligible prime q values for lane 1 through d=185, and no hit past d=2. Other finite lanes do hit: d=15, lane 7 gives m=482, q=467, Y=211302, pair (13,2322) and slack 7. These are exact finite checks, not evidence of impossibility for arbitrary d. The quantitative obstruction does not settle infinitude on lane 1, the prime-values question at cubic equality, or Erdős–Straus.
