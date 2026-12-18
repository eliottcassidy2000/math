# Odd-order disjoint circles: the third completion remembers a square class

In the Miquelian inversive plane of odd order Q, send a named disjoint pair to concentric norm circles of radii 1 and t, with t∈F_Q* and t≠1. Write χ for the quadratic character. The number of projective circles disjoint from both is exactly
```
C(t) = Q−3 + (Q+1)((Q−4)²+χ(t))/4.
```
The two values differ by (Q+1)/2. In particular the [uniform pair degree](https://github.com/eliottcassidy2000/math/blob/320d1fbf18996c3693fa11a89c0bdd95e3555e97/research/witt-hasse-count-extremizers-two-circle-factors.md) does not continue to the third circle. For Q=5 the counts are 5 and 2; for Q=7, 24 and 20. The normal form is [Hungerbühler–Kusejko, Thm. 5.2](https://math.ch/norbert.hungerbuehler/publications/Steiners_Porism_in_finite_Miquelian_Moebius_planes.pdf#page=12) (the disjoint-pair normalization; no enumeration from that paper is assumed).

## Count in the normalized chart

The Q−3 other concentric circles qualify. A nonconcentric circle has equation N(z−c)=r with d=N(c)≠0 and r≠0. Write y=d−r. It is disjoint from N(z)=a, a=1 or t, iff
```
A_a=(a+y)²−4ad
```
is a nonzero square. Indeed the trace and norm of z/c are (a+y)/d and a/d. A nonsquare discriminant gives the two conjugate roots, zero gives the tangent point, and a nonzero square gives two base-field roots, neither having that trace and norm as an element of the quadratic field.

For a fixed y, the two expressions are linear in d and their roots in d agree iff y²=t. In the character expansion of the two square indicators (1+χ(x)−1_{x=0})/2, the sum of the product of characters over d is −χ(t) for distinct roots and (Q−1)χ(t) for equal roots. Summing over y gives exactly Q, since the number of equal-root values of y is m=1+χ(t). The linear character sums vanish and each zero indicator sums to Q. At the root of A_1, the other expression is (t−1)(t−y²); at the root of A_t the first is ((t−1)/t)(y²−t). Their summed characters are −χ(1−t) and −χ(t(t−1)). Consequently the count over all (y,d), before restrictions, is
```
S=(Q²−Q+B+m)/4,     B=χ(1−t)+χ(t(t−1)).
```
Exclude d=0 and y=d, which each give Q−2 admissible pairs, overlapping at (0,0). With Q+1 choices of c per d≠0, the third circles not through infinity, in this particular normalized chart, number Q−3+(Q+1)(S−2Q+5).

A projective line circle is Tr(kz)=v, with k up to F_Q* scaling and v scaled accordingly. Half the Q+1 directions have square N(k), half nonsquare. Its two discriminants are v²−4N(k) and v²−4tN(k). For v≠0 combine the two normal square classes: the parameter w=N(k)/v² runs twice over the nonzero field elements, and the tests become χ(1−4w)=χ(1−4tw)=1. The same two-indicator expansion, now with distinct roots, gives (Q−6−χ(t)−B)/4 values of w≠0 (subtract w=0). At v=0 exactly one normal class qualifies if t is a square, none otherwise. The total line count is therefore (Q+1)(Q−5−B)/4. Adding cancels B and proves C(t). This cancellation is why the projective count sees only the relative square class while the affine count in the normalized chart need not.

For proof replays across bases: enumerate d,y∈F_Q and count the two strictly-positive character tests, retaining d≠0,y≠d; separately take v∈F_Q for normal N(k)=1 and a chosen nonsquare, weighting each by (Q+1)/2, and add Q−3. This checked all 298 nontrivial ratios over primes 3 through 47.

## Total triples and marked Hasse extremizers

An unordered pair of distinct limiting points gives a pencil of Q−1 disjoint circles by mapping it to 0 and infinity and taking all nonzero norm radii. Every disjoint circle pair appears in one such pencil by the concentric normal form. Counting pencil/pair incidences gives exactly the independently known total number of disjoint pairs, so each appears once. Inside one pencil, the fractions of pairs with square and nonsquare ratio are (Q−3)/(2(Q−2)) and (Q−1)/(2(Q−2)): each radius has (Q−3)/2 same-square-class choices and (Q−1)/2 opposite choices. Multiply the mean of C(t) by the total number of disjoint pairs and divide by three. This gives
```
projective triples = Q²(Q−1)(Q−3)²(Q²−3Q−1)(Q²+1)/48.
affine triples     = Q²(Q−1)(Q−3)²(Q²−3Q−1)(Q²−3Q−2)/48.
```
For the affine count, projective transitivity makes the fraction missing infinity equal to (Q²+1−3(Q+1))/(Q²+1); at Q=3 both counts vanish and this fraction is unnecessary. At Q=5 there are exactly 600 affine triples.

For the two-block Hasse hierarchy take the [separated-field hypothesis](https://github.com/eliottcassidy2000/math/blob/77b64a2f3035910a10883ac6ce34f7c8173333ea/research/witt-square-rank-staircase-separated-field.md) Q+1>2(s−1)², h=s−3≥1 and rank h²−j with 0≤j≤2h−2, in the staircase step requiring bidegree-(3,3) common factor. This range implies 4√Q<Q+1, so the [saturation classification](https://github.com/eliottcassidy2000/math/blob/4517be7f9e4e377aae329df49b178fe3501027f9/research/witt-saturated-common-factors-are-disjoint-subfield-circles.md) forces the factor to be an affine disjoint triple. Rank one at h=1 also follows by the degree bound; an extremizing word can be made invariant by the involution/gcd argument since any common bidegree (u,u) with u<3 would bound its zeros by u(Q+1)+2(3−u)²<3(Q+1). The number of extremizers is the affine triple count multiplied by binom(Q²−3(Q+1),j). As in the two-circle case the named residual zeros determine their residual space by interpolation; the common zero set recovers the three circles because a different circle meets their union at no more than six sites and Q+1>6+j.

This is an exact local completion and saturation count. Neither the quadratic character label nor the higher-rank count gives cross-prime comparison for absolute shtuka.
