# Cross-driver aliquot fans: an elementary unbounded family, and a repunit guard for a third target

The [different-driver two-tower law](https://github.com/eliottcassidy2000/math/blob/3e943a3edb118f8b3f145c125ef9cf53af7c5256/research/aliquot-distinct-prime-fixed-core-towers-sharp-three-meetings.md) exhibits three common targets of two marked towers. The [fixed-driver fan](https://github.com/eliottcassidy2000/math/blob/093e2c0a1014c8044ce7ca2ced3e045a12ef68b4/research/ramanujan-aliquot-prime-core-fans-unbounded-maynard.md) applies an admissible bank and Maynard's theorem at a common landing. Changing the quantifiers gives a simpler unconditional construction with *distinct* prime drivers, and an exact arithmetic test for when such a fan could share a third target.

## Two common targets, unboundedly many disjoint towers

Let S be even. For every representation S=p+q with distinct odd primes p<q, take the marked tower q p^e, e≥0. It sends q to 1 at e=0 and pq to S+1 at e=1, since the proper divisors of pq are 1,p,q. At a fixed S, different unordered pairs automatically have disjoint prime sets, because a prime has only one complement S−p. Thus all drivers, all cores and all second sources in this collection are distinct. For example at S=24, the pairs (5,19), (7,17), (11,13) give three such towers with second target 25.

For an integer X≥3 let P count odd primes at most X. The binomial(P,2) pairs are distributed over at most X possible even sums ≤2X, so some target S+1≤2X+1 has at least binomial(P,2)/X arms in this exact model. This bound is unbounded along a sequence of X using only Euler's divergence of the reciprocal prime sum: if P²/X were bounded, then P=O(sqrt(X)), which would make the reciprocal prime sum converge by summing on dyadic intervals. No fixed-sum Goldbach assertion is needed; no fixed set of drivers is prescribed. Unlike the fixed-dyadic-driver construction, even the two layers are prescribed (e=0 and e=1). The e=1 receipts are falling, not rising, since pq>p+q+1 for distinct odd primes.

## A third landing compiles to the same repunit in every base

For any arm of this fan, keeping p,q fixed with p+q=S, the exact output is
```
s(q p^e) = 1 + S R_p(e),       R_p(e)=1+p+...+p^(e−1),  R_p(0)=0.
```
Consequently a common third target Z is equivalent to the integer (Z−1)/S having *one repunit representation in every marked prime base*. This also preserves positive exponents and distinct current sources, because the prime pairs in the fan are disjoint. In particular:
- If two distinct drivers hit it at the same exponent e≥2, the strictly increasing polynomial R_p(e) contradicts equality.
- If one driver hits it at e=2, then R−1=p is prime. Any other representation R=R_q(f), f≥3, gives R−1=q R_q(f−1), composite. So in a multi-arm fan at a third common target **all exponents are at least 3**.
- For odd drivers, R_p(e)≡e mod2. Thus the third-layer lengths all have the same parity, while simultaneously having distinct lengths.

For two bases this is the standard equal-repunit (Goormaghtigh) equation, with the additional common-core guard that S−p and S−q must both be distinct primes. An isolated repunit equality is not itself a full aliquot receipt. Conversely these two explicit guards are sufficient. The first and second targets were set before any sieve; an equality of phases or a collection of pairwise third meetings would not substitute for the shared integer repunit.

This is independent of the earlier example with drivers 2 and 5: that example uses a pure prime-power tower and does not have the common two-layer semiprime form.
