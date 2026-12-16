# The Beal octal counts over odd rings, and an aliquot model of the 36 clock

This extends the [four finite-field counts](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md), the [signed quarter-turn monodromy](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md), and the [aliquot 20–41–42 Bruhat chart](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md). All claims here are local or finite.

## 1. Exactly which odd-modulus reports die at the next precision?

The joint report curve is
    (1+d)^4(x−1)^2+64d(1−d)^2 x=0.
Its normalization is a sphere with u²=−d. At odd p set a=(2/p), b=(−1/p), and s=2+a. There are s rational nodes, all simultaneously split when b=1 and nonsplit when b=−1. Counting rational nodes versus rational branches gives p+1−2b−ab, or p−2,p+2,p,p+4 in classes 1,3,5,7 mod 8. The ordered four offsets encode two signs, not four different sizes of a nonsingular fiber.

There is an exact refinement to R=Z/p^r. At each rational node the number of points reducing to that node is

    p^(r−1)[1+(r−1)(p−1)]              if split,
    p^(2 floor(r/2))                  if nonsplit.

Add these node tubes to p^(r−1) times the number of smooth residue points. There are p+1−2s smooth residue points in the split case and p+1 in the nonsplit case. This yields the full odd-prime-power census; CRT multiplies the local counts for odd composite moduli, using unimodular projective rows (not every merely nonzero row).

**Integral normal form.** In any node tube, d+1 is a unit. Put A=64d(1−d)²/(1+d)^4 and y=2x+A−2. Then
    y²=A(A−4)=−d·[16(1−d)(d²−6d+1)/(1+d)^4]².
The square-bracket coordinate has unit derivative at all three odd-prime node locations. Moreover d is a unit square on each rational node tube, by Hensel, so multiplying the bracket by the chosen square root changes coordinates integrally. Thus the tube is y²+z²=0 with both coordinates divisible by p. In the split case it is uv=0 by another integral change. For 1≤v_p(u)=e<r, the numbers of u and of allowable v multiply to (p−1)p^(r−1), independent of e. The row u=0 contributes p^(r−1). In the nonsplit case the norm valuation is 2 min(v_p(y),v_p(z)), and both coordinates must be divisible by p^ceil(r/2). This proves both counts.

Here is the exact multiplication-table and Riemann-sphere distinction. A split tube has just 2p^(r−1)−1 points coming from its normalization (u=0 or v=0 in R). Every remaining point is a nontrivial zero product of the odd prime-power multiplication table. If its two truncated valuations are e,f<r, it lifts through precision e+f and fails at e+f+1. A nonsplit tube has no rational normalization branch at all. A nonzero tube point of minimal coordinate depth e<r lifts only through precision 2e, whereas the exact node persists as a report with no branch. Thus a legitimate projective point at infinity, a rational report with no rational branch, and a finite modular zero product have different receipts. This extends the [old nonzero projective-row versus invalid [0:0] chart](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/moore_cover_projective_flag_8910_20261208/README.md). Like an odd-modulus [Collatz marked-table](https://github.com/eliottcassidy2000/math/blob/b07f5ab23369796ae7a2296de2d665d165e277db/research/seven-twenty-one-sixty-three-ladder-square-sum-quadratic-fence.md) comparison, the first precision of failure is additional information, not supplied by equality of entries modulo p. No Collatz descent follows.

## 2. Why the aliquot half-plus-small-divisors match selects cutoff 5

Keep the D profile's first two layers on [1,2) and single layers on [2,B), with B≥4. At the prime 2 and 4≤B≤8, the 1/2 pairing between u and 2u is unchanged. The two pairs using 4u each have weight 1/4, with combined multiplicity three and cutoff u<B/4. Their contribution is (3/4)(1−4/B). Thus the actual overlap charge in log-2 units is
    C(B)=1/2+(3/4)(1−4/B)=5/4−3/B.
At B=5 this is 13/20=1/2+3/20, from [the preprint, §4.2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf).

For an odd prime q≥5, the proper divisor weights of 4q are {1,2,4,q,2q}. The marked subset {1,2,2q} gives
    A(q)=(1+2+2q)/(4q)=1/2+3/(4q).
Hence C(q)=A(q) exactly at q=5: within the displayed interval solve 3/4=15/(4q), and beyond it the actual overlap charge is nondecreasing (each increased cutoff adds pair integrals) while A(q) strictly decreases. At q=5 the divisor subset summing to 13 is unique: without 10 the sum is at most 12, and after 10 only 1+2 makes 3. The missing proper-divisor weight is 4+5=9, giving total aliquot sum 22 rather than 13. This is an exact crossing of two marked functions, *not* a spectral interpretation of the full divisor sum.

## 3. An exact 36-site monodromy action on an aliquot chart, with a sign tax

The old divisor-sum cell geometry uses sigma(20)=|P²(F2)|·|P¹(F5)|=7·6. Keep its second factor X=P¹(F5), of size sigma(5)=6, and now square that factor. Its 36 cells carry a **regular action by the actual abstract monodromy group** C3²⋊C4:

Identify X with F25^×/F5^×, hence with Z/6 by choosing a primitive generator. Translation c:z→z+2 has two three-cycles. The projectivity r:z→1−z is multiplication by the generator followed by the F5-linear Frobenius of F25. It swaps the cycles and inverts c. On X×X the two commuting c-actions give C3², and J(z,w)=(w,1−z) has order four and conjugates them by a signed quarter turn. J cycles all four quotient parity pairs, so the group has 36 elements and acts freely and transitively. This strengthens the match of cardinalities: it identifies the 36-sheet **generic torsor as an abstract group action** after choosing a sheet, not the covering maps or their arithmetic inertia.

Retain a square-class orientation of each F5 line instead: X⁺=F25^×/(F5^×)² = Z/12, twice as many flags. The same dictated semilinear r-lift becomes z→1+5z, not inversion on Z/12. Its square flips the sign, z→z+6. Thus J has order eight on the oriented square and its fourth power flips both signs. The order-three lift c:z→z+8 still intertwines by the same signed quarter turn. The resulting group has size 72, has a central simultaneous-sign kernel over the 36-action, and two regular orbits on the 144 oriented pairs. Neither changing a lift by a constant sign nor projecting the two 3-adic field coordinates to the cyclic ring Z/9 makes this obstruction disappear. In particular F9 is not the odd table Z/9: its additive group is C3² and its norm-one multiplicative subgroup has order four; (Z/9)^× has order six.

Taking three independent oriented readings yields |(X⁺)^3|=(2·sigma(5))³=12³=1728, an actual finite cardinality attached to the same aliquot factor. Independently on the Beal curve j=1728(1−1/D) comes from the cubic discriminant and is the modular value of the square lattice. It is **not** inferred from the oriented count. A still different archived appearance is Q_21(1000)=1728 versus Q_5(1000)=432, where the same matched Collatz tape has different carry depth; see [the audited root-27 carry receipt](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/session66_root27_aliquot_graph_interfaces_20261026/session66-incoming-review/REPORT.md). These three occurrences should not be collapsed into a single arithmetic correspondence.

The common structural lesson is specific: keep the signed lift, the common-input overlap, or the first failed higher-precision read when the quotient forgets it. No global shtuka, spectral-height proof, or Collatz result is claimed.
