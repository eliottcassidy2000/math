# Moving-pencil CT rank: period-block certificates through degree 16

2026-12-22. Extend [Neményi's coprime rectangle density](https://github.com/eliottcassidy2000/math/blob/6214560dc510fa8acde7a52b70d085a630b03a6c/research/nemenyi-keller-coprime-rectangle-three-coin-full-density.md), [Heraclitus's binomial CT pivots](https://github.com/eliottcassidy2000/math/blob/76ee910fc497a988246c4aba6720347670fb5978/research/heraclitus-keller-binomial-constant-term-two-semigroup-pivots-monomial-spectrum.md) and Weil's scalar CT reduction. This is a theorem on the separated pencil's filtered scalar image, not general Keller or JC.

Let T(u)=Σ_(d∈D) A_d u^d, 2≤d≤N=max D, all A_d nonzero, characteristic zero. Define
    C_j(S)=CT_u ((S−T(u))/u)^j
          = Σ_n (−1)^n binom(j,n)[u^j]T(u)^n S^(j−n).
Write R(J)=dim span(C_0,…,C_J), g=gcd(D), h=gcd(d−1:d∈D). The ceilings are 1+floor(J/g) and 1+floor((N−1)J/(Nh)), by input and output grade restrictions.

**Theorem.** For every support D⊂{2,…,N} containing N, N≤16, on a nonempty Zariski-open coefficient subset, and also when every A_d=1,
    R(J)=min(1/g,(N−1)/(Nh))J+O_T(1).
Pure supports are immediate. All 32,752 supports with ≥2 terms and degrees3…16 are proved by the finite certificate and all-order shift argument below. Not an extrapolation from finite J ranks; exceptional signed coefficient points in general remain open.

## One-period certificate

Put j=Na+r, k=(N−1)a+o. Then n=a+r−o, and for U(v)=1+Σ_(d<N)(A_d/A_N)v^(N−d),
    [u^j]T(u)^n=A_N^(a+r−o)[v^((N−1)r−No)]U(v)^(a+r−o).
The deficit D_(r,o) is independent of a. Normalize by the same (-1)^a binom(Na,a) A_N^a. Every fixed-offset entry is now rational in a and the nonzero coefficients: the shifted binomial ratio has finitely many factors, and the coefficient at a fixed deficit is polynomial in n by finite binomial expansion of (1+(U−1))^n. Thus one nonvanishing minor at one a certifies a rational function which is not identically zero. For fixed coefficients where the numerator polynomial in a is nonzero, the certificate holds for all sufficiently large a; this condition is Zariski open and nonempty.

Let D_r be the least deficit in the semigroup of N−d congruent to −r mod N. Every column of the block j=Na,…,Na+N−1 has degree ≤(N−1)a+H, with H=max_r(r−(r+D_r)/N) over active residues. Project onto the N−1 top output slots [(N−1)a+H−N+2,(N−1)a+H], retaining only h-divisible rows. If projected rank equals min(N/g,(N−1)/h), triangular elimination gives actual image vectors with those leading degrees, since all omitted rows are lower. Slide a: the leading-degree bands are disjoint, proving the lower slope with bounded loss. The minimum-deficit leading lanes alone sometimes already give the full count; their nonvanishing coefficients at all-one specialization and generically follow by the same argument.

## Two-period repair

When a single top period has deficient rank, retain two input blocks and the upper two output bands. If their total projected rank is at least U plus the number of rows in the lower band, where U universally bounds upper-band rank, then every lower row is a pivot after upper cancellation. This is enough: slide by one period, not two. Reusing input columns in adjacent block combinations does not compromise independence of their distinct actual leading degrees.

A maximum bipartite matching between upper rows and columns whose deficits belong to the semigroup is a universal rank upper bound U. This is just a structural support bound, not an assumption that a matching gives a nonzero minor. Modular elimination at a=30, coefficients one, modulo prime1,000,003 certifies literal nonzero minors in characteristic zero. Census:

| N | lead alone | one-period cancellation | two-period ordinary repair | additional identity |
|---:|---:|---:|---:|---:|
|3|1|0|0|0|
|4|3|0|0|0|
|5|6|1|0|0|
|6|13|2|0|0|
|7|22|9|0|0|
|8|43|20|0|0|
|9|78|47|2|0|
|10|151|103|1|0|
|11|281|221|9|0|
|12|559|458|6|0|
|13|1069|954|23|1|
|14|2131|1927|37|0|
|15|4194|3898|98|1|
|16|8341|7942|100|0|
|total|16892|15582|276|2|

## Two nonstructural upper-band identities

D={3,6,13}, lower coefficients A,B. The single-period band has offsets −1,…,10. Row9 and row10 are supported only in column r=12. Remove columns r=12,11,9,10 (four dimensions). Of the remaining columns, only r=6,8 contribute to rows5 and4. In both columns the row4/row5 ratio is identically −(12a+5)A²/(2B), and the crossed identity is unconditional. At r6 the deficits are7 and20 (one B and two A factors); at r8 they are31 and44 (B³A and B²A³); the factorial ratios give the same scalar. Hence rows4,5 add ≤1 and rows−1,…,3 add ≤5: upper rank≤10, whereas structural matching gives11. Two-period total rank22 at the test specialization proves all12 lower output degrees are recovered, generically and for all-one coefficients.

D={2,6,8,15}, lower coefficients A,B,C. Band offsets −1,…,12; rows11,12 only have column14. After removing it, rows9,10 only have columns12,13. Their row9/row10 ratios are respectively −(14a+10)A²C/B² and −(14a+10)(A²C/(3B²)+2AB/(3C)). The first uses deficits18,33, the second32,47 (47=13+13+7+7+7=13+9+9+9+7). They coincide when B³=A C², including all-one coefficients. Then upper rank≤12 and two-period total rank26 yields all14 lower rows. For the generic case use specialization (A,B,C,A_15)=(2,3,1,1) at a=30: high rank13 meets matching and low rank14 is full. So both specialized and generic slopes close, but require distinct upper bounds.

## An explicit all-nonzero-coefficient repair, beyond genericity

For D={2,3,5} with lower A,B and top C, columns 5a and 5a+1 both lead at output degree4a. Their normalized next coefficients at 4a−1 are respectively −4a²AB/C and −4a[A³/(3B²)+(a−1)AB/(3C)]. The difference is (4a/3)[(2a+1)AB/C−A³/B²], nonzero for all but at most one positive a. Columns5a+2 and5a+3 lead at 4a+1 and4a+2. So rank density4/5 for ALL nonzero coefficients, despite raw minimum-deficit lane count only three. The collision's normalized derivative creates the missing lane.

[Exact verifier](https://github.com/eliottcassidy2000/math/blob/e95d0fc99cc9fdc7a9f464f4d91f1730ab641bcd/research/code/hadamard_keller_ct_period_block_generic_support_rank_through16.js).

## Remote archive mechanisms

* [THM-4034 exceptional quartic conductor degree178](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/01-canon/theorems/THM-4034-exceptional-quartic-global-conductor-degree-178.md): the numerical-semigroup conductor alone misses a signed global relation. Here structural matching alone misses two upper-band identities.
* [Euler's named width-two pivot pool](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/research/euler-named-two-pivot-width-two-pool-exact-budget.md): literal two-block overlap changes a feasible read budget. Neighboring period blocks here restore the missing leading degree without assuming input pools are independent.
* [THM-3419 generic Kummer regular sector rank](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/01-canon/theorems/THM-3419-generic-kummer-response-regular-sector-rank.md): generic sectors and root-multiplicity effects must be separated; here the gcd ceiling and exact signed coefficient defects are separate layers.

Evidence supports the conjecture of eventual gcd-ceiling attainment for every finite support and all nonzero coefficients. A uniform structural proof or a genuine exceptional support above degree16 is more valuable than merely increasing a raw cutoff.
