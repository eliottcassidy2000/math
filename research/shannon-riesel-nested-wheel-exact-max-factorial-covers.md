# Exact nested-wheel theorem and factorial covers at the 3→5→7 prime transition

The [November Zsigmondy-wheel atlas](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md) left W1, whether nesting is without loss, as a conjecture. In the nontrivial range this follows from the CRT fiber argument directly, and gives a stronger optimization theorem. We also obtain exact counts of all minimum-prime-odd-part covers at 24, 80 and 112, and a two-sign obstruction.

Let W(2^a m) be the set of odd primes whose doubling order divides N=2^a m, with m odd. Each guard chooses a single congruence residue modulo its order. Let C_m be the largest number of points of Z/m coverable by one selected residue class modulo d=oddpart(ord_p(2)) for each non-dyadic prime in W(N). The mixed guard p of order 2^i d restricts on each marked dyadic row c∈Z/2^a either to nothing or to one class modulo d, by CRT.

**Exact maximum theorem.** For base 2 and 0≤a≤5,
[
\max_{\text{all phases}} |\text{covered phases}|=2^a m-m+C_m.
]
For a≥6 the maximum is 2^a m because the dyadic guards alone suffice.

Proof: through order32 there is exactly one prime of each dyadic order 2,4,8,16,32 (the five known Fermat primes F0...F4); hence the dyadic guards cover at most 2^a−1 rows. Any given pattern leaves k≥1 uncovered rows. In each, the restriction of the mixed guards covers at most C_m points. Thus its total is at most (2^a−k)m+k C_m ≤2^a m−m+C_m. Conversely choose nested binary residues 0 mod2,1 mod4,... leaving exactly the row 2^a−1. Lift an optimal odd cover by CRT, aligning every guard's dyadic part with that row. This attains the bound. At a≥6, 641 and 6700417 both have order64 and supply the two distinct final leaves after nesting the first five dyadic guards. For m=1 set C_m=0 (no mixed guards); for a=0 the one row is the whole set. Thus the exact existence criterion is “dyadic subwheel covers OR odd wheel covers.” This resolves W1 when the dyadic wheel is incomplete, and corrects its unqualified wording when it is complete. No need to classify nonnested choices separately. For a wheel that cannot be fully covered (C_m<m), every maximizing pattern must have k=1. The dyadic guards must be pairwise disjoint and hence are exactly nested along the path to the unique hole, up to choosing that hole. This is a precise binary-tree consequence, not just a density estimate.

## Prime odd-axis case, exact labelled counts

If m=q is odd prime, let c be the number of mixed primes. Each covers one column, so C_q=min(q,c). In particular 8×3 is covered with 3 mixed primes; 8×5 has precisely one hole at maximum; 8×7 has two holes. This recovers the 24/40/56 distinction with no search over global phases.

Suppose a≤5, c=q and some mixed prime has full dyadic valuation a (order 2^a q). Every full cover must have exactly one uncovered dyadic row: all q mixed guards must be present in every uncovered row to cover all q independent columns, but the full-order guard is present in at most one row. Thus all dyadic classes are nested, determined by the choice of missing row, and all mixed primes assign their column phases bijectively to the q columns. Conversely every such assignment works. This gives exactly
[
2^a q!
]
distinct marked phase patterns. Translation by Z/N acts freely (common modulus is N) so there are (q−1)! normalized patterns up to translation—not merely a lower bound. The older exact factor-order atlas has:
 
| odd prime | critical a | period | mixed primes | marked covers | translation classes |
|---|---:|---:|---:|---:|---:|
| 3 | 3 | 24 | 3 | 48 | 2 |
| 5 | 4 | 80 | 5 | 1,920 | 24 |
| 7 | 4 | 112 | 7 | 80,640 | 720 |

The counts of full-order primes are respectively 1,1,2, so the hypothesis holds in all three cases. The odd assignment itself is an exact S_q-torsor: permutations of columns act freely. CRT translation quotients by the regular C_q action, while quotienting by all odd-axis affine relabelings gives (q−2)! orbits (1,6,120). This is about named arithmetic phase choices, not a claim that S_q acts by automorphisms of a single ordinary tournament. It gives a concrete factorial family alongside the [CM 3→5→7 ramifications](https://github.com/eliottcassidy2000/math/blob/85f09c5bda9e2010d59b8fbbf29117d44e46863f/research/shannon-eisenstein-torsion-riesel-three-chart-126-overlap.md). At the dyadic depth six the Fermat-5 two-factor split explains why later odd primes stop determining mere existence; it does not constrain future Fermat primality.

## One-prime/two-sign obstruction

For self-dual Riesel/Sierpiński coverage with the same coefficient, a guard may serve both signs only for even doubling order; the sign-change phase shift is half that order. Suppose a≤5, q odd prime, and keep the genuine dyadic order-2 guard. Its two opposite sign classes cover complementary parity halves. For any higher dyadic guard, its shift is even, so it can add points in the initially uncovered parity half of **at most one** of the two signs. Across both sheets, even with all such guards, at least (2^{a−1}+1)q cells remain uncovered after the dyadic passes. A mixed even-order guard of order 2q changes parity on sign-reversal; its total useful capacity across both still-uncovered parity halves is at most 2^a cells. One of order 2^i q, i≥2, has an even half-shift, so it serves at most one initially uncovered parity half, giving capacity at most 2^{a−i}. Thus a necessary condition is
[
2^a\nu(2q)+\sum_{i=2}^a 2^{a-i}\nu(2^i q)\;\ge\;q(2^{a-1}+1).
]
Omitting the order-2 guard cannot improve feasibility since it may always be added with arbitrary sign phase. Applying the atlas factor counts at the three critical periods gives a total combined-hole lower bound of 12,22,35 respectively for 24,80,112. These are obstruction lower bounds, not claims of sharp two-sign maxima. (Odd-order guards usable for just one sign change the model; this is the same-prime self-dual-wheel definition W3.)

The rooted-grid proof is analogous to the [Mondrian 42 crossing homology](https://github.com/eliottcassidy2000/math/blob/f899e9ad56b3a1a5c27723409340b3d38450745c/research/shannon-tournament-surface-classification-and-mondrian-seam-homology.md): keep the actual contact row and its independent phase directions; counting a total scalar loses the obstruction. It uses the known primitive-order data and does not settle the least Riesel number globally.
