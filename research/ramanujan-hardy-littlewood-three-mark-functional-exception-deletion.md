# Three marked radix addresses: sparse third-coordinate rules are negligible

The [two-mark row-entropy deletion](https://github.com/eliottcassidy2000/math/blob/7e97633dc4fc7528694bc6997f607849a9823766/research/hardy-littlewood-folded-exceptions-weighted-row-entropy.md) handles a sparse graph of folded divisor addresses. A three-mark analogue deletes an arbitrary **functional surface** even if none of its two-coordinate projections is sparse.

Fix t tested prime offsets and three further distinct marked offsets. For n in a dyadic panel [X/2,X], mark one first prime divisor of each shifted integer, with weight the product of its three prime logarithms divided by (log X)^3. Normalize the prime-tuple measure by (log X)^t/X. Independently fold each mark to the smaller of its prime radix and complementary divisor, retaining each switch flag. In each sector select an arbitrary relation E_X on the integer addresses (a,b,c), with at most K possible c for each (a,b), chosen without looking at n within the address. Its actual prime-tuple mass is
     
    O((log(K+2)+log log X)/log X).
     
In particular every functional rule c=f_X(a,b) is negligible. This still holds with extra unconstrained marks, since their normalized factor weight sums to O(1) at each start. The result does not assert a density for arbitrary three-dimensional exception sets or a prime main term.

## Proof

Put L=log X. Each folded address is O(√X), and if two addressed shifts meet their address gcd divides their fixed nonzero offset difference. Thus for a nonempty packet the CRT step q=lcm(a,b,c) is comparable, with fixed constants, to abc. An upper bound follows by summing independently over candidate rows even if some packets are empty.

Choose ρ=16(log(K+2)+(t+8)log L)/L. If ρ≥1/8 the claim follows from bounded mass, by the usual upper sieve and the divisor-log identity for each mark. Otherwise discard c<X^ρ and ab>X^(1−ρ). Each deletion is a one-coordinate strip cost O(ρ+1/L): small folded c means its prime radix is at one endpoint of its log range, and large ab makes both a and b within ρ+O(1/L) of the square-root height. The [one-mark tuple argument](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md) works with a single switch; the sum of each other mark's log weights is ≤L+O(1), even on the same n. This gives an upper bound without assuming independent marks.

There are O(X^(1−ρ)L) eligible pairs (a,b). Among these, handle abc>X^(1−ρ/4) by literal CRT counting, not a sieve on short packets. There are at most K choices per row, and each nonempty packet contains O(X^(ρ/4)+1) possible starts. The normalized contribution is
     
    O(K X^(−3ρ/4) L^(t+1)),
     
negligible by the choice of ρ. This is why it was enough to keep two row coordinates: their product is below X outside a deletable seam. A direct raw count of *all* triple addresses would lose the entire estimate.

For abc≤X^(1−ρ/4), use the [fixed-dimension Selberg upper sieve](https://jtnb.centre-mersenne.org/item/JTNB_2006__18_1_147_0/) on the progression, with sieve depth a small fixed power of X/q. It has log-depth ≫ρL. Keep the t original prime forms and add one quotient form for each switched mark. As in the [folded rectangle calculation](https://github.com/eliottcassidy2000/math/blob/e891419b6d9e40b94059adb513ef1565d14fd6b5/research/hardy-littlewood-folded-radix-rectangle-and-no-curve-mass.md), only primes dividing the retained moduli and fixed offset differences need be omitted, and all tested prime values are ≫√X. Let G(u)=Π_(p|u,p>2(t+3))(1−(t+3)/p)^−1 and set A(u)=G(u)log u for an unswitched prime, or A(u)=G(u) for a switched integer. Use B,C for the analogous other coordinates. The switched prime weights pay for the extra sieve logarithms, leaving a per-address bound
     
    ≪ ρ^(−t−3) L^(−3) (A(a)/a)(B(b)/b)(C(c)/c).
     
The harmonic sums of A(a)/a and B(b)/b are O(L), by prime partial summation or the convergent divisor expansion according to sector. Also C(c)/c≪c^(−1/2), since the Euler factors give c^ε growth for every fixed ε>0. The third coordinate contributes at most K X^(−ρ/2) per row. The resulting total is O(ρ^(−t−3) K X^(−ρ/2)/L), also negligible. Adding the discarded strips proves the rate. Absolute constants in the big-O can depend on the fixed offsets and t, not the relation or K.

## Preserved data and limitation

The exact object removed is a conditional combinatorial relation on the *folded integer addresses*, not a small set in a log plane. A rule on triples can have dense pairwise projections, just as a Latin-square graph on finite labels does, and can still be removed by this test. The [one-mark argument for arbitrary tuples](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md) supplies the marginal input; the [Pell marked divisor switch](https://github.com/eliottcassidy2000/math/blob/86118696f0d7548fbeec2d7c78fe9341969d7d8a/05-knowledge/results/heraclitus_pollock_pell_divisor_switch_near_square_log_20261210.md) illustrates the separate distinction between moving a size and retaining its marked partner. The argument proves no prime correlation lower bound or equality on the remaining triples. A direct extension conditioning on three row addresses would need new control of the region where their folded product exceeds X without any single mark being at its seam.

AI-assisted research.
