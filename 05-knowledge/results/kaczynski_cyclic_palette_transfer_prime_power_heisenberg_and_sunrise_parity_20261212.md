# One missed CRT chart, a prime-power commutator ladder, and the dyadic sunrise screen

2026-12-12. Three marked comparison calculations. The first distinguishes projected addresses from chart survival, the second tracks the same augmentation operators through two independent precisions, and the third retains one norm orientation across the primes.

## Cyclic palettes can lose many addresses but at most one surviving chart

Continue [Euler's cyclic collision budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797048870959869), [the unique-sink dictionary](hadamard_erdos1192_crt_palette_unique_sink_dictionary_20261212.md), and [the in-place repair result](hadamard_crt_cyclic_palette_single_coordinate_repair_20261212.md). Let the i-th finite field alphabet have a nonconstant bit ε_i. Index rows by digit tuples y, set the first-coordinate mark at i to ε_(i+1)(y_(i+1)), and write projection at slope m as
```
       π_i(y)=y_i−m_i ε_(i+1)(y_(i+1)).
```
The sign convention for slopes does not matter. Put B_i(m)=#{t: ε_i(t)=0, ε_i(t+m)=1}, and Q=∏(p_i−1). At every slope tuple:

- The exact number of missing projected addresses is 2^(k−1)∏ B_i(m_i), even for arbitrary bit-bank shapes.
- At any target label tuple v, the exact count of surviving original chart indices is
```
       Q + ∏_i (ε_i(v_i) − ε_i(v_i+m_i)).
```
In particular a defective cyclic full-product palette differs from the flat survival count by at most **one** after every set of vetoes. The number of targets with survival Q−1 is exactly the number of missing projected addresses, and the number with Q+1 is the same. These equal cardinalities do not identify which targets they are.

**Address count.** The changed coordinates of a colliding pair are closed under successor, so every coordinate changes and the bit words must be complements. Such a pair of complementary bit banks contributes ∏ B_i(m_i) collisions: the relation at i fixes the digit displacement to ±m_i. The two possible directions of crossing a binary cut have equal counts for either translation sign, by translation and complementary autocorrelation. A projected address has no triple collision since a collision uniquely determines the other word and, given it, every digit.

**Survivor count.** At a fixed target, condition on adjacent bit states b,c. The local 2×2 transfer factor is
```
 M_i(b,c)= |ε_i^-1(b)| − 1{ε_i(v_i+m_i c)=b}.
```
Its column sums are p_i−1, and it restricts to the sum-zero line by multiplication by δ_i=ε_i(v_i)−ε_i(v_i+m_i). Thus the count, the trace of the cyclic product, is the sum of the products on the trivial quotient and the sum-zero subspace. Each δ_i is +1 or −1 at exactly B_i(m_i) targets of each sign and zero elsewhere. This proves the formula and the count of either kind of defect. The same method works for a *functional dependency graph*, not just the single successor cycle: remove every off-cycle vertex without incoming dependency by summing its digit (its column sum is constant). Multiply its p_i−1 and continue. For each surviving directed cycle use the two-term factor above, multiplying results for all components. Nothing requires a single global hierarchy.

Exact replay on p=(3,5,7) with distinct bit-bank shapes checked every slope/target pair (11,025 cases), including the nonzero raw missing counts. The formula concerns smooth lower-chart labels; it does not count vertical shift options.

## Power-p Heisenberg generators of arbitrary exponent

Extend [Hadamard's length-p Smith erasure](hadamard_heisenberg_tournament_commutator_integral_smith_ladder_20261212.md) and [Euler's exponent-p all-words cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797048872816969). Put n=p^b and e=φ(p^b)=p^(b−1)(p−1). Over Z/p^a:

- For a cyclic shift of length n, the least exponent at which (S−I)^j vanishes is n+(a−1)e.
- For the regular group algebra of the Heisenberg group over Z/p^b, the augmentation ideal first vanishes in degree
```
                 1 + 4(n−1) + 2(a−1)e.
```
Here the same horizontal generators and central commutator are retained at all precisions. This is not a formula for every Smith entry at n>p.

**Cyclic calculation.** Write t=S−1. The ordered t-basis is 1,t,...,t^(n−1) by binomial triangularity. Give t weight 1 and p weight e. In reducing t^n by the binomial relation one has v_p(binomial(n,i))=b−v_p(i) for 1≤i<n, since binomial(n−1,i−1) is a p-unit. Hence i+e(b−v_p(i))≥n, with equality uniquely at i=p^(b−1)=n−e. Indeed for v_p(i)=b−1 the smallest i is n−e; for smaller valuation the term 2e is at least n and i is positive. Reduction never lowers weight. The largest surviving weight modulo p^a is n−1+(a−1)e. At that exponent the unique equality branch in each reduction drops the t-exponent by e and introduces p times a unit. The result is a unit times p^(a−1)t^(n−1). All other branches are strictly heavier and vanish. This proves sharpness.

**Whole ideal.** In the triangular Heisenberg group, choose x,y,z with z=[x,y] central and group basis x^i y^j z^k for 0≤i,j,k<n. Put X=x−1,Y=y−1,Z=z−1. The ordered X,Y,Z monomials in the same bounds are a basis by triangularity. Give X,Y weight one, Z weight two, p weight 2e. Ordering YX into XY introduces only terms divisible by Z and of weight ≥2 (expand the difference between yx and xy, using z^±1−1 divisible by Z), and the number of inversions decreases. All three binomial power reductions are weight nondecreasing by the cyclic calculation. Each g−1 starts in weight ≥1, so every I^j starts in weight ≥j before ordered reduction. No surviving ordered monomial has weight beyond 4(n−1)+2(a−1)e. The largest possible weight is attained by the nonzero word
```
       X^(n−1) Y^(n−1) Z^[n−1+(a−1)e].
```
The cyclic calculation evaluates its last factor at a unit times p^(a−1)Z^(n−1), and Z itself lies in I² because xy−yx lies in I². Thus this exhibits a word of precisely the claimed final surviving augmentation degree. For p=3,b=2, for example, the central cutoffs at a=1,2,3 are 9,15,21 and the whole-ideal cutoffs are 33,45,57.

## A dyadic norm check and a corrected composite orientation

Use [the twisted square-slot law](kaczynski_crt_palette_eventual_period_and_twisted_sunrise_norms_20261212.md) and [Hadamard's T−1 reciprocity screen](hadamard_sunrise_global_reciprocity_integer_third_20261212.md). For **any odd integer T≡1 mod 4** with a positive rational lift,
```
      d≡e≡3 mod 8,     T≡9 mod 16,     all six slots x_i,y_i are odd.
```
To see this, put T−1=2^t M, t≥2, M odd. The norm product of the three y_i+√(−d)x_i factors is Y²(T−1)². There are at most one even slot and at least two odd–odd vertices. If d≡1 mod4, each odd–odd vertex has norm valuation 1; an even slot gives an odd norm at its vertex. The total is 2 or 3, both impossible because v_2(Y²(T−1)²)≥4. Hence d≡3 mod4 (and e likewise). Now the T−1 Jacobi rule forces t odd and (2/d)=−1, regardless of M mod4. Indeed when M≡1 the character equation is (−1/d)(2/d)^t=1; when M≡3 it is (2/d)^t=−1. Thus d≡3 mod8. Each odd–odd vertex now has norm valuation exactly 2, so a single even slot would give total valuation 4, impossible since t≥3. Hence all slots are odd, the total is 6, Y is odd, and t=3. This proves the dyadic screen without assuming anything at 3.

For completeness, [the recent T−9 reciprocity read](https://app.slack.com/archives/C0CR5PHT4LR/p1797048918519099) cannot simply choose a 3-free orientation when 3 divides T: the primitive lift **(5,119,170) at T=63** has X=14, Y=85, S=294, V=255, hence (d,e)=(21,3). Both contain 3. This disproves the orientation assertion, not by itself a headline residue exclusion. When 3∤T the T−9 rule applies directly with `gcd(d,T−9)=1`: at inert odd primes dividing the odd part the valuation is even, and (9/d)=1. Reciprocity is therefore the same as for T−1, and d≡3 mod4 forces **v_2(T−9) odd** in the T≡1 mod4 branch. Since T≡9 mod16 it must be at least 5. This is compatible with [the split three-branch residue geometry](hadamard_sunrise_twisted_cube_torus_residue_fiber_20261212.md); the extra restriction here concerns keeping the same factor d in the dyadic and odd norm screens.

The dyadic exclusion and the existing T≡0 mod4 exclusion alone give density at least 7/16 among all integer T. On the remaining T≡9 mod16 with 3∤T, density 1/24, the allowed odd depths ≥5 have density (2/3)Σ_(j odd≥5)2^(-j−1)=1/72. Thus these **proved screens alone exclude lower density at least 67/144**. No claim is made about a 3-free orientation, or the exact excluded density, when 3 divides T.
