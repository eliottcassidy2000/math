# Cyclotomic resultant excludes every two-site maximal Collatz exchange clock

**PROVED:** in the marked periodic adjacent-swap construction of the Plasma cycle chapter, a divisibility-maximal period t≥2 occurring at exactly two disjoint exchange sites cannot have its primitive denominator bank completely cancelled, for **every** t (prime, prime power, or mixed composite), every relative phase, and every base word with X=2^L>Y=3^H, H≥1. No coprime base counts or offset nonproportionality condition is needed. The surviving primitive bank is quantitatively at least (8/5)^φ(t)/κ with κ∈{1, largest prime of t}. For more sites there is an exact phase-sensitive resultant bound and an accompanying sufficient condition.

This is the continuation of [unique maximal clock](https://github.com/eliottcassidy2000/each-problem/commit/89be07e0d61a29f88b446ccee8b81cbd7e06e7a6), [phase arc](https://github.com/eliottcassidy2000/math/commit/51a62807835d0593e3e8c665ceee7f107cace1c4), [same-phase and narrow period-two windows](https://github.com/eliottcassidy2000/each-problem/commit/795decba1c07c707b151bc649d5a3b3d48db70f2), and [prime-power two-site exclusion](https://github.com/eliottcassidy2000/each-problem/commit/03eee2aea56fc7f5dab96901255fad489773f98a). The last leaves small mixed periods and proportional offsets open; a cyclotomic resultant removes both. The [Plasma pinned cycle source](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex) is a construction within parity words, not a general integer-cycle characterization. The concurrent peer correspondence independently verified the norm comparison.

## 1. A general resultant tariff with no zero-resultant loophole

Let P_t be the primitive prime-power part of X^t−Y^t, so homogeneous Φ_t(X,Y)=κ P_t. Here κ is either 1 or a single largest prime divisor p of t, at the first power; κ≠1 implies p≥5 because X even, Y divisible by3 and coprime. This inherited exact primitive-bank identity includes primitive full prime-power valuations. Nonprimitive denominators of other edit periods cannot remove these same factors when t is maximal.

Normalize the signed coefficients c_i=±2^(b_i)3^(k_i) of the sites at period t by stripping their common monomial u0=2^min(b_i)3^min(k_i), a unit modulo P_t. Let d_i=c_i/u0 and phase a_i∈[0,t−1]. The complete cancellation test at the primitive bank, up to units, is

    P_t | f(X/Y),   f(Z)=Σ_i d_i Z^(a_i),

where division is taken in the residue ring (Y coprime to P_t). Grouping equal phase exponents is permitted, but do not discard signed marks. Let R=Res(Φ_t(Z,1),f(Z)) be the integer resultant. Because X/Y is a root of the monic cyclotomic polynomial mod P_t, the integer Bézout identity for the resultant shows

    gcd(P_t,f(X/Y)) | R.

Indeed the same root relation holds modulo that gcd; both terms in an integer polynomial Bézout expression of R vanish there.

Crucially R never vanishes. The b_i are distinct physical swap positions. In a cyclotomic number field and at any place above 2 every root of unity is a unit, while the normalized d_i have pairwise distinct valuations. The unique minimum valuation in f(ζ) cannot cancel by ultrametricity, for any root of unity ζ, even with repeated phases. This proves R≠0 (and measures why no archimedean equality can make the norm argument degenerate). It is stronger than merely observing f is a nonzero polynomial.

Writing N=φ(t) and C=Σ_i|d_i|, the product formula for a resultant against a monic polynomial gives

    1≤|R|=∏_(ζ primitive t)|f(ζ)|≤C^N,
    P_t/gcd(P_t,f(X/Y))≥P_t/|R|.

There is also a phase-aware improvement. Let C_a be the sum of the normalized signed coefficients at phase a and c_t(k)=Σ_(ζ primitive t) ζ^k the integral Ramanujan sum. By AM–GM applied to the squared absolute values,

    |R| ≤ (M_t)^(N/2),
    M_t = (1/N) Σ_(a,b) C_a C_b c_t(a−b).

For prime t this is exactly [t Σ C_a² − (Σ C_a)²]/(t−1). These bounds apply to arbitrary many tied sites, not just pairs, and retain the actual phase labels. Thus complete cancellation is impossible whenever either bound is strictly below P_t. The phase-aware bound counts an actual finite character orbit, neither an unmarked sum nor random phases.

## 2. Uniform two-site norm comparison

For two ordered disjoint sites b1<b2, normalize by the common monomial. Their magnitudes are a=3^v and b=2^u with 0≤v≤H−1, 1≤u≤L−2, so

    C=a+b≤Y/3+X/4=X(1/4+s/3),  s=Y/X∈(0,1).

For each primitive root ζ, |1−sζ|≥1−s; also

    |1−sζ|²=(1−s)²+s|1−ζ|².

Multiplying the latter inequality over all primitive roots yields Φ_t(X,Y)≥X^N s^(N/2) Φ_t(1,1). Since t≥2, Φ_t(1,1)≥1. Combining both inequalities,

    Φ_t(X,Y)≥X^N max(1−s,√s)^N.

Uniformly for 0<s<1,

    max(1−s,√s) > (8/5)(1/4+s/3).

For s≤3/8, the left side is at least 5/8 and the right at most 3/5. For s≥3/8 square √s>2/5+8s/15; the resulting concave quadratic is positive at 3/8 and1, hence throughout the interval. Therefore

    P_t > (8/5)^N C^N /κ ≥ (8/5)^N |R|/κ.

If κ=1 the ratio exceeds one. If κ=p≥5, then N≥p−1, and (8/5)^(p−1)>p (already true at5, then increasing ratio). Hence P_t>|R|≥gcd(P_t,f(X/Y)); full cancellation impossible for every period. Quantitatively a surviving primitive denominator exceeds (8/5)^φ(t)/κ. The result does not depend on the actual phase displacement or the relation Hu=Lv, and uses no large-clock cutoff.

This proof uses only the exact affine coefficient of a disjoint adjacent swap, the maximal-clock primitive-bank identity, and elementary cyclotomic norms. Thus it covers all phase choices, including phase modulo two and t with many distinct prime factors, including any proportional offsets that escaped the powered phase approach.

## 3. Many-site span test independent of phase width

After common-monomial stripping the normalized absolute sum is exactly the local numerator-change bank of the physical window extending from the first site to the end of the last site. Let its length be w, odd count h, and number of disjoint marked unequal dominoes s0. Every unmarked zero contributes factor 2 to dominoes to its right, every unmarked one factor 3 to those to its left. Moving unmarked zeros before all dominoes and unmarked ones after all dominoes simultaneously maximizes all contributions. The resulting bank is

    C ≤ 2^(w−h−s0) 3^(h−s0) (4^s0−3^s0) = B.

This is the sharp domino compression from the concurrent edit-budget analysis. Combine it with the norm tariff to obtain an exclusion at ANY phase assignment whenever

    κ B^φ(t) < Φ_t(X,Y).

In particular a period-independent physical sufficient condition is B < (2/3) max(X−Y,√(XY)): since κ^(1/φ(t))<3/2 (p≥5 gives p^(1/(p−1))≤5^(1/4)<3/2), the full bank cannot divide even the resultant. This sufficient condition is different from one based on the shortest phase arc; it applies even when marked phases are scattered around the entire period. The mean-square Ramanujan expression may improve it substantially for a given signed phase assignment.

The bound is not universally satisfied for three or more sites, and a large resultant does not prove cancellation. Repeated multi-site mixed clocks remain a genuine residue test.

## 4. Exact mixed-composite replay and typed lenses

Enumerate every base word of lengths 4..8 with X>Y>1, every disjoint pair of unequal adjacent sites, and every relative phase at periods 6,10,12,14,15,18,20,21,22,24,26,28,30,33,35,36,42,45,60. Compute Φ_t via the divisor recurrence, strip its possible largest-prime factor, and take the exact gcd of normalized signed phase numerator with that bank. All 636,160 tests survive, including 6,358 partial cancellations; minimum surviving bank 127. The elementary proof, not this finite screen, handles the unbounded mixed or proportional families.

Archive roots: [wild repeated cyclotomic Frobenius order](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/research/frobenius-wild-repeated-cyclotomic-two-step-exact-coupled-order.md) retains coupled prime powers; [minimal cyclotomic directions](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/collatz_cyclotomic_minimal_directions_20261210.md) distinguishes physical marks from omitted modes; [simplex/cuboid cyclotomic](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/simplex_cuboid_cyclotomic.md) supplies an older homogeneous norm viewpoint. The general phase covariance is a cyclotomic Ramanujan kernel, not a GRH zero statement. The closure is for the specified periodic exchange construction, not ordinary Collatz cycles in general, and says nothing about divergent orbits.


## 5. Three tied sites on a balanced cyclic base: all periods

The phase-independent window tariff closes the three-site case for **every cyclically balanced mechanical/Christoffel base**, including repeated nonprimitive mechanical bases. It does not require the phases to fit a short arc or the edits to be consecutive. Other edit periods may still be arbitrary, provided the three tied sites have maximal period t.

Choose the largest cyclic gap g between the three marked starting positions, so g≥ceil(L/3). Rotate the base cut to the next marked start. Each marked unlike pair remains intact (the cut lies at its start, not inside another disjoint pair). The physical window from first start to the end of last pair has length w=L−g+2≤2L/3+2. This rotation of the periodic word preserves the primitive bank: the cyclic shift acts affinely on its rational cycle point by a numerator multiplier power of 3 and division by a power of 2, both units at every primitive prime. Equivalently the old sites are relabelled and their phase origins shift by whole base blocks, leaving their periods and maximality unchanged. For an integer cycle one may also simply rotate its starting state.

A balanced cyclic base of H ones and length L has h≤(H/L)w+1 ones in this window. Since X>Y, H/L<p=log_3 2. With three dominoes the sharp bound from section 3 becomes

    C≤ (37/216) 2^w (3/2)^h
     ≤ (37/144) 2^((2−p)w).

Consequently

    C/X ≤ (37/144) 2^((2−p)(2L/3+2)−L).

The exponent decreases for L≥24 because p>1/2. At L=24, using p>0.6309, its value is at most .6438<2/3. Therefore

    C/X < (37/144)(8/5) = 37/90
        < (√5−1)/3 ≤ (2/3)max(1−Y/X,√(Y/X)).

The last inequality follows because the two functions cross at (3−√5)/2 and their maximum is minimized there. For the middle comparison, (67/30)^2<5. This is exactly the period-independent sufficient bound in section 3, so every such balanced base of L≥24 is excluded.

**Small lengths.** For lower mechanical words w_i=floor((i+1)H/L)−floor(iH/L), L=6..23, enumerate all three disjoint cyclic unlike start positions and all three rotations to a start. There are 28,326 triples. All but two satisfy the same exact sufficient test C<(2/3)max(X−Y,√XY), verified by integer comparisons 3C<2(X−Y) or (3C)^2<4XY. The two are the same alternating length-six base (H=3), starting all three dominoes at the even or odd positions. The canonical normalized magnitudes are 9,12,16, hence C=37 and X=64,Y=27. All primitive ζ≠1 satisfy |64−27ζ|>37. If κ=1 the resultant bound closes directly. If κ=p≥5, use Φ_t(X,Y)≥(1728)^(φ(t)/2). For p≥37, (1728/1369)^((p−1)/2)>p: at p=37 the exact comparison is 1728^18>37·1369^18, and the ratio grows faster than p thereafter. Thus Φ_t>p·37^φ(t). For the remaining primes, let d=ord_p(64/27). A nonprimitive p in Φ_t requires t=d p^e, e≥1. Here is the exact finite order/inequality table at e=1:

|p|d|minimal t|φ(t)|1728^(φ/2)>p·1369^(φ/2)?|
|---:|---:|---:|---:|---|
|5|4|20|8|no|
|7|2|14|6|no|
|11|5|55|40|yes|
|13|2|26|12|no|
|17|16|272|128|yes|
|19|6|114|36|yes|
|23|11|253|220|yes|
|29|28|812|336|yes|
|31|10|310|120|yes|

For p=5,7,13 the comparison at e=2 already passes (multiply the listed φ by p). Higher e only improves it. The three remaining individual clocks t=20,14,26 have exact primitive banks 47798026766381, 6920732911, 255482254825706096917, respectively, exceeding the corresponding bounds 37^φ(t)=3512479453921, 2565726409, 6582952005840035281. These are homogeneous cyclotomic evaluations divided by p, with no approximate root computations. So the exceptional base also satisfies the strict resultant test in every case.

The elementary balancing hypothesis is used for L≥24; the finite small-length sweep covers every lower mechanical word and hence its rotations, which are the cyclic balanced Christoffel bases. The proof does not assume an unverified classification of arbitrary nonmechanical finite balanced strings.

No assumption about actual parity of rational periodic points is used beyond the inherited denominator-to-integer-cycle implication. A nonzero primitive bank at the maximal period rules out integral cycles in this construction. Four or more tied sites on a balanced base remain a different regime because the shortest physical arc can occupy at least 3/4 of the base and the above exponent may be positive.


## 6. Balanced base with many edits: a sparse-density exclusion, not just three sites

The sharper use of balance is to price each **marked coefficient itself**, rather than the maximum over arbitrary reorderings in the window. This considerably extends section 5 to growing numbers of tied sites.

Let s0≥2 disjoint marked starts have largest cyclic gap g. Rotate so their starts lie at 0=b_1<...<b_(s0)=L−g. Let h_i=k_i−k_last. Because the two corresponding unlike pairs each contain one odd bit, h_i equals the count of odd bits in the interval between their first positions, length b_last−b_i. Cyclic balance yields

    h_i ≤ (H/L)(b_last−b_i)+1.

Hence each stripped term satisfies

    2^(b_i)3^h_i ≤ 3·2^(b_i) (3^(H/L))^(b_last−b_i) < 3·2^(b_last).

The last term is exactly 2^(b_last). Thus

    C≤(3s0−2)2^(L−g).

In particular all maximal-period sites in any balanced base obey a phase-independent exclusion whenever

    2^g > 90(3s0−2)/37.

Indeed then C/X <37/90 < (√5−1)/3 ≤ (2/3)max(1−Y/X,√(Y/X)), so section 3 proves the primitive bank survives, whatever the period t≥2 and its phase assignment.

Pigeonhole gives g≥ceil(L/s0). The sufficient condition includes every fixed number of tied sites at sufficiently large L, and even s0≤L/(log₂ L+4) for all sufficiently large L: then 2^g≥16L while 90(3s0−2)/37<8s0≤8L. Much more exactly the obstruction uses the real maximum **physical spacing**, not a bound on number of phase labels.

Consequently any integral periodic point in this balanced-base exchange grammar would require, at **each** maximal clock t, a site bank of cardinality Ω(L/log L) for growing base length, with no long unmarked physical gap. This is not a statement for arbitrary unbalanced parity words and does not exclude a dense marked bank. The improvement combines the old Berggren/Christoffel balance mechanism with the named cyclotomic resultant, not with a heuristic probability of parity. The previous three-site theorem retains its exact all-length completion and supplies a concrete finite fence.
