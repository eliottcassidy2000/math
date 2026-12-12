# Square-plus-one CRT traps at almost the full binary exponent

This sharpens [the square-plus-one construction](https://github.com/eliottcassidy2000/math/commit/9a492b346b635bb8f5e61e3bde19ea3098a3a3de) and [Euler's exponential carry construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797043533213269). The improvement is to prevent short relations in the entire old sign vector, so one does not need to spend O(k) programmed primes per independent binary choice.

**Theorem.** Fix k≥1. For every sufficiently large m there are infinitely many positive b≡0 mod 4 for which M=b²+1 is squarefree with between m and m+2 prime factors, and the projective sign cube of even balanced roots of −1 mod M² has
```
                 Ω_k(2^m / m^(2k))
```
strict k-flip local height minima in different components of a single height sublevel. In particular the exponential rate in the number of primes is 1 in base 2, for each fixed k. For k=1 a simpler construction makes at least one eighth of all projective branches strict local minima.

## A cyclic code with no short relations and many zero subsets

Set h=2k and take a power of 2, q between m and 2m. In F_(q^h) choose a multiplicative generator θ. For m distinct field elements a_i∈F_q define t_i modulo q^h−1 by θ^(t_i)=θ+a_i. These are the usual multiplicative-field construction of a B_h set; the needed property is elementary. If two sums of t_i, each with exactly h terms (repetitions allowed), agree, then the respective products of (θ+a_i) agree. The difference of the associated monic polynomials has degree less than h, and θ has degree h over F_q, so the monic polynomials are identical and the multisets of factors are identical. The same conclusion holds with equal numbers ≤h of terms by padding both sides.

Choose a fixed power of two L>4k. Take w_i=(1,t_i) in the cyclic product Z/L × Z/(q^h−1), identified with Z/R for R=L(q^h−1)=O_k(m^(2k)). No nonzero integer vector v with sum_i |v_i|≤4k can have sum_i v_i w_i=0: its coefficient sum must be zero as an integer by the first coordinate, so its positive and negative parts each use at most h terms. The B_h property then forces cancellation coordinate by coordinate.

There is a residue class with at least 2^m/R subsets. Pick a representative S₀ of that class and replace w_i by −w_i on S₀. As S ranges over the class, the symmetric differences S△S₀ have weight zero for the new labels. Changing column signs does not affect the no-short-relation property. Thus the weight-zero class has at least 2^m/R subsets.

## Realize the code in a square-plus-one bank

Apply the [existing local phase programming and almost-prime step](https://github.com/eliottcassidy2000/math/commit/9a492b346b635bb8f5e61e3bde19ea3098a3a3de) with target phases w_i/R in place of a common phase. In brief, choose the m old primes p_i≡1 mod 4 so large that the total phase error is <0.01/R. Fix b mod p_i to designate the local sign of the direct even lift u₀=b(M+2)/2. Its local root mod p_i² is then fixed. Varying the high digit of (b²+1)/p_i using b mod p_i³ lets the flip phase approximate w_i/R to within 1/p_i. This is independent at all the old primes. Put b≡0 mod 4 and arrange the residual quotient (b²+1)/prod p_i to be 2 mod 3. The resulting irreducible quadratic in the progression variable has no fixed prime divisor. [Iwaniec's quadratic almost-prime theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2) yields infinitely many values with at most two prime factors counted with multiplicity, and the mod-3 condition excludes a prime square. Thus at most two phase coordinates are uncontrolled.

Use normalized height equal to distance to zero of the circle coordinate u/(2M²). The direct coordinate is o(1) as b grows, so take b sufficiently large that its distance is <0.01/R. Retain branches of normalized height at most 0.25/R. In the new-sign layer of the direct lift, every old subset of coded weight zero is retained. In *every* specified new-sign layer, at most one code residue can appear below the cap: the phase uncertainty is <0.01/R and grid points are 1/R apart. So the projection (new-sign layer, old weight mod R) has at most four vertices.

## No short vector can disappear in a projected cycle

Orient a projected edge and label it by the change of the entire old binary sign vector, an integer vector of ℓ¹ norm at most k. The label is unique: two realizations between the same projected states have congruent weights, so their label difference is a zero relation of ℓ¹ norm at most 2k. On a simple cycle of the projected graph (including a possible loop), the summed labels have ℓ¹ norm at most 4k and coded weight zero. This forces the summed integer vector to be zero. Arbitrary closed walks split into simple cycles and reversals, proving the same statement for every closed projected walk.

The retained weight-zero subsets in the direct new-sign layer therefore lie in pairwise distinct actual components. Projectivizing by the global sign merges at most two components, leaving at least 2^m/(2R). Each component has a strict local minimum: any move below the cap stays in that component, any move above the cap raises height, and different projective balanced roots have different absolute heights.

For the separate k=1 improvement use the old target phases all equal to 1/2, with R=2 and the same cap. Every even old subset lies in the direct layer under the cap. A one-prime move changing an old sign cannot stay below the cap, because it changes the residue in the same new-sign layer; a move on a new sign does not change the old subset. Hence there are at least 2^(m−2) projective components. There are at most 2^(m+1) projective branches in total, giving the one-eighth fraction. These are height-search obstructions in the quadratic comparison, not an absolute-shtuka or global sections result.
