# An unconditional logarithmic fifth-ramp gain on many caps

The [growing fifth ramp](https://github.com/eliottcassidy2000/math/blob/479d3aac36c5f09957c7d03f66c31153171a3f4a/research/gilbreath_unbounded_fifth_ramp_and_schinzel_many_ramps_20261214.md) puts the hot append back on the fifth quadratic chart and uses a Pell orbit to return to the small wheel. Combining that endpoint with [a null-direction shear](https://github.com/eliottcassidy2000/math/blob/d8c5ab8aa8397eacf7a0760e00e5056f8c461256/research/ramanujan_gilbreath_short_fifth_ramp_quadratic_cap_spacing.md) gives a polynomial return without the Pell order.

**Theorem.** There are arbitrarily large even full caps B with an all-prime-admissible gap word having at least **2B+c log B** exact step-two comparisons before a hot one, for an absolute c>0. More quantitatively, for each fixed 0<ε<1/2, and all sufficiently large X, at least order X^(1/2−ε) caps in [X/2,X] allow at least 2B+c_ε log X cold comparisons. This is *wheel admissibility*, not a consecutive-prime realization.

## The unit null mark avoids every inert prime

For integer t set
```
b = 1 − t + 2t²,
y = 1 + 4t²,
z = 2 − 4t + 4t².
```
Then y²+z²=8b²−3 and y+z=4b−1. If an odd inert prime p≡3 mod 4 divided 8b²−3, it would divide both y and z. But 4b≡1 gives 2(8b²−3)≡−5 modulo p, impossible at such a prime. Thus the four full unit-floor mountain charts have no opposed-center collision at any inert prime: their only candidate differences, after clearing the denominator, are 5, 4b²+1, and 8b²−3. One may obtain the polynomial by holding A=4b−y−z=1 fixed on the cone (4b−y−z)(4b+y+z)−(y−z)²=6. The explicit identities were checked for t=0,…,1000 as well.

## Put the hot endpoint back on the same chart

Let w≡1 mod 3 be large, K=2048+32(w+2), and M the odd primorial through K. Set t=Mk, k≥1, and take b≥2w+3. The four long ramps are two unit-floor mountains. Their period in full offsets is L=2(b²−1), with ascent centers −1/4 and L−1/4 and descent centers 2b²+1/4 and L+2b²+1/4. On the fifth ramp ascend from half-gap 1 to w, then append half-gap 2w+3. The hot half-difference is w+3≡1 mod 3. Its endpoint is 2L+(w+2)(w+3), so it lies on the same fifth ascent chart. The total cold count is 4(b−1)+w−1=2B+w−5 for B=2b.

For odd primes p≤K we have b≡1, so all period shifts are zero and all offsets are covered by two charts of opposite signs with center separation 5/2. Their complement is nonempty: mod 3 one misses 1, mod 5 one misses 3 and 4, and for p≥7 the two-chart character count is at least (p−5)/4 unless the centers coincide, in which case only one square chart is present. The prime 2 misses every odd residue. For p>K, the four long charts miss at least p/16−17√p/16−4 residues via [Weil's character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), after compatible center mergers. The choice of K gives p>1156, so this bound is at least p/32−4>w+1, exceeding the number of extra offsets on the fifth ramp and hot append. All wheels therefore pass.

For the unbounded sequence choose k=2w+3: the elementary Chebyshev bound log M=O(K) gives log B=O(w). For the count in a dyadic interval, use log M≤4K (for example, sum the central-binomial bounds on dyadic intervals). Choose w≡1 mod 3 of order ε log X with a sufficiently small coefficient, e.g. w≤ε log X/256, so M≤X^ε for all sufficiently large X. The polynomial B(k)=2−2Mk+4M²k² is increasing for k≥1, and order √X/M integers k put B(k) in [X/2,X]. All their caps have the same admissible fifth-ramp length. Thus the advancing wheel costs one exponential in w, not an exponential of a Pell order.
