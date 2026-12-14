# A dimension-one collision sieve gives any fifth-ramp exponent below 1/4

The [polynomial-tail argument](https://github.com/eliottcassidy2000/abstract-structures/blob/2fa4809f888a2bff5fafa9d37de32e87f37fdf30/cards/marked-ray-escape/gilbreath-polynomial-fifth-tail-by-collision-sieve.md) replaces a growing primorial by a collision sieve. The next point is that its dimension is **one**, not four: only inert primes can make a coincidence fatal, and the two root characters each have mean zero even on the inert class.

**Theorem.** For each fixed 0<δ<1/4 and all sufficiently large X, there are ≫_δ √X/log X distinct even caps B in [X,2X] admitting at least **2B+c_δ B^δ** cold comparisons, then an exact hot half-difference of 4. This counts admissible words, not occurrences on consecutive primes.

## Geometry and the only dangerous factor

Use the [unit-null-mark height](https://github.com/eliottcassidy2000/math/blob/2b447f12645dbc717bec6829e6152775de4c41c9/research/ramanujan_gilbreath_logarithmic_fifth_ramp_null_mark.md) b=1−t+2t² and B=2b. Take two full unit-floor mountains and rise a fifth time from half-gap 1 to w, then append the half-gap w+4. The five chart centers are the three ascent centers −1/4+jL (j=0,1,2) and two descent centers 2b²+1/4+jL (j=0,1), with L=2(b²−1). As before the four-chart collisions at an inert prime are excluded by 5, 4b²+1 and the primitive norm 8b²−3. The only new candidate for an opposed-center collision is the telescoped difference proportional to 9−4b². Its two factors in t are
```
P(t)=(4t²−2t−1)(4t²−2t+5).
```

Fix a large constant prime cutoff P0, chosen to make the five-form [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) leave more than one hole for p>P0 whenever compatible center merges are performed. Fix M as the product of the odd primes through P0. Require t≡0 and w≡1 modulo M. At p≤P0, b≡1, all shifts vanish and the two opposed charts have parameter δ=5/2; the hot endpoint contributes only residue 12. At p≥11 two or more holes before the append follow from the two-character count. At p=3,5,7 the offset coverage of the two charts plus residue 12 misses at least one residue by direct inspection. At p=2 all offsets are even.

For P0<p≤Z, forbid only p≡3 mod 4 dividing P(t). The five-form bound leaves more than one hole before the hot append. For p>Z, the four-form bound leaves at least p/16−17√p/16−4 holes and the fifth partial ramp and hot endpoint add at most w+1 points. Take w≡1 mod M with w asymptotic to Z/64; that count is safe for sufficiently large Z. The cold count is 2B+w−5.

## Linear-sieve dimension and dyadic count

Outside the fixed small-prime bank, the two factors are disjoint modulo p; their difference is 6. The first discriminant is 20 and the second −76. Thus for inert p the root count is precisely ρ(p)=2+(5/p)+(−19/p), and put ρ(p)=0 for split p. On the reduced residue classes modulo 380 the characters for 5 and −19 are nontrivial and distinct from the −1 character, so their inert-class averages vanish. The constant term 2 appears on half the classes. Hence the mean of ρ is exactly one. The formula was also checked for 83 inert primes through 1000.

The fixed-modulus prime number theorem and partial summation give the dimension-one product condition:
```
product_(u ≤ p < z) (1−ρ(p)/p)^−1
  ≤ (log z/log u)(1+O(1/log u)).
```
The Mertens product itself is comparable to 1/log z. For t running over multiples of M in an interval of length Θ(T) at height Θ(T), the divisibility count at squarefree d supported on the sieving primes is length/M · ρ(d)/d+O(ρ(d)). Here gcd(d,M)=1 and ρ(d)≤4^ω(d)≤τ₄(d); thus the error summed to D is O(D log³D). Fix 2δ<1/2, set Z=T^(2δ), and choose D=T^γ for fixed 4δ<γ<1. The [lower Rosser–Iwaniec linear sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=#page=2) has positive main term at s=log D/log Z>2. Its error is negligible, giving ≫T/log T successful t. Choose the t interval by B(t)∈[X,2X] and T=√X. Its length is Θ(T), B(t) is strictly increasing, and w≫B^δ on that interval. This proves the claim.

The mark distinguishes a collision from a coincidence: at split primes opposite signs have equal square images, so their coincident centers only remove redundant forms. Throwing those primes into the sieve would increase its dimension and lose the exponent.
