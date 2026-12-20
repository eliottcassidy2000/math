# The mod-eight Gilbreath apex reads a first-carry layer

Extend [Euclid's dyadic mod-four fold ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/37212876001f7d35327ccdfaada389443fe759ff/abstract-concepts/gilbreath-dyadic-mod-four-odd-fold-sierpinski-ledger.md). At depth d=2^k−1, mod eight introduces a new, named layer: exactly (k−1)3^(k−2) candidate cells for k≥2, corresponding to exactly one binary carry. Two pairs of actual consecutive-prime windows isolate this layer: their lower fold ledger and linear part already agree modulo eight, but this layer changes the apex by four.

Let D=shift−1, g=(Dp)/2 for an odd increasing list p, and a_t be the row after t absolute-difference updates from g. Define f_(t,i)=max(0,−(Da_t)_i). Thus f stores the *negative magnitude*, not just the sign. Exact iteration of a_(t+1)=D a_t+2 f_t gives
```
apex = (D^(d+1)p)_0/2 + 2 Σ_(t<d) Σ_(i≤m) (−1)^(m−i) binom(m,i) f_(t,i),
m=d−1−t.
```
For mod 8, use f mod 4 at the 3^k−2^k odd-coefficient cells; use f mod 2 at the valuation-one cells; ignore every other cell. In particular a negative *even* fold can matter in the first group if its magnitude is 2 mod 4, but not in the valuation-one group.

The counts are exact candidate counts, not assertions that every cell can be varied independently. For a row m write m=i+j. By the factorial digit-sum formula, v₂ binom(m,i) counts the binary carries when adding i+j. Over all rows 0≤m<2^k, each no-carry position has three digit-pair choices. Exactly one carry occupies two consecutive positions: it begins with (1,1) and ends with (0,0). Choose one of k−1 starting positions, with three choices at each of the other k−2 positions. The omitted row 2^k−1 has 2^k odd coefficients and no positive-valuation coefficients. For all precision levels, the same count by valuation is the coefficient vector of the polynomial ([ [3,z],[1,3z] ]^k)_(0,0)−2^k, with rows indexed by incoming carry and columns by outgoing carry. A fold with valuation v is needed mod 2^(b−1−v) when computing mod 2^b, and is ignored if v≥b−1.

If two lists have the same span and matching mod-four marks, write their difference as 4z. Their linear terms differ mod eight by exactly 4z_(2^(k−1)). The endpoints cancel by the span condition. The only interior coefficient of valuation one in row 2^k is the central binomial coefficient; all others have valuation ≥2. Indeed binom(2^k,i)=(2^k/i)binom(2^k−1,i−1) and the last factor is odd. Thus only the midpoint's extra mod-eight bit is needed for the linear part.

## Consecutive-prime witnesses

At depth three take (499,503,509,521,523) and (859,863,877,881,883). Both span 24 and have the same pointwise residues mod 8. At depth seven take (36749,36761,36767,36779,36781,36787,36791,36793,36809) and (48757,48761,48767,48779,48781,48787,48799,48809,48817). Both span 60, again with the same mod-eight marks. For each listed window the tuple (linear mod 8, signed odd-coefficient fold sum mod 4, valuation-one fold sum mod 4, integer apex) is respectively
```
(6,1,0,0), (6,1,2,4);   (6,1,2,4), (6,1,0,0).
```
Thus even the upgraded odd-coefficient ledger alone does not read the extra bit. These are interior prime windows, not prime-2 wall counterexamples.

Compare the [same-chamber mod-four invariant](https://github.com/eliottcassidy2000/abstract-structures/blob/bf03aade78cbe6c0307336de527ddbb93d2f9a00/abstract-concepts/staircase-five-fixed-exact-interval-certificate.md), the [Rule 90 Pascal cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f48b4c86f3a2169f5a966d5e33bf12421bf1f9fc/abstract-concepts/pascal-separator-moment-transport-and-gilbreath-flat-chambers.md), and [Hensel-style delayed precision](https://github.com/eliottcassidy2000/math/blob/f9717c9b8bc9bbc5eb76fcab9c98d61b82cd6665/research/gauss-selector-overlap-exact-lookahead-profiles.md). Here the carry is in the coefficient, not in the prime residue itself.
