# Four odd marks, the Cayley partial product, and the aliquot reading of 13/20

Let the four *marked* integers be (p−2,p+2,p,p+4), in that order, without assuming primality. The projective change
```
t=(x−p)/2,        z=(1+t)/(1−t)
```
sends them to (0,∞,1,−3). This is one normalization of their cross-ratio. It is unimodular at every odd modulus: in x-coordinates the matrix has determinant 4. Changing p translates the entire chart and does not change its cross-ratio. If p is odd, at least one of p−2,p,p+2 is divisible by 3; the four marks should not be treated as a four-prime pattern.

## What is undefined, and what the odd table reads

Transport multiplication of z back to t. In homogeneous coordinates [a:b] and [c:d] the transported product is
```
[a d+b c : b d+a c].
```
Over a field of odd characteristic the only indeterminacies are the two ordered pairs (+1,−1),(−1,+1) in t, which are 0·∞ and ∞·0 in z. A vanishing denominator with nonzero numerator is instead an ordinary projective point at infinity.

For a composite odd modulus m, use the projective line of unimodular pairs up to multiplication by a unit (a pair is admissible if it does not vanish simultaneously modulo any prime dividing m). Now the output fails exactly when **some** prime divisor ℓ of m sees an opposite pair (+1,−1) after reduction. This includes local base points even if neither input is globally a zero or a pole. Over Z/9, for example, t=2 and t=7 give [0:6], which is not unimodular, although both inputs are finite, neither is ±1 modulo 9, and the reduced polynomial pair is not literally [0:0] modulo 9. Conversely a nonunit denominator with a unit numerator is a legitimate projective point but does not give an affine division result.

There are exactly two undefined ordered pairs of the four marked labels if 3∤m, and four if 3|m: the extra pairs pair p+4 with p+2, because −3 reduces to zero at 3. Counts retain labels even when two reductions coincide. More generally, for all affine t addresses the proportion of permitted ordered pairs is the **exact CRT product** ∏_{ℓ|m}(1−2/ℓ²). For all projective addresses the analogous factor is ∏_{ℓ|m}(1−2/(ℓ+1)²), since each residue point has the same number ℓ^(e−1) of lifts over ℓ^e. Neither proportion is a statement about arbitrary partial multiplication catalogues, which may impose a separate rule excluding outputs outside the catalogue.

The relation to the signed shortcut maps is literal on the odd branch: T₋(x+2)=T₊(x)+2 for odd x. Apply it to the overlapping pairs (p−2,p), (p,p+2), (p+2,p+4). The gap-two mark is retained, but on the even branch the difference after halving is one. Thus an odd-modulus table can read the rational halves, while it needs a separate parity mark to determine which Collatz branch was taken. This is the distinction in the [signed table arcs](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) and the [older defined/undefined catalogue quotient](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/harmonic_bypass_marked_valuation_quotient_974_slots_20261210.md): preserving the operation with its domain is stronger than remembering just the numeric output of an attempted division.

## Which fourth point gives 1728?

Keeping 0,1,∞ fixed, the harmonic alternatives are −1,1/2,2. In the original x-address these are respectively ∞, p−2/3, p+2/3. Their Legendre j-value is 1728, exactly the [harmonic fibre in the Beal modular chart](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md). The arithmetic fourth mark p+4 instead gives λ=−3 and j=35152/9 by the Legendre formula. The pair of fractional harmonic completions both meet the projective point at infinity on reduction at 3 after writing them as primitive homogeneous pairs [(3p±2):3]. This is a separate collision from the p+4 mark becoming projectively zero in the normalized coordinate mod 3. A line can be the same abstract sphere without preserving either fourth mark, as in the [fourth-projective-mark comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/triangle_235_236_237_fourth_projective_mark_20261208.md).

## The exact divisor-sum echo, and its limitation

The [preprint’s §4.2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=15) obtains 13/20 as one half plus a 3/4 weight times a reciprocal-frequency interval of mass 1/5. That is the analytic proof’s source of the coefficient.

There is also a rigid divisor reading using the 3-primary parts of the [36-element monodromy group](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) and the harmonic j-value 1728. They are 9 and 27. With σ the full divisor sum and s the proper-divisor (aliquot) sum,
```
σ(9)=13,  s(9)=1+3=4,     σ(27)=40,  s(27)=1+3+9=13,
13/20 = 2σ(9)/σ(27) = 2(1+9)/40 + 2·3/40 = 1/2+3/20.
```
On the primary divisor chain the endpoint weights give 1/2 and the middle 3 gives 3/20; 27 is the new top, removed in the aliquot read. The normalized echo has a uniqueness property: for a prime q and a≥0, 2σ(q^a)/σ(q^(a+1))=13/20 forces (40−13q)q^(a+1)=27, hence q=3 and a=2. It is not the whole-number aliquot ratio: σ(36)=7·13=91 and s(36)=55, whereas σ(1728)=127·40=5080 and s(1728)=3352. Nor can 13/20 be s(n)/n for any n: the reduced denominator would force 20|n, already giving σ(n)/n≥σ(20)/20=42/20>33/20. This mirrors the marked-prime-power reading in the [archived aliquot table](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_table_untouchable_primes_chains_seven_twentyone_20261026.md). It is an exact normalization identity, not a derivation of the height inequality from monodromy.
