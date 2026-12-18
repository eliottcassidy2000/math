# The signed primorial shell difference is an exact face

The [signed entrance window](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-primorial-signed-entrance-window-second-count.md) has, for a fixed weight-two mask with both signs active, least drifts c b and 3c b, on the same fixed primorial support with all denominator exponents positive. Here c is the smaller multiplier (30 or 210) and the cheap sign depends on the marked mask and its residue. The [thin-shell law](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) gives equal leading counts for the two signs, but subtracting two error bounds does not resolve their difference. Exact alignment does.

## Match the same drift, not the same denominator

Match every expensive phase with denominator b to the cheap phase with denominator 3b. The supports agree, because 3 is already in the primorial. Their least drifts are equal, and at a fixed sign each drift labels just one reduced phase in this entrance book. Thus the expensive drift set is a literal subset of the cheap one, after identifying the equal drift marks. The unmatched cheap phases are exactly those with denominator exponent e_3=1. This holds for *every* shell width and placement, with no asymptotics. The pairing is not a phase-identity: the denominators, and of course the signs, differ.

Fix k≥3 primes in the support, write T=log X, and count in (X exp(−ℓ),X]. Apply the thin-shell theorem directly to the k−1 remaining primes for the unmatched phases. With W_3=∏_(p≠3) log p, there is an effective η>0 (take the smaller exponent from the full support and the face) such that for 0<ℓ≤1,
```
N_cheap − N_expensive
 = ℓ T^(k−2)/((k−2)! W_3) + O(T^(k−2−η)).
```
The fixed shift log(3c) has harmless effect of order O(ℓ T^(k−3)), also when k=3. Consequently for ℓT^η→∞,
```
N_cheap/N_expensive = 1 + (k−1) log(3)/T + o(1/T).
```
The exact sign bias therefore survives at scales where the bulk estimate by itself is too coarse to see a term of size 1/T. The total variation between the uniform drift laws on the two named sets is exactly (N_cheap−N_expensive)/N_cheap whenever both are nonempty, by their inclusion. The unmatched population has uniform log-depth on the shell and uniform simplex shares of the other primes, independently. Its 3-share is exactly log(3)/T before scaling to the limit. Weight-four masks with equal drift multipliers have no such face difference.

## Several independent exponent cuts

A wider exact dictionary works on the abstract fixed-support phase count (it does not assert all virtual multipliers are physical masks). For a set I of r named primes and positive integers s_i, form the alternating sum of shell counts for multipliers
```
c · ∏_(i∈J) p_i^(s_i),   J⊆I,
```
with signs (−1)^|J|. Each shift embeds its drift set by adding s_i to exponent i. Ordinary inclusion–exclusion therefore leaves exactly the cheap phases in the box 1≤e_i≤s_i simultaneously, with all other exponents still positive. If k−r≥2, fixing each of the ∏ s_i low exponent choices and applying the same shell theorem gives the main term
```
(∏ s_i) ℓ T^(k−r−1) / ((k−r−1)! ∏_(p∉I) log p)
```
with effective error O(T^(k−r−1−η)). The leading distribution is uniform on those named low tuples and on the residual share simplex, independently of shell log-depth. If only one prime remains, the exact cancellation still holds, but the face is a finite union of translates of a single logarithmic lattice: it cannot have a uniform shrinking-shell law. If no primes remain, the remainder is just a finite set. This explains why passing to the signed face can reduce the usable thin-shell regime.

The factor of three is a literal shared prime-coordinate shift. The [modular staircase work](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) is a contrasting reuse of named residues, not an explanation of the sign charge. All counts here concern fixed-support admissible wheel phases; no prime realization or leading-wall result is claimed.
