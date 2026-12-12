# Exact gluing when full and punctured pencils share one anchor

Interpolate [the sparse-pencil formula](https://github.com/eliottcassidy2000/math/commit/edcf8269dd2295d0bbe212b522ca7ac56bd822b0) with [the complete-pencil calculation](https://github.com/eliottcassidy2000/math/commit/320d536d54dd51adc8c137cfd581ba10e3d82d88). Take d≥m+1, d≥3, an odd prime p, and independent dual coordinates x₀,x₁,…,x_m. Keep the common anchor x₀. Let f pencils keep all p directions x_i+a x₀, and u=m−f keep p−1 directions, omitting any one slope in each such pencil. (Translate x_i by a multiple of x₀ to make the omitted slope zero.) These mixtures have a clean exact formula; the deeper saturation comes from the full-pencil support, whereas the first visible digit counts the punctured pencils.

Put k=1+fp+u(p−1), r=k(p−1), ε=1_(m not congruent 1 mod p), and δ=1_(u>0 or ε=1). Let
```
a = (p−1)+m(p−1)(p−2)/2,
b = (p−2)(u+ε)+δ,
J = k−1 if f=0, and k−2f if f>0.
```
The exact exponent multiplicities for the integral gluing quotient are
```
d−1 : b
d−2 : J+2a−2b
d−3 : r−J−2a+b.
```
There are exactly max(f−1,0) p²-saturation digits in the pullback saturation, but they do not create a fourth Smith depth.

## Where only the full pencils can carry the extra digit

Use the same decomposition F=g(x₀)+Σ_i h_i(x₀,x_i) with h_i(x₀,0)=0 in the augmented rational span. A punctured pencil means h_i has zero nonconstant projection along its missing direction: subtracting its x_i=0 slice changes only the anchor direction. If F is integral, each h_i is integral. Let H_i be the sum of its p² entries. A missing marginal would have to be constant H_i/p before its zero-sum correction, but its level sums are integers, hence p divides H_i in every punctured pencil. The displayed zero-sum condition on F is p·Σg+ΣH_i=0. Each full pencil can independently realize its residue by one supported entry in h_i; choose the sum of g to enforce that relation. Therefore precisely the f full-pencil residues have the sole linear condition ΣH_i≡0 mod p, giving max(f−1,0) second saturation digits.

For the dual ambient intersection, h_i remains integral because it is a difference of slices. The common fractional part of F can reach 1/p² iff a full pencil exists (a delta-minus-mean on that plane gives it). When f=0 all H_i are multiples of p, so the common denominator is at most p, and the anchor gives one such digit. As in the complete-pencil proof, the extra high residues in a full pencil pair integrally after scaling by p²: they repeat on exactly p off-anchor directions, and the anchor part of an integral function has no high residue. Thus the gluing still has just the three Smith slots. The saturation index and dual common fractional index give total valuation (d−3)r+J+2a, yielding the last two counts once b is known.

## Why the first digit counts missing slopes

For all degrees 0≤j≤p−2, each separate pencil contributes its j private monomials (evaluation on at least p−1 slopes), with the single shared anchor term, so the pullback rank is a. For mixed degrees j and p−1−j both positive, a complete pencil contributes **no** private pairing: a power sum below p−1 is zero, including the constant because there are p slopes. A punctured pencil contributes exactly −1 to one private constant pair. The anchor–anchor contribution is 1−m because every pencil, full or punctured, has power sum −1 at degree p−1. Mixed private–anchor entries vanish. Thus each interior degree has block rank u+ε. The final block with constant output has rank δ: its row is nonzero exactly if some private pairing survives or the anchor term does. This proves b and the table.

Example over F₅³: one full and one punctured pencil give 10 directions and (Z/25)^7 ⊕ (Z/5)^26. Replacing one of the two punctured pencils by a full one changes the chart in two opposite ways: more local directions, but *fewer* first-prime visible Smith factors. These are finite series of marked sections, not an absolute-shtuka construction.
