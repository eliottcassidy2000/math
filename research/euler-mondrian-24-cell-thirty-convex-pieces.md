# Thirty translation labels also give thirty convex pieces

Use the exact [30-label certificate](https://github.com/eliottcassidy2000/math/blob/a1f21290069057f4b7b4c2ecab43119009e9f9d5/research/mondrian-24-cell-rank-five-thirty-translations.md). Write a displacement as
`d = k w + (s,z₂,z₃,z₄)`,
where s is 0 or 1 and the three z entries have parity s. Independence of the five directions gives a unique register. Let C be the rotated target tesseract. For this displacement use the single closed convex polytope
`P ∩ H_s ∩ (C−d)`, where H₀={x₁≥0} and H₁={x₁≤0}.

To verify that this merges precisely the elementary pieces, work away from their boundary hyperplanes. When s=0, the first wrap is zero and the remaining integer lattice shift is (k,z₂/2,z₃/2,z₄/2) in the given T basis. When s=1, the first wrap is (1,−σ₂,−σ₃,−σ₄) and the remaining shift has address (k,(z₂+σ₂)/2,(z₃+σ₃)/2,(z₄+σ₄)/2); all entries are integers for every sign choice on the last three axes. Thus only x₁'s sign matters, not the other three orthant cuts. For any interior point of the displayed intersection the two-step map uses exactly d, and the converse is immediate. The closure agrees because each listed label already has an open cell, and the convex polytope is the closure of its own interior.

The previous dissection's coverage and disjoint interiors therefore pass unchanged to thirty convex pieces. This doesn't improve the number of shifts or prove optimality. It improves the piece budget from the explicit 115 orthant/address cells to exactly one convex piece per label in that construction.
