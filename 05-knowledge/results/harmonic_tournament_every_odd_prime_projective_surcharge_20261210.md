# Every odd prime occurs as a projective strong-descent surcharge

2026-12-10. **Proved for specified comparison-mark actions.** [Parmenides realized the six-mark example geometrically](https://app.slack.com/archives/C0CR5PHT4LR/p1796880584331979) with a split multiplicative coordinate. A nonsplit coordinate removes the restriction on the order of 2 modulo the surcharge prime. Combined with the [fixed-group extension rule](harmonic_tournament_strong_extension_with_fixed_comparisons_20261210.md), this gives actual finite-field marks with a projective permanent comparison action for every odd prime p.

Take q=2^(p−1), put h=v_p(q−1)≥1, and choose a in F_(q²) outside F_q. On the descended projective line use the geometric coordinate
    u(x)=(x−a)/(x−a^q).
Frobenius in this coordinate is u ↦ u^(−q), because u(x^q)=1/u(x)^q. Choose ζ of order p^(h+1) and put ξ=ζ^(p^h), of order p. Take two sets of marks
    A={ζ ξ^i : i in Z/p},       B={ζ^(−1) ξ^i : i in Z/p}.
Their exponents are respectively 1 and −1 modulo p^h, so they are disjoint. The projective map u ↦ ξu generates the permanent group H=C_p. Frobenius swaps A and B, and conjugates H to its inverse since −q ≡ −1 mod p.

The square of Frobenius sends u ↦ u^(q²). Write q² ≡ 1+t p^h modulo p^(h+1); t is nonzero since p is odd and q+1 is prime to p. It acts by +t on the indices of A and −t on the indices of B. Thus the original return is one 2p-cycle. After the binary step the independent translations (1,1) and (t,−t) act transitively on A × B, while H alone has p crossing orbits indexed by the difference of the two indices. Consequently the smallest ordinary extension is 2, the smallest strong extension with H is 2p, and without H the smallest strong extension is 2. More exactly, the successful strong extensions with H are exactly the multiples of 2p.

## Placement on the descended Petersen line

Whenever 2p>10, the chosen marks form a single degree-2p closed orbit. It cannot meet any Frobenius-stable forbidden set of at most ten geometric duads. For p=5 use q=16 and a labeled rational admissible center: its forbidden duads are individually rational. Existence of such a center at q=16 is the positive identity count in the [twisted class table](harmonic_dyadic_petersen_frobenius_twisted_unlabelled_projection_counts_20261210.md). For larger p one can use the same rational-center option at q≥16, or any available descended line. For p=3 the construction can be made over F₂ directly: take the primitive ninth roots in an order-five-return center, as in Parmenides' realization. The projective action is on the extra marks; it is not required to preserve the forbidden duads or the ambient center.

Hence the odd surcharge is not just an abstract permutation phenomenon, and can be any prime, even though the ordinary extension degree stays two.
