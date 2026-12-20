# Two unflagged Paley boards recover a genus-two local numerator up to twist

[Gauss's mixed-correlation dictionary](https://github.com/eliottcassidy2000/math/blob/867fee9a104cb66af96ab89071ff350c37093b92/research/gauss-projective-paley-mixed-correlations-anchor-zeta.md) reads the even coefficients of the auxiliary cover's zeta numerator without specifying a split fiber. Here is a flag-free repair in genus two: keep the **same six named test sites** over the base field and its quadratic extension. Merely using higher even branch degrees in the base field cannot replace the second board.

Let T be six rational projective sites over an odd field of size q, and C_T their smooth branched double cover. Put
     
    P(u)=1−a u+b u²−q a u³+q²u⁴.
    
Let b' be the u² coefficient for C_T over F_(q²). Gauss's unnormalized mixed read for branch degree 2 over a field of size Q is b_Q + 5 − Q: this is the degree-two coefficient of (1−Q u²)P_Q(u)/(1−u²)^5. Thus we can read both b and b' from degree-two branch ensembles, without a split frame. The two boards may choose independent scalar twists. The read on each is unchanged by that ambiguity.

**Exact inversion.**

    a² = (b² + 2q² − b')/(2q).

Indeed if the four Frobenius roots are α_i, then b'=e₂(α_1²,…,α_4²)=e₂(α)^2−2e₁(α)e₃(α)+2e₄(α). Reciprocity gives e₃=q e₁ and e₄=q². It follows that the two unflagged reads recover the two possible polynomials P(u) and P(−u); a single signed reference read selects one. A base-field twist has the same quadratic-extension curve, so no sign is being inferred from an even extension. No cross-ratio reconstruction or isomorphism assertion is implicit.

**Strict example.** Over F_11 use T={0,1,2,3,4,5} or T={0,1,2,3,4,6}. Their (a,a_(q²)) pairs are (0,−12) and (−4,+4), so both have b=6. They agree on every unflagged even-degree correlation over F_11, but b'=278 and −74; the quadratic-extension degree-two correlations are 162 and −190. For an independent finite replay use F_121=F_11[v]/(v²−2): the character at v y+x−t is χ_11((x−t)²−2y²). Sum the product over (x,y) and subtract the split-infinity contribution 1 in the trace. The base check uses the same rule with y=0 and the base quadratic character directly, rather than the norm character.

Genus one has a sharp contrast: the even part of its numerator is always 1+Q u² over every extension F_Q, so unflagged four-site reads on arbitrarily many extensions still carry no trace. In genus two the quadratic extension converts a formerly hidden odd coefficient into a contribution to an even one. This is a finite-field readout theorem, not rational rank.

## Archive transfers

- [Cylinder-aligned affine pencil Gram](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/research/lagrange-paley-elliptic-pencil-gram.md): reuse the same marked sites rather than matching only two histograms.
- [Projective frame torsor](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/01-canon/theorems/THM-2626-paley-borel-projective-frame-torsor-and-physical-c13-boundary.md): distinguish the chart-dependent sign from what survives independent frame changes on both boards.
- [Split-anchor histogram inversion](https://github.com/eliottcassidy2000/math/blob/be202a30852225a0109722ea9cc7987d152a3629/research/projective-paley-anchor-histogram-inversion.md): there a sign antisymmetry restores a hidden distribution; here the complementary field read restores its squared coefficient without choosing the sign.
