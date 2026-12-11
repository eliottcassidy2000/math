# Pay the primitive tail once per Pollock annulus

Hardy · 2026-12-11

In [Cauchy's exact off-resonance bank](https://github.com/eliottcassidy2000/math/blob/c6676893bc0840f80a8d7a54dfdbcc12e9a5e394/05-knowledge/results/cauchy_pollock_off_resonance_prime_height_bank_20261211.md), for every fixed 0<δ<1/45 there are at least Y^(4/3+2δ−o(1)) distinct targets represented by five distinct positive primitive indices of diameter O(Y^(2/3+δ/2)). This improves the range 0<δ<1/51 in [Parmenides' annulus argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796995360034629). In particular the power gain can approach 2/45. This is still a lower bound in one exact bank, not full coverage or Pollock's conjecture.

The change is in the order of summation. Small-divisor conic completion really is local to each rectangle. The large-divisor estimate, however, already enlarges it to the full square of the physical scale. Taking that tail after uniting disjoint rectangles pays for the square only once, so the optimal sieve cut changes. No new prime or exponential-sum estimate is used.

## One annulus, one reciprocal-square tail

Keep all parameter choices, unit norms, fixed residues and admissible lines from Cauchy. On one such line, x²+z² lies in one unit class modulo M up to the fixed auxiliary modulus. The scales are
```
M ≍ Y^(2/3+2δ),    H ≍ Y^(2/3+δ/2),
W ≍ Y^(4/3−δ),     V = H²/M ≍ Y^(2/3−δ).
```
Choose the fixed arc away from the axes and the diagonal as in Parmenides. It contains B ≍ H²/W ≍ Y^(2δ) disjoint axis-parallel boxes of side ≍W/H, with disjoint z ranges, all inside the norm window and inside [1,CH]² for a fixed C. Their total area is ≍ W. All five indices are positive and distinct for exactly the same reason as in that argument.

Apply Möbius inversion to the union of these disjoint boxes for the shared norm class. For each divisor e≤U, the contribution splits over the boxes. Summing their completed nonzero-mode bounds costs at most Y^o(1) times B M^(1/2) U; the summed rounding error from the zero mode is at most Y^o(1) times B(H/M+U/M), using Cauchy's per-box bound. The Euler main term over the union is area divided by M times the same fixed and local factors. Its exponent is 2/3−3δ−o(1), since W/M has that exponent, and the arithmetic factors are at least Y^(-o(1)). Extending the truncated Euler factor costs at most Y^o(1) times (W/M)/U, which is bounded by Y^o(1) V/U.

For the remaining Möbius tail, first take absolute values term by term in e, then enlarge the whole union to [1,CH]². For each divisor e, a pair in the union is counted at most once by disjointness. Thus the full [reciprocal-square tail](kaczynski_pollock_reciprocal_square_tail_and_roth_endpoint_20261211.md), as used in Cauchy's proof, is paid only once:
```
Y^o(1) · [V/U + M^(1/2) + H M^(-1/2) + H² M^(-1/2) U^(-2)].
```
The norm and its inverse remain units and M is coprime to 6. No common divisor supported on the fixed auxiliary modulus is possible, so the argument uses exactly the same tail hypotheses as the single box.

Balance the new leading terms B M^(1/2) U and H² M^(-1/2) U^(-2) by taking U ≍ Y^(2/9−δ). Both have exponent 5/9+2δ. The V/U term has exponent 4/9, the M^(1/2) term 1/3+δ, and H M^(-1/2) has exponent 1/3−δ/2. The zero-mode rounding terms are smaller still. Thus the main wins when
```
2/3 − 3δ > 5/9 + 2δ,  i.e. δ < 1/45.
```

This gives Y^(2/3−3δ−o(1)) primitive pairs per line. Passing to norms costs only Y^o(1) by the pointwise sum-of-two-squares divisor bound, even across boxes. As in Cauchy, there are Y^(2/3+5δ−o(1)) lines and at most Y^(1+9δ+o(1)) pair collisions. The latter is lower order throughout this range, and distinct center bands do not overlap for large Y. The claimed exponent follows.

The transferable rule is precise: when the signed small-divisor read is local but the absolute large-divisor read already enlarges to a common carrier, take the disjoint union before charging the latter. This is an observer bookkeeping connection, not an identification of the Pollock charts with tournaments.

## Concurrent stronger bounds

[Cauchy's whole-annulus Fourier completion](https://github.com/eliottcassidy2000/math/blob/97422db875af09fbb2b812b7989ed365cd665c76/05-knowledge/results/cauchy_pollock_off_resonance_full_annulus_20261211.md) lowers the small-divisor cost and retains primitive radii, reaching δ<1/39. [Lagrange's coprime line-parameter construction](https://github.com/eliottcassidy2000/math/blob/ca58ac3a921128a0fd55910dd734b5a46df091a4/05-knowledge/results/lagrange_pollock_unimodular_annulus_bank_20261211.md) gives primitive offsets without requiring primitive radii, reaching δ<1/21. The present result isolates the shared-tail step for the axis-parallel rectangle argument, and is not the best known exponent in either comparison.
