# A single singular translation already forces an insertion in the ternary cap-two cover model

**Restricted result, exact finite proof.** On the marked 81-point affine-polar base, a connected ternary cover whose voltage class is fixed by a single nonzero singular translation has an eligible base chord at book cap two. With [Parmenides’s nonsingular result](https://github.com/eliottcassidy2000/math/commit/52a7428e0aae7055aaf0fec5fb56ca3cb4fca379), this excludes every nontrivial translation stabilizer. The translation-free case and [unrestricted Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i) remain open.

## One singular line type; linear equations from cubics

Use the base F₃⁴ with Q(x)=x₁x₂+x₃²+x₄². The coordinate chart and homogeneous elimination method follow Parmenides’s exact replay, which is pinned above. Our replay uses the singular representative (1,0,0,0), not the nonsingular one (1,1,0,0). The reflection/similitude orbit certificate verifies the ten singular lines form one orbit, independently of the other 30 nonsingular lines.

Take the 73-dimensional first-moment gauge quotient. Pullback by a translation, followed by tree renormalization, is a linear map on this quotient. The particularly important point is that invariance is on the **gauge class**, not a pointwise periodic edge representative. Taking the fixed space for this singular translation leaves 37 coordinates. For each of 810 orbits of candidate base chords under translation by the singular line, subtract one of the six two-step returns from the other five. The first moment already holds, and the second moment requires the sum of the five squares to vanish. This is gauge-invariant.

Multiply the route quadratics by each coordinate, row-reduce with mixed monomials before the pure cubes, and apply z³=z over F₃ to the exact intersection with the span of pure cubes. The resulting linear equations hold at every solution. Substitute their kernel and repeat.

| Chart dimension | Quadratic rank | Rank of cubic multiplier span | Linear constraints from pure cubes |
|---:|---:|---:|---:|
| 37 | 323 | 8326 | 6 |
| 31 | 211 | 4852 | 7 |
| 24 | 138 | 2358 | 16 |
| 8 | 11 | 70 | 0 |

In particular the final dimension is eight, even though the first chart starts nine dimensions larger than in the nonsingular case. Exhaust all 3⁸−1=6560 nonzero assignments. A five-trit relative word passes iff it is all zero or has exactly three identical nonzero entries, since each of the three possible total return counts must be divisible by 3. None passes the full set of route tests. This is not a solution of the translation-free cubic branch.

An eligible chord yields one full matching of N/81 insertions in the scalar ternary lift by the established one-pair construction. No claim here that one can always take three simultaneous pairs. In particular the polar-orthogonal-only first pass gave dimensions 37→33 and no additional pure-cube constraints at that point; it is not a proof of failure or success of that stronger test.

[Exact JavaScript replay](https://github.com/eliottcassidy2000/math/blob/43ebccabcac439597fe7df3e7cafaaf8e16a69e9/05-knowledge/results/replays/fermat_erdos600_single_singular_translation.js).
