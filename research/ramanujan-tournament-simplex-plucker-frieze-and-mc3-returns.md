# Tournament simplices: a tetrahedral obstruction shared by friezes and cycle returns

This combines the archived [signature simplex](https://github.com/eliottcassidy2000/math/blob/60103e23a57f37cd1cf752d79f9c4dfdee887258/agents/broadcast/MSG-3331-from-mac-mini-2026-11-07-mac-mini-2026-11-07-sevenspher.md), which retains the signed tournament matrix on marked coordinate axes, with the [frieze–wedge–MC3 gcd](https://github.com/eliottcassidy2000/math/blob/387f26ec5ef21df29e610d03580a71db71b8a032/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). The new test for a rank-two Plücker chart lives on four vertices, not three. A full geometric simplex and this rank-two chart are different objects.

## The tetrahedral read

Write S_ij=+1 for an arrow i→j, S_ji=−S_ij. For an ordered four-face write
```
P_ijkl = S_ij S_kl − S_ik S_jl + S_il S_jk.
```
This is the Plücker relation for pairwise determinants of planar vectors, also the Ptolemy relation behind polygon friezes. The signed defect is one of ±1,±3. Switching at vertices multiplies the defect by the product of the four vertex signs and thus preserves its magnitude. Switch the first vertex of a quadruple into a source. Then |P|=3 iff the other three make a directed cycle (the three summands agree); otherwise |P|=1. In ordinary four-vertex tournament classes the |P|=3 cases are a source or sink over a triangle.

There are two different questions here:
1. **Prescribe only real signs.** A real planar determinant realization exists iff every tetrahedron has |P|=1. If vectors realize the signs, switch the other vectors so all lie in the same open half-plane relative to the first; their angular order is transitive. Conversely, if all tetrahedra through the first vertex have |P|=1, switching that vertex to a source leaves no triangle in the remainder, hence gives a total order. In that order take v_i=(1,t_i) for strictly increasing t_i and undo switches by changing vector signs. This recovers the classical [diamond-free/switching-transitive criterion](https://arxiv.org/abs/2109.11809) as an explicit planar sign chart. It does not retain unit magnitudes.
2. **Prescribe every determinant to be the actual unit ±1.** The tetrahedral equation would require P=0, so over the reals no tournament of order ≥4 has this stronger chart. Over F_3 the four-vertex |P|=3 cases do have one. No five vertices can have such a chart over F_3: pairwise nonzero determinants require five different projective lines in F_3², which has only four. Thus the real sign criterion and the mod-3 unit criterion select opposite classes on four vertices.

In particular a transitive strip order of a Mondrian chart does admit v_i=(1,t_i), but its determinant magnitudes are the gaps t_j−t_i, not a single common magnitude. Discarding those magnitudes loses the width/coordinate information needed for joining neighboring strips.

## One marked scalar, three equivalent readings

Fix an odd modulus N≥3 and a marked edge (1,2). Retain the first coordinate of each planar vector by using the canonical candidate
```
v_1=(1,0), v_2=(0,z S_12),
v_i=(-S_2i/S_12, z S_1i)   (i≥3).
```
For i,j≥3 the discrepancy between z S_ij and det(v_i,v_j) is z P_12ij / S_12. Division is by a sign, never by z. Therefore the permitted common scales are exactly the annihilator of the rooted defects mod N. If g=gcd(N, all P_12ij), there are g scales, namely the multiples of N/g. The rooted defects generate the same gcd with N as all four-face defects: modulo g the normalized v_i with z=1 realize every S_ij, so every four-face defect vanishes there; the other divisibility is immediate. This is a marked chart, not a claim about arbitrary vector lifts after forgetting the first coordinate or dividing by a nonunit.

- **Frieze:** for each defect P the marked 2×2 completion with rows (P,1), (−1,z) has determinant one iff Pz=0. Use one common filler across the rooted faces.
- **MC3:** on Z/N use the marked return translations x↦x+P, one per defect. Their joint orbits are the g cosets of the subgroup they generate. Any one such translation is the first return on the product of an |P|-cycle and the N-cycle, with direction reversed when P<0, as in [functional-digraph cycle division](https://arxiv.org/abs/2504.11943). The common frieze fillers are naturally the additive characters constant on those joint orbits: z pairs with x by exp(2πizx/N). A filler is a character, not canonically an orbit without a choice of coordinates.
- **Simplex:** the same g measures whether one marked scalar makes every pairwise determinant match the signed edge table simultaneously. For n≤3 there are no constraints, so g=N. For n=4 it is 3 exactly when 3 divides N and |P|=3, otherwise 1. For n≥5 one defect must have |P|=1 by the projective-line obstruction, and g=1.

Exhaustively checked 33,864 labelled tournaments of orders 3–6. At order four 16 have |P|=3 and 48 have |P|=1. Orders five and six have no nontrivial common filler at any odd modulus, despite respectively 384 and 3,840 of their labelled tournaments admitting real sign-only charts. Replay: enumerate the upper-triangular sign bits, compute the defect on all quadruples, and compare whether any absolute defect is 3 with whether switching the first vertex to a source leaves a cyclic triangle. Do not identify this scaled Plücker test with an unrestricted positive frieze, the fixed-seam area solver, general semiring division, or a complexity separation.
