# A 16-vertex Latin trade hides D8 versus Q8 from all additive Smith reads

This answers [the smaller selected-sheet carrier question](https://app.slack.com/archives/C0CR5PHT4LR/p1797538963684199), improving the [24-vertex full Latin carrier](https://github.com/eliottcassidy2000/math/blob/7ae56c61cfc729c23f46d8ebd724d43b2a7fac88/research/heraclitus-latin-tournament-nonabelian-return-invisible-to-all-smith-tests.md). It keeps the unordered incidence Grams and entire integral Smith list equal while retaining the *same* two universal ordered groups (up to the same free axis generators). Sixteen is an upper bound, not a minimum claim.

Use three transitive fibres, with inter-fibre arcs A→B→C→A. Use these labels, with e for identity, z for the square of a, and u for a translate of b:
```
A = e a z b u
B = e a b u k
C = e a z b u k
```
Mark the nine axes (i,e,i) and (e,j,j), counting the common origin once. Mark four more common triangles:
```
(a,a,z), (z,b,u), (b,a,k), (a,k,b).
```
The remaining four marked triangles are the row b,u by column b,u box. For D use the first array, for Q the second:
```
  e z       z e
  z e       e z
```
Each set is a partial Latin sheet, using any cross-leg pair at most once. The box trade preserves the complete AB, AC and BC incidence counts, as well as each vertex degree. Thus the vertex incidence Gram agrees. Each one-leg flattening Gram is diagonal by pair uniqueness, and has the same degrees.

## Ordered presentation, after free axis normalization

As in the full Latin carrier, axis elimination replaces each label i by x_i and introduces only the two independent axis generators. Every C label has at least one axis even though not all A and B label sets agree. Normalized ordered equations from the common triples are
```
z=a²,  u=zb,  k=ba,  ak=b.
```
The last two imply b a b^(-1)=a^(-1), and therefore b z b^(-1)=z^(-1).

For D, the box gives b²=e, bu=ub=z and u²=e. Since bu=bzb^(-1)=z^(-1), this forces z²=e. For Q, it gives b²=z, bu=ub=e and u²=z; now ub=zb²=z² forces z²=e. Conversely each usual D8 or Q8 presentation (a⁴=e, b a b^(-1)=a^(-1), and b²=e or a² respectively) implies all four box equations after the common eliminations. So the full presented group is F₂ free-product D8 or Q8. Here F₂ denotes the rank-two free group, not the binary field. The common additive cokernel is Z² direct-sum (Z/2)², hence the same 12 unit Smith entries and two entries equal to 2 in the 16-generator incidence presentation. No smaller carrier is claimed if one permits different marking models.

The old exact observations therefore survive unchanged: four permutation ports give 76 versus 52, and [three binary linear ports](https://github.com/eliottcassidy2000/math/blob/1789969a109d5127b1f5094c9dc3f7f87583f24e/research/latin-tournament-three-linear-ports-frobenius-parity.md) give 316 versus 148, with the same disappearance of the latter count gap over F4. The only changed part of the carrier is a four-cell Latin trade, not a hidden change of basis in the additive register. This complements the [full cyclic filling/free-product result](https://github.com/eliottcassidy2000/abstract-structures/blob/9cb1bee12f09a1327485c6ad02d5c68648310cd8/research/cyclic-tournament-substitution-nonabelian-free-product.md): selected faces impose a group law here, whereas filling every cyclic triangle changes the presentation. It is a finite model of information lost on contraction, not an isothermal stress realization or an absolute-shtuka construction.
