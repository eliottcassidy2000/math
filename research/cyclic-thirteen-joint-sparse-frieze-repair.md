# One six-edge seam repairs the ternary and thirteen-adic charts together

The [sparse second-digit repairs](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md) cost six positions modulo 9 and two modulo 169 separately. Their displayed optimal supports do not coincide. If physical comparison positions are the scarce resource, the joint minimum is nonetheless **six**.

Keep the six-edge ternary perfect matching off vertex 5. In its listed order,
```
edges: (0,2) (1,7) (3,9) (4,12) (6,11) (8,10)
E_3:       1     1     1      2      1      1
E_13:      2     7     1      0      0      0
```
Here an upper entry is incremented by pE_p, and its transpose decremented by the same amount. Combining the two corrections by CRT gives upper-entry increments modulo 1521=9·169:
```
1209 1443 858 1014 507 507
```
Each is a multiple of 39, so the literal signs agree modulo 39. The original simplex retains the required three planes mod 9 and five mod 169. The separate ternary lower bound gives minimality of the six-position union. There is no assertion that the p=13 correction uses its own individually minimum support inside this matching.

**Persistent thirteen-adic side.** In the mod-13 kernel coordinate basis used by the sparse repair replay, the columns for (0,2),(1,7),(3,9) span the whole three-dimensional alternating-form space: their rank is three. Consequently the same three physical edges suffice at every precision 13^k. To induct, split off the unit block after the preceding repair. After adding 13^kE, the next defect on the lifted kernel changes linearly by the restriction of E to the mod-13 kernel. This restriction is surjective on the same three edges, independent of the previously chosen digits. Equivalently take the derivative of the Schur complement in a basis with the bottom three reducing to that kernel. Mod 13 the cross terms are zero, and higher terms in the increment do not affect the next digit. No corresponding assertion at every higher power of 3 is made.

**Replay.** Use the function data(p) in the linked sparse repair. Its target and elementary columns are in the same fixed named basis. Verify the E_13 row with the original verify function; it gives target exactly modulo 13. The six columns restricted to that basis have rank three, already attained by the first three, which one checks by the nonzero 3×3 determinant modulo 13. For CRT, all increments in matching order are the unique residues below 1521 congruent to 3E_3 mod 9 and 13E_13 mod 169. The shared **support**, not just the total count of repairs, transports between the two local charts.
