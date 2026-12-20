# Paley mod-32 parity holds for every reflection-symmetric branch frame

The [canonical extension-cell reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/4609467960d7b0b74994b4f308c0266875737d1a/abstract-concepts/paley-mod32-one-canonical-tournament-cell.md) predicts just the parity of one cell. For **every affine reflection-symmetric four-anchor set** over any odd F_q with q≡3 mod 4, the prediction is a theorem. The reflection pairs all qualifying exterior vertices except possibly its midpoint, and the midpoint matches exactly in the strong-tournament case with q≡3 mod 8. Asymmetric frames remain open.

## Pairing

Translate so the midpoint is zero; translation changes no difference sign or trace. Order the anchors as (u,−u,v,−v), where u,v are nonzero and not equal up to sign. Since −1 is nonsquare, choose u and v square by naming the corresponding sign in each pair. Write e=χ(2), A=χ(v−u), and B=χ(v+u). The six upper-triangular arc signs are exactly
```
              u→−u   u→v   u→−v   −u→v   −u→−v   v→−v
                −e     A      −B        B       −A      −e.
```
The outdegree rule for the canonical set M now reduces to eight cases:
```
 e    A    B      frame type       M
 −    −    −      transitive      {u,−v}
 −    −    +      strong          {−u,−v}
 −    +    −      transitive      {−u,v}
 −    +    +      strong          {−u,−v}
 +    −    −      strong          {u,v}
 +    −    +      transitive      {u,−v}
 +    +    −      strong          {u,v}
 +    +    +      transitive      {−u,v}
```
These cases use only the displayed six arcs. Each selected set contains one anchor from each reflected pair. Since χ(−x−a)=−χ(x+a) for exterior x, the map x↦−x preserves the selected cell and acts in pairs outside its unique fixed point x=0. The midpoint has plus signs at precisely {−u,−v}, since u and v were chosen square. It belongs exactly to the strong cases with e=−1. By the quadratic character of two, e=−1 iff q≡3 mod 8 in this setting: the prime field has the same residue mod eight as q (the extension degree is odd) and its square character is preserved. Hence the canonical parity is as predicted in all eight cases.

The cell count itself need not vanish or be determined by the lower faces. This argument proves only its parity, and only on the stated class. It concerns local trace data, not BSD rank.
