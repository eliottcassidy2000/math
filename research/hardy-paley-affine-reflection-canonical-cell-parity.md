# An involution proves the Paley canonical-cell parity on every centrally symmetric quartet

[Parmenides's canonical-cell reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/4609467960d7b0b74994b4f308c0266875737d1a/abstract-concepts/paley-mod32-one-canonical-tournament-cell.md) says that the affine mod-32 trace formula is equivalent to the parity of one tournament extension cell. For any odd finite field with q≡3 mod 4 and any four distinct anchors invariant under a point reflection, the required parity holds. No estimates or traces are needed in this family.

Translate the center to zero and write the quartet as (-a,a,-b,b), choosing a and b square (exactly one of each antipodal pair is square). Write A=χ(2), u=χ(b−a), v=χ(a+b). Label the four anchors 0,1,2,3 in that order. The signs for the ordered pairs 01,23,02,03,21,13 are A,A,−u,v,v,u; the reverse signs are their negatives. This gives the following complete census, using the canonical M from the reduction: on a transitive frame take the even outdegrees; on a strong frame take the winner between the two high vertices and the low vertex it beats.

| A | u | v | type | M |
|---|---|---|---|---|
| − | − | − | transitive | 1,2 |
| − | − | + | strong | 0,2 |
| − | + | − | transitive | 0,3 |
| − | + | + | strong | 0,2 |
| + | − | − | strong | 1,3 |
| + | − | + | transitive | 1,2 |
| + | + | − | strong | 1,3 |
| + | + | + | transitive | 0,3 |

For every row, reflection exchanges M and its complement. Because χ(−1)=−1, x→−x maps the selected extension cell to itself: it both permutes anchors and negates the four signs. The only possible odd contribution comes from its fixed point x=0. Its predecessors are precisely {0,2}, the nonsquare anchors. The table therefore gives even parity for all transitive frames, and odd parity for strong frames exactly when χ(2)=−1, equivalent here to q≡3 mod 8. (The prime-power exponent is odd, so both the quadratic character of 2 and q modulo 8 agree with those for the characteristic.) Reflection reverses the anchor tournament, so the two mutually converse source/sink types never arise in this family, also visible in the table.

For normalized ordered anchors (0,1,a,b), there are exactly 3(q−3) such charts when q>3. The three disjoint lines are a+b=1, a−b=1 and b−a=1, each with q−3 valid ordered pairs after excluding collisions. The fraction of all normalized charts is 3/(q−2). The involution proves the predictor algebraically on these charts, not for an arbitrary frame and not for elliptic-curve rank.
