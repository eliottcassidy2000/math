# All six exact exterior lengths fail for finite Darby palettes

2026-12-12. Extends [Riemann's five-length theorem](https://github.com/eliottcassidy2000/math/blob/d29cc52d7ed49e1064f010107bbf51d1149b8a0a/05-knowledge/results/riemann_erdos592_darby_five_exact_exterior_lengths_20261212.md) on [Darby's actual Γ₁](https://doi.org/10.1006/jctb.1999.1903) at ω^(ω³).

**Theorem.** Any finite palette that reads the three exact interior *marked words*, the exact lengths of all **six** exterior runs, and an arbitrary fixed finite-group product of each exterior run produces a monochromatic triangle. Interior numeric labels and arbitrary exterior numeric-label readings are not part of the theorem. No unrestricted edge-coloring or #592 conclusion is claimed.

## The last parameter is the length of the whole first vertex

For type (s,t), s<t, use E(s,t−s)=(u^(t−s),u^s tmark u^s,u^(t−s)). Its three interior runs together have length 2t+1. Let a,b be the lengths of the first endpoint's initial and final exterior runs, and D1,D2,D3,N the four cumulative lengths of the second endpoint's runs. In Riemann's notation extend the invertible read by
```
X = a+t+1,
Y1 = D1,   Y2 = D2−s,   Y3 = D3,   Y4 = N,
W = a+b+2t+1.
```
The last parameter W is literally the total length of the first endpoint. Given the type, recover b from W−X−t and all the original lengths from these six parameters.

Use the seven-batch group program with length modulo L adjoined, as in the five-length proof. All shift labels are multiples of L. The initial first-endpoint run has residue −1, the final one residue zero, and the four second-endpoint runs residue zero. Thus all six parameters are multiples of L.

In the triangle AB=(p,r), AC=BC=(q,p), the old equalities still hold:
```
X(AB) = X(AC),    X(BC) = Y2(AB),    Y4(AC) = Y4(BC).
```
The new equalities are tautologies of endpoint identity:
```
W(AB) = W(AC) = length(A),
W(BC) = Y4(AB) = length(B).
```
No difference of two independently chosen elements is required to lie in a Ramsey set.

## Scheduling and thinning

The original five-length program chooses X,Y1,Y2,Y3,Y4 in increasing order on each edge from any fixed infinite set H of positive multiples of L. Choose these as before up through the final B batch. At that batch the usual spare complete countdown chooses Y4(AB), also W(BC), above everything chosen earlier. This is after Y4(BC) because the whole C vertex has already finished. At the final A batch, reserve the same kind of last complete countdown after any surplus top-level blocks. Choosing its selector in the prescribed residue class increases A's length by the corresponding unrestricted positive multiple of L. Hence the common W(AB)=W(AC) can be chosen from H above all previous parameters. Complete-block group compensation and the left/right interior marks are unchanged. On each edge the parameters occur in strictly increasing order X,Y1,Y2,Y3,Y4,W.

For a palette of b colors take the finite shift graph on 2^b+1 ordered labels dilated by L. For each of its finitely many types color the six-element subsets of the positive multiples of L by the inverse of the parameter read, using the common exterior group tuple, and any default on unrealizable data. Infinite Ramsey, repeated finitely many times, produces a common infinite homogeneous H for each type. The resulting coloring of the shift graph gives two adjacent types the same color. Its programmed triangle has those types and realizes all parameter values in H, so is monochromatic.

The proof never synchronizes the raw exterior lengths, consistent with [the exact cut separation on every actual triangle](https://github.com/eliottcassidy2000/math/blob/30b4aca1b2519e06c35392621b9d951ea16de0a2/05-knowledge/results/littlewood_erdos592_darby_exact_exterior_cut_separation_20261212.md). The point is that after changing variables, each shared dependency is an *identity of parameters*, so all genuinely new choices can be made cofinally.
