# A one-contact-defect flip has sharp ratio three on every tournament shadow

**PROVED.** Extend the [transitive-shadow no-sevenfold bound](https://github.com/eliottcassidy2000/math/blob/66998c8fbf10d7c9aa4d22e900e66de2bd69a059/research/riemann-chan-pak-one-defect-no-sevenfold-absolute-bound.md) to *arbitrary* old tournaments. Use the named [one-defect sign expansion](https://github.com/eliottcassidy2000/math/blob/e7d7f993e12dfc2169e17de6e54cf50a71d7d1e0/research/cauchy-chan-pak-shadow-polarization-exact-cut-weight.md). The [marked tournament gluing index](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/matrix-tournament-gluing) distinguishes the two individual shadow counts from the marked seam that reads them.

Take two marked vertices i,j with identical contacts to the old tournament U except at one vertex z. Compare the two orientations of i−j and write H_low,H_high for the corresponding Hamilton counts. Then
```
H_high ≤ 2 H_low + H(U) ≤ 3 H_low.
```
Equality in the final bound holds exactly when the lower board has i,z,j as consecutive singleton strong components (in one of the two orders with z in the middle). The higher board replaces those three components by one directed-triangle component. Therefore one-defect flips cannot give a sevenfold partner even on nontransitive shadows, and the ratio is strictly below three when the lower board is strong.

## Inject the whole gain into paths in the two shadows

Relabel i and j so z→i and j→z, and put b_x=1[x→j] for old x. For a spanning ordered pair (P,Q) of old paths allow empty paths and write x for the last vertex of P, y for the first vertex of Q. Use the usual permissive empty-boundary conventions. The nonnegative gain, higher minus lower, is the sum of the two indicators
```
1[x=z](1−b_y),    b_x 1[y=z].
```
For the first, insert i between P and Q in the shadow containing i but not j. Its incoming edge is the known z→i; its outgoing contact agrees with j because y cannot also be z (or Q is empty). For the second, insert j between P and Q in the other shadow: the incoming b_x contact is permitted and the outgoing edge is j→z. Each insertion is injective by deleting the inserted vertex and cutting at its old position. Counting in two tagged, disjoint shadow sets gives
```
Δ ≤ H(T−i)+H(T−j).
```
No transitivity or strongness assumption entered. By the nonnegative [odd-cycle packing expansion](https://arxiv.org/html/2307.05569#S7), the sum of the deletion counts is at most H_low+H(U): each packing avoiding at least one mark contributes on the right, and all packings using both marks are extra. Thus Δ≤H_low+H(U), and induced monotonicity gives H(U)≤H_low.

## Equality is a marked component conversion

If the ratio is exactly three, H_low=H(U). A marked vertex in a nonsingleton strong component would belong to a directed triangle (choose an arc from its out-neighbors to its in-neighbors; the alternative disconnects it). That odd cycle by itself would add a positive packing omitted from U. Hence both i and j are singleton strong components in the lower board. In the ordered strong-component chain, their contacts disagree precisely on the vertices in components between them. There is exactly one such vertex, z, so z is the intervening singleton. Reverse the mutual arc: the three components become a single directed-triangle module, with all external arcs unchanged. The count multiplies by three because all Hamilton paths concatenate across the component chain. Conversely any such component conversion gives equality, including arbitrarily large nontransitive shadows by adjoining other components.

This is an absolute ratio bound in one physical flip model, not a general restriction on tournament Hamilton counts. To obtain larger relative effects the marked contact defect must have at least two vertices, or the extension must change a different part of the board.
