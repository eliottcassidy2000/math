# Johnson fence gluing first detects holonomy at third excess

[The minimum-cross theorem](https://github.com/eliottcassidy2000/math/blob/1df6be9ce10dbde80cdbfcc5b672a9df667555a0/research/shannon-permutation-fence-balanced-shore-support-and-minimum.md) contracts a full permutation chart to a Johnson graph. At the minimum, each seam can use independent named lifts. At the next two coefficients, the quotient and the internal graph still suffice. At **third excess**, triangles first detect the named transport: they return a transposition on one shore. This is the tree-gauge versus chord distinction in the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

Let the shore sizes be r,s; use b=binom(r+s,r), d=rs, and F for the internal Laplacian on a fiber S_r×S_s. Weight all internal edges 1 and all cross edges z. Let W(z) be the spanning-tree polynomial, and a the coefficient at the least power z^(b−1). Write
`R(z)=W(z)/(a z^(b−1))`.
Let F^+ be the pseudoinverse, t_j=tr((F^+)^j), and u_{r,j}=tr(U_r(F^+)^j) for right translation U_r by a transposition on the r-shore (omit if r=1), and similarly on the s-shore. Translation here is on positions after identifying a reference fiber; all same-shore transpositions are conjugate.

The first three logarithmic coefficients are
```
[z]   log R = b d t_1
[z²]  log R = -b(d²+d)t_2 / 2
[z³]  log R = b[(d³+3d²)t_3 − d((r−1)u_{r,3}+(s−1)u_{s,3})] / 3.
```

## Proof

The constant-on-fibers subspace and its orthogonal complement are invariant under the two Laplacians: each adjacent pair of Johnson fibers is joined by the perfect matching swapping their two differing positions. On constants the cross Laplacian is the ordinary Johnson Laplacian. On the complement the internal Laplacian F_0 is invertible, one F per fiber on its mean-zero subspace. The cross Laplacian is dI−M, where M is Johnson adjacency with those matchings as transport blocks. Each matching is a graph isomorphism for the internal transposition edges, so F_0 commutes with M on this complement. Kirchhoff gives
`R(z)=det(I+zF_0^(-1)(dI−M))`.
Use the formal logarithm and trace. The diagonal of M is zero, and the diagonal of M² is dI because each immediate return along a seam inverts the transport.

A directed Johnson triangle based at an r-subset is of two kinds. After one replacement there are s−1 continuations replacing that same moving slot by another previously outside slot, and r−1 continuations retaining the newly entered slot while replacing another previously inside slot. Each kind completes in one edge. Composing the three named position swaps produces a transposition within the two initially outside positions in the first kind, and a transposition within the two initially inside positions in the second. Thus the diagonal trace of F_0^(-3)M³ is b d [(r−1)u_{r,3}+(s−1)u_{s,3}]. This inserts exactly the claimed term, with sign minus from (dI−M)^3.

## A concrete difference at 2+2

Here b=6, d=4 and F has nonzero eigenvalues 2,2,4, so t_1=5/4, t_2=9/16, t_3=17/64. A shore swap contributes signs −,+,− to those eigendirections, hence u_{r,3}=u_{s,3}=−1/64. The three unsigned logarithmic moments (multiplying by 1,−2,3 respectively) are **30, 135/2, 717/4**. Thus the first three excess counts relative to the minimum count are **30, 1665/4, 14189/4**. Independently, setting within-shore weights to 1 in the [balanced four-mark polynomial](https://github.com/eliottcassidy2000/math/blob/b2f88752ce758082cbd370c69f05760d3f732f41/research/gilbreath-laminar-permutation-repair-tree-law.md) yields R=(1+z)^9(1+z/2)^2(1+3z)^6(1+2z), giving the same coefficients.

As a comparison, replace every matching by identity after a chosen product identification of the fibers. This graph has the same quotient, fibers, seam degrees, minimum, and first two excess counts. Its triangle term uses u=t_3 instead, giving third logarithmic moment 663/4 (rather than 717/4). Its cubic excess coefficient is therefore lower by **9/2**, relative to the same minimum count. Two matrix reads cannot see this discrepancy; the three-edge return can. These are tree identities on permutation charts, not statements about prime adjacency.
