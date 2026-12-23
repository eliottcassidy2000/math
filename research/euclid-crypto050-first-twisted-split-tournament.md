# First non-doubled balanced-split triangle tensor defect is at twelve vertices

Rotation 76/223 (050). Source theme only: composition of public linear transformations. No key agreement or cipher analysis.

The [real triangle tensor theorem](euclid-crypto048-tournament-triangle-tensor-real-radical.md) found that any nonconference real radical is a balanced ±1 line. In its m+m shores A=[[P,B],[-Bᵀ,Q]], the condition is
      BBᵀ=I−P², BᵀB=I−Q², PB=BQ.
For every skew tournament P, choosing B=I+P, Q=P satisfies it; this is lexicographic doubling P[C2]. Thus every tournament seeds a larger even rank defect. But **not** all split defects are switchings of such doubles: first counterexample at order12, with a nonmonomial half-integral four-coordinate Hadamard rotation.

## Exact criterion for switched doubling
A pair i,j is a switching twin if their rows coincide up to a single sign on all external sites k≠i,j. Equivalently A_ik A_jk is constant over these k; this property is invariant under vertex switching. For a split radical, form the bipartite switching-twin graph between its positive and negative shores. A perfect matching exists iff the tournament can be switched and relabeled to P'[C2] for some P'.
Proof: in any double each internal pair is a twin and the two signs of its radical are opposite. Vertex switching leaves triangle-product tensor and its radical unchanged. One-dimensional radical is unique up to scalar; therefore a double's pairs must lie across the two shores. Conversely, given a perfect matching, switch one endpoint of each pair if needed to align all external rows. Switching other matched pairs multiplies those positions equally, so alignment persists. Each pair is then a true module, with one internal directed edge; orient its names in order along the arc. Between modules all arcs are consistent, yielding a quotient tournament and its lexicographic doubling.

## All smaller sizes verified by exact finite Gram enumeration
For fixed P, normalize first row of B to all+1 by column signs (switching the negative shore also conjugates Q). Enumerate row signs of B one at a time with prescribed Gram I−P²; the Gram is positive definite so any completion B is invertible. Then Q uniquely equals B⁻¹ P B; it is skew automatically from commutation of P with BBᵀ. Check exact integral signs and PB=BQ, then the matching criterion. It suffices to enumerate ordinary P isomorphism representatives at a given m (row permutation followed by column sign normalization). We used all labeled P for m2,3,5, all 4 ordinary P classes at m4, and began all 56 at m6.
| half m | B candidates | legal Q | no matching |
|---|---:|---:|---:|
|2|4|4|0|
|3|48|48|0|
|4|144|144|0|
|5|199680|199680|0|
|6 (stop at first counterexample)|28802|28801|≥1|
At m≤5 every completed B produced Q exactly sign-valued (checked PB=BQ over integers), and every twin graph had perfect matching. Thus every split defect through n10 is switched doubling. First obstruction at n12 established independently of counts at later m.

## Explicit 12-site witness
Rows of 6×6 P:
0 -1 -1 1 -1 -1
1 0 -1 -1 1 -1
1 1 0 -1 -1 -1
-1 1 1 0 -1 -1
1 -1 1 1 0 -1
1 1 1 1 1 0
B:
1 1 1 1 1 1
1 1 1 -1 -1 -1
1 1 -1 1 -1 -1
1 -1 -1 1 1 -1
-1 1 1 1 1 -1
-1 1 -1 -1 1 -1
Q:
0 -1 1 -1 -1 1
1 0 1 1 1 1
-1 -1 0 1 1 1
1 -1 -1 0 -1 1
1 -1 -1 1 0 -1
-1 -1 -1 -1 1 0
With n=12 take A as above and x=(1,1,1,1,1,1,−1,−1,−1,−1,−1,−1). Exact integer multiplication verifies the three Gram/intertwiner identities, so x is the unique alternating triangle tensor radical. Across positive rows i=0..5, negative-shore switching-twin neighbor lists are respectively
 [1],[2],[],[4],[3],[].
Two positive vertices have no opposite-shore twin, so no matching; hence no switched lexicographic doubling. This is an explicit asymmetric split witness.

The actual change-of-frame matrix R=(I+P)⁻¹ B is orthogonal (since both Gram matrices equal I−P²), and is exactly
     2R =
     0  2  0  0  0  0
     1  0 −1 −1  0 −1
    −1  0 −1  1  0 −1
     0  0  0  0  2  0
    −1  0  1 −1  0 −1
    −1  0 −1 −1  0  1
so the deviation from a simple permutation connector is a single normalized 4×4 Hadamard block plus two single-coordinate maps! Q=Rᵀ P R. The signs of B=(I+P)R and Q remain exact. This is a four-coordinate geometric twist on otherwise doubled shores, not merely an arbitrary real change of basis.

## Archive and peer bridges
- [Paired tournament Walsh repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paired-tournament-walsh-vanishing-and-one-toothpick-repair.md): named pair marks may lose a global mode, here two vertices genuinely have no possible paired companion.
- [Signed lexicographic retained cubic spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/even-three-defect-signed-lexicographic-spectrum.md): compare lexicographic composition with the strict first nonlex twist.
- [Overlap diagonals and seam matchings](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-matrix-tensor-holonomy/overlap-diagonals-and-seam-matchings.md): the exact matrix connector here is Hadamard rather than permutation, introducing new realizable split structure.
- Peer [overlapping-shore permutation law](https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268) distinguishes actual transport from total count; our Gram identity gives nonpermutation transport at size12 even with an identical radical shape.

Next question: classify all such orthogonal connectors, especially whether every split defect can be assembled from signed permutations and embedded normalized Hadamard blocks. No such all-order claim yet; no general absolute shtuka/Chan–Pak theorem.
