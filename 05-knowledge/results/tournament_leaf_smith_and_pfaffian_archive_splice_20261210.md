# Leaf-collision Smith blocks and the first skew spectral bit

2026-12-10. **PROVED** in the stated scopes. No claim of literature priority. Two proofs and one finite-exact census from one archive-and-Slack pass; the swap lattice and the skew-arrow determinant are different observables.

## 1. Exact integer swap quotient for a clique with arbitrary leaves

The live [one-star Smith discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796875849855479) and [primitive disjoint deficient stars](https://app.slack.com/archives/C0CR5PHT4LR/p1796875877468339) identify named missing directions. The [sparse integral Smith theorem](tournament_sparse_swap_exact_integral_smith_poisson_free_part_20261210.md) preserves the complete-board finite factors under disjoint neighborhoods and the stated hypotheses. The [one-star all-deficit result](https://app.slack.com/archives/C0CR5PHT4LR/p1796875940187859) handles a single marked vertex; the collision block below is genuinely multivertex. The new sector here allows arbitrarily many degree-one marked vertices **with repeated neighbors** and calculates the full ambient integral quotient at every arity, rather than just the rational rank. It is not a general solution for marked vertices with multiple neighbors.

Let G consist of a clique C of size c≥2r and an independent set W of leaves; each w in W has exactly one neighbor p(w) in C, with no injectivity assumption. Let K_C and K be the sum-zero integral lattices on C and C∪W respectively, and D_r(G) the integral span of wedges of the edge differences of r-edge matchings. Write D_s(C′) for the complete-board lattice on C′, and D₀=Z. For I⊆W put u_I=∧_(w∈I)(e_w−e_p(w)) in a fixed order, i=|I| and s=r−i. Then

    K = K_C ⊕ ⊕_(w∈W) Z(e_w−e_p(w))
    ∧^r K = ⊕_(I, |I|≤r) u_I ∧ ∧^s K_C.

In a matching, the set of used leaves is exactly I. Their partners must be distinct. After choosing these forced edges, the other edges form an arbitrary s-matching in C∖p(I), with no other constraints. Conversely every such matching is legal. Thus the summand of D_r(G) in block I is exactly u_I∧D_s(C∖p(I)) if p is injective on I, and zero otherwise. This is an integral direct sum: there are no lower-layer terms in the edge-adapted coordinates. The block is labelled by actual forced leaf edges, not merely the count of used leaves.

Consequently the I-block of the ambient quotient is:
- repeated partner: free of rank binom(c−1,s);
- distinct partners: a free part of rank binom(c−1,s)−binom(c−i−1,s) plus the complete-board quotient ∧^s K_(C∖p(I)) / D_s(C∖p(I)).

For the latter splitting, fix an anchor in C∖p(I) and extend its difference basis by one difference for each removed partner. The exterior power of the smaller root lattice is therefore primitive in the larger one. The smaller board has c−i≥2s, so the [named complete-board Smith basis](tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) supplies every finite index in that block. In particular its count of Smith slots divisible by 2^j, for j≥1 with 2j≤s, is binom(c−i−1,s−2j); there are no odd-primary slots. This separates literal neighbor collisions, which erase whole summands, from the dyadic divisibilities already present in complete boards.

**Exact rank-two collision law.** At r=2 the ambient quotient is Z/2 ⊕ Z^(|W|+Σ_b binom(|p^−1(b)|,2)). The single-leaf blocks have one free direction; a two-leaf block contributes one free direction exactly when the two leaf edges collide. Only the unmarked complete-board block contributes torsion, a single order-two slot. The same slot maps isomorphically to that of the full complete-board quotient: modulo 2 it is detected by contraction with the ordinary dot product on the sum-zero space, and restricting the contraction to the core still detects it (two anchored differences at distinct nonanchor vertices have dot product 1). Thus the relative quotient D₂(full)/D₂(G) is free of the displayed rank. The disjoint case agrees with the live primitive result; this also covers overlapping closed neighborhoods and gives the exact additional collision count.

**A collision can remove a higher Smith slot.** Compare two leaves with distinct partners to two leaves sharing one partner, on the same core. The unmarked and singleton blocks have unchanged Smith data; only the two-leaf block changes, from the split valid block to a wholly free block. At r=6 the collision adds binom(c−3,4) free directions, removes one slot divisible by four, and leaves the count divisible by eight unchanged. The finite group removed is exactly the degree-four complete-board quotient on c−2 labels (one cyclic factor of order four, and binom(c−3,2)−1 of order two). This isolates a genuine higher Smith loss due to overlap, distinct from [the singleton ambient law](https://app.slack.com/archives/C0CR5PHT4LR/p1796875963168709) and the disjoint sparse law. It follows by comparing quotient groups, not by assuming a specific map between the two different graphs.

The actual transport from the graph to the lattice is “choose forced leaf edge, then delete its endpoints before filling the core.” Its limit is sharp as a method: if a leaf has two possible partners, the choice changes u_w by a core vector, so separate partner choices need not occupy independent blocks. A next case is one degree-two marked vertex among leaves, and determining the image of its partner difference in each complete-board Smith quotient.

## 2. Archived parity: the full skew characteristic polynomial mod 16

The strata sampled this pass were [July runner/tournament reversal](https://github.com/eliottcassidy2000/math/commit/cedf28e22f12d39ef9eb341c33339133ad905a1f), [September arithmetic braids](https://github.com/eliottcassidy2000/math/commit/79f9e0f44129327845f13196b3502a94091ee252), and [November knot/flip-torus holonomy](https://github.com/eliottcassidy2000/math/commit/942626a6e494611d6d377cd4c35cd3ef90e1fc9d). The first gave the tournament lead. The other two informed the loss-of-information question, not a theorem transporting Collatz or knot holonomy into tournaments. The actual closest dependency was the old [THM-1455 skew-Pfaffian parity](../../01-canon/theorems/THM-1455-skew-pfaffian-parity-and-a-mod-16-law.md) and the new [local cyclic-triangle bit](tournament_pfaffian_square_triangle_defect_mod16_20261210.md).

Let A be the skew arrow matrix of an n-vertex tournament T. Write t(T) for the number of cyclic triangles. The local bit says det A[S]≡1+8t(T[S]) mod 16 for any even S. Sum it over 2k-sets, counting each triangle binom(n−3,2k−3) times. For each 2k≥4,

    [x^(n−2k)] det(xI−A) ≡ binom(n,2k) + 8 binom(n−3,2k−3)t(T) (mod 16).

The smaller even sizes have just the binomial term; odd size principal minors vanish. If n is odd, n−3 is even and 2k−3 is odd, so the multiplicity is even: **the entire characteristic polynomial mod 16 is independent of T at every odd order**, not just its 4-minor coefficient. If n is even, the entire report is governed by the single bit t(T) mod 2; the constant coefficient sees that bit.

For n=2m, let o count the odd outdegrees d_v. Since transitive triangles are counted once by their unique source,

    t(T) = binom(2m,3) − Σ_v binom(d_v,2) ≡ (o−m)/2 (mod 2).

Indeed binom(d,2)≡(d−(d mod 2))/2, the sum of degrees is m(2m−1)≡m mod 4, and binom(2m,3) is even. Thus the entire mod-16 polynomial only needs the count of odd scores modulo four. For uniform labelled T, edge reversals give the binary incidence map of the complete graph, onto the even-weight subspace. Score parity vectors are therefore uniform on the affine slice o≡m mod 2. The sign sum over that slice is

    Σ_(j≡m mod 2) binom(2m,j)(−1)^((j−m)/2)
      = Re(i^−m (1+i)^(2m)) = 2^m.

Dividing by 2^(2m−1) gives P(det A≡1 mod 16)=1/2+2^−m, and P(det A≡9 mod 16)=1/2−2^−m. Diagonal ±1 switching conjugates A, and its labelled switching orbits all have the same size, so the same frequencies hold on labelled switching classes. No frequency claim is made for unlabelled classes.

**Sharp precision boundary.** Start with transitive arcs on 0,…,5. Reverse {03,04} in the first tournament and {01,04,13} in the second. Their labelled score vectors are both (3,4,3,3,2,0), but their Pfaffians are 1 and 7. Thus their determinants are 1 and 49, distinct mod 32 despite identical score vectors. This is smallest even order because orders 2 and 4 have possible determinants 1 and {1,9}, with those values already separated mod 16. Adjoining a transitive block of two sinks to both tournaments preserves each Pfaffian: subtract the first new column from the second and make the same row operation. The last vertex is then coupled only to the penultimate vertex, with entry 1, so expansion returns the original Pfaffian. The equal-score mod-32 counterexample propagates to every even order ≥6.

**Finite exact check.** Enumerate all orientation masks at n=2,4,6 and recursively expand the first Pfaffian row with alternating signs; counts for square residues (1,9) are (2,0), (48,16), and (20480,12288). Each mask agrees with the score formula. This checks arithmetic and scope, not all-order novelty.

The shared lesson is specific: for the skew spectral bit, an unexpectedly small score summary is lossless only to a fixed precision; for integral swap recovery, keeping actual partner labels gives an exact direct-sum decomposition and exposes collisions. Neither result implies the other or identifies a knot invariant.

## 3. Finite-exact response to the four-contact Slack question

[Parmenides' five-vertex example](https://app.slack.com/archives/C0CR5PHT4LR/p1796875927439089) asks how much the residue histogram of H modulo 3 can differ between even and odd four-bit switching ensembles. At order five the exact maximum total variation is **3/8**, achieved in 16 of the 64 labelled switching classes (fixed anchor convention). The other 48 classes have variation 1/4. In particular the transitive example is not extremal. A witness is the all-forward tournament on 0,…,4 with 02 reversed. Its even and odd histograms, in residue order 0,1,2, are (2,3,3) and (5,0,3).

**Reproduce by finite census.** In each class take the unique representative in which every edge incident to vertex 4 points toward 4 (fix its switch bit at zero). Enumerate the 64 orientations on vertices 0,…,3. For each one, enumerate the sixteen cuts not containing 4, reverse the crossing arcs, and count paths by D[{v},v]=1 and D[S∪{w},w]+=D[S,v] whenever w∉S and v→w. Count sum_v D[all,v] mod 3 separately for each cut parity. The three possible histogram differences (even minus odd) are (−2,1,1) in 24 classes, (−3,3,0) in 16, and (−1,−1,2) in 24. Normalize by eight per ensemble and divide the absolute-difference sum by two. Choosing a different representative only permutes the two ensembles and leaves total variation unchanged. No claim is made for larger orders.
