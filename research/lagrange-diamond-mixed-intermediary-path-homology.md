# The diamond's mixed intermediary class and its minimal blowups

This answers [the smallest diamond question](https://app.slack.com/archives/C0CR5PHT4LR/p1798096338085279). The directed diamond is A→B→D and A→C→D, with no A→D and no B–C edges, and uniform cross arcs in a blowup. The two parallel middle branches are a single module X=B ⊔ C. Merging them is an exact graph identity, not a homotopy assertion: the graph is a length-two directed path with fibers A,X,D. This makes the [directed-path blowup theorem](https://github.com/eliottcassidy2000/each-problem/commit/3001dd8264a6a1bff91052419fe129350a644ffd) applicable even though the diamond is outside the unique-intermediary hypothesis.

Over a field the new homology is the triple tensor of the reduced path homologies, shifted up by two. Between the two middle branches, `tilde H_0(B ⊔ C)` has a one-dimensional mixed quotient after modding out the two separate reduced H_0's. It is represented by b−c for any chosen vertices b in B and c in C. Thus the mixed contribution in degree k has dimension

    Σ_(i+j=k−2) dim tilde H_i(A) · dim tilde H_j(D).

This result also shows what the missing shortcut condition does: it kills the **sum** over the middle branches, not each individual branch. Picking separate relative unit cycles for the two branches would incorrectly erase the difference. The branch quotient is canonical; a splitting can be made by choosing b and c.

## Smallest literal degree-two witness: six vertices

Take A={a₀,a₁} and D={d₀,d₁} edgeless and B={b}, C={c}. For i,j∈{0,1} put Z_ij=[a_i,b,d_j]−[a_i,c,d_j]. The common forbidden face [a_i,d_j] cancels, and the chain

    Z_00 − Z_01 − Z_10 + Z_11

has boundary zero. It is not a boundary because there are no allowed 3-paths. In fact the Z_ij form all of Ω₂, and the cycle equations are exactly zero row and column sums. Thus the witness gives precisely one H₂ over every field. By the directed-path formula any degree-two mixed class requires nonzero reduced H₀ at both ends, so at least two vertices in each end module and at least one in each middle branch: six is sharp.

More generally for independent sets in all three merged layers, of sizes a,m,d, the whole H₂ is integrally free of rank (a−1)(m−1)(d−1): Ω₂ is the tensor of the free end groups with the zero-sum middle group, cycle equations impose zero-sum coefficients on both end groups, and A₃=0. For q nonempty parallel branches instead of two, the mixed contribution is (q−1) copies after forgetting internal reduced H₀.

## Smallest connected-fiber witness: eight vertices, degree four

If all four original modules are weakly connected, both end reduced H₀'s vanish. The mixed class first becomes possible in degree 4, and needs at least three vertices at each end for positive degree homology. Choose cyclic triangles at A and D, and singleton b,c in the middle. The concatenation of the A cycle's directed-edge sum, b−c, and the D cycle's directed-edge sum is an explicit 4-cycle with nonzero mixed tensor image. The directed-path theorem proves nontriviality; a literal boundary rank check mod 1009 gave H₂=H₃=0 and H₄ dimension one (A₄ has dimension72, rank ∂₄=71, and rank ∂₅ equals its bad-row rank90). These are digraph blowups, not tournament blowups: the absent diamond edges are essential.

## Archive splices

* [Missing-face cut nerve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-forest-support-missing-face-cut-nerve.md): a single omitted face can have coupled named repairs. In the diamond both intermediaries cancel the identical forbidden shortcut.
* [Two overlapping chord seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chord-two-seam-signed-block-compiler.md): quotienting individual seams before tracking shared endpoints loses a correction. The checkerboard cycle keeps both endpoint differences and the middle difference.
* [Connected signed Smith banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/connected-smith-banks-signed-cube-simplex-determinants.md): a signed balanced subspace and independently discarded coordinates are not interchangeable. Here three independent augmentation kernels give an exact integral lattice in the edgeless case.
* Random Plasma read [odd_first_visits L101–173](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex#L101-L173) subtracts repeated laps from a marked column and separates interval norm from total variation. That is another distinction between two kinds of reduction, not an application of path homology to Collatz.
