# Two decomposed checkerboard shores: all block exchanges in one step

Extend [the one-decomposed-shore result](https://github.com/eliottcassidy2000/math/blob/6354800876b316d1f9a097dd8ef039b2ca191346/research/euler-checkerboard-many-block-one-step-completion.md). The [relational certificate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/eaa98ef8978095e048fd6255230e7ba7500ef394/abstract-concepts/dec21-sierpinski-paper-packet-relational-certificate-dictionary.md) is the motivation: keep the marks that identify each overlap, then ask when ordinary automorphisms can legitimately exchange them.

Let both nonzero binary shores U and V be direct sums of blocks, each of dimension at least **two**. Let P be the class-two group on U,V,Z=U⊗V with law
    (u,v,z)(u',v',z')=(u+u',v+v',z+z'+u'⊗v),
using the tensor order U then V. Use the full product of block linear groups as complement, and form G=P⋊A. Write m_(U,d),m_(V,d) for block multiplicities.

**The ordinary tower completes after at most one rung.** The first Aut step adds all equal-dimension block permutations independently on both shores. It adds an exchange of the two entire shores **exactly when their dimension multisets agree**, even if the two total dimensions happen to agree in other cases. These are all the new outer symmetries. The exact jump factor is
    (∏_d m_(U,d)! m_(V,d)!) · (2 if the profiles agree, otherwise 1).
The successor is centerless and complete. This is a group family, not a new contact-lattice construction.

## Recovering the shores and the binary-plane blocks

Let A* be the displayed enlarged complement. A and A* each contain the normal marked base B, the product of the individual GL_d(2). It has no nontrivial normal 2-subgroup, even at d=2 (where GL_2(2)=S3). A normal 2-subgroup of A or A* therefore intersects B trivially and must centralize it. Its centralizer is trivial: a moved block cannot commute with an element supported there, and each base factor is centerless. Hence P is the characteristic normal 2-core on both rungs.

The square modulo the central coordinate is the map (u,v)↦u⊗v. Its two maximal linear zero spaces recover the **unordered** shores. On either rung, the subgroup of the quotient preserving the shores is intrinsic; it acts as a direct product of the two shore groups, each characterized by acting trivially on the other shore.

Within either shore group, the blocks of dimension d≥3 come from the nonabelian minimal normal subgroups: collectively these are exactly the corresponding simple bases, generated in an equal-block wreath factor by its minimal normal base. A nontrivial normal subgroup of such a wreath factor meets its base, whose centralizer is trivial. Individual simple direct factors of the recovered bases have difference spaces precisely the original blocks.

The size-two blocks require a different mark, since S3 is not simple. The largest normal 3-subgroup of the shore group is exactly the product T of the C3 factors in the two-dimensional blocks. Indeed it is trivial in each wreath component of dimension d≥3 by intersection with the nonabelian simple base. For the S3 component, a normal 3-subgroup intersects the base within T, so its image centralizes the quotient base C2^m modulo T; block permutations are faithful there. It therefore lies in the base and then in T. The centralizer of T in the S3 component is T itself: a nontrivial permutation moves its support, and a transposition on an individual block inverts the corresponding C3. Consequently this component contributes no nonabelian minimal normal subgroup. In T the elements of rank two for g−I are exactly the two generators on a single block. Their difference spaces recover all the binary planes, separately from the larger simple-block marks.

Thus a linear map induced by an automorphism must permute equal-dimensional blocks within shores, or exchange whole shores with equal profiles. Conversely each of those operations extends to P and normalizes the original complement. For a shore exchange the term u⊗v in the central coordinate corrects for reversing the product order: with identifications chosen, the map is (u,v,z)↦(v,u,transpose(z+u⊗v)). At the enlarged rung all these actions are already implemented by its complement.

## Why neither rung has residual shears

After the quotient and shore actions are removed, the center action is trivial by the bracket. The remaining core automorphism is a central shear in Hom(U⊕V,Z). Modulo the inner ones the two summands are
    (End(U)/<I_U>)⊗V  and  U⊗(End(V)/<I_V>).
Invariance under the two independent shore groups forces both to vanish: the full block groups have no nonzero common fixed vector on their own shore. Thus after an inner correction the automorphism fixes P pointwise. The only remaining ambiguity is then a central 1-cocycle of the complement with values in Z, because the centralizer of P is Z.

Here one need not assume a fixed-point-free odd-order element on either entire shore. In the shore-preserving product K_U×K_V, the restriction of a cocycle class to K_U belongs to H¹(K_U,U)⊗V and is invariant under K_V (the two factors commute). Since V has no invariant vector, the restriction is principal. Subtract a principal cocycle to make it zero on K_U. Commutation then makes the values on K_V fixed by K_U, hence zero. For A* with an exchange, this product has index two and is normal. A cocycle vanishing on the product takes values fixed by that product on the remaining coset, and these too are zero. This proves the needed vanishing without division by the order of the complement.

Finally each quotient is centerless by the trivial centralizer of B. A central element in the full group would therefore lie in Z and be fixed by the shore groups, which is impossible. The enlarged rung is centerless and admits no outer automorphisms. For example, U with block dimensions (2,2,3) and V with (2,3,3) has jump factor four and no shore exchange. U and V both of type (2,2,3) have jump factor eight, combining two independent swaps with the whole-shore exchange.
