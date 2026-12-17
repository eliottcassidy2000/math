# The full pairing histogram recovers the nonradical Smith type

The [higher-frieze-pivot example](https://github.com/eliottcassidy2000/math/blob/c5e5fea75f2157abff6e546136b650e7ff783cdb/research/frieze-higher-pivot-independent-completions-and-hidden-pairing.md) distinguishes two frames with the same Gram matrix by their zero-pairing counts. Here we replace the single zero count by an order-stratified histogram and invert it. This is about two free homogeneous additions, not arbitrary affine added ports.

Let K be any finite module with a bilinear alternating form into R=Z/p^e (in the frieze application, the form is the restriction of the ambient form to the pivot kernel). Let H=K/rad(K). Define C_j as the number of **ordered** pairs (x,y)∈K² whose pairing equals one specified residue of additive order p^j, including the zero residue at j=0. Use one residue for each order, not a sum over all residues of that order.

For any x, its linear functional on K has image an ideal of R. Its cardinality is exactly the additive order of x in H: multiplication by p^j kills the functional precisely when p^j x belongs to the radical. For image size p^r, a residue of order p^j belongs to it exactly when j≤r, and then all its fibers have |K|/p^r elements. Write M_r for the number of x in K whose class has exact order p^r. It follows that

    C_j = |K| Σ_(r≥j) M_r / p^r,
    M_j = p^j (C_j − C_(j+1)) / |K|,

with C_(e+1)=0. In particular C_0−C_1=|K| |rad(K)|. If |K| is not initially supplied, obtain its square by summing the histogram over all residue values, with multiplicity φ(p^j).

The cumulative values F_j=(M_0+…+M_j)/M_0 give |H[p^j]|. Thus log_p(F_j/F_(j−1)) counts cyclic factors of H of length at least j, and successive differences recover the elementary exponents of H. The histogram does not determine the radical's internal elementary exponents: the zero pairing on Z/p² and on (Z/p)² gives the same histogram but different addition laws. This separates the direction from the [marked return group](https://github.com/eliottcassidy2000/abstract-structures/blob/4d010b62610740388cc6af74d497edb4b16256f7/concepts/guarded-computation/frieze-nonunit-pivot-sl2-orbits-and-marked-return-group.md) and from the [precision-drop observer](https://github.com/eliottcassidy2000/math/blob/45412c4e96627c6d1d0143d93b53cbca43c3043b/research/frieze-nonunit-pivot-exact-precision-loss.md): equal cardinality, group law, and precision maps are not interchangeable.

Example: the full symplectic plane over Z/4 has counts (88,48,72,48) at residues (0,1,2,3). In order classes, the differences give M=(1,3,12), so F=(1,4,16), recovering two cyclic factors of order 4 and trivial radical. The four-element isotropic kernel instead has (16,0,0,0), so H is trivial.

Replay checked all 38 rectangular submodules p^bR×p^cR for (p,e)=(2,2),(2,3),(3,2),(5,1) against direct pair enumeration. These counts do not imply that a Mondrian seam realizes any such pairing. Nor can this linear ideal-based inversion be applied to odd-prime absolute Gilbreath differences without proving a fixed coherent sign chart across the relevant input ancestry.
