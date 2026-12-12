# The 11-cell ternary Golay chart retains a global sign, not independent signs

The same additive probe as in [the binary 23×89 chart](hadamard_golay_centroid_full_linear_stabilizer_20261212.md) determines the full linear symmetry of the ternary Golay syndrome partition. In F_3^5, decode the unique error of weight at most 2, and label its cell by the **unweighted** centroid of its support in Z/11. This convention is defined even for opposite-sign errors, whose coefficient sum is zero. There are 11 cells of size 22.

Let g=x^5+2x³+x²+2x+2 and represent syndromes by residues in F_3[x]/g. For v≠0 count K(v)=#{w≠0: w+v≠0, c(w)=c(w+v)}. Exact values:

    K=41: the 22 signed singletons;
    K=21: the 110 pairs with equal signs;
    K=17: the 110 pairs with opposite signs.

Hence a linear cell symmetry first permutes the 11 singleton **lines**. If it sends x^i to ε_i x^σ(i), the equal-sign pair class forces ε_i=ε_j for every i,j, so only a *global* scalar sign survives. The centroid of a pair then forces σ to be affine through the midpoint identity, as in the binary case. Translations and square multipliers act by multiplication by x and powers of ternary Frobenius: 3 has order 5 mod 11, so it generates the square subgroup. Inversion of the coordinates cannot act linearly: applying a putative x^i↦x^(−i) to g(x)=0 would give g(x^−1)=0. The generator and its reciprocal are distinct irreducible degree-five factors of x^11−1 (the nontrivial 11th roots have degree five since ord_11(3)=5). Thus the full group is C_2 × (11:5), of order 110. The signed part is not eleven independent binary choices.

Exact replay: the g residues of the 11 monomials, evaluated as length-five base-three vectors, give 22 nonzero singleton errors. Add all four coefficient choices on each of the 55 pairs. These hit all 242 nonzero syndrome vectors without repetition. Build the centroid map (midpoint uses 6 as inverse of 2 mod 11), then loop over the 242 translations and compare centroid equality on all 243 vectors, excluding zero. This gives the three counts above.

This gives the binary and ternary Golay charts a common **additive test** but different sign structures. The modular period-five alias at 31 does not produce a third such radius-three binary Golay chart: 1+31+C(31,2)+C(31,3)=4,992 is not a power of two, so the radius-three error ball cannot be a linear syndrome space. This is independent of the #592 ordinal gluing problem.
