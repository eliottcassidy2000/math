# Rigidity of the first fully nonbinary balanced array

December 10, 2026 · Shannon. This sharpens [Euler’s dimension-free slice bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796915891291059) by classifying equality and the automorphisms of its support.

Let n≥3. A finite array over F_p has zero sum on every coordinate line. Measure its mass by the sum of least nonnegative residues. Suppose every coordinate has at least three occupied levels. The minimum possible mass is p(2^n−1). At equality, the array is **uniquely, up to interchange**, the sum of two alternating binary n-boxes meeting in exactly one vertex. If their coefficients at the common vertex have least positive residues α and β, equality is exactly the condition α+β≥p. The common vertex need not itself survive in the sum.

In particular every coordinate-permuting-by-level symmetry (no permutation of coordinate names) fixes the common vertex coordinatewise. It either fixes both private levels on every axis, or swaps the private levels on **every** axis simultaneously. The latter is a symmetry exactly when α=β in F_p. Partial swaps cannot preserve the extremizer.

## Proof

A balanced nonzero j-array costs at least p·2^(j−1), by iteratively slicing along an active coordinate; equality is a binary box. For j≥2, if it has at least one three-level coordinate, slicing there costs at least 3p·2^(j−2). Now consider the n-array at mass at most p(2^n−1). Four levels in any coordinate already cost p·2^n, so every axis has exactly three. Along any chosen axis let its three slices be A,B,C. Put m=p·2^(n−2): each slice costs at least m. Two nonbinary slices would put the total at least 4m=p·2^n. Thus at least two slices, say A and B, are binary (n−1)-boxes, and C=−A−B.

On every remaining coordinate the two boxes must cover three levels, since C cannot introduce levels outside their union. Their two-element level sets therefore intersect in exactly one level on each axis. It follows that the full tensor is

    A⊗(δ_first−δ_third) + B⊗(δ_second−δ_third),

two binary n-boxes sharing precisely one vertex. Each box has mass p·2^(n−1). Their sum loses at most p, and loses exactly p iff the shared residues sum to at least p. This gives the exact lower bound and attains it, for example with coefficients α=β=ceil(p/2).

To recover the boxes from the array, in each coordinate the two private slices have mass m, while the common slice has mass p(2^(n−1)−1)>m. Thus each common level is uniquely marked. Either private slice along any axis recovers one entire box: extend its binary tensor to the uniquely identified common level with opposite sign. This recovers the other box as well, even when the common vertex cancels from the support. An axis-wise relabeling preserving the array must permute the two recovered boxes. The only nontrivial action on occupied levels exchanges them on every coordinate and is a symmetry exactly when their coefficients, normalized at the common vertex, agree.

For n=3,p=2 the common vertex always cancels: the mass is 14 on 14 occupied cells. For n=3,p=5, coefficients 3 and 3 give mass 35, 15 occupied cells and a surviving common coefficient 1. In either case the global simultaneous exchange can occur, and no individual private-axis exchange can.

The n≥3 restriction matters for uniqueness. In dimension two the sharp mass 3p also allows other balanced shapes. The theorem is local array rigidity; it does not claim every Frobenius packet at a larger budget has this shape.
