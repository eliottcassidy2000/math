# The hypercube rare-noise prefactor splits at a strict median

This is a factorization of the [cube ideal algorithm](https://github.com/eliottcassidy2000/math/commit/65ff87cb177d45b17dc570cbae79f44ca07006f5) for the [rare-noise mark law](https://github.com/eliottcassidy2000/each-problem/commit/59f8604d7185274137f4e38b54d2e814146702e2). It applies to linear heights in odd dimension and to the XOR-folded height family in even dimension. It gives the exact Q5 coefficient and a smaller computation for both strict-median families. Even-dimensional linear heights have a middle tie and are not covered by this factorization.

Use reflected heights a(v) increasing along the compatible order. Write h=2m for the vertex count. In the two families above, the height distribution is symmetric (ordinary binomial in odd dimension, doubled binomial with d-1 odd for the folded family). The middle split is between distinct heights k and k+1, with a unique lower half L={a<=k}, and the only allowed consecutive-position shift is c=k-m.

**Every lower-half linear extension is admissible.** If vertex v occupies position i in such an extension, there is an ascending path from v to level k lying in L. This is immediate for Hamming height; for folded height use an effective-coordinate ascent, lifting the XOR step by flipping either folded coordinate. The path leaves at least k-a(v) subsequent vertices in L. Hence i<=m-k+a(v), exactly the required nonpositive-error condition i+c-a(v)<=0. A height-reversing cube automorphism pairs upper-half linear extensions with reversals of lower-half linear extensions and switches the sign of every error, since the sum of the two reflected heights is 2k+1. Cross-half precedence constraints are automatic in the concatenation. Thus the two half choices are independent and equally weighted.

## Integer square formula

Let q=sum_L a(v)-m(m+1)/2-mc. This is the total lower-half negative error, and the upper-half positive error is also q. For an ideal S of the lower-half poset, use
    i=|S|+1,
    u=sum_S a(v)-(i-1)i/2-(i-1)c.
On adjoining an available vertex v, multiply the current integer weight by binom(u+b,b), b=a(v)-i-c. Let D be the final sum for the whole lower half; every b is nonnegative by the preceding path argument. Then
    D = sum over lower-half extensions of q! / product b!,
and the prefactor contribution of this one labeled height is D²/(2q+1)!. Multiply by the number of conjugate heights in the family, as in the [equality classification](https://github.com/eliottcassidy2000/math/commit/4ad0caff23240f50a102165493a72fc0e210eb65).

## Exact checks

For Q3, the half gives q=5 and D=180, so the full coefficient is 8·180²/11! = 1/154. For the Q4 folded family it gives D=257157085230549504000, whose square independently reproduces that family's unnormalized integer coefficient in the whole-cube algorithm.

For Q5, only the linear family occurs, giving q=113 and the reduced computation uses the 16 vertices of weights 0,1,2. The resulting coefficient is exactly 32 D²/227!, where
    D=14447157299021097778419673926597301793093849164281168099576013360981667527609206827107686469109423743902400622100480000000000
The noise power is 226. This uses at most 2^16 subset states for this case and no enumeration of complete orders.
