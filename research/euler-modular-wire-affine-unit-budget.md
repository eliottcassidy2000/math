# Affine unit slices force triangle wire product at least 60

For either nine-point translation law in characteristic three, a triangle of linear maps realizing its addition tensor must have wire product at least 60. The candidate (3,4,5) is not claimed to realize it.

More generally let A be a D-dimensional local algebra with residue field k (split local), and use either of the input vertices for its multiplication tensor. If wires of dimensions a and b meet at that vertex and the remaining wire has dimension c, then

    ab ≥ D − 1 + binom(ceil(D/c)+1, 2).

Indeed, the flattening injects the D-dimensional input space into the a-by-b matrices. The affine hyperplane 1+rad(A) has dimension D−1 and every element acts by invertible multiplication. A matrix X in the image of this hyperplane induces a network slice of rank at most c·rank(X) (the uncompressed matrix is X ⊗ I_c, up to reordering). Thus the entire affine space has minimum matrix rank r=ceil(D/c). Apply the lower-rank affine-space theorem of [Clément de Seguins Pazzis](https://arxiv.org/abs/1102.4027): codimension ≥ r(r+1)/2. For a commutative group algebra use the nondegenerate coefficient-of-identity pairing to take any vertex as an input; all three inequalities hold.

For D=9, sort a≤b≤c. If a=1, flattenings alone give product ≥81. If a=2 then b≥5, and a product <60 requires b=c=5. The inequality for the 2-by-5 slice space needs dimension product at least 8+3=11, not 10. If a=3, b≥3. When b=3 and product <60, c≤6, so 9<11 excludes it. When b=4 and product <60, c=4, and the 3-by-4 space must have dimension product at least 8+6=14, not 12. With a≥4 the product starts at 64. Thus the first product not excluded is 60. Both possible triples there are (2,5,6) and (3,4,5), but 2-by-5 still fails for c=6, leaving only (3,4,5).

For comparison, the previously proved tight-cut rule ab=D ⇒ c≥D is the r≥2 special case of the inequality. The improved bound comes from all invertible slices in one affine family, rather than one invertibility read or the full singular-set dimension. This is a cost for exact linear triangular tensor networks, not by itself a communication bit lower bound or a Tate-conjecture deduction.
