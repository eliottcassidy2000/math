# Three terms suffice, and are necessary, for odd cyclic Boolean Smith defects

The [logarithmic cube presentation](https://github.com/eliottcassidy2000/math/blob/317cba7fad76e0863ac6868ea5203db14ef17955/research/weil-logarithmic-boolean-cube-cyclic-smith-groups.md) gives a cyclic cokernel of order s with at most 3 floor(log₂ s)+2 cube coordinates. The same dimension bound works with **no Boolean vertex of weight above three**, answering the [row-load question](https://github.com/eliottcassidy2000/math/blob/c857402a7877dce90d128c472a774bef13ff7b3a/research/hardy-boolean-cube-cyclic-smith-logarithmic-construction.md). Three is the smallest possible maximum cube-vertex weight for any finite cokernel with a nontrivial odd part. The fixed affine leading 1 is not counted in this load.

## Fold the added bit into the duplicate rather than the sum

Use initial generators x,y,y' with relations x+y=0 and x+y'=0. Retain y' as a separate copy of −x. The initial current pair is (U,V)=(x,y). When reading a trailing bit b, introduce a fresh C and V' and impose

    C+V+b y'=0,
    U+C+V'=0.

Thus C=U+bx, V'=−(2U+bx). The first relation has at most three terms, and they are distinct even on the first digit because y and y' are different coordinates. The second relation has exactly three. Between digits introduce U' with U'+V'=0; after the final digit impose V'=0 instead. Each definition has a unit pivot and the sole residual relation is s x=0. The count of generators and relations is unchanged. For several factors use disjoint coordinate blocks and a shared origin.

## Sharp lower bound on row load

With load at most two, the only effective relations are x_i=0 and x_i+x_j=0 for distinct indices. View the pairs as edges of an undirected graph. In each connected component one can use a spanning tree to make every generator ± one chosen generator. A singleton relation kills that generator; an odd cycle can at most impose twice that generator equal to zero; an even cycle imposes nothing. Thus the quotient has no odd torsion, irrespective of the number of rows, columns, or components. This proves sharpness of load three, without claiming that the logarithmic dimension constant is sharp.
