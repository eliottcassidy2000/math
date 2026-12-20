# Sharp quintic strength and an all-orders budget on named actives

The [five-read witness](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md) uses a squared reciprocal area. Here are two exact bounds on that term, and one identity valid at every order. These concern local bulk first-order Walsh coefficients, not the total variation of an arbitrary decision tree.

Write C=4/π². Take r active names of even parity; the inactive names are odd. Use the positive active-amplitude gauge, with B_(a,j)=sqrt(C)/(a−j), as in the [cofactor proof](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). The coefficient for r actives and r−1 inactives is signed by (−1)^(r−1), and its strength is det([1 | B_J])².

## Sharp five-name bound and separation from every other layout

With three active names and two inactive names, first remove the sqrt(C) column factors. The resulting determinant is twice the area of the triangle formed by the three rows in the two reciprocal coordinates.

If an inactive name is not flanked by its two immediate active neighbors in the selected triple, its reciprocal column does not contain both −1 and +1. Every other possible reciprocal has absolute value at most 1/3. The spread of this column is therefore at most 4/3, and the other column's spread is at most 2. The absolute determinant is at most 8/3: a triangle in a rectangle of side lengths u,v has twice its area at most uv. One proof is to maximize the absolute determinant successively over each of the six scalar coordinates at an endpoint, leaving three rectangle corners, with repeats allowed.

If both inactive names are flanked, their two pairs of adjacent active neighbors must share one of the three names. Their separation is therefore exactly two, and the five names form a consecutive alternating run AIAIA. In that case the reciprocal columns on 0,2,4 against 1,3 are (-1,1,1/3) and (-1/3,-1,1), with absolute augmented determinant 32/9. Thus the unique maximizing layout up to translation and reflection has strength (1024/81)C². Every other layout has strength at most (64/9)C², only 9/16 as large. The latter is an upper bound, not asserted to be the second-largest value.

## Keep the active labels, sum over all inactive completions

For any fixed set A of r distinct active names, regardless of their spacing,

    Σ_(J subset of odd integers, |J|=r−1) det([1 | B_J])² = r.

Indeed, the complete reciprocal rows are orthonormal. The squared norm is C Σ_(n odd) 1/n²=1. For distinct even a,b, their scalar product is zero by partial fractions: truncate to odd j∈[-L,L], use
1/[(a−j)(b−j)] = (1/(a−j)−1/(b−j))/(b−a), and translate by the even gap b−a; only boundedly many boundary terms of order 1/L remain. All scalar products converge absolutely.

On any finite cutoff, apply Cauchy–Binet to the matrix with both the ones column and the available B columns. Subtract the Cauchy–Binet sum for B alone. The difference counts exactly the minors containing the ones column. In the limit it equals det(I+11ᵀ)−det(I)=r by row orthonormality; nonnegativity justifies the limit of the sum. For r=3, for example, the single consecutive alternating completion uses (1024/81)C² of the total strength 3, or about 69.2%. This is a budget at each *fixed* active support, not a bound on all branches of an adaptive procedure.

The factorization separates local geometry (which named columns carry the strength) from the global budget (how much strength there is). It neither assumes independence of the parity sheets nor makes a claim about consecutive primes.
