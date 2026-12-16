# Odd-prime Lucas cells can hide a coefficient on one diagonal

The [disjoint-face decoder](https://github.com/eliottcassidy2000/math/blob/34115251af37816d8d0908ec663d4d4e87b1c7a0/research/gilbreath-lucas-disjoint-face-decoder-sharp-fault-budget.md) uses a special Boolean fact. In an odd-prime cube a changed coefficient can be supported on a diagonal much smaller than its rectangular footprint. Here is the exact relative distance in a wide range.

## Statement

Use reduced polynomial functions on F_p^b, with every variable degree at most p−1. Fix low digit vector s. All coefficients at strict coordinatewise supersets of s are zero; at s the coefficient is one. Coefficients at other positions are unrestricted. Let d_i=p−1−s_i and define m(d) as the least nonzero-cell count of such a function.

- If D=sum d_i ≤ p−1, then **m(d)=D+1**, attained on a diagonal.
- A coordinate with d_i=p−1 factors off exactly p: **m(d)=p·m(d with i omitted)**. A coordinate with d_i=0 can be omitted at no cost.
- More generally D+1 is always a lower bound; partitioning the coordinates into groups each of degree sum at most p−1 gives the upper bound product over groups of (1 + group degree sum). These two bounds are not claimed to coincide.

In particular the formula covers every binary d and gives precisely the Boolean rectangular multiplier. Over F_3, s=(1,1) has distance 3, not 4: 1−(x−y)^2 is its explicit unit-coefficient witness. For any odd p, take b=p−1 and all d_i=1. The binary-looking extrapolation gives 2^(p−1), but the true relative distance is p. For p=5 the four low digits s=(3,3,3,3) already give a 16→5 drop. This is a different observation model from the cap-30 physical binary seam.

## Proof: the coefficient is an evaluation at infinity

The one-variable Lagrange basis at a∈F_p is L_a(X)=1−(X−a)^(p−1). At degree k≥1 its coefficient is −a^(p−1−k); at degree zero it is 1−a^(p−1). Within the list of degrees k≥s_i this coefficient transform is, up to sign, the reverse-ordered moments m_j for 0≤j≤d_i. If s_i=0 the degree-zero formula has an extra constant moment, removable by triangular row subtraction using k=p−1. That subtraction preserves the desired all-zero-but-last target. Tensoring these transforms gives exactly the moment equations

    sum_x w(x) prod_i x_i^j_i = [j=d] times a fixed nonzero scalar,
    0 ≤ j_i ≤ d_i.

Scale the weights to make the scalar one. Equivalently, the weights recover the top coefficient for every test polynomial of coordinate degrees at most d_i.

If w has at most D support cells, allocate each cell to a coordinate with a spare slot, never allocating more than d_i to i. For every allocated cell put the corresponding linear factor in that coordinate. Fill any spare degrees with X_i. The resulting polynomial has top coefficient one yet vanishes on every weighted cell. This contradicts the moment equations.

If D≤p−1 choose D+1 distinct a in F_p and put weights on (a,…,a). Under this substitution every monomial of the test box has degree ≤D, and only j=d has total degree D. Read univariate top coefficient by Lagrange interpolation: weight 1/prod_{c≠a}(a−c) at a. Every weight is nonzero. The same construction on each group gives the product upper bound.

If d_i=p−1, take as the i-th test factor each Lagrange delta L_a. Its top coefficient is −1, independent of a. Every slice X_i=a therefore must solve the remaining moment problem with nonzero target; conversely optimal scaled slice witnesses can be assembled. This proves exact factoring. When d_i=0 all tests ignore i, so summing across that coordinate cannot increase support, and a single slice suffices.

These statements also give an exact physical distance δ·m(d) for the coefficient-at-s observation if its high-block vector has code distance δ and the lower/unrelated coefficients are unconstrained: any changed high coordinate costs m(d), and putting a fixed scaled witness independently in each of the δ changed blocks attains it. If other coefficients are restricted this is only a lower bound. In particular this is a relative distance for one coefficient after strict supersets are fixed, not a general prime-gap decoding theorem.

## Ternary replay

I checked all allowed location subsets among the nine cells by Gaussian elimination: put columns (x^i y^j)_(i≤d_1,j≤d_2) at the selected cells and ask whether e_(d_1,d_2) lies in their span. The minimum support table, in degree order 0,1,2 on each axis, is

    1 2 3
    2 3 6
    3 6 9

It certifies the off-axis obstruction at (1,1) and the slice factoring on the outer row and column. The underlying distinction is disjoint face summation versus a diagonal that represents the same coefficient functional using fewer physical cells.
