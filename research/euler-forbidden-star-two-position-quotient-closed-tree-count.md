# The two-forbidden-slot star quotient has a closed spanning-tree count

In the [maximum marked-swap quotient](https://github.com/eliottcassidy2000/math/blob/2429cc5f4adb6a556386559cba8ccdb62b742df1/research/gauss-forbidden-star-two-extreme-quotients.md), take exactly two forbidden slots, so k=n−2. Put m=n−1, the number of unmarked names. Quotient states are ordered distinct pairs (i,j) of these m names. Moves change one entry to an unused name, or reverse the pair. For m≥3 its ordinary Laplacian spectrum is
```
0             multiplicity 1
m             multiplicity 2(m−1)
2(m−1)        multiplicity m(m−3)/2
2m            multiplicity (m−1)(m−2)/2.
```
Equal eigenvalues at small m add their multiplicities. Its tree count is therefore
```
m^(2m−2) · [2(m−1)]^(m(m−3)/2) · (2m)^((m−1)(m−2)/2) / [m(m−1)].
```

## Two sheets without a large determinant

For a function on ordered pairs write r_i=sum_{j≠i} f_ij and c_j=sum_{i≠j} f_ij. Directly
```
(Lf)_ij=(2m−1)f_ij−f_ji−r_i−c_j.
```
The symmetric sheet has operator 2(m−1)f_ij−r_i−r_j. Its constant subspace gives eigenvalue zero, the functions f_ij=u_i+u_j with Σu=0 give eigenvalue m, and the symmetric functions of zero row sum give 2(m−1). The first two spaces together supply all m possible row-sum directions: on the constant function the row sum scales by m−1, and on the sum-zero functions by m−2, both nonzero. This proves their multiplicities. On the antisymmetric sheet the operator is 2m f_ij−r_i+r_j. Its gradient functions f_ij=u_i−u_j with Σu=0 give eigenvalue m, and the zero-row-sum functions get 2m. Here r_i=m u_i for a gradient, so the rank of the row-sum map is m−1. Kirchhoff then gives the product above.

At m=3 the quotient is K3,3 and the formula gives 81. At m=4 it gives **10,485,760**. In that case n=5,k=3, each of the twelve internal star fibers is a six-cycle. The number of maximum marked-swap trees in the 72-state restricted chart is therefore `6^23 · 10,485,760`, by the independent named lifts. The symmetric/antisymmetric split retains the swap of the two forbidden slots; the ordinary unordered-pair quotient alone would miss the whole antisymmetric factor. This concerns abstract repair charts, not prime adjacency.