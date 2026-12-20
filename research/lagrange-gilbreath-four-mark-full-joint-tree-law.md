# Full joint prime-edit law in the 24-fence chart

The [optimal-tree factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) isolates a full four-prime permutation chart. [Cauchy's single-prime law](https://github.com/eliottcassidy2000/math/blob/4c961f153dec2cdf33994bfa86974b31d34d5fba/research/cauchy-gilbreath-optimal-fence-single-prime-edit-distributions.md) follows from its weighted determinant. We give a factorization for **all six named swap types simultaneously**, and an exact independent-sum law when two primes are considered jointly.

Label the four named primes 1,2,3,4. Let x_ij be the weight of a swap of i and j, W=Σ_(i<j) x_ij, and L the weighted K4 Laplacian with those edge weights. Write L° for the restriction to the sum-zero space. Let K be the weighted K3 Laplacian on the three perfect matchings of K4: the edge whose endpoints are exchanged by transposition (ij) has weight x_ij+x_kl, where kl is the opposite pair. The weighted spanning-tree polynomial of the 24-chart is
```
τ(x) = (2W/24) det(L°)^3 det(2W I−L°)^3 det(K°)^2 .
```
Divide by τ(1)=22,799,473,113,563,136 for the joint probability generating function. In particular set x_ij=t_i t_j to get the joint inventory of the four primes’ individual counts.

## Block factorization

The chart is the Cayley graph of S4 with its six transpositions, named by the prime pair being changed. Its weighted Laplacian acts in the regular representation by Σ x_ij(I−ρ((ij))). The five irreducible blocks are trivial, sign, the natural sum-zero space on four points, its sign twist, and the sum-zero space on the three perfect matchings. To see this list is exhaustive: the natural sum-zero representations for S4 and the quotient S3 on matchings are irreducible (differences of a vector and a transposition generate the coordinate differences), the sign twist is distinguished from the natural one by the trace at a transposition, and the squares of their dimensions sum to 24. Each block has multiplicity its dimension. The sign block is 2W; the natural block is L°; negating each transposition changes it to 2W I−L°; and each pair of opposite transpositions acts as the same swap on the perfect matchings, giving K°. The matrix-tree theorem multiplies these nontrivial eigenvalues and divides by 24.

## One marked pair and its opposite

Set the weight of swap 12 to a, that of swap 34 to c, and each of the four cross-swaps to b. For a uniformly chosen tree in the chart the normalized joint PGF is
```
(a+c+4b)/6
× [(a+b)(c+b)b/4]^3
× [(c+3b)(a+3b)(a+c+2b)/64]^3
× [b(a+c+b)/3]^2 .
```
The natural eigenvalues are 2(a+b),2(c+b),4b, from the within-pair differences and the between-pair difference. The matching eigenvalues are 6b and 2(a+c+b). Substituting gives the formula. Direct fraction-free Laplacian determinants agreed at all 64 choices of a,b,c in {1,2,3,4}.

The number of cross-swaps has the law
```
5 + Bernoulli(2/3) + Binomial(9,1/2)
  + Binomial(6,3/4) + Binomial(2,1/3),
```
with independent terms. The minimum of five occurs with probability 1/14,155,776, or in exactly 1,610,612,736 of the named trees. Conditional on that rare minimum, the number of 12-swaps is 6+Binomial(6,1/2), and the number of 34-swaps is its complement to 18: take the coefficient of b^5, proportional to (ac)^6(a+c)^6. This is a joint tree law, not a probability that the 11 protected positions are simultaneously prime.
