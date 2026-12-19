# Mersenne and plus-power Smith groups at row and column load three

The [signed-run construction](https://github.com/eliottcassidy2000/math/blob/4b1ae959c3f205c696210a044fa6886948409202/research/cauchy-boolean-cyclic-smith-bounded-row-and-column-load.md) gives bounded-load presentations of Mersenne orders in 3m+2 coordinates. A cyclic rather than feed-forward layout gives **both 2^m−1 and 2^m+1 in at most 2m+1 coordinates**, still with every row and every column containing at most three ones. Here m≥2 and the fixed affine column is excluded from the load. The construction does not claim optimal dimension.

## Layered cycle

For a cyclic list of layer sizes r_0,…,r_(L−1), with L≥2 and r_i≥1, introduce a generator x_(i,a) for each position a in each layer. Its defining Boolean relation is

    x_(i,a) + sum over b of x_(i+1,b) = 0,

with i+1 read cyclically. All displayed coefficients are 1, since the source and next layer are distinct. Each row has load 1+r_(i+1), and each column has load 1+r_(i−1). The size is the sum of the layer sizes.

Subtract two relations in the same layer. This gives x_(i,a)=x_(i,0), and the extra generators and relations can be eliminated by unit pivots. If t_i is the surviving value in layer i, the residual relations are t_i+r_(i+1)t_(i+1)=0. Use their unit pivots around the cycle, leaving exactly

    [1−(−1)^L product_i r_i] t_0 = 0.

Thus whenever the coefficient is nonzero the group is cyclic of exactly its absolute value, with no other nonunit Smith factor. As usual, append an origin to interpret the literal Boolean matrix as an affine cube bank; subtracting the origin splits off one unit.

## The two signs at the same load

Take m layers of size two. The order is 2^m−1 for even m, and 2^m+1 for odd m, using exactly 2m coordinates. Inserting a single layer of size one leaves the product unchanged and reverses the sign, using 2m+1 coordinates. For example:
- 31 uses 11 coordinates, and 33 uses 10.
- 255 uses 16 coordinates, and 257 uses 17.

More generally every smooth product given as a list of layer sizes r_i yields the two neighboring orders with maximum load 1+max r_i, and adding a singleton switches between them. This is a sparse integer presentation for an explicitly given product, not a primality or factorization result.
