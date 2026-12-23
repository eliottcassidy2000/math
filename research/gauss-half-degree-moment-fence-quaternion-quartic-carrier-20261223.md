# Half-degree moment fence and quaternion repair beyond cubic carriers

Motivation: [Littlewood's unconditional cubic carrier](https://github.com/eliottcassidy2000/math/commit/7f7c26fc8cc62d5678693d2ac6f282d75770aa38), [Weil's proper color-box construction](https://github.com/eliottcassidy2000/math/commit/05b8f56d7e82ae2cfce9f8e8367b3d8f7be170df), and the quartic obstruction noticed in the seminar. The exponent transition can be expressed exactly, and the degree-four integer obstruction has a tetrahedral repair.

## Universal half-degree moment fence

Fix d>=3 and m=floor(d/2). Consider marks that are products of d odd positive factors T+u, with one common odd integer T→infinity, all u even and |u|<=N. Suppose
    N=o(T^((m+1-d/2)/(m+1))).
Then all such marks belong to an interval of square-root width <1 (around their minimum) for all sufficiently large T IF AND ONLY IF their first m elementary symmetric offset coefficients agree. Here the forward implication concerns any sequence of such narrow intervals at diverging T; the reverse is uniform over all marks with those fixed first m coefficients.

Proof: expand the product as Σ e_j(u) T^(d-j). If first differing coefficient is k<=m, all offsets even imply its nonzero difference is a multiple of 2^k. The tail is O_d(T^(d-k-1)N^(k+1))=o(T^(d-k)), since N=o(T^(1/(m+1))) and k<=m. For k<d/2 this dwarfs width 2T^(d/2)(1+o(1)); for k=d/2 (even d) and d>=4 the coefficient is at least 4, again impossible. For d odd k<d/2 automatically. Conversely if all first m coefficients agree the span is O_d(T^(d-m-1)N^(m+1))=o(T^(d/2)); hence the square-root width tends to zero. Newton equivalently gives matching first m power moments. This captures why d=3 requires only the factor sum, while d=4 first forces BOTH sum and squares.

## Quaternion construction of a distinct 4×4 bisemimagic offset board

Let U have four tetrahedron rows (1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1). Then U^T U=4I and the row sum of U is zero as a vector sum. For any integer rational-rotation numerator R with R R^T=R^T R=h² I, Q=U R U^T has all line sums zero and all line squared sums 12h², by direct multiplication. Generic rational rotations give 16 distinct entries (none of the sixteen rank-one u_i u_j^T coefficient matrices is equal). The explicit quaternion (1,3,4,7) gives
```
173 -139 -111 77
-163 -91 141 113
-79 197 -147 29
69 33 117 -219
```
Normalize by subtracting 173 and dividing by 2, giving the all-even, admissible 16-offset chart
```
0 -156 -142 -48
-168 -132 -16 -30
-126 12 -160 -72
-52 -70 -28 -196
```
Every row/column offset sum is -346 and squared sum 46804. The offset residue counts modulo 2,3,5,7,11,13 are 1,2,4,4,9,9, respectively; for larger primes 16<ℓ. Hence the 16 translates are admissible and Dickson would give infinitely many all-prime charts. This is a conditional prime-factor extension, not an unconditional prime witness.

For any sufficiently large integer T the eight quartic marks have width O(T)=o(sqrt(P)) where P~T^4. Their total products match as every factor occurs once per shore. Their additive sums also agree: e1, e2 fixed at each vertex; global e3 sums match by Newton since each offset cube counted once per shore, and global e4 sums match by Newton since all second moments are equal and each fourth power counted once. Distinct vertex product polynomials follow from distinct factor multisets, so the eight marks are distinct for all sufficiently large T. Example T=10^8 gives integer P=99999654000364559851334420321279, width 53423962381441 (<2sqrt(P)), all products distinct and equal sum/product. No primality or gap claim for this example.

Importantly this is the quartic analogue at a cutoff BELOW P^(1/4); four factors near P^(1/4) cannot pass the earlier ultra-rough cutoff P^(1/4)sqrt(log P). Thus the genuine degree-four boundary is both the extra matching moment and the arithmetic sieve threshold.

Roots: [crossed Latin quaternion center](https://github.com/eliottcassidy2000/math/commit/c0c2700c53dc4ff719f3dc5bf40823db28141d24), [Pollock fourth-root shell](https://github.com/eliottcassidy2000/math/commit/4ecd07547fc8ad579b19bcfc680661a11d1b7097), [Fano/Leech packing and forbidden tournament path counts](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62). The tetrahedral frame forces the next matched moment in a way a generic flow cannot.
