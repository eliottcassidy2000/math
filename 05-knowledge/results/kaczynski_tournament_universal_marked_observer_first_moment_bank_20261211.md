# An order-optimal bank of flipped observers for any marked tournament

[Shannon's flipped-observer readout](https://github.com/eliottcassidy2000/math/commit/dc184504e9e51802abf4027fa72856b0784809c4) reads odd moments of a new attachment. Its **first** moment suffices for a universal small bank: for any fixed tournament parent on n vertices, Θ(n/log n) nonadaptive ±1 observers always recover the entire unknown marked attachment from those first moments, with no extra bit for even n and one specified attachment bit for odd n. The lower bound pertains only to using the first scalar moment per observer, not to full spectra.

## The exact binary obstruction

Let A be the parent's integral skew adjacency matrix (off-diagonal entries ±1). Let v∈{±1}^n be the unknown attachment, and w∈{±1}^n an observer. Compare the characteristic polynomials using both orientations of the arc between the unknown vertex and the observer in the block matrix

    [ A       v     w ]
    [ −v^T    0     ε ]
    [ −w^T   −ε     0 ].

Their difference has coefficient 4w^TAv at degree n−2, up to the overall sign from ordering the two polynomials. This follows by taking the two-by-two Schur complement with (xI−A)^(-1); the even terms cancel and the first coefficient of its odd part is A/x². Thus one such experiment gives w^TAv exactly.

Modulo 2 one has A=I+J, where J is the all-ones matrix. For even n this is invertible. For odd n its kernel has dimension one, spanned by the all-ones vector. Skew symmetry implies the characteristic-zero matrix has rank at most n−1 when n is odd, so its rank is exactly n−1. Every coordinate of a primitive integral vector on its kernel line is odd, as that vector is nonzero modulo 2. Consequently no vector in the kernel can have even one coordinate zero. This proves injectivity of v↦Av on each slice where one prescribed attachment bit is known. Without the bit, a collision exists **iff** the primitive kernel vector has all entries ±1; the only collision pair in that case consists of its two global signs. For this exceptional pair all flipped observer spectra, not just first moments, coincide: Av=0 kills every odd cross moment, and the diagonal quadratic terms are invariant under v↦−v. A regular odd parent supplies an example with kernel spanned by the literal all-ones vector.

## Compress n first moments to O(n/log n)

It remains to make sure the bank recovers Av from binary attachments, not from arbitrary integer vectors of bounded height. For a candidate difference d=(v−v')/2, set z=Ad. Ignore z=0 by the preceding parity argument. All coordinates are integers of absolute value ≤n. There are at most 3^n distinct z, but only exp(O(√n log n)) with support less than √n, by choosing their support and then a value in [−n,n] at each of its positions.

Choose m independent uniformly random sign observers. If z has support s≥1, then the chance one observer gives zero is at most 2^(−s) binom(s,⌊s/2⌋): absorb the signs of its nonzero coordinates, and equal weighted sums of strictly positive coefficients are an antichain of subsets. The bound is at most 1/2 for every s≥1, and O(s^(−1/2)). A union bound over sparse images therefore costs exp(O(√n log n))·2^(−m). Over the dense images it costs 3^n·(O(n^(−1/4)))^m. Both go to zero, uniformly in A, for m=ceil(8n/log n) at large n. The bank is chosen ahead of the unknown attachment. For the finitely many remaining n, n linearly independent sign vectors suffice: two such vectors differing at any one position span that coordinate vector.

Finally each scalar w^TAv takes at most 2n(n−1)+1 integer values. Injectively distinguishing 2^n attachments, or 2^(n−1) with one anchor bit, requires Ω(n/log n) such moments. This matches the construction in order. The proof is a compression theorem for a specified labeled parent, not reconstruction of the parent itself or a statement about the evolution of Rule 30.
