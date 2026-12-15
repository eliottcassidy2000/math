# Keep the common Gilbreath middle with one exact convolution

**PROVED for the local relaxation.** The [shared-middle screen](https://github.com/eliottcassidy2000/math/blob/2eb90ac74c7a161cd93e5e16fa8fa350326448ad/research/gilbreath_shared_middle_two_fold_centered_screen.md) improves a bound by requiring the two child heights to have one common middle witness. Its exact update, including all existing child and output masks, can be computed in quasi-quadratic bit time in the height cap rather than enumerating all height triples. The packing is a counting algorithm, not a quotient that discards the middle coordinate.

Let the three prior candidate sets be A,B,C, both child masks be P,Q, and all heights be integers from 0 to H. For each y in B form the sets
```
L_y = {|a−y| : a in A} ∩ P,
R_y = {|c−y| : c in C} ∩ Q.
```
Deduplicate each child set. The desired difference magnitudes are exactly the absolute differences of l and r with a common y, intersected with the supplied apex mask.

## Pack the shared variable, then read only its matching band

Set S=2H+1. Form two ordinary zero-one coefficient polynomials in z, marking the following addresses:
```
F marks S y + l            for y in B, l in L_y,
G marks S(H−y) + H−r       for y in B, r in R_y.
```
In their product an exponent is S H + S(y−y') + H+l−r. The central band [S H,S H+2H] can be reached **only** if y=y': the width of the last term is exactly S−1. Thus the coefficient at S H+H+δ is the **number of distinct compatible triples (y,l,r)** with signed difference δ. This keeps y alive through multiplication even though every output we want lies in one band. Positive support at δ or −δ gives the absolute difference; count the δ=0 coefficient only once. Apply any apex mask at the end. These are counts of local triples, not counts of original prime tapes or ways of choosing the outer candidates a,c.

Construct both polynomials by scanning the two height-pair sets, in O((H+1)²) simple operations. At any product coefficient there are at most (H+1)² contributing pairs: the offset y−y' and l−r are uniquely determined by division by S, and each y,l allows at most one contribution. Encode the coefficients as blocks in a power-of-two base strictly greater than (H+1)². One multiplication of O((H+1)² log(H+2)) bits then produces the exact coefficients without carries into adjacent blocks. Bit extraction is direct. With [quasi-linear integer multiplication](https://annals.math.princeton.edu/2021/193-2/p04), the update costs O((H+1)² log²(H+2)) bit operations. This is numerical in H, not polynomial in log H, and a practical bitset may be cheaper for modest H. The bound covers arbitrary holes in the input sets and child masks.

To recover a compatible triple for a marked δ, restrict B by halves and keep whichever half still gives a positive coefficient, then match l with r=l−δ for the final y. This uses logarithmically many restricted products, not a search over all triples. It restores one local witness, without asserting global compatibility across overlapping three-cell footprints.

## A cheaper top bound when no child masks are imposed

If P,Q impose no restrictions and only an upper bound is needed, the **exact maximum** of the shared-middle two-fold expression already occurs at an endpoint of B. Indeed
```
||a−y|−|c−y|| = min(|a−c|, |a+c−2y|).
```
For fixed a,c the second argument reaches its largest value at the smallest or largest allowed y; the first is constant. At either endpoint y, compute the nearest and farthest distances to A and C, and take the larger of the two cross differences. Sorted sets need only nearest-neighbor searches and their endpoints. This shortcut is not a complete support calculation: for a=0,c=4 and B={0,2,4}, both endpoint reads give 4, while the interior gives 0. Arbitrary child masks can invalidate the top shortcut as well, which is why the packed update keeps them.

Independent BigInt replay compared the central band with direct signed-difference counts on 2,500 masked set instances of caps 0 through 24. The algorithm gives exactly the same local relaxation as the shared-middle screen, not a stronger wall proof. The archive analogy with [two-stride joint directions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bffb8152729d56267c11d27f1543f5ab6d06189c/sources/fermat-project11-many-stride-direction-matroid-and-count.md) is specific: preserve the label used for compatibility until after the two contributions have been joined, instead of comparing independent margins.
