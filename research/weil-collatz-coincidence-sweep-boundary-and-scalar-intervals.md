# Boundary correction and two scalar intervals for the Collatz coincidence sweep

The [Euler replay](https://github.com/eliottcassidy2000/math/blob/04d8173f05c7d67fc4766bb938dd8515f8df4478/research/euler-collatz-two-coincidence-seams-exact-sweep.md) and the [two-seam sweep through level 17](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) have a ten-label discrepancy at levels through 15. It is a boundary convention: for the determinant-zero seam the comparison is strict in X=4x+1, not in x. Thus 4x+1>4RD is equivalent to **x≥RD**, where R=3^ℓ and D=2^71. Euler's x>RD test drops exactly one valid predecessor candidate in each of levels 6 through 15. All ten additional labels descend; the common maximum 474 is unchanged. This does not invalidate the larger sweep, which already included them.

## Exact one-row form

Write W=2^52 and b_j for the unscaled fixed-point integer cut within a level. Let
```
A_j=b_(q_j−h_j)−6WD,    B_j=8WD−b_(h_j).
```
For the coarse row these are A₀=262997934298194, B₀=350724658831383; for the medium row they are A₁=35237446333021, B₁=46987572391422. They are obtained by the exact binomial-basis cut evaluation in the earlier replay. Both differences are smaller in the medium row. As a result the common two-row inequalities, for every ℓ≥1, reduce to a single interval on each seam:
```
zero determinant: x=RD+j,    0 ≤ j ≤ floor((R A₁−3W)/(6W));
one determinant:  x=2RD−j,   1 ≤ j ≤ floor((R B₁+W−1)/(4W)).
```
The same proof as the paired-cut derivation gives these with x integral. In the first case a source must be strictly above the boundary **in X**. The destination cut is R times b_(q−h) multiplied by 3^(e−1), while the new X is 3^e(X+1)/2, so parity cancels. In the second case the destination cut is exactly the next common level boundary; the strict source lower bound becomes 4Wj<RB₁+W. The minus one in the numerator enforces it for integer j. For ℓ=0 the earlier replay explicitly handles any negative destination index and yields no labels.

In particular j=0 in the first seam meets the two-row interval inequalities from ℓ=6 onward. For 6≤ℓ≤44 it can be dismissed without a long orbit calculation: x=2^71·3^ℓ reaches 3^ℓ in 71 successive halvings, and 3^44<2^71. At level 6 it falls through the floor after 10 halvings. This family alone says nothing about the other labels at levels 18 and higher.

The distinction mirrors the [marked modular-table first crossings](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md), where integer state and page index are different data; the [exact prime-gap residue reset](https://github.com/eliottcassidy2000/math/blob/07d32f401e15f6be73220b7938fccd4e3ac4b6b8/research/weil-gilbreath-2-6-10-bounded-mismatch-transition-116.md), where the residue survives a marked transition; and the [sharp jet support cutoff](https://github.com/eliottcassidy2000/math/blob/b3b82e94ade348045c7115735b154c1e46798ef8/research/weil-bsd-dec19-mixed-phase-and-sharp-jet-recognition.md), where an equality case changes which witnesses are retained. The present correction still concerns only the two identified seams and does not exclude the shortest candidate cycle.
