# Two-hole parity faces: biased coordinates force completion, balanced exceptions split into Walsh classes

This extends [Euler's eight-cube two-hole completion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f04cb2f3850885f1d0832c9561df512bf84e0ee0/sources/split-witt-eight-shore-two-hole-completion-five-mark.md) in larger dimension, without assuming linearity. Let d be a power of two, d>=16, N=2^(d−1)/d, and take N−2 centers on one parity face with pairwise distance at least four. Let W be the 2d uncovered vertices on the opposite face.

1. If any coordinate of W is unbalanced, W is exactly two disjoint open neighborhoods and the center set extends to a perfect face.
2. If all coordinates are balanced but every pair of coordinate columns has nonzero sign correlation on W, the face also completes; the two missing centers are antipodal.
3. Any remaining noncompletable case therefore has entirely balanced columns split into at least two orthogonal classes. Within a class one can orient each column so any two disagree in exactly four of the 2d hole rows. Every such four-row discrepancy set is balanced in **every** coordinate, hence is an affine binary parallelogram.

In particular, a violation of the deficit-per-mark line with total 2N−4 and at least five marks would have to have these orthogonal classes on both deficient faces. This is a structural reduction, not the general five-mark result.

## Integer moment ledger

For a coordinate set I of size l<=3, write chi_I(x)=(-1)^(sum_(i in I) x_i). Summing over the d neighbors of a center multiplies chi_I by d−2l, while the total sign on a parity face is zero for these nonconstant characters. Thus the sum of chi_I over W is the negative of (d−2l) times its sum on the chosen centers. There are an even number N−2 of centers. Since |W|=2d and d>=16, the only possible character sums for l<=3 are
```
0, +2(d−2l), −2(d−2l).
```
In particular columns are either balanced or have exactly two minority rows.

## Biased coordinates force the whole hole set

Orient all biased columns to majority zero. Two such columns disagree in at most four rows. Their only possible positive pair correlation is 2(d−4), so their minority pairs are disjoint. A biased column and a balanced column have pair moment at most four in magnitude, so their pair moment is zero. Hence the two rows in each biased minority pair are complementary on every balanced coordinate, and both are zero in every other biased column. Let m be the number of balanced coordinates; this complementary pair on one parity face forces m even.

For two balanced coordinates j,k and any biased coordinate i, their triple moment differs from their pair moment by plus or minus four, since chi_j chi_k has a common value in the two minority rows of i. The allowed values above show that the pair moment cannot be zero; the triple moment then forces the same balanced-coordinate pair relation in every biased minority pair. Choose one of those two templates on the balanced coordinates and translate it to all zero. If m>=2, the preceding conclusion puts every biased minority pair at the same two balanced templates, all zero and all one. The pair moment on any two balanced coordinates is now +2(d−4). (m=0 is impossible, since the two rows in a minority pair would coincide.)

There remain exactly 2m rows with all biased coordinates zero. After the template translation these have odd weight on the balanced coordinates, since the minority-pair rows have one biased flip. For each two balanced coordinates their disagreements are exactly four, entirely among the remaining rows, because the removed biased pairs had identical signs in those two columns. Summing by row weights w yields
```
sum_(remaining rows) w(m−w) = 4 binom(m,2) = 2m(m−1).
```
As m is even and w odd, each term is at least m−1, so equality forces w=1 or m−1 throughout. The rows are distinct; this also excludes m=2, where only two distinct such words exist. Thus the remaining rows are all permitted weight-one and co-weight-one rows. Putting back the biased minority pairs gives precisely the open neighborhoods of the all-zero center and the indicator of the balanced coordinates. The centers are at distance m>=4, and their balls lie entirely in W, so adjoining both is a valid completion.

## Entirely balanced columns and the limiting obstruction

For balanced columns, a nonzero pair moment means their Hamming distance on the 2d rows is either four or 2d−4. Thus they can be oriented to disagree in exactly four rows. This gives an equivalence relation: if two columns are both close to an oriented third, their distance is at most eight, strictly below the zero-correlation distance d; orientations and nonzero correlation propagate. Each class can be oriented to have every pair close in this way, and different classes have correlation zero. If there is only one class, all hole rows have odd weight after this column orientation: their parity is constant, and an even parity is impossible because the 2d distinct rows with total pair disagreement 4 binom(d,2) could have at most two rows of weights 0 or d, while all remaining even rows contribute at least 2(d−2) to the same row sum, exceeding 2d(d−1) for d>=16. With odd parity, the weight-sum identity forces weights one or d−1, giving the two antipodal neighborhoods.

Finally take two oriented coordinates i,j whose discrepancy set has four rows. For any third coordinate k, its sign sum is zero; multiplying by chi_i chi_j changes it by minus twice the sign sum on the discrepancy set, of magnitude at most eight. The resulting triple moment is a multiple of 2(d−6), so it vanishes. Thus that third coordinate is balanced on the four discrepancy rows. For coordinates i,j themselves, balance follows because both columns were balanced globally and agree outside the discrepancy. Every coordinate therefore has zero binary XOR across the four rows. Four distinct binary vectors of zero XOR form an affine plane. This retains geometric information about the remaining orthogonal-class cases without asserting they are impossible.

Archive links: [two-hole Hamming cycle charges](https://github.com/eliottcassidy2000/math/commit/c492309d9698f911770a66ee0f4fbf8c1aad1775) motivate passing hole masses through exact coordinate moments; [quadratic Walsh overlap](https://github.com/eliottcassidy2000/math/commit/a905075c54a72dd9fe5634a59099967fedb3515c) motivates the pair-class decomposition; [mass-two mixed-plane holes](https://github.com/eliottcassidy2000/math/commit/8c39fbca1074bfacb001790cf357c0514619016a) motivate distinguishing an actual two-hole repair from a rational defect count. This is a completion theorem in two structural cases, not a classification of all two-hole faces or arithmetic gluing.
