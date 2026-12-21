# Unequal spacing: full-grid rigidity and new five-site prime defects

This extends the [equally spaced boundary](https://github.com/eliottcassidy2000/math/blob/ade61507f05ac29bee0e0ef7330884bc49c3a3f8/research/gilbreath-shore-rigidity-exact-boundary-divisor-staircases.md). Normalize the old residual levels by translation and their common lattice unit, taking the sign so the alternative slope is higher. A binary third row means consecutive differences of the absolute second curvatures are at most one.

## Full grid: one extra, zero-only family

For k>l≥2 levels at the two slopes and kl consecutive indices, all grid pairs occur exactly once. Dividing by the nonzero slope difference and orienting signs gives two nonnegative integer sets A,B with unique sum A⊕B=[0,kl−1]. By the [de Bruijn additive-system theorem, with Nathanson's proof](https://arxiv.org/abs/1301.6208), applied after adjoining kl times the nonnegative integers, the two sets are formed by disjoint collections of mixed-radix places below kl. To see that kl is a place boundary, the smallest positive element of the third summand is kl and at any smaller place that summand is absent. A or B cannot own a larger place, since their elements are below kl.

The normalized old word is the contribution of A's digit places divided by the first A place weight d. Group consecutive places of the same color. If B owns only the initial places, this is the monotone staircase floor(i/l). Otherwise, in the word with the d-fold repetitions removed, let the first A block have radix b and the next B block radix e. Ordinary increments are 1, first resets have increment −(b−1), and the first carry to a higher A block has increment be−(b−1).

* For d≥3, each increment creates two equal absolute curvatures touching zeros, so its magnitude must be ≤1. That excludes a higher A carry, or a terminal B reset of magnitude k−1.
* For d=2, neighboring increment magnitudes become adjacent curvatures. A higher A carry has magnitude ≥3 beside an ordinary 1. If there is no higher A block, l≥4 because B has both leading and later places, so k−1≥4 and a reset also fails.
* For d=1, b≥3 gives curvature b next to zero at the first reset. Thus b=2. A higher A block must exist since k>l≥2. At its first carry the curvature has magnitude 2e−2 next to the ordinary curvature 2, forcing e=2. With a higher A block of radix h, any later B reset produces curvature 4h−2 next to 2, impossible. Exactly the A(2),B(2),A(h) pattern remains.

The extra case is therefore l=2 and k even, with normalized word 0,1,0,1,4,5,4,5,…; its absolute curvature is constantly 2 and its third row is zero. The actual eight-prime witness starts at 89,606,761: its offsets are 0,12,28,40,48,60,76,88. For each odd candidate from start to end, trial divide by odd divisors through its square root; precisely those eight offsets survive. The half-offsets have four levels at slope 7 and two at slope 6.

## One missing cell: the five-site nonzero boundary changes

At k=3,l=2 and n=5, orient the alternative slope upward, divide by the slope difference, and translate the two alternative offsets so the index sets are A and A+d with d>0. The complete column contains three old levels, so the differences between old levels and d are integers. The six grid cells give the multiset [0,4] plus **one extra index** j (an outside index or a repeated covered index). At least two old levels occur in both columns, so d≤4. Recover A uniquely for each d,j by scanning in order with
```
1_A(i) = 1_[0,4](i) + 1[i=j] − 1_A(i−d).
```
Keep indicators in {0,1}, a set of size three, and choose one of the two available columns at a duplicated index. Indices in either translate lie in [−d,4+d] because each old level occurs at some actual index. Thus it is a finite exact scan of four d values; each normalized selected level is divided by the gcd of A's differences.

The resulting binary words, up to sign and translation, are
```
normalized word     third row
0,1,1,2,2           00
0,0,1,1,2           00
0,3,4,3,4           00
0,1,0,1,4           00
0,1,1,3,3           10
0,0,1,3,3           01
0,0,2,3,3           10
0,0,2,2,3           01
```
The last four are new unequal-spacing nonzero types. The consecutive primes **19,23,29,31,37** have half-offsets (0,2,5,6,9), represented as 3i−b_i with b=(0,1,1,3,3), or at slope 2 with residuals (0,0,1,0,1). Their second row is (1,2,2) and their literal third row is (1,0). Every odd omitted integer is 21,25,27,33 or35, divisible by 3,5,3,3 or5 respectively. All four nonzero types have witnessed signed unit-scale orientations: the lower listed starts 19,17,29,23 for the four rows respectively yield normalized traces as above. This verifies that the nonzero rigidity threshold at **full** overlap is robust, but its extension one site below the boundary depends on equal spacing.

These are finite carrier and prime-adjacency statements, not a Gilbreath proof.
