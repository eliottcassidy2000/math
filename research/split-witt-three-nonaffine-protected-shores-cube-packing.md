# Three common protected shores: exact syndrome packing beyond the affine orbit

The [affine-orbit construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d4b04895f5e0849137b3e92f6a93b759eb111e36/sources/split-witt-multiple-shores-affine-syndrome-orbit.md) coarsens an entire affine coset to one protected shore. This note solves the smallest non-affine common-neighbor problem in the same architecture: exactly three distinct protected syndrome cosets, each full. The exact local subproblem is packing an open or closed radius-one neighborhood in a 3-cube with forbidden points, not a single translation matching.

Let C be a binary [q,k,>=2t+1] code, S its syndrome group, and E the error syndromes of weight <=t. Select three distinct nonzero syndromes A; protected singleton candidates fill the three cosets indexed by A. Require the three translates a+E to be disjoint. Each of m named neighbors forms safe pairs with *every* protected singleton, and h neighbors are also safe as individual candidates. At the syndrome level, neighbor y with chosen syndrome s occupies the translate s+A, and if it is additionally marked alone it occupies the point s as well. Thus every unmarked neighbor consumes an open footprint A and every marked neighbor a closed footprint B=A union {0}. Distinct footprints must be disjoint in F=S minus (A+E), because all pair cosets are full. Conversely disjoint packing suffices: give each neighbor any vector of the chosen syndrome and use its common XOR queries with all protected labels. A marked neighbor consumes only its one actual word at s; conservatively treating its syndrome as used is necessary against other full pair cosets and against repeated neighbor placements.

## Dependent case: a four-point coset, no extra cost for the mark

If rank(A)=2, then A=H minus {0} for the two-dimensional subspace H. The condition on protected error balls forces E to meet each H-coset at most once, because A+A contains every nonzero element of H. Hence an H-coset either has all four points free, or has three protected syndromes and just one free point. Both open and closed footprints fit only in the all-free H-cosets, each allowing exactly one neighbor. So the condition is simply m<=number of all-free H-cosets, with any 0<=h<=m. This is a different reduction from coarsening the protected set to a full affine orbit: the unused singleton in a blocked H-coset is real but cannot host a pair footprint.

## Independent case: a local cube table, then a small convolution

Write A={e_1,e_2,e_3} as a basis of L=span(A) of dimension three. The footprints never leave an L-coset. In each coset label the points by cube coordinates and choose either parity convention. Set G=F intersect that cube, and let G_0,G_1 denote its two parity faces of size at most four. The maximum number u_j of further unmarked neighbors in this cube with exactly j marked ones is as follows:
```
j=0:  u_0 = 1_(|G_0|>=3) + 1_(|G_1|>=3).
j=1:  feasible iff some s+B lies in G.
      u_1 = 1 iff some such s lies in a full four-point parity face;
      otherwise u_1 = 0.
j=2:  feasible iff the whole cube is free; then u_2=0.
j>=3: impossible.
```
Every smaller nonnegative unmarked count under a feasible j is also attainable. For j=0, translating the three unit neighbors yields any three of the four points of one parity face, and no second triangle fits in that face. For j=1, the closed footprint takes one point, s, in its own face and three points in the opposite. An additional open footprint must use the three remaining points in the singleton's face, possible exactly if that face was full before the mark. For j=2, disjoint closed balls in the 3-cube occupy all eight points; their centers must be antipodes, and antipodes indeed partition the cube. This proves the table, with no assumption that a face's individual points can be selected independently.

To decide m,h, distribute the h marks among the cubes with their feasible j options, and add the u_j values. Feasibility is exactly that the largest sum is at least m−h, computable by integer convolution/DP in the marked count. For larger linearly independent A the same decomposition yields named open/closed radius-one ball packing in ordinary cubes of dimension |A|; the small cube table here is exact only in dimension three.

## Exact eight-query example beyond the affine orbit

Use q=8 with syndrome columns 1,8,10,16,20,32,33,24 in six bits; these span the syndrome space, and distinct nonzero columns give distance at least three. Thus the code has dimension k=2; t=1 and E is zero together with those eight columns. Take A={1,2,4}. The E values project injectively modulo the even face of L=span(1,2,4), so the three protected shifts are disjoint. There are 37 free syndromes. The seven marked neighbor syndromes
```
31, 40, 47, 48, 55, 56, 63
```
give disjoint closed footprints. The latter six use antipodes in three full cubes and the first uses the partially free cube through 24. These are optimal in number of marked neighbors for that free set by the cube table: the partially free cube of size five fits one, three full cubes fit six, and the other four have only two free points each.

The actual word replay obtains 12 protected singletons (three cosets of four), 84 safe shared pairs and seven safe shared singletons. The protected error balls occupy 108 words, and the shared safe words occupy 91 different other words. Fill the remaining 57 words with disjoint safe isolated candidates. This gives exactly 256 padded histories in eight legal checks; seven would require 12·8+148=244 histories and cannot suffice. The bit-level replay enumerated every word of length eight, computed its syndrome, and checked all protected one-bit corruptions and all selected safe pair/singleton results; 57 were left over, as claimed.

Archive links: [Hamming-ball tetrahedral overlaps](https://github.com/eliottcassidy2000/math/commit/2da705d0747b94b1f3c668fbde0fb5c535ed143c) motivate using the actual closed neighborhood rather than just its size; [two-to-three shore edits](https://github.com/eliottcassidy2000/math/commit/a825a08f1806f5bf5782ac4b9091e117003122b3) motivate separating the dependent and independent three-shore regimes; [Erdős #600 three omitted footprint pairs](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) motivates keeping named face occupancy in the packing criterion. This resolves three common full shores, not arbitrary partial overlap or all determinant feedback states.
