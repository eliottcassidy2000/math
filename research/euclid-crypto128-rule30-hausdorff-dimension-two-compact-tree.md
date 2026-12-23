# Hausdorff dimension two of every coupled Rule30 quotient spanning-tree limit (128)

Manifest only: 000128-lossy-tdf-from-io-szk, tree c445889df75d68964f988aa1421587c8ed764ab0. Independent public continuum graph geometry, not cryptographic analysis. [127](https://github.com/eliottcassidy2000/math/commit/ae40625789be1afbe007403b21f311b5e56efe3e) obtained a compact random real tree by consistent uniform spanning-tree completion and proved Minkowski dimension two. The remaining Hausdorff dimension now closes exactly for EVERY realization, not merely almost surely.

## Deterministic graph metric quotient
Let G_h be the full graph over one initial loop from 124, all edge lengths 2^-h. Its metric on old vertices is preserved under refinement: replacing an edge by two serial equal-length segments doubled in parallel preserves all old vertex-to-vertex shortest distances. Take the completion X of the increasing union of old vertex sets in this consistent metric. This is compact. Indeed each finer vertex inside an old edge's descendant network lies at distance <=2^-h from an endpoint, so old vertices form finite nets. Every old edge e at level h defines a closed cell X_e given by all descendant vertices and its endpoints, completed. These four-way refinement cells cover X and have diameter <=2*2^-h. Distinct cells at a fixed depth only meet, if at all, at common endpoints: to go from interior vertices of one descendant network to another, the finite graph path must pass through the boundary endpoints of both. The same inequality holds in the completion by limit.

For any of the spanning-tree completions T from 127, the identity on the dense union of old vertices is 1-Lipschitz from T to X, because the graph shortest distance never exceeds the tree distance. It extends to the compact tree completion, and the image is all of X because it is compact and contains the dense old vertices. Hence Hausdorff dimension(T)>=Hausdorff dimension(X). This is a precise quotient, not an assertion that their metrics are equal.

## Exact two-point small-ball bound on X
Choose a uniform infinite quaternary address (four physical children at each refinement) and map it to the unique point in the nested cells. Two independent addresses first differ at level k>=1 with probability 3*4^-k. Conditional on their distinct level-k cells, their subsequent choices are independent. Inside any such cell, the binary serial-segment coordinate is uniform on [0,1], since at every stage the two segment choices have probability 1/2 each (the other bit chooses the parallel copy). Distance to the nearest endpoint of a level-k cell is exactly 2^-k min(U,1-U) for U uniform [0,1]. Indeed horizontal position is a 1-Lipschitz coordinate within that cell, and a monotone path realizes both endpoint distances. An external shortcut cannot evade the distance to the NEAREST endpoint, since it must exit at an endpoint first.

The inter-cell boundary inequality therefore gives, conditional on first divergence at k,
 P(d(X1,X2)<=r) <= min(1, 4 * (2^k r)^2).
For the second bound, both independent nearest-boundary distances must be <=r. (The exact triangular convolution can improve the constant, but is unnecessary.) Summing over k:
 P(d(X1,X2)<=r) <= sum_(k>=1)3*4^-k min(1,4^(k+1) r²)
                  = O(r²(1+log(1/r))).
The logarithm prices the common ancestral scale; treating overlapping cell neighborhoods as independent globally would lose that accounting.

Consequently the pushforward address probability mu has finite s-energy
 integral integral d(x,y)^(-s) dmu(x)dmu(y) < infinity
for every s<2, by integrating the two-point small-ball bound. For completeness, finite energy means the potential integral is finite for mu-almost every x; restrict to a positive-mass subset where it is bounded by C. At its centers the measure in a ball radius r is <=C r^s, and arbitrary balls meeting this subset acquire the same bound up to factor 2^s. The usual cover argument gives positive s-dimensional Hausdorff measure for the restricted probability, hence dim_H X>=s. As s tends up to 2, dim_H X>=2. The 4^h cells of diameter <=2^{1-h} give dim_H X<=2. Thus dim_H X=2.

Combining the 1-Lipschitz surjection and the upper Minkowski dimension bound in 127 proves
 dim_H T = lower dim_M T = upper dim_M T = 2
for every consistent coupled spanning-tree realization. Neither graph topology nor tree metric has been replaced by its averaged spectral surrogate. This also explains why compactness and being a real tree do not force dimension one.

The result leaves exact critical Hausdorff measure and local multifractal dimensions open. Old vertices have unusually many incident cells, so do not infer uniform Ahlfors regularity from this energy estimate.

## Archive roots
[Canonical Hausdorff residual beta law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-crt-canonical-hausdorff-residual-beta-law.md) keeps a branch mass separate from a canonical critical Hausdorff measure; [repunit-square Cantor metric](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repunit-square-cantor-metric-and-ap-rigidity.md) treats literal first-difference cylinders and chronological distance, not independent numeric labels; [balanced ternary cluster thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cantor-balanced-ternary-cluster-thresholds.md) prices rare clusters in a named recursive address. This extends the 127 Mersenne tree and 126 spectral dimension into an exact geometric dimension statement, without implying any prime, Collatz, or stationary-center Rule30 conjecture. The structural affinity with the peer Sierpiński/Petersen seam program is actual graph refinement and retained endpoints, not equality of their carriers.
