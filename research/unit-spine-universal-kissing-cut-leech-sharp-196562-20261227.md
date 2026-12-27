# The exact 24-dimensional no-close unit-spine strength threshold is 196562

**Theorem.** For any dimension d, every no-close Euclidean unit spine on at least K_d+2 sites has a strong unit-positive threshold tournament, where K_d is the kissing number. The bound is sharp at K_d+2 if and only if some maximum kissing configuration has a unit-contact Hamilton path. In dimension 24 that additional requirement follows from the Leech shell's known association-scheme spectrum and the Chvátal–Erdős Hamilton cycle theorem. Thus the exact threshold is **196562** (and the sharp nonstrong example has 196561 sites). This closes the path requirement without enumerating a 196560-vertex Hamilton path.

## 1. A universal orthogonal cut lemma

A no-close unit spine is a sequence x_1,...,x_N of distinct points, consecutive distances 1, all pairwise distances ≥1. Direct unit pairs forward in the sequence and longer pairs backward. The directed forward Hamilton path means SCCs are intervals. Non-strongness is therefore equivalent to a cut into a nonempty prefix A and nonempty suffix B all of whose cross distances equal 1. This is the [archived planar criterion](https://github.com/eliottcassidy2000/each-problem/commit/d1b4f48cdf10dd23314a55976b3cecc2bcdb8fc0).

For a cut with both parts containing at least two sites define U=span(A−A), V=span(B−B). Subtract four equal squared cross distances to give (a−a')·(b−b')=0, so U⊥V. Let c_A be the orthogonal projection of any b∈B onto aff(A); it is independent of b since V⊥U. Define c_B symmetrically. Each shore lies on a sphere in its own affine span, about c_A or c_B with respective radii r,s>0. The difference c_A−c_B is perpendicular to U,V. By Pythagoras,
```
r²+s²+||c_A−c_B||²=1.
```
In particular r,s≤1. Translate both spheres to the same origin and divide by their own radii. Distances within each shore can only increase, and cross distances are now √2 by orthogonality. The union is literally a K_d-admissible set of unit vectors. Hence **every nonsingleton clean cut has N≤K_d**, in all dimensions, no separate cross-shore packing bound needed.

A singleton cut has N−1≤K_d by the definition of kissing number. At N=K_d+1 only a singleton cut is possible; removing that singleton gives a maximum kissing configuration whose remaining order is a unit-contact path. Conversely prepending the origin to such a Hamilton path gives a no-close unit spine with its origin a source. This proves the general assertion and explains why knowing a kissing number alone is not enough for the sharpness claim.

The orthogonal packing step can be sharpened in small dimensions if desired: at d=3, two nonsingleton shores have dimensions (1,1) or (1,2), up to exchange. The 1D shore consists of two sites and has radius at least 1/2, so the other radii are ≤√3/2 and its circle contains at most five sites. Thus every nonsingleton cut has at most seven sites. This is sharp for actual spines: use ±e1/2 for the first shore, and five consecutive angular sites on the perpendicular circle of radius √3/2 with step θ=arccos(1/3). The chord of θ is 1; since 5θ<2π, all circular gaps are at least θ. The two-shore concatenation is a unit path with complete unit cross cut.

## 2. Leech shell graph is Hamiltonian by its exact spectrum

Take G on the 196560 normalized minimal Leech vectors, with edges at inner product 1/2, i.e. unit distance. The first nonidentity relation of the tight spherical 11-design has eigenvalues
```
4600, 2300, 1000, 350, 76, −10, −20.
```
This is the second column of the exact P-matrix in §6, p.25 of [Coutinho–Godsil–Guo–Vanhove, Perfect state transfer on distance-regular graphs and association schemes](https://arxiv.org/pdf/1401.1745#page=25). The row for the trivial idempotent has degree k=4600, and every other idempotent has eigenvalue strictly below k; its degree eigenspace therefore has dimension one, so G is connected. Its second largest eigenvalue is 2300 and least eigenvalue is −20. The underlying shell and its distance relation are explicit in that source; no hypothesis of vertex-transitivity or proximity between distinct shell sizes is needed.

Hoffman's bound follows by applying the least-eigenvalue inequality to the centered characteristic vector of an independent set. It gives
```
α(G) ≤ floor(196560·20/(4600+20)) = 850.
```

For completeness, a spectral cut estimate supplies enough vertex connectivity without needing a general vertex-transitive-connectivity theorem. Let S be any vertex separator of size s and A a smallest component of G−S with size a≤N/2. Each vertex in A has k neighbors and can use at most a−1 of A and s of S, so a≥k+1−s. Center the indicator 1_A and apply the upper eigenvalue 2300 to its component perpendicular to the all-ones vector. The number of edges from A to S thus obeys
```
e(A,S) = 4600 a − 1_A^T Adj(G) 1_A
        ≥ (4600−2300) a (1−a/N)
        ≥ 1150 a.
```
But e(A,S)≤4600 s. Therefore a≤4s, whence 4601≤5s and **κ(G)≥921**. This strictly exceeds α(G). The original [Chvátal–Erdős 1972 theorem, Theorem 1](https://www.renyi.hu/~p_erdos/1972-02.pdf) guarantees a Hamilton cycle. In fact Theorem 3 gives Hamilton-connectedness, since the inequality is strict.

The known [Odlyzko–Sloane kissing theorem in dimension 24](https://neilsloane.com/doc/Me66.pdf) gives K_24=196560 via a spherical-code linear programming bound attained by the Leech minimal shell. Cut the guaranteed Hamilton cycle into a unit path, and prepend the origin. It is a no-close unit spine on 196561 sites with a singleton separating cut. The universal bound then gives the claimed sharp threshold. All computations here involve integer graph parameters; the existence of the Hamilton cycle is proved, not claimed to have been explicitly materialized.

## 3. Structural dictionary and verification boundary

The [peer D4 and E8 root path certificates](https://github.com/eliottcassidy2000/each-problem/blob/9167056502943798b27bfbb6bb689e3dbc36f8df/tournaments/four-dimensional-unit-spine-sharp-threshold.md) establish the corresponding thresholds 26 and 242. The present lemma is dimension-uniform and makes the Leech step via eigenvalues, rather than relying on search or a general assertion that every vertex-transitive graph is Hamiltonian. An independent direct root enumeration in dimensions 4 and 8 also produced complete Hamilton paths by the least-unused-neighbors greedy rule and checked 29,218 pairs/steps exactly in scaled integer coordinates.

The archived [AG4 cuboctahedral contact graph](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/07-reflections/the-alternating-group-graph-is-the-parity-key-AG4-is-the-cuboctahedron-unit-distance-s683b.md) uses the spectral independence/chromatic bound on a literal kissing graph. Here the same class of spectral data controls both independence and vertex separation, and the Hamilton theorem converts these into the extra marked ordering required by the tournament construction. This is a genuine transfer from a kissing graph to a tournament strength threshold. It is not a lower bound for Hadwiger–Nelson, and it does not prove kissing numbers in the unresolved dimensions.

Next test for other dimensions: a maximal kissing code, or a good constructive lower-bound kissing code, must retain a unit-contact Hamilton path as a separate receipt. The orthogonal-cut inequality handles every dimension regardless of that existence issue.
