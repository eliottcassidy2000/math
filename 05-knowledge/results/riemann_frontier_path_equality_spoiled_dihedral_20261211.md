# Equality in the all-prime Eulerian frontier bound

For an odd prime p, the [column-bounded frontier theorem](https://github.com/eliottcassidy2000/math/commit/d0411c5f85af12830db97ee1ca86610cc8ae649d) gives the sharp rate 1−(2−2cos(pi/p))/p^R. In that entire class (including aggregate column balance without assuming each slice balanced separately), equality forces **one** faulty slice; that slice is a dihedral affine map with one value spoiled, and every other slice is dihedral. In particular no genuinely different rank-(p−1) map attains equality.

## The path forces one defective slice

In the Eulerian augmentation, equality requires adjacent ordered Perron values only and all cut weights exactly one. The grounded path eigenvector is strictly increasing along the path, so the cut at the ground has outgoing and incoming integer count exactly one each. The total row deficit of the original folded matrix is therefore one. In each slice its total deficit is the number of unordered input pairs with equal images, since each unordered pair is enumerated exactly once by its positive input difference. A single missing count implies exactly one repeated image pair in exactly one slice. All other slices are permutations.

By the one-collision counting argument, all these slices are individually column-balanced. In applying the energy proof to each separately, each term is nonnegative and the offending slice alone already costs at least the grounded-path energy bound. Thus every permutive companion contributes zero energy on the strictly increasing Perron vector. It cannot move between two distinct folded increment classes. In particular it preserves the ±1 input graph, a p-cycle, whose automorphisms are x↦±x+b on F_p. Removing these diagonal companion matrices leaves the single bad slice in exactly the extremal grounded-path form.

## Recovering the physical faulty map from its folded path

The last diagonal entry of the single-slice matrix is p−1. Let a be its folded increment label. This means that **p−1 of the p edges** on the input step-a cycle have output separation ±a. Drop the one remaining edge: the preserved edges form a spanning path with input sites x,x+a,…,x+(p−1)a. Their images give a walk of length p−1 on the output step-a cycle. Because the map's image has size p−1, the walk visits exactly p−1 distinct vertices.

Lift the walk to the integer line in units of a. Its range width is at most p−1, so none of the distinct visited integers coincide modulo p. Every intermediate integer between its extrema is visited. Thus its width is exactly p−2. Between occurrences of the two extrema it must make at least p−2 steps, and a nonmonotone traversal would cost at least p (two extra steps). The traversing segment is therefore monotone with exactly p−2 steps. There is only one remaining step, before or after that segment. It must return one step into the range since the range is already complete.

Hence p−1 consecutive input sites obey one affine slope ±1 and the exceptional endpoint carries the sole spoiled value. Conversely any spoil by a nonzero increment has the same grounded path after relabeling increment classes by that increment and perhaps reversing signs. For example in affine-identity coordinates spoil g(0)=a; input difference t normally stays t and the two incident exceptional pairs yield t−a and t+a, folded at the endpoints. This is exactly the extremal path. The affine-near-slice class previously gave a sufficient construction; the path argument here shows it is forced at equality for all column-bounded mixtures.

For p≥5 a faulty function cannot be obtained by spoiling two different dihedral affine maps: those affines would coincide at ≥p−2 positions, impossible for distinct slopes or distinct parallel translates. Consequently there are exactly 2p²(p−1) defective functions attaining equality and, with M=p^(R−1) labeled slice positions, exactly M·2p²(p−1)·(2p)^(M−1) extremal labeled gates in this class. At p=3 the defective-function count is 18 rather than 36 because each such function has two possible dihedral repairs.

## Archive draws

- [Square-path spectra and curvature thresholds](https://github.com/eliottcassidy2000/math/commit/9e1ae5aaf724ef8de84aa82c4a523132a81e34b7): use equality in the ordered path inequality rather than a separate random search.
- [Berggren non-backtracking legality](https://github.com/eliottcassidy2000/math/commit/b1255a717b156fdcbe768e3298e4a21bb9d4f083): recover an actual local map from how much backtracking its observed walk can afford.
- [The corridor determinant theorem](https://github.com/eliottcassidy2000/math/commit/72c67719240ebcc546f90464a57d62937f897ebe): identify the unique lost rank slot before comparing higher-dimensional structure.
