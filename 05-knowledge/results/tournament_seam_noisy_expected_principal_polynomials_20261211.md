# Expected principal characteristic polynomials cannot see a reversed tournament seam

The [labeled subset cycle reversal](https://github.com/eliottcassidy2000/math/commit/3f01f3024f8d17d51ce767c64f1cecb4f025cba7) preserves the clean principal determinant and permanent witnesses. In the [independent arc-noise setting](https://github.com/eliottcassidy2000/math/commit/1252ae5b85537935a0e2dc3c90a981cf1e2c1778), it also preserves **the expected characteristic polynomial and expected zI−A permanent on every labeled principal subset**, at every reversal rate. This does not assert equality of the noisy laws or of every expected trace power, which are nonlinear in the coefficients.

Let the two tournaments differ by reversal of the entire substitution skeleton (children arbitrary, even unequal). Each unordered edge independently flips with probability epsilon_uv, the same in the two experiments. Within each child the rates may be arbitrary; between children require the rate to be constant on each unordered pair of children, allowing a different rate for each such pair.

## Independent reversal gives a matching correction

Fix a labeled subset X, let A_X be the random adjacency, and let M_X be its mean. The following identity actually holds for any tournament:

    E det(zI−A_X)
      = Σ_(matchings L on X) [Π_(uv in L) epsilon_uv(1−epsilon_uv)]
                                 det(zI−M)_(X minus endpoints(L)).

The empty matching is included. In the permutation expansion, directed cycles of length >=3 depend on distinct underlying unordered edge variables, so their expected product is the corresponding product of mean entries. A transposition is different: its two arcs never coexist, so its expected adjacency product is zero, whereas the product of mean entries is epsilon_uv(1−epsilon_uv). Its sign in the determinant expansion is negative. Set each transposition factor to zero by adding the opposite of its mean contribution and expanding over the disjoint chosen transpositions. The signs leave the positive matching weights displayed above. The analogous expected permanent formula has a negative matching correction on each selected edge. Fixed points contribute z deterministically.

## The mean-weight cycle-cover equality is still exact

The mean entries on a child pair are two soft arc weights, 1−epsilon and epsilon, assigned according to the clean direction. In each cycle of each directed cycle cover, cut at changes of child, reverse the order of the whole runs, and leave their interiors untouched. A single-child cycle is left alone. The same labeled vertices occur, the cycle decomposition has the same lengths, and each interchild step is reversed at the block level. Whether that step follows or opposes the clean interchild direction is preserved when the skeleton is reversed. The weight is preserved since the reversal rate only depends on that unordered child pair. Within-child steps keep their exact labels and weights. This is an involution; it acts on soft cycles regardless of their original weight or orientation. Diagonal fixed points are untouched.

Thus the deterministic principal mean determinants and permanents agree on all subsets. Every matching correction has the same weights on the same deleted labels; apply the equality to the complement of its endpoints. This proves the stated noisy invariance and explains why one can have other noisy statistics that detect structure even when every expected principal characteristic coefficient is blind.
