# One chart inequality closes the even three-prime Schur classification

Extend [Euler's radical-10q calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797029790215179). In stable winding, **the only even radical with exactly three prime factors that can have a primary Schur alias is 30**. The previously treated {2,3,q} and {2,5,q} axes supply the small cases. The new proof treats all odd primes 5<=p<q with q>=11 at once, replacing the earlier ratio bound q>8p. The observed mixed-chart minima on the 10q axis are instances of the exact lower bound p(q²−1)/4.

## The common-root chart

Use the same first split as in [the separated-prime result](adjacent_edit_schur_even_three_prime_large_separation_20261211.md): n=2pqt, split modulo t, and rescale. In a mixed 2pq chart take w=z^q, eta=w^a with aq=1 mod 2p, and xi=z/eta a primitive q-th root over Q(w). The q signed readings for residues r mod q, multiplied by eta^r, must all be equal to one A in Q(w). Consider A nonzero.

Write u=-w, a primitive p-th root. In the basis indexed by 1,u,...,u^(p−1), an integer coefficient vector representing A is unique up to adding the same integer to its p entries. Such a vector exists by using any of the residue readings: an antipodal pair contributes the signed difference of its two coefficients, up to a unit sign. Thus the partition of the p indices into classes of equal entries is intrinsic to A. It is not the one-class partition, since A is nonzero.

At a residue r, each global index i is represented by one antipodal pair among the 2p sites. Its absolute cost, if the coefficient at i is nonzero in that chosen chart, is at least the distance W_i(r) to the nearer endpoint of that antipodal pair. In the circle of length pq, the pair reduces to the position congruent to r modulo q and to qi modulo p: indeed a site r+lq carries w-exponent ar+l, hence exponent index i modulo p, so r+lq=qi mod p. The sign from replacing w by -u does not affect the lower bound. In particular, as r runs, each i samples an equally spaced q-point grid of step p on that circle. For different indices their grids are fixed translations of one another, with translations constant in r.

## Two disjoint unequal pairs give the desired cost

Suppose the coefficient classes of A admit two disjoint pairs of indices whose entries are unequal within each pair. At every r at least one member of each pair must carry a nonzero coefficient, since changing the integer representative adds a single common constant. Thus a pair {i,j} costs at least min(W_i(r),W_j(r)) at that residue. Summing over r is the distance-cost of a q-point grid to the nearer of two fixed centers on a circle of length pq, by the fixed translation between the grids.

Split the sample points into their two Voronoi classes. Each class occupies an arc that can be unwrapped about its center; its points are linearly p-spaced or farther apart. If the two class sizes are b and q-b, the median lower bound is

    p [floor(b²/4)+floor((q-b)²/4)] >= p(q²−1)/8,

where q is odd. The two disjoint pairs therefore cost at least p(q²−1)/4 in total.

If two disjoint unequal pairs do not exist, all but one coefficient belong to the same class. This is the elementary matching statement for the complete multipartite graph on the equality classes: with at least five vertices, a matching of size one forces a single part of size p−1. The distinguished index must be nonzero, or else all other indices are nonzero. In the second case their combined cost is at least the cost of the distinguished index anyway: for fixed r the p pair positions are equally spaced by q, so the sum of all p distances is at least q floor(p²/4)>=pq, while any one distance is at most pq/2. Thus each residue costs at least the distinguished-index distance. Summed over the q-point grid this is at least p floor(q²/4)=p(q²−1)/4.

This proves in all cases the mixed-chart lower bound. It is attainable as a free chart cost: take A to be a signed power of u, allow the singleton representative in each chart, and center its q-point grid at its median. The signed-cardinality and first-moment constraints are not needed for this lower bound.

## Applying the budget

For q>=11, p(q²−1)/4>2pq, so a nonzero mixed chart cannot fit the stable Fermi budget. If all mixed chart readings are zero, the signed difference lies in spaced 2p-fibers. The [even two-prime occupation argument](adjacent_edit_schur_even_three_prime_large_separation_20261211.md) excludes two nonempty fibers by signed first moment, and one by the base 2p theorem. Hence the primary harmonic is injective throughout the radical 2pq tower for these primes.

The existing {2,3,q} classification excludes q>=7 when p=3; the 10q case q=7 excludes the only pair with 5<=p<q<11. The [radical-30 census](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) supplies actual aliases when the support is {2,3,5}. No classification of odd radicals or of four distinct prime factors is asserted.
