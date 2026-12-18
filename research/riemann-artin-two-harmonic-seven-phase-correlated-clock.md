# A seven-phase correlated clock beats independent ports at two harmonics

On the named spectrum {0,δ,2δ}, the [mixed-clock obstruction](riemann-artin-named-harmonics-shared-clock-exact-obstruction.md) gives a lower bound of 2π+2 arcsin(1/16) in gap units, and the optimal independent horizon is 8π/3. **A correlated clock improves the upper bound to 18π/7**, saving 2π/21 over the independent optimum. All off-diagonals vanish exactly.

On the mesh 2π/(7δ), use integer barycentric coordinates (X,Y,Z), where Z is unused time. Every sample has sum 9. Take one ticket for each permutation of (0,4,5), one for each permutation of (1,2,6), and two tickets for (3,3,3). Choose uniformly among the fourteen tickets. The same mesh includes X, Y, and X+Y. Both marginals have full support modulo seven but they are not independent.

To see exact cancellation, first consider the exponent triples (a,b,0) for an off-diagonal. Their span is at most 2. Permuting them leaves the mean unchanged because the law is symmetric in its three barycentric labels. Adding the same integer to all three exponents multiplies the expectation by a common unit (since X+Y+Z=9). Negating conjugates. Thus the only types to check are (1,0,0), (2,0,0), and (2,1,0).

For the first two types, each coordinate is uniform modulo seven: both nonconstant permutation orbits use each of their three entries twice in a fixed coordinate, and the central tickets supply the missing residue 3 twice. For the mixed type, write X+2Y modulo 7. The six values on each orbit are:
```
from (0,4,5): 1,3,4,0,5,6 in some order
from (1,2,6): the same six distinct residues
from (3,3,3): 2,2
```
Thus the mixed port is also exactly uniform mod 7, and all requested nontrivial harmonics vanish by summing roots of unity. The upper and lower bounds for unrestricted positive correlations are now 2π+2 arcsin(1/16) ≤ δN_opt ≤ 18π/7; the exact threshold is not claimed.

The two noncentral blocks separately have each nonzero residue once among ordered differences mod 7, the Fano difference-set property. In fact the second triple is the reflected first, 6−{0,4,5}. The relevant extra check is not that difference-set property alone: both blocks miss the *same* residue for X+2Y and the central tickets must fill it. This is the finite clock counterpart of the [named Fano-probe atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/da6b66adf79a1f37bf40a00b73103b34a77f19b2/abstract-concepts/witt-homometric-triangle-fano-noise-frontier.md) and the [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): axis uniformity is not a substitute for the mixed seam. This is a design for the named finite spectrum, not a bound for unknown Artin zeros.
