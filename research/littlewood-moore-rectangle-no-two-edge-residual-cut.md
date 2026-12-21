# Mass-50 equality excludes two-edge cuts in the Moore-57 residual graph

Conditional on a degree-57 Moore graph and on the mass-50 equality pair. Use D for rectangle adjacency, Y for residual adjacency, S for the rectangle-by-residual incidence, and L=7I−Y. The residual shore T has centered indicator x and centered rectangle discrepancy X=Sx. The spectral-transfer identity gives
    (D+8I)X=SLx .
It comes directly from the rectangle–residual block of A²+A−56I=J.

Suppose a two-edge cut exists. [Fermat's exact two-edge analysis](https://github.com/eliottcassidy2000/math/blob/6ea4007e7aac72ffceae19a27cde5ba12d03c08a/research/fermat-moore-mass50-residual-small-cuts.md) says the edges form a matching u–a,v–b with u,v on the positive side. The positive endpoint permutations meet in a cell r with X_r=+1. The negative support of X is contained in the union of the permutations of a and b. In particular the latter support is disjoint from r.

No negative cell can be a D-neighbor of r. Indeed if such a cell q belongs to the permutation of a, the full graph already has the path r–u–a–q, and a rectangle edge r–q would complete a square. If it belongs to the permutation of b, use r–v–b–q. All four vertices on either path are distinct. Therefore (DX)_r≥0, and ((D+8I)X)_r≥8. But Lx=e_u+e_v−e_a−e_b, so (SLx)_r≤2. Contradiction.

Together with Fermat's rounding exclusion of one- and three-edge cuts, each connected residual component is at least four-edge-connected. This is strictly about the mass-50 equality footprint, not the existence of the Moore graph or a bound on the positive-tie depth. The reason the previously feasible alternating mask now fails is that the rectangle adjacency forbids carrying the required negative charge into its positive overlap.
