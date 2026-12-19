# A marked window decoder for both cycle seams at every height

Let the cycle have length $h=2m\ge4$, seam sign $\sigma\in\{+1,-1\}$ and $n-1$ physical layers. Set $g=\gcd(m,n)$, $c=m/g$, and $t=n/g$. There is an explicit first-layer reading of each bipartite shore's integral cokernel:

| seam | cokernel | reading of the marked first-layer port $j=r+kg$, $0\le r<g$ |
|---|---|---|
| positive | $\mathbb Z^g/\langle t\mathbf1\rangle$ | $e_r$ |
| negative, $t$ odd | $\mathbb F_2^g/\langle\mathbf1\rangle$ | $e_r$ mod 2 |
| negative, $t$ even | $\mathbb Z^g$ | $(-1)^ke_r$ |

Here $j$ counts consecutive ports on **one** first-layer shore (physical columns of a fixed parity), starting from the chosen first port of that parity. A gauge change at a port changes the corresponding sign of its integer coordinate. For $n=1$ the empty strip has trivial cokernel and there are no ports.

This unifies [Euler's positive odd-height calculation](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md), [Kaczynski's reflection fold and mod-2 Smith calculation](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md), and [Riemann's negative all-height classification](https://github.com/eliottcassidy2000/math/blob/31f14928f197b0ad31cb40971a77494c7aefd470/research/riemann-koizumi-negative-cycle-all-height-smith-law.md). The new pieces are the uniform marked decoder, an elementary proof for both seams by the same window move, and the positive even-height formula. No vertical perfect matching is assumed when the number of physical layers is odd.

## Proof

Write the full strip adjacency as H. Eliminating the layer generator vectors successively in its cokernel presentation uses their coefficient-I blocks. With v_0=v_n=0, their recurrence is v_(i+1)=-A v_i-v_(i-1), where A=S+S^(-1), S is the signed shift by one on the length-h cycle, and S^h=σI. The last relation on v_1 is u_n(-A), where u_1=1, u_2=X, u_(n+1)=X u_n-u_(n-1). The Laurent identity u_n(S+S^(-1))=S^(-(n-1))∑_(i=0)^(n-1)S^(2i) lets us drop the invertible prefactor on the relation side. Thus no marked first-layer generators are changed. Both original shores are presented separately: H interchanges shores, each recurrence substitution keeps the colour of the generator eliminated, and the final geometric-sum relations stay within a first-layer column parity.

Each column-parity sequence has e_(j+m)=σe_j and relations R_j=∑_(i=0)^(n-1)e_(j+i)=0 for all j. Equivalently use e_(j+n)=e_j from differences R_(j+1)-R_j and retain just R_0=0. The shift by g is a signed identification within each residue class. If σ=+1 the identifications are ordinary. If σ=-1 and t odd, traversing m times t gives a sign flip, but traversing n times c is the identity, so 2e_j=0; Bézout then identifies all j modulo g. If σ=-1 and t even, c is odd and every Bézout relation u c+v t=1 has u odd. Thus shift by g gives a sign flip. The proposed coordinate maps respect both original shifts and are right inverses on the g representative generators before imposing R_0, so no other relations are hidden. In R_0 each residue appears t times, with ordinary additions, additions mod 2, or alternating signs, respectively. This is exactly the table.

Consequently a negative-seam integer load at the marked ports obstructs only through the parities of its g buckets, with the all-one vector identified with zero, below the transition. Above it, liftability instead requires each signed integer bucket sum to vanish. For the positive seam, all ordinary bucket sums must be equal and that common value must be a multiple of t. These tests concern arbitrary loads supported on the first layer separately on each shore. Deeper loads can be transported using the same layer recurrence; no assertion about a one-to-one correspondence of matchings is made.

## Replay and archive bridge

A direct integer Smith elimination on the literal signed biadjacency matrix checked 360 cases (even h=4,…,20, n=1,…,20, both signs). On the negative h=24 cycle, the heights 3, 6, 12, 24 gave, respectively, 2, 5, 11 independent binary defects and then 12 free directions with no torsion. At h=24, n=8 the positive seam has 3 free directions and one order-two slot, whereas the negative seam has 4 free directions and no torsion.

The [24-piece Mondrian raw Smith table](https://github.com/eliottcassidy2000/math/blob/478c61edcf8be2134a9d5f912b416d6246c127bb/research/mondrian-24-raw-smith-group-and-lift-survival.md) is a concrete contrast, not a tiling equivalence: its marked area Jacobian has Smith exponents all the way up to 12; the signed-window defect here is killed immediately by doubling or is free. The shared diagnostic is to test the actual marked lift rather than infer it from a parity rank or total count.