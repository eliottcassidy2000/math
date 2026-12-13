# The unbounded signed-class obstruction survives on bipartite shores

**PROVED in the physical shared-width Catalan chart model.** The [odd-anchor construction](https://github.com/eliottcassidy2000/math/blob/505018f138002b0c2d1bcd2c8e6365ca6c202173/research/erdos600_unbounded_signed_classes_actual_catalan_rounding_erdos_20261213.md) pins a common phase to zero. Here the phase is free. A CRT-controlled total bipartition imbalance supplies exactly the coefficient of that phase needed in each prime layer. There is no extra cycle or physical restriction from using an odd anchor.

Fix h≥1. Use h(h+1) distinct odd primes: two for each port i and two for each pair i<j. Let Q be their product and require total normalized residue W≡1 mod Q. The shore is a thick central complete bipartite block with h thick complete bipartite blocks attached by single bridges. Choose the shore signs so the bridge in each arm goes from a positive vertex of the center to a negative vertex of the arm. Let d_i be the signed imbalance of arm i and C the signed imbalance of the whole shore.

If every internal edge is tight, write s for the sign-normalized residue of the center and t_i for that of arm i. Put u_i=t_i−s. The bridge label is −u_i, and the global mass is
```
C s + Σ_i d_i u_i = 1  (mod Q).
```
Choose C and d_i with the following local coefficients by CRT. The unspecified d_j in each row are zero.

| Prime layer | C | Nonzero d coefficients | Forced read |
|---|---:|---|---|
| Private bridge i | 0 | d_i=1 | u_i=1 |
| Private arm i | 1 | d_i=1 | t_i=1 |
| Pair i,j, difference | 0 | d_i=1, d_j=−1 | t_i−t_j=1 |
| Pair i,j, sum | 2 | d_i=1, d_j=1 | t_i+t_j=1 |

Take the center's signed imbalance to be C−Σ_i d_i, and achieve any integer imbalance by making the appropriate side of its complete bipartite block larger. The same applies to the arms. All equalities in the table are local to the named prime; they do not assert all t_i are 1 modulo Q.

The mass equation is solvable: for instance set s=0 and solve it separately at every prime using a coefficient d_i=1. Set the vertices to the corresponding alternating residues in their blocks. This has only h nonzero bridge labels, and all are genuinely nonzero by the private bridge layers. If δ and M are the smallest positive and largest values of the [physical local loss table](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6), choose both shore sizes of every block strictly above hM/δ and h. Any optimum for actual loss pays at most hM, and any optimum for non-tight-edge count pays at most h. Hence deleting non-tight edges leaves every complete bipartite block internally connected: between opposite vertices use the direct edge and that many edge-disjoint length-three paths minus one. Tight connectivity makes all normalized phases constant on each block, forcing the table in every optimum.

Consequently every optimum has exactly h non-tight edges, all bridges, and at least h distinct nonzero opposite residue classes among the arm labels. The anchor may use another class. All assignments lift at sufficiently large prescribed normalized total W≡1 by the [central-width construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-residue-minimum-frustration.md). The shore is bipartite, hence triangle-free, and can be realized with private old centers. The result leaves unrestricted #600 open.

The reusable mechanism is to keep a free reference phase and price it through an independent global mass coefficient: 0 reads a difference, 1 restores an individual absolute phase, and 2 restores the sum. This matches the separation of common phase from local residue tests in the [rational-jump CRT ledger](https://github.com/eliottcassidy2000/math/blob/513476517759604b92c55e085b2b98a50a6466cb/01-canon/theorems/THM-2520-rational-jump-crt-dichotomy-and-delayed-owner-forcing.md).
