# The four tournament phases factor through a literal cube

In the [four score parity fibres](https://github.com/eliottcassidy2000/math/blob/9c27a3d5868b1bc8017585c767254ac55a944bc1/research/hadamard-cubic-parity-solids-tournament-balanced-fibres.md), identify each pair of opposite edges of the old tetrahedron. On the six labeled orientation bits put one intermediate bit for the XOR of each opposite pair. Every arc reversal changes exactly one intermediate bit, and toggling both edges of any opposite pair changes none. Thus there is an exact factorization

    Q6  →  Q3  →  K4
    64     8     4

The first map has eight orientations per vertex; the second identifies antipodal binary words, because the three nonzero even score-parity directions sum to zero and any two are independent. The second map is the ordinary bipartite double cover of K4. Under every marked parity path, the final intermediate sheet changes iff its length is odd (for a closed base path). This is why the triangle in K4 is real but does not close in the cube until it has been traversed twice. Over the four score phases, the cube makes the independent missing odd/even bit visible.

There is also an exact marked Petersen realization. Assign phase 111 to old name 1 and the singleton phase e_j to old name j (j=2,3,4). Flipping the old arc ij translates the four phases by p_i+p_j, which swaps the ij pair and the opposite pair kl. Add a fifth name. In KG(5,2), regard the old names as the four vertices {i,5}. Label an edge ij of their K4 by its complementary old pair kl. Its subdivision point kl is adjacent exactly to {i,5} and {j,5}. Among the six subdivision points, two are adjacent precisely when the corresponding old edges are opposite. This gives Petersen itself, and its three seam edges correspond exactly to the three XOR axes of the intermediate cube.

This also explains the distinction from the 1,1,1,5 unlabelled metagraph tiling census: the cube factor is on labeled arc orientations, not tilings after identifying arbitrary labels. It gives a marked parity accounting for the cycle-to-cubic transition, not a new constraint on Fermat numbers.
