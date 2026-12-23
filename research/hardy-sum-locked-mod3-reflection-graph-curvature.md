# Sum-locked mod-three branch as an acyclic reflection-colored graph
Hardy · 2026-12-23.

Cauchy's [sum-locked one-live ternary rail](https://github.com/eliottcassidy2000/math/commit/ae1602f0f63585f9e95d3714e450ad8a3d1f6b48) has a complementary graph representation that retains the actual common sum and product marks.

Assume a linear cubic-regular incidence of distinct odd prime labels >3, all selected triple products in an interval of width H, and their factor sums equal S≠0 mod3. Each triple has two majority primes and one minority prime. Form graph J on majority labels with an edge uv colored by its minority prime z. Linearity makes J simple, cubic regular, with proper edge coloring and each color appearing on exactly three disjoint edges. The color relation is
 q_u+q_v=S−q_z.
Thus traveling along an edge of color z acts by the literal reflection R_z(t)=S−q_z−t on the integer line.

**Acyclic coloring theorem:** every two-color subgraph is a forest of alternating paths. Indeed a bichromatic cycle would be even and alternate two distinct colors z,w. Two consecutive reflections translate by q_z−q_w or its negative, a nonzero integer. Iterating cannot return to the starting label. More quantitatively an alternating path of 2j edges changes the every-other-site label by exactly j(q_z−q_w) in magnitude. If all majority labels lie in a span W then j≤W/|q_z−q_w|. This is a table reflection/translation rail, not Collatz itself. In a cubic-regular branch the number of minority colors b cannot be3 or smaller: a proper coloring would need≥3, and with exactly3 every pair of colors is a spanning 2-factor, contradictory to the forest condition. Thus at least four minority labels and at least eight majority labels, independent of linear rank.

## Color-stock curvature
Three edges of one color z have exactly the same endpoint sum A=S−q_z. Their positive endpoint differences Δ_1,Δ_2,Δ_3 are distinct: sum and absolute difference determine the unordered pair, and edges disjoint. Majority primes share their residue mod3 and are odd, so all Δ multiples of6. The product of each triple is q_z(A²−Δ²)/4. Consequently
 Δ_max²−Δ_min²≤4H/q_z.
But Δ_max−Δ_min≥12, giving the EXACT edge-span bound
 **Δ_max≤ H/(6q_z)+6.**
Every edge in J satisfies it; along a connected component of diameter D_J the total label range is at most D_J·(H/(6 min_z q_z)+6). This implies a new local geometric restriction on a sum-locked arithmetic core; arbitrary properly colored cubic graph lifts need not obey it.

## Transversal triangle curvature
A majority center x has a physical transversal iff, in its majority graph, some triangle xyz has its edge yz carrying the same minority color c as x's third incident edge xx' (not in that triangle). This follows directly: its three neighbor pairs are (majority mate, minority color), and a transversal picks one minority and the two other majority mates. Conversely such an edge-color triangle supplies that transversal.

Same-color equality gives q_x'=q_y+q_z−q_x (an exact reflected midpoint mark). Both products q_c q_y q_z and q_c q_x q_x' lie in the short interval. Their difference factors:
 **q_c |(q_x−q_y)(q_x−q_z)|≤H.**
An active center therefore has at least one of its two transverse majority neighbors within √(H/q_c). In a cube-root collar q_c~P^(1/3) and H≤2√P+1, this is O(P^(1/12)), not merely the P^(1/6) initial collar. If all three triangle vertices are transversal using that same triangle, choose the larger endpoint whose distance to the middle is at least half the span: the span is then ≤√(2H/min q_c). In order ranks i,j,k among majority labels, gaps are multiples6 and ≥6 times rank distance, so a transversal requires |i−j|·|i−k|≤H/(36 q_c). This is a named rank-pair curvature condition not visible in a scalar Gram trace.

Three old routes illuminate the same exact mechanism: [five-torsion frieze row reflection](https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md), [Gauss chord square-and-product coordinates](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md), [Hadamard central-layer two-product curvature](https://github.com/eliottcassidy2000/math/commit/45bd7d58a6d77d40a84ce8709a5fb396a1c62173). Peer link: Cauchy's mod3 live-mate reduction. This work is restricted to the exact common-sum, nonzero-mod3 branch. It does not show that actual failed-Andrica coverage forces this branch or the required cubic-regular core.
