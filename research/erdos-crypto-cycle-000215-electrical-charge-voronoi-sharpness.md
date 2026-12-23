# Sharp electrical coordinate tariffs and a missing bipartite Voronoi facet

Cycle 59/223. [Source 215](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks) uses least-energy currents for modulo orientations. We analyze the exact charge-lattice geometry behind the edgewise bound, independent of the flow conjectures.

Let G be any connected positively weighted undirected graph. Let A be the lattice of integral zero-sum vertex charges, L the conductance Laplacian, and ⟨b,c⟩_E=b^T L^+c the energy inner product on zero-sum real charges. Write R_uv=⟨e_u−e_v,e_u−e_v⟩_E.

## Theorem 1: sharp coordinate bound
For all integer z∈A, the potential φ=L^+z satisfies

    max φ−min φ ≤ ⟨z,z⟩_E.

Consequently the midpoint (e_u−e_v)/2 is in the energy Voronoi cell of A for EVERY pair of vertices, adjacent or not. For an integral residue coset modulo 2mA, the local minimizer bound |φ_b(u)−φ_b(v)|≤mR_uv is sharp over the collection of all charge cosets. In particular the source's single-edge leverage bound m w_uv R_uv is sharp as a coordinate inequality over unconstrained charge cosets, not necessarily over the more restricted orientation parity cosets.

Proof. If z=0 trivial. At any level t strictly between min and max potential away from the finitely many potential values, S_t={v:φ(v)>t} is nonempty proper and z(S_t) is the net electrical current flowing through its cut. Every crossing current is positive outward, hence z(S_t)>0. It is integral, so at least 1. Integrate from min to max: ∫ z(S_t)dt=Σ_v z_v(φ_v−min φ)=z·φ=⟨z,z⟩_E, proving the claim. For v=e_u−e_v, |⟨v,z⟩_E|≤⟨z,z⟩_E, which is exactly the inequality saying v/2 is no farther from zero than any lattice point z. By scaling, b=m v minimizes energy in its residue coset b+2mA (compare to every 2m lattice move), and its potential difference is mR_uv. Alternatively the general local bound follows by comparing an energy minimizer b against the two moves b±2m v. Multiplying potential drop by edge conductance gives the current claim.

## Theorem 2: the whole-cell obstruction
Even using all pair moves cannot characterize the Voronoi cell. On the unweighted K_(s,s), s≥2, write z=+1 on one shore and −1 on the other. Then z is a genuine Voronoi facet vector of A; along its ray the Voronoi cell ends exactly at z/2. But every pairwise root-move inequality holds all the way to t z at t=(2s−1)/(2s), a factor 2−1/s greater. Thus an entire bipartite charge mode can be missed by ALL local two-vertex optimality tests, despite every individual coordinate tariff being sharp.

Proof. The Laplacian has eigenvalue 2s on z, eigenvalue s on the two shore-zero-sum spaces, and eigenvalue zero on constants. Hence ||z||_E²=1. If w∈A, 2w−z has odd integer entries and squared Euclidean norm at least 2s. Energy on the zero-sum space is at least Euclidean norm squared divided by 2s, so ||w−z/2||_E²=||2w−z||_E²/4≥1/4. Equality requires the vector 2w−z to lie on the eigenline of z with every coordinate magnitude1; thus 2w−z=±z and w=0 or z. This midpoint is in the cell with exactly those two nearest lattice points, giving a genuine facet; convexity gives the ray through t≤1/2, while comparing to z rejects t>1/2.

Potential of t z has gap t/s across shores and zero within each. For u,v opposite shores, project e_u−e_v onto z: squared projection norm 2/s, other nonconstant squared norm 2−2/s. Thus R_uv=(2/s)/(2s)+(2−2/s)/s=(2s−1)/s². The root inequalities |φ(u)−φ(v)|≤R_uv/2 are exactly t≤(2s−1)/(2s). Within-shore inequalities always hold. This proves the exact defect ratio.

## Three archive roots
- [Zonotope conductance/Foster matroid invariant](https://github.com/eliottcassidy2000/math/commit/328a59b4dc4608e8e4ae54f934791f238786743e): coordinate conductance is a genuine geometric statistic, but not the full charge Voronoi diagram.
- [Pair-space vs slope correction and third leg](https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0): the difference between a pair chart and its true multi-vertex extension is explicit here.
- [Sharp coarea and additive parity bound](https://github.com/eliottcassidy2000/math/commit/910dad3281880a9ec940d28a24fb784892b66c76): integrality of cut charge supplies the all-pair midpoint theorem.
Peer's square/tetrahedral rank constraints motivate distinguishing local pair tests from one hidden whole-shore mode. K3,3 yields ratio 5/3; at s=57 it is 113/57. These are bipartite graph calibrations, not a Moore-57 existence implication or proof of Tutte's flow conjecture.
