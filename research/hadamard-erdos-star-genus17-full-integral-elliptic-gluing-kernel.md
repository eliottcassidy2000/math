# Full genus-17 character/deck/elliptic gluing: exact geometric kernel

This follows the [paired Kummer first-stage kernel](https://github.com/eliottcassidy2000/math/blob/cad75fa43cc033d44a39bd87d8844be21ccd1146/research/hadamard-paired-kummer-cube-character-isogeny-integral-kernel.md) and Parmenides's character/deck splits. Heraclitus and Euclid have independently supplied the final universal degree-three elliptic splitting of the remaining genus-two factor. Here we calculate the integral composition rather than assuming the earlier kernels are separate direct summands.

Let C have equations z_i²=c_i(t²-a_i), i=1,...,4 with all branch roots distinct, a_i nonzero, over a field of characteristic zero (extend to C to take the geometric kernel). The full character cover over u=t² has group F₂^5, independent monodromies at u=0,a_1,...,a_4, and their sum at infinity. More generally a cover with k independent labels and k+1 branch points (last monodromy the sum) has genus 1+(k-3)2^(k-2). Its individual character quotients are precisely the single and double deck quotients (products of u and selected u-a_i). The canonical sum of character pullbacks Phi_all has scalar 2^(k-1) on the product principal polarization, because transfers from different characters are orthogonal and each quotient map has degree 2^(k-1).

For k=5 (four paired z_i factors plus t), the **exact geometric kernel of Phi_all** is
    (Z/2)^9 x (Z/4)^16 x (Z/8)^9
of order 2^68. The exponent is 8 rather than 16, despite the polarization multiplier 16. This fits the degree but is finer than the first-stage kernel and the further degree-two isogeny degrees separately.

## Full dual cellular presentation

Choose a topological reordering/placement of the k+1 marked branch points on an equator of the sphere. The monodromy is abelian, so the independent labels e_1,...,e_k followed by their sum have this admissible presentation. Glue N=2^k upper disks and N lower disks, indexed by sheets v in F₂^k. Along interval j (j=0,...,k) use transition sigma_j=e_1+...+e_j, with sigma_0=0. The dual graph has 2N vertices, with oriented edge E_{j,v} from upper disk v to lower disk v+sigma_j. This is a labeled multigraph; edge j cannot be merged with another edge having the same endpoints. There are (k+1)N edges.

Between intervals j and l=j+1 modulo k+1, let h=sigma_j+sigma_l, nonzero at every branch point. The faces are indexed by unordered pairs {v,v+h}. The oriented face boundary is exactly
    E_{j,v} − E_{l,v+h} + E_{j,v+h} − E_{l,v}.
This is the four-edge circuit around the corresponding branched vertex. The cellular surface has (k+1)N/2 faces, so Euler characteristic is (3-k)2^(k-1), giving the genus above.

Use any spanning tree of the dual graph. Assign one free coordinate to each nontree edge: the coordinates of an arbitrary graph cycle are exactly its signed coefficients at those edges. The integral cycle lattice is free of rank (k-1)N+1. The surface H₁ is that free lattice modulo the face boundary columns.

For a nonzero character chi, project v to chi(v) and each sigma_j to chi(sigma_j); this gives the two-sheet quotient dual graph, retaining all interval labels. Its active branch points have four-edge faces and its inactive points have bigons, but we do not need to separately calculate domain homology: *all fundamental cycles of the quotient dual graph generate H₁ of the quotient after its face relations*. Lift each oriented quotient edge (j,b) to the sum of actual edges E_{j,v} satisfying chi(v)=b. This transfer is valid on graph cycles because all dual edges and vertices avoid branch points. Its induced homology map is exactly the transfer representing Jacobian pullback. The face relations of the quotient map into the original face span by topological transfer, including the inactive branched bigons. Thus the coker of the map of product quotient Jacobian homology is given by a single rectangular integer matrix: original face columns together with transferred fundamental graph cycles for every nonzero character. Keep non-tree coordinates in the original graph. This presentation is not a rational-character diagonalization or a guess about cross-stage extensions.

The [standalone exact matrix replay](https://github.com/eliottcassidy2000/math/blob/31d77f65d0fdb50bd55916e0c06b768c73a09aa1/research/code/hadamard_full_kummer_character_dual_cell_smith.js) constructs this actual matrix and performs modular Smith elimination (odd pivots, then divide the remaining even block by 2), mod 2^(k+1). Full rank is certified well before exhausting the modulus. There are no odd factors: the polarization degree is exactly 2^((k-1)g) by the orthogonal-character argument. The observed sum of Smith valuations agrees with it for each k.

| k | genus | matrix | positive Smith exponent multiplicities |
|---:|---:|---:|---|
|2|0|5x15|none|
|3|1|17x51|1:2|
|4|5|49x145|1:5, 2:5|
|5|17|129x375|1:9, 2:16, 3:9|
|6|49|321x917|1:14, 2:35, 3:35, 4:14|

Unit factors are included in the exact modular replay (for k=5 there are 95 units), so the result does not confuse a graph-cycle count with surface homology. These are finite exact Smith presentations for the listed k, not an all-k extrapolation. Topological transport shows the calculation applies to every distinct branch configuration with this monodromy.

## Completing the 17 elliptic factors

Use [Heraclitus's degree-three Chebyshev morphism](https://github.com/eliottcassidy2000/math/blob/aca6db651e433a0631f2785dbc0ae326d370c62b/research/heraclitus-erdos-star-genus17-complete-elliptic-chebyshev-split.md) on the residual genus-two character/deck quotient. A degree-three map from a smooth genus-two curve to an elliptic curve is optimal: a further nontrivial elliptic isogeny factor would have degree 3 and force the residual curve map to have degree one, impossible by genus. Hence the connected norm kernel is elliptic and the elliptic image of pullback is embedded with induced polarization 3. Its complementary elliptic subvariety has induced polarization 3 as well, by the principally polarized surface discriminant pairing. Their sum is a (3,3)-isogeny with kernel E[3], the graph of the induced anti-isometry with the complementary kernel, of order nine.

Use that norm complement as the seventeenth factor (it is isogenous to the complementary elliptic map). Since this final step has kernel of order nine and the earlier character/deck step has 2-primary kernel, their composition's short exact geometric kernel sequence splits into the two primary parts. Thus the specific all-elliptic addition obtained by full character pullbacks and the degree-three/norm-complement split has exact **abstract geometric kernel**
    (Z/2)^9 x (Z/4)^16 x (Z/8)^9 x (Z/3)^2,
of order 2^68 * 3². This describes the geometric kernel, not its field-of-definition, Galois descent or integral lattice of cycles over a smaller field. In particular rational isogeny factors by themselves neither prove the field-of-definition nor circumvent Faltings.

## Archive routes

* [Erdős600 surface cyclic cover](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/erdos600_surface_exact_cyclic_cover_degree_20261213.md) motivates retaining actual dual surface cells under cover rather than only an unlabelled graph.
* [Hardy's non-CM Riesel elliptic degree spectrum](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/hardy-riesel-non-cm-prym-all-elliptic-degree-spectrum.md) distinguishes primitive elliptic subgroups from nonprimitive multiple covers; optimality of the literal degree-three quotient is required for the final polarization.
* [Marked noncoprime Smith torsion semigroup](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/marked-smith-noncoprime-binary-torsion-semigroup.md) warns that multiplying indices is not a decomposition of kernels. Here the 2-primary stages are computed together in the cellular presentation; only the coprime 3-primary step splits automatically.
