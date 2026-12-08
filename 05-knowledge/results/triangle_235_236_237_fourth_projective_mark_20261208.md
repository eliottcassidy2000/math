# The fourth point behind (2,3,5), (2,3,6), (2,3,7)

This extends the [sphere-corner tetrahedron](harmonic_sphere_corner_tetrahedron_20261207/README.md), [Ferrers guards](ferrers_tetrahedron_riemann_sphere_triplets_20261208/README.md), [3→5 Petersen fold](moore_3_5_15_interpolation_hinge_spc_20261208.md), and the [19/37 signed incidence hexagon](six_factorizations_incidence_hexagon_19_20261208.md). The fourth point is not a fourth sign of curvature. It tells how two rotations sit relative to one another, on a single complex projective line.

## 1. Three metrics, one marked quotient

The angles π/2, π/3, π/r have excess π(1/r−1/6). The orientable double of the reflection triangle is an orbifold on the Riemann sphere with cone orders 2,3,r, and Euler characteristic 1/r−1/6. At r=5,6,7 this is +1/30,0,−1/42. Its marked cone points may all be put at 0,1,∞, so the complex quotient sphere alone cannot identify the metric.

- At 5 the spherical cover has 60 orientation-preserving sheets (120 reflection triangles), with group A5. In the quotient of the great-circle subdivision, 2 is an edge midpoint, 3 a triangular face center, 5 a vertex of the icosahedron; duality swaps 3 and 5 for the dodecahedron. This is the same A5 used on the five Petersen letters; the graph itself is not the triangle surface, and its full S5 has an extra index-two action.
- At 6 the equianharmonic torus E=C/Z[ω], ω²+ω+1=0, covers the 2,3,6 quotient with deck group μ6. Square tiling lives on the different flat signature (2,4,4), not (2,3,6); triangular and hexagonal tilings are a dual pair on the latter flag geometry.
- At 7 the Fano group PSL2(F7)≅GL3(F2) supplies a degree-168 surface cover, the Klein quartic. Multiplying −1/42 by 168 gives −4 and therefore genus 3. For the Fano and modular descriptions see [Baez, Klein's Quartic Curve](https://math.ucr.edu/home/baez/klein.html). This is an actual seven/Fano bridge, not a Moore graph of degree seven. The modular orbifold (2,3,∞) is yet another point on the same family: here the marked third element is parabolic, not finite order or the identity.

## 2. A literal fourth Riemann-sphere point

Develop the triangles by two projective rotations A,B with SL2 lifts of traces 0,1. Arrange the ordered A eigenlines at ∞,0 and the ordered B eigenlines at λ,1. This fixes the projective frame, and λ is a cross-ratio. Use A=diag(i,−i), B=P diag(β,β^−1) P^−1 with β=e^(iπ/3) and P columns (λ,1),(1,1). A direct trace gives

    z = tr(AB) = √3 (1+λ)/(1−λ),
    δ = z²−3 = 12λ/(1−λ)².

The lifts can select z=2cos(π/r), giving λ=(z−√3)/(z+√3). The real λ values for 5,6,7 are respectively negative, zero, positive. Thus the fourth point travels past a marked eigenline at the flat transition. This is distinct from the fixed quotient marks 0,1,∞. If λ has imaginary part, this is complex projective deformation, not a fourth Riemannian curvature sign. The cusp r=∞ has z²=4, not 3; it has a parabolic product (it cannot have scalar product since the two factors have different projective orders).

The old harmonic points {0,∞,−1,+1} carried directions of approach at an undefined operation. Here the four marks are fixed-point directions of two Möbius maps. In the chosen gauge λ=−1 is harmonic and yields z=0, i.e. projective product order two. The link is the very same cross-ratio machinery, not an identification of the two particular quadruples.

## 3. A fourth mark is not always enough: the lost affine seam

In the A-eigenbasis the same trace constraints force

    B = [ (1−iz)/2    b ;
                 c   (1+iz)/2 ],     bc = δ/4.

The complementary off-diagonal amplitudes are two directional transports. Changing the eigenline scales acts inversely on them; the trace remembers their product. At δ=0 three classes with the ordered A frame fixed survive: b≠0,c=0; b=0,c≠0; b=c=0. The first two are opposite triangular extensions, exchanged by reflecting the complex affine frame. They remain distinct under holomorphic conjugacy of the marked pair: the action of B at the common fixed point has derivative β² in one case and β^-2 in the other. In either nonzero case the two Möbius rotations share a point at infinity but have distinct affine centers: their commutator is a nonzero translation. The zero/zero case has the same traces but gives only cyclic C6, with no translation lattice. For an explicit plus chart choose b=1,c=0. A acts as z0↦−z0 and B as z0↦β^-2 z0 + β^-1 at the flat point; their distinct centers force the nonzero commutator. One can let b shrink to zero by conjugation, and this is why the semisimple trace reads both as the same point.

This formalizes the prior corner/guard table: at the degenerate point the two directed seam flags (b≠0,c≠0) may read 00,10,01, never 11. It also gives a testing rule for the tournament metagraph: the product or a return trace can agree while a one-sided probe distinguishes the actual attachments. It does not assert existence of a tournament realization of these matrix groups.

The same two generators give a signed algebra: let C=2B−I+zA. Then A²=−I, C²=δI, AC=−CA. For real δ<0 the corresponding real algebra is Hamilton's quaternions; for δ>0 it is split M2(R); at δ=0 the abstract algebra has square-zero ideal generated by C and AC, with quotient C in the sense of the complex numbers. This flat algebra has nonzero triangular realizations and a realization killing the ideal. For δ≠0 complexifying either real algebra gives M2(C), which acts projectively on the Riemann sphere. This is a literal version of the hidden complex fourth perspective, alongside the cross-ratio, not identification with split-complex scalars.

The signed trace data give an additional arithmetic distinction:
    
    δ_5 = (√5−3)/2 = −φ^−2;     δ_5²+3δ_5+1=0.
    δ_7³+4δ_7²+3δ_7−1=0.

The first relation comes from z=φ; the second from the real cyclotomic cubic for 2cos(2π/7) after subtracting 1. Both are units. The 5 label is negative at both real embeddings; the 7 label is positive at one embedding and negative at the other two (δ=2cos(2kπ/7)−1, k=1,2,3). Thus at 7 the same algebra is split at one real place and Hamiltonian at the other two. At 5 it is Hamiltonian at both. This is a concrete real-place version of the old signed golden charts.

## 4. The flat sphere has actual 19- and 37-sheet returns

The preceding note supplied 19 and 37 as successive positive cubic defects. Here they become isogeny norms on the *same flat cover*. Multiplication by α=3−2ω or β=4−3ω on E descends to a rational self-map of E/μ6=P1. Its degree is the norm, respectively 19 or 37, and these maps commute, with product degree 703 and multiplier 6−23ω. On the first kernel the Eisenstein unit ω reads 3/2 mod 19; on the second it reads 4/3 mod 37, exactly the two adjacent incidence-channel comparisons.

More explicitly, let p be either norm. For a target cone point of order m∈{2,3,6}, the m-fold stabilizer acts affinely on the p lifts of a marked representative on the torus. It has one fixed lift, because its nontrivial multiplier has order m modulo p and 1 minus that multiplier is invertible. The other p−1 lifts fall in m-cycles, also free for each nontrivial stabilizer power. After taking the quotient, the branch fiber has one point of local degree 1 and (p−1)/m points of local degree m. Away from the three cone values it is unramified. At the weight-six point this gives the exact old hexagonal orbit sizes, 1+3·6 and 1+6·6, now on the fibers of actual maps of the sphere. The 19- and 37-address models are not Euclidean embeddings of their finite quotient graphs; it is the degree and marked branching that survive.

The common rule is to keep both the quotient and its marked directions. The same complex sphere supports three inequivalent metrics; the same flat trace supports different affine lifts; the same 6-fold torus symmetry acts on different prime-sized branching fibers.
