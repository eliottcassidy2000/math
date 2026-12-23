# Three-layer planar Keller maps: second resonance ray closed
Session 051, [pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000051-key-agreement-from-symmetric-actions/README.md) only; independent pure algebra. Extends [050](https://github.com/eliottcassidy2000/math/commit/74d45da4672409c41eaff063b3f9130691dcf991).

**Theorem.** In characteristic zero, a normalized planar Keller map with three nonzero homogeneous layers of degrees d, e=2d−1, f=4d−3 (d≥2) is linearly conjugate to a shear. Together with 050, only the ray (r,2r,3r) remains for nonshears, r=d−1. No unrestricted Jacobian claim.

Write H=(h1,h2), K=(k1,k2), L=(0,P) after a linear conjugacy (det DL=0, homogeneous dependence). The coefficient equations are
div H=0; div K+det DH=0; C(H,K)=0; div L+det DK=0; {h1,P}=0; {k1,P}=0,
where C is polarized determinant and braces are the Jacobian bracket. These follow by grouping degree shifts r,2r,3r,4r,5r,6r,8r.

If k1=0, det DK=0, so P_y=0 and h1_y=0. The full map is triangular; determinant one and normalization make it a shear.

Otherwise gcd(e,f)=1, so the zero bracket forces k1=bM^e, P=cM^f for a linear form M and nonzero b,c. The other bracket forces h1=aM^d, allowing a=0.

Case M not proportional to x. Conjugate by the linear map (x,y)↦(x,M), preserving verticality of L and retaining nonzero b,c. With constants U,V, the trace equations give
H=(a y^d,U x^d), K=(b y^e,a U d x^(d−1)y^d+V x^e), L=(0,c y^f).
The mixed HK bracket reads
−a²U d²(d−1)x^(d−2)y^(2d−1) −a V d e x^(e−1)y^(d−1) −b U d e x^(d−1)y^(e−1)=0.
The three x-exponents are distinct for d≥2; thus U=0 from b≠0. But div L+det DK=c f y^(f−1)−b V e² x^(e−1)y^(e−1)=0 is impossible because c≠0 and e>1.

Case M proportional to x. Absorb constants into a,b,c. Then H=(a x^d,−ad x^(d−1)y+U x^d), K=(b x^e,(a²d²−be)x^(e−1)y+V x^e), L=(0,c x^f). Since div L=0, det DK=be(a²d²−be)x^(2e−2)=0 forces be=a²d², hence a≠0. But C(H,K)=−a b d e x^(d+e−2) cannot vanish. This finishes the proof.

## Archive bridges
- [Two homogeneous layers](https://github.com/eliottcassidy2000/math/blob/main/research/planar_keller_two_nonlinear_degree_layers_are_shears_20261214.md): isolated determinant equations.
- [Three-line Frobenius resonance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_three_line_frobenius_resonance_weil_20261210.md): named resonance survives aggregate degree information.
- [Radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md): coprime homogeneous degrees force one direction.
- Peer spectral perspective: Hadamard's signed tournament quotient has a distinguished matching mode despite losing other named registers; our monomial exponent separation distinguishes the surviving ray rather than merely counting it.
