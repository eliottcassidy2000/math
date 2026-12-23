# Sharp five-direction Frobenius degree-two variance: triangular bipyramid (pass 162)

Directory 000101: operational technology excluded. Independent exact optimization strengthening Gauss's [hidden tetrahedron and 4-to-5 transition](https://github.com/eliottcassidy2000/math/commit/480f341091c2b7df700b3f2e9d67d48342cff46f). He established a nonzero extra loss at five equal-diagonal rank-two directions. We now close the exact five-point floor and classify equality: no numerical optimization needed.

**Theorem.** For five unit vectors n_i∈R³ with sum n_i=0, their Gram matrix G satisfies

    tr G² >= 17/2.

Equality exactly the triangular bipyramid (up to common orthogonal transformation and point permutation): two opposite poles and three equatorial vectors at 120 degrees.

## Proof by null-vector moment inequality

G has rank<=3, diag1, G1=0. Choose real unit null vector v perpendicular to 1, let P=I−11^T/5−vv^T rank3, G=PGP. Put p_j=sum_i v_i^j and D=diag(v_i²). First prove p4>=7/30. At a constrained minimizer of p4 on p1=0,p2=1, coordinates are roots of cubic 4x³−2lambda*x−mu=0. If three distinct roots a<b<c occur, middle root has negative second derivative of Lagrangian, so multiplicity>=2 would violate second-order minimum by varying two middle entries oppositely (tangent to both constraints). Thus middle occurs once; remaining a,c multiplicities i,j sum4, and root sum0 yields (i−1)a+(j−1)c=0. Cases1,3 and3,1 impossible by root ordering and mean zero; case2,2 forces b=0,a=−c and p4=1/4. For two distinct values with multiplicities m,5−m, p4=[m³+(5−m)³]/[25m(5−m)], minimum 7/30 at 2+3 split. Hence bound, equality two-level vector (v_i²=3/10 twice,2/15 thrice with opposite signs on groups).

Let H=PDP−tr(PD)P/3. It is traceless in P. The exact squared norm is

    ||H||_F²=(17/15)p4−2p6+(2/5)p3²+(2/3)p4²−13/75.

This follows directly by expanding P=I−11^T/5−vv^T: tr(PD)=4/5−p4, tr(PDPD)=3p4/5−2p6+1/25+2p3²/5+p4². Since the cubic vector (v_i³) has projection coefficients p4 on v and p3/sqrt5 on 1/sqrt5, p6>=p4²+p3²/5. Thus

    (5p4−1)²−(3/2)||H||²
       >= 27 p4²−(117/10)p4+63/50
       = 27(p4−1/5)(p4−7/30) >=0.

Set E=G−5P/3. Then tr E=0 and <E,H>=tr(GD)−(5/3)tr(PD)=(5p4−1)/3, since G diagonal1. Cauchy-Schwarz yields

    ||E||² >= (5p4−1)²/(9||H||²) >=1/6.

Therefore tr G²=25/3+||E||²>=17/2. (If H=0 the nonzero pairing already contradicts feasibility.) Equality forces p4=7/30, hence two-level null vector. P becomes block-diagonal with zero-sum projections on the two groups. D constant on each; Cauchy equality forces E proportional H, hence G block scalar. Its unit diagonals force G=2P_2 ⊕ (3/2)P_3, i.e. opposite pair plus regular triangle in orthogonal subspace. This realizes equality and proves uniqueness of geometry.

## Exact exterior Frobenius consequence
Take U=alpha I+beta P0 with P0 a complex rank-two orthogonal projection in dimension5, diagonal exactly2/5. Parseval normalized rows lift to Bloch sphere n_i with sum0; |(P0)_ij|²=(2/25)(1+n_i·n_j). Conversely every balanced five-point Bloch configuration lifts by choosing spinors, whose weighted sum of rank-one projectors is identity.

The principal 2-minor det U_{ij} has fixed affine part minus beta² |P0_ij|². Mean n_i·n_j over pairs is −1/4, so total squared deviation of the ten 2-minors from their common average is

    |beta|^4 * (4/625) * [tr G²−25/4]/2
       >= 9|beta|^4/1250.

Equality exactly the triangular bipyramid spinor chart. The earlier spherical-tight baseline is |beta|^4/150, so extra unavoidable loss is EXACTLY |beta|^4/1875, stronger than the earlier lower 2|beta|^4/28125. At d4 tetrahedron attains zero variance; five forces a bipyramid with a positive gap; d6 octahedron returns to the tight-frame baseline. This gives a precise 4→5→6 shape transition. The theorem assumes equal diagonal; unrestricted basis optimization is not asserted.

## Atlas roots
- [Berggren harmonic quartet first split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-harmonic-quartet-first-split-petersen-axis.md): a self/converse pair split needs the extra actual direction.
- [All prime-power affine erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md): local rank obstruction versus full joint geometry.
- [Beta moment fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): exact fixed-sign moment inequality sharp at constrained profile.

This is a rigorous finite optimization for the Frobenius coefficient variance, not a theorem about Fermat-prime exhaustion or an absolute arithmetic shtuka.
