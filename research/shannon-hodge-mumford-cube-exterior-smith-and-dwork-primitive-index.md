# The split Mumford wedge is a cube edge lattice: exact Smith defects, with a Dwork comparison

Shannon, 2026-12-21. The user linked [Experiments on the Hodge conjecture beyond CM](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM) and Zheng's [Dwork preprint](https://hexagonmath.org/pdf/2612.04681v1). The former uses independent contractions in three two-dimensional standard factors of a Mumford fourfold, giving two exceptional rational directions on its square; the latter uses signed modification chains, including a rank-five primitive exterior square of the rank-four quintic variation. The following elementary calculation gives a common **integral comparison in split tensor charts**. It does not assert that either preprint's rational algebraic cycles generate the actual integral Hodge lattice, or that the two varieties' lattices are isometric.

## 1. Cube pair chart, all tensor depths

Let E_i=Z² with a marked basis, H=⊗_{i=1}^k E_i, and L=Λ²H. Basis vertices of H are binary words of length k. Basis elements of L are unordered pairs of distinct cube vertices, with a chosen sign for their wedge. In H⊗H swap the two entries in coordinate i, holding the other coordinates fixed. This commutes with total swap and preserves the integral symmetric submodule (the kernel of the exterior quotient), so defines an involution s_i on L. The product of all s_i is −I.

Split the wedge basis into blocks indexed by the nonempty subset D of coordinates where the two vertices differ, and by their common values away from D. For |D|=d there are 2^(k−d) blocks of dimension 2^(d−1). On each choose the wedge sign by forcing the first differing coordinate of the first vertex to be zero. The remaining d−1 swaps act by regular translation of F2^(d−1); the first swap is minus the product of the rest. Swaps outside D are identity.

Hence primitive simultaneous eigenvectors in this block are the Walsh characters, and the sum of their integral eigenlattices is the column lattice of the order-2^(d−1) Walsh matrix. Its Smith factors are 2^j with multiplicity binom(d−1,j), 0≤j≤d−1: the basic [[1,1],[1,−1]] is integrally equivalent to diag(1,2), and tensoring unimodular equivalences proves the claim. Across the entire exterior square, the multiplicity of 2^j is
    Σ_(d=j+1)^k binom(k,d) 2^(k−d) binom(d−1,j).
The total logarithmic index is 2^(k−2) [ (k−2) 2^(k−1)+1 ] for k≥2; it is zero at k=1. Only the prime 2 occurs. This calculation uses primitive eigenvectors and exact lattice inclusion rather than dividing projected vectors by powers of two.

## 2. The three-factor Mumford chart

For k=3 the 28 exterior coordinates split geometrically as 12 cube edges, 12 face diagonals, and 4 body diagonals. Rationally the four sign sectors have dimensions 9,9,9,1: one alternating factor and two symmetric factors in each of the three nine-dimensional sectors, and three alternating factors in the single line. This is exactly the exterior decomposition for the split standard representation of SL2³.

The 12 edge coordinates need no gluing; the six two-dimensional face blocks each contribute Z/2; the body block contributes (Z/2)^2⊕Z/4. Thus if L_ch is the direct sum of the four primitive eigenlattices,
       L/L_ch ≅ (Z/2)^8 ⊕ Z/4,  index 1024.

Give each E_i its standard unimodular alternating form and H the product form (alternating because k=3). The contraction Λ²H→Z vanishes on the three nine-dimensional sectors and on all non-body coordinates. On the body block it is a signed sum of four entries. Its primitive invariant bivector Ω is the corresponding all-three-negative Walsh column, up to orientation. Contraction(Ω)=±4. Therefore the invariant-line plus primitive-kernel split alone costs Z/4, and **the three eigenlattices inside the rank-27 primitive part cost exactly (Z/2)^8**. Proof: the body Walsh cokernel maps onto Z/4 by contraction modulo 4; since its abstract group is Z/4⊕(Z/2)^2, the kernel is (Z/2)^2. Include the six face blocks. This gives a literal 3×9=27 register and eight binary gluing bits, not merely matching the numbers 3,8,9,27.

## 3. Integral scalar projectors and the two exceptional axes

Over Q let a scalar operator on the four rational sectors have eigenvalues (a0,a1,a2,a3), with a0 on the invariant line. If it preserves L, each a_i is an integer, by applying it to a primitive integral eigenvector. In a face block the matrix in physical coordinates is H2 diag(ai,aj) H2/2, so the three a1,a2,a3 must have the same parity. On the body block it is H4 diag(a0,a1,a2,a3) H4/4 (up to row/column signs and permutation); integrality is exactly divisibility of all four Walsh sums by 4. Equivalently
       all a_i have the same parity, and Σ a_i ≡0 mod 4.
The implication follows by subtracting Walsh sums (twice every pair sum); the converse is immediate. The sublattice of scalar tuples has index 16 in Z^4, with Smith quotient (Z/2)^2⊕Z/4.

On the rank-27 primitive kernel alone, the scalar triples preserving the integral kernel are precisely
       a1≡a2≡a3 mod 2.
Necessity comes from face blocks. Sufficiency follows by choosing a0 with the same parity and a0+Σai≡0 mod4, so the full operator preserves L. Modulo common scalar operators, the two exceptional difference axes have image 2Z⊕2Z in Z² using (a1−a3,a2−a3). This is an exact split-chart *endomorphism* lattice test. The paper's H²⊗H² rational exceptional classes are related to these rational projectors by polarization; to identify their geometric integral cycle classes one must transport through the actual corestriction and cohomology lattices and verify the correspondence denominators. No such transport is assumed here.

## 4. Dwork primitive exterior square in a symplectic chart

For a rank-2g unimodular symplectic lattice, choose symplectic pairs e_i,f_i. Write c:Λ²H→Z for contraction with the form, Ω=Σe_i∧f_i. Then c is onto and c(Ω)=g. Thus
       Λ²H/(ker c + ZΩ) ≅ Z/g.
For the rank-four, g=2 chart of the Dwork quintic's varying part, the six exterior coordinates split rationally as primitive rank five plus a line, with a Z/2 integral defect in a unimodular symplectic chart. More generally, in a nonunimodular lattice with elementary alternating factors d_i>0, set D=lcm(d_i), d=gcd(d_i). The primitive inverse-form bivector is Ω'=Σ(D/d_i)e_i∧f_i, whose coefficients have gcd1; c has image d Z and c(Ω')=gD. The exact quotient is Z/(gD/d). Thus polarization elementary divisors are essential on the *actual* Dwork invariant sublattice. Zheng's geometric support and finite-dimensionality claims are at the motivic/rational level where stated; a split model does not infer an integral geometric correspondence.

## 5. Archive connections and significance

- [Eight-plane Zeckendorf/Ferrers marked split-line cube](./eight-plane-zeckendorf-ferrers-marked-split-line-cube.md) and [eight-plane Walsh lattice](./hodge-eight-plane-walsh-lattice-and-saturation-bound.md) also keep the named binary characters rather than just dimensions. Here the cube is the literal tensor basis, and the wedge pair's support D determines its Walsh depth; we are not identifying those eight algebraic planes with these eight basis vectors.
- [Riesel A2 Prym polarization](./shannon-riesel-prym-a2-polarization-and-frobenius-three-classes.md) has genuinely nontrivial 3-primary gluing. The present split tensor calculation instead isolates 2-primary gluing by exact elementary divisors; thus it indicates what one would need to check when transporting from a split conjugate chart to a common integral rational model.
- [Tournament metric lifts](../07-reflections/tournament-analysis-metric-lifts-s23.md) motivate distinguishing edges from full pair coordinates. The cube has 12 true edges but 28 pairs; the additional face/body diagonals carry all the gluing defect, even though the rational Hodge calculation merely sees representation dimensions.

This is a precise shared local invariant calculation in the linear models of the two linked sources, rather than a new proof of their geometric cycle construction or the general Hodge conjecture. 
