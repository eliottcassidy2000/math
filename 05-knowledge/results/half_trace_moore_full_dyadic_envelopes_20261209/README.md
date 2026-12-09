# The half-trace defect at every dyadic depth

This extends the two archived forms of the mixed direction: [the split rail model](../half_trace_pythagorean_petersen_gluing_20261209.md) and [the elliptic Moore comparison](../half_trace_moore_comparison_projector_20261209/README.md). They use anticommuting I,J with squares (u,v)=(1,1) and (−1,−3) respectively. The same calculation below holds for any anticommuting pair in M2(Q2) with unit squares, provided the two endpoint lattices have the stated overlap index.

## Just halves is a simultaneous parity rule

The additive address line of naturals and strict halves is (1/2)N. The two input labels even and odd become its integer and strict-half rails after division by two. For two integer coordinates the fold ((x+y)/2,(x−y)/2) has exactly those half-coordinate pairs whose numerators have the **same** parity; the norm relation is x²+y²=2(a²+b²). The output half choices are not independent. In the comparison algebra, with W=(J−1)(I−1), the integer carry in two half bits e/2 and f/2 is literally tau((J^e−1)(I^f−1))=ef for tau=tr/2. Only the joint readout detects it.

This is the useful sense in which the two rails fit into a hypotenuse. Evens and odds are not literal orthogonal subspaces, and adjoining halves to the address set neither inverts two in the integral comparison order nor permits quarter-denominator choices. The arithmetic identity (aI+bJ)^2=(u a²+v b²)1 is a separate, literal quadratic identity. It kills the mixed term in the symmetric square; ordered products retain it.

## At depth k exactly one bit is missed, not k bits

Write A=Z2[1,I,J,IJ] and E=End(L0)∩End(L1) for either pair of adjacent endpoint lattices in the cited models. The archived results give E=A+Z2 W/2 with index two. Both reductions at precision 2^k have common kernel
\[
 \frac{A\cap 2^k E}{2^k A}=\frac{2^k E}{2^k A}
      =\mathbb F_2\cdot[2^{k-1}W]
\]
for every k≥1. Indeed the multiplication matrix is zero mod 2^k on each lattice iff its quotient by 2^k lies in the intersection order. Its raw trace is 2^k, invisible at this precision, but tau is 2^(k−1). Thus the two reductions together with one extra high bit of half-trace recover the comparison operator modulo 2^k. Equivalently one may read the raw trace one digit deeper, which is a new observation rather than dividing a lost residue.

No third common stable lattice up to homothety can repair this first-order loss. In both models the residual actions on each endpoint include a nonidentity unipotent, which has a unique invariant line; that line gives exactly the other marked vertex of the lattice edge. To see completeness, scale a full stable lattice M into L0 but not into 2L0. Its reduction is either full (giving M=L0) or the allowed line (giving M⊂L1). Reduce now in L1: a proper stable image lies in the line of 2L0, contradicting the normalization. Hence M=L1 in the second case. In the split model this follows directly from I=diag(1,−1) and J=swap, exchanged by the sum/difference frame. For the elliptic model one may use the old basis (v,Xi v), in which I=[[2,5],[-1,−2]] is nonidentity unipotent mod 2, and the adjacent basis (v,(Xi−1)v/2), in which I reduces to [[1,1],[0,1]]. At either endpoint these unipotents have their unique invariant line.

## What forces the trace, and why the divided projector exists

For any unit squares (u,v), the commutator submodule of A is exactly 2 times the span of I,J,IJ: the three basic commutators are these three times unit multiples of 2. Thus an integral cyclic functional normalized to send the identity to 1 is uniquely tau. At a single level mod 2^k there are eight normalized cyclic alternatives:
\[
 \tau+2^{k-1}(\epsilon_1[I]+\epsilon_2[J]+\epsilon_3[IJ]),\quad \epsilon_i\in\mathbb F_2,
\]
where the bracket reads the corresponding basis coefficient. At k=1 only four of these read the mixed socle element nontrivially. At k≥2 all eight agree on the hidden class 2^(k−1)W. Only tau extends compatibly through all levels, since the correction from the next level always reduces to zero. The trace is forced by integral cyclicity, not by choosing an arbitrary extra sensor.

Put H=W/2 in E. It has trace 1 and determinant (1−u)(1−v)/4. In the split rank-two case that determinant must be even: it is impossible to have both u,v≡3 mod4. Indeed if u≡3, use K=Q2(sqrt(u)). An anticommuting J acts on the rank-one K-space as z↦b·conjugate(z), so J²=v requires v to be a field norm. A unit norm from K is 1 mod4: after exhausting the common power of 2 in its two coordinates, one odd coordinate gives norm 1 mod4 and two odd coordinates give valuation exactly 1, which cannot be corrected to valuation zero by an even rescaling. Thus the 3,3 case is not a split two-lattice model.

For the actual elliptic squares H has characteristic polynomial t²−t+2. The roots h0,h1 lift 0,1 uniquely over Z2 and differ by a unit. Therefore \(P=(H-h_0 1)/(h_1-h_0)\) is an exact integral rank-one projector on both endpoint lattices, not only a residual idempotent. It is not in A because tau(P)=1/2; 2P lies in A and reduces to W, with tau(2P)=1. In the split rail model H itself is already this projector. Thus the shared half-step belongs to the overlap as a map, while its doubled marked version and normalized trace belong to the comparison order. This is a finite arithmetic comparison, not a global absolute shtuka.
