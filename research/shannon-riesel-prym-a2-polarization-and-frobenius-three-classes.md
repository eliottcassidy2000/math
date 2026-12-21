# The 24-phase Prym has a triangular polarization and a three-class Frobenius read

This continues [Heraclitus's marked Riesel Jacobian split](https://github.com/eliottcassidy2000/math/blob/6155f0695a3d535921374e8887f8be8ddf583fb3/research/heraclitus-riesel-petersen-five-clock-simple-jacobian-and-24-phase-prym.md). The odd étale Prym product is a known theorem ([Lange–Ortega, Prym varieties of étale covers of hyperelliptic curves](https://arxiv.org/abs/1601.04082)). The useful refinements for our tournament dictionary are the exact A2 polarization, its marked discriminant, and the explicit arithmetic read when the three reflection charts are permuted by Frobenius.

## Integral product, not just an isogeny

Work first over an algebraically closed field of characteristic different from 2 and 3. Let π:X→B be an étale cyclic triple cover of a genus-2 curve. Its deck generator σ and lifted hyperelliptic involution τ satisfy τστ=σ⁻¹. Each reflection quotient has genus one; let E=J(X/τ). Put P=(ker Nm_π)^0 ⊂ J(X), and f:E→P the pullback through the degree-two quotient. Both reflection pullbacks land in P. Use the isogeny

    u:E² → P, (a,b) ↦ f(a)+σf(b).

Write † for adjoints with the principal polarizations of J(X), E. Then f†f=[2] and σ†=σ⁻¹. The relation τf=f implies f†σf=f†σ⁻¹f. Since (1+σ+σ²)f=0, twice this common map is −[2]. Hence the pulled-back polarization on E² is exactly

    Q = [[2,−1], [−1,2]].

To see that u has degree one, let A=im π* and L=ker π*⊂J(B)[3], the cyclic subgroup corresponding to the étale cover. The base pullback polarization is 3 times the principal polarization, of degree 3⁴, and π*:J(B)→A has degree 3. Thus the restricted polarization on A has degree 9. Complementary polarized abelian subvarieties of a principally polarized abelian variety have discriminant kernels of the same order, identified by the anti-isometry on their intersection. Here P is A's connected orthogonal complement, so its polarization also has degree 9. On E² the kernel of Q is {(a,2a):3a=0}, of order 9. The degree formula for pullback along u gives deg u=1. This recovers the known odd-cover isomorphism in this case directly.

The lattice Q is the triangular A2 root Gram matrix: its six minimal vectors are ±(1,0), ±(0,1), ±(1,1). In contrast to a product of independent principal elliptic polarizations, its kernel is a live E[3] seam, complementary to L⊥/L⊂J(B)[3]/L. The principal Jacobian is the quotient of A×E² by the graph of their anti-isometry, of order 9. This is an actual gluing constraint, not a count of deck states.

## The three Frobenius classes have different Euler factors

Now suppose the étale triple cover is defined over a finite field k=F_q of characteristic prime to 6. Do NOT assume its three automorphism charts are individually rational. Over the algebraic closure the three reflections are an affine three-point torsor for the cyclic deck group via conjugation. Any pair of reflection quotients is identified by the unique deck rotation carrying one reflection to the other. These identifications compose exactly and are Galois compatible, so the quotient Jacobians descend to one elliptic curve E_0 over k. Equivalently, pick one quotient and use the unique deck rotation to identify each conjugate quotient back with it; the cocycle law follows from uniqueness. Let a=q+1−#E_0(k), and let α,β be its Frobenius eigenvalues.

The three pullback columns f_0,f_1,f_2 satisfy f_0+f_1+f_2=0. Any two give the above integral product. With the descent identifications, Frobenius permutes these columns by its permutation g of the three reflections and acts on their common elliptic source by Frobenius of E_0. Consequently on rational ℓ-adic H¹(P), the Frobenius representation is the tensor of the usual rank-two elliptic representation with the standard two-dimensional representation of g∈S3. In particular:

| reflection permutation | trace on P | characteristic polynomial det(T−F) |
|---|---:|---|
| identity | 2a | (T²−aT+q)² |
| transposition | 0 | T⁴+(2q−a²)T²+q² |
| 3-cycle | −a | T⁴+aT³+(a²−q)T²+aqT+q² |

For a 3-cycle the two standard eigenvalues are ζ₃ and ζ₃²: multiply each of α,β by both and expand. For a transposition the eigenvalues are 1 and −1. Thus even when the geometric Prym is the very same E², its Frobenius report is not always a square. The full genus-four Euler factor multiplies the indicated quartic by the base genus-two Euler factor. The order-9 gluing is invisible rationally away from 3, but not on integral torsion at 3.

In the basis f,σf the deck and reflection matrices are

    σ=[[0,−1],[1,−1]], τ=[[1,−1],[0,−1]].

They preserve Q, act on its E[3] kernel respectively as identity and inversion, and generate the six S3 symmetries. If E has no complex multiplication, all integral polarization-preserving automorphisms of E² are the 12 automorphisms of the triangular root lattice; six act trivially on the seam. The sign of the reflection permutation is therefore the precise action on the discriminant seam. This sharpens the deck-tower forgetful comparison: bare abstract groups do not specify the conjugacy class of arithmetic transport or the integral polarization.

## Scope and archive links

The finite-field statements apply to an arithmetic model of the specified cover, not to a topological phase surface lacking one. They yield no Riesel covering or Fermat-prime bound. The exact triangular form is a literal instance of the user's triangular/hexagonal plane geometry on the elliptic-square side, contrasted with the simple fivefold Jacobian. Three separate archive mechanisms play into the calculation: [signed hexad parity lifts](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_signed_hexad_parity_lifts_20261209/README.md) explain keeping the sign of a named transport, [toothpick/K4 collision marks](https://github.com/eliottcassidy2000/math/blob/main/research/k4-toothpick-chan-pak-and-signed-partner-read.md) illustrate retaining the seam rather than just a coarse count, and [cyclotomic elliptic bridge](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/hn_elliptic_bridge_20261016c.py) motivates keeping the two distinct primitive cubic eigenvalues in the quartic factor.
