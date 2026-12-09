# Meeting an integer in a marked matrix: simple shadows and the height return

2026-12-09. Follows the [absolute-shtuka boundary test](../absolute_shtuka_integral_research_20261209/README.md), [tournament/elliptic marks](../absolute_shtuka_tournament_elliptic_marks_20261209/README.md), and [Snaky/Collatz swap](../snaky_collatz_elliptic_transport_filters_20261209/README.md). The candidate is a testable principle—**one marked integral lift with arithmetic comparisons plus a height readout**—not a definition claimed to subsume the entire announced program. This note gives a complete rank-two example.

## 1. The same integer operations produce all the prime simple shadows

Use S=[[0,-1],[1,0]], T=[[1,1],[0,1]], R=ST. Projectively S and R have orders 2 and 3, and SR=T. The exponent of T is an integer translation: on the fixed affine line T^m:x↦x+m. Reducing that same frame modulo p^k gives a translation of exact order p^k (the only scalar power is the identity), and the reductions of S,T generate PSL2(Z/p^k). Indeed powers of T give every upper shear, conjugating by S gives every lower shear. A matrix over the local ring has a unit entry in its first column, and Gaussian elimination with these shears and a swap reduces it to a diagonal determinant-one matrix, itself a product of shears. The same argument and CRT permit independently prescribed elementary matrices in each prime-power component for reduction modulo a composite modulus.

At prime level the images of (S,R,SR) have orders (2,3,p). The spherical inequality 1/2+1/3+1/p>1 selects precisely the prime cases p=2,3,5, giving the familiar S3, A4, A5 images. There are still simple PSL2(Fp) images for p≥7, where the corresponding triangle group is hyperbolic, not itself the finite image. The distinction makes A5's dodecahedral/icosahedral role natural without pretending to classify all finite simple groups geometrically.

## 2. The tower has one simple head and a forced chain below it

For p≥5 let G=PSL2(Z/p^k), and K_j its kernel of reduction modulo p^j, 1≤j≤k. Choose the representative near I to identify
\[
 K_j/K_{j+1}\simeq\mathfrak{sl}_2(\mathbb F_p)
\]
additively by I+p^jX ↦ X mod p. Trace zero follows from determinant one. Surjectivity follows by lifting the off-diagonal coordinates and the diagonal unit, or from elementary generators. The action of the prime quotient is the adjoint action. It is irreducible: invariance under conjugation by I+tE and I+tF for all t gives invariance under their linear coefficients ad(E), ad(F), by interpolation of quadratics; hence invariance under ad(H) too. Such a subspace is a Lie ideal, and sl2 in characteristic ≥5 is simple.

Every normal subgroup is G or one of the K_j. If a normal subgroup N lies in K_1 and is nontrivial, choose its first nonzero layer j. Irreducibility forces all of K_j/K_(j+1) in the image of N. Taking p-th powers sends each leading entry X in layer j to the same entry in layer j+1; this follows by the binomial expansion mod p^(j+2) and iterates. Hence N fills every remaining layer and equals K_j by cardinality. If N has nontrivial prime image, simplicity of PSL2(Fp) gives the whole prime image. Commutators with K_1 produce first-layer vectors (Ad(g)−I)X in N∩K_1. They are not all zero, so this contains K_1 by the previous argument and N=G. At k=1 use simplicity directly. In particular a prime-power lift does not produce a new nonabelian simple head. The extra depth is exposed by a marked unipotent order p^k, not by reciting the original simple quotient again.

This is the same kind of separation as in the Tate example: the spectrum/head can agree, while integral depth matters. It is an analogy of readout and filtration, not an identification of a congruence group with a Tate module.

## 3. A sharp local height criterion for a genuine integer in the tower

On the upper unipotent rail, the compatible tower has parameter x∈Z_p, not necessarily x∈Z. Write r_k for the balanced integer representative of x mod p^k. Consecutive r_k differ by a multiple of p^k. If
\[
 \limsup_{k\to\infty}|r_k|/p^k < 1/(p+1),
\]
then eventually |r_(k+1)−r_k|<p^k by the triangle inequality with the two scales, hence all later r_k are literally the same integer. Conversely an integer has limiting ratio zero. The constant is **sharp**, even among rational nonintegers: the p-adic number 1/(p+1) has balanced residues (1−(−p)^k)/(p+1), whose normalized magnitude tends to 1/(p+1). Entrywise this is also a sharp test for an SL2(Z_p) frame to be a genuine SL2(Z) matrix; the determinant of the reconstructed matrix is 1 because it is 1 at every level. Use actual SL2 frames here, not independently chosen projective signs. This is a plain height test, not a substitute for one in the conjectural realization.

Integer generation on every finite quotient does not force such a return. For example a tuple of p-adic unipotent rails indexed by the primes can use different ordinary integers in different components. Every finite collection of its congruences has a common integer solution by CRT, but one integer need not satisfy them all. Even genuine integrality on each separate rail does not ensure one common lift. A cofinal sequence of compatible comparisons with uniformly bounded ordinary representatives would force a single integer by finite pigeonhole and uniqueness. This proves in a rank-two test why an archimedean height readout on the **same frame** is substantive, not an optional check tacked onto local descent.

## 4. What does and does not explain exceptional primes

The [Ogg/Monster comparison](https://celebratio.org/Ogg_AP/article/1157/) uses a different readout: genus zero of the Fricke quotient X0(p)+ (or the all-rational supersingular condition). The simple-head/tangent-layer pattern above applies both at p=23, in the Ogg list, and p=89, outside it. So it does not distinguish those two at the level of that structural pattern. The new distinction is **which global quotient or observable is being tested**. Likewise the [tournament/torsion/Ogg atlas](../torsion_ogg_sporadic_tournament_atlas_20261208.md) must not promote a local 11-rotation or a timing count to a global classification of sporadic groups.

For the absolute-shtuka program, the next use is specific: ask for a comparison that both retains the integral Tate boundary and puts an effective bound on a common lift or section. The arithmetic analogue of “the integer is there” is not that all modular tests have solutions; it is that a single lift survives them with the right height control. Nothing here derives the advertised abc, Roth, or Vojta estimates, nor is it evidence about the authors' unpublished definition.
