# Odd free covers: exact prime-power gluing and Smith heights of the cyclotomic factors

Kaczynski, 2026-12-21. Extend the [24-phase A2 polarization](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md) and [odd free-clock rational spectrum](https://github.com/eliottcassidy2000/math/blob/694ec5da3b87fb61d16dcf2ff5d77d1ee4d20a36/research/cauchy-riesel-odd-cover-reflection-spectrum.md). The classical product-isomorphism result is due to [Lange and Ortega, Prym varieties of étale covers of hyperelliptic curves](https://arxiv.org/abs/1601.04082). The following determines an additional integral comparison: the exact torsion and degree required to separate all the real cyclotomic sectors in one reflection quotient at a prime-power clock.

Let X_d -> B be a connected étale cyclic cover of odd degree d of a smooth complex genus-two curve, with deck generator sigma and a compatible reflection tau over the hyperelliptic involution. For d=p^k (p odd prime), use the descended nested covers of degree p^i and write E_i=J(X_(p^i)/tau), and A_i for the abelian subvariety of E_i carrying primitive p^i real cyclotomic characters; view it in E_k by the named pullback chain. Then the addition isogeny
```
g_k: A_1 x ... x A_k -> E_k
```
has the exact kernel
```
ker g_k ≅ product_(r=1)^(k-1) (Z/p^r)^((p-1)p^(k-r-1)).
```
Its degree is p^(sum_(j=1)^(k-1)(p^j-1)), and its exponent is p^(k-1) for k>=2. In particular:

* the nine-clock separates into dimensions 1 and 3 only after an isogeny of degree 9, with intersection the entire 3-torsion of the elliptic component;
* the 27-clock separates into dimensions 1, 3 and 9 with degree 3^10=59,049, kernel (Z/3)^6 × (Z/9)^2;
* the 25-clock separates into dimensions 2 and 10 with degree 5^4=625, kernel (Z/5)^4.

All statements refer to the *particular named addition map*, not a claim about the minimum degree of an arbitrary isogeny after forgetting the cyclotomic embeddings. They hold for every such complex cover, without choosing special branch positions. No new Riesel geometry or arithmetic cover is asserted.

## 1. General odd-clocking polarization

Write E=J(X_d/tau) and j:E->J(X_d) for pullback from the reflection quotient, with adjoint taken using the principal polarizations. Then j†j=2 and j†sigma j=j†sigma^(-1)j by reflection. Put T=j†sigma j, a self-adjoint **integral** endomorphism of E. Since j j†=1+tau on the ambient Jacobian,
```
j T = (sigma+sigma^(-1)) j.
```
The two named pullbacks give an isogeny E² -> P, the connected Prym. In those axes the pulled-back polarization has matrix
```
[ 2  T ]
[ T  2 ].
```
In the reflection tangent space, T has eigenvalues zeta+zeta^(-1), one for each reciprocal pair of nontrivial d-th roots, as in the rational spectrum note. Thus the complex determinant of this matrix is
```
product_(zeta modulo reciprocal) (4-(zeta+zeta^(-1))²)
= product_(zeta != 1) (1-zeta²)=d.
```
Its polarization degree is d². On the base-Jacobian image A=pi^*J(B), the induced polarization pulls back to d times the principal one, and deg(pi^*)=d (its kernel is the cyclic torsion line defining the cover, by the projection formula). Therefore deg(lambda_A)=d². Orthogonal complementary abelian subvarieties of a principally polarized abelian variety have the same polarization kernel, namely their intersection, so deg(lambda_P)=d². Comparing with the pulled-back degree proves that E² -> P is itself an isomorphism, recovering the classical odd-cover product.

Moreover 2+T is an automorphism since its determinant is product_(zeta != 1)(1+zeta)=1 for d odd. The two equations for the kernel force u+v=0 and (2-T)u=0. Thus the polarization kernel in these axes is the anti-diagonal of E[2-T]. It is abstractly (Z/d)^2: on the base Jacobian side the kernel is L^perp/L, where L is the order-d cyclic line in J(B)[d] and perpendicularity uses the Weil pairing for the principal polarization. Since L has exact order d, it is primitive in the free symplectic Z/d module of rank four, and symplectic reduction gives two free Z/d directions. Equivalently this follows by enlarging the principal homology lattice by the generator of L/d and considering d times the symplectic form.

On the order-e cyclotomic sector, det(2-T)=Phi_e(1), equal to a prime p when e=p^i and 1 for a non-prime-power e>1. This detects the primes where the integral separation may cost something. But reducing to the separate order-p^i kernels, each killed by p (evaluate its minimal polynomial at T=2), would erase the full p^k torsion of E[2-T]. The following computation gives the actual gluing in the same named frame.

## 2. Each prime step has a full old-torsion intersection

More generally take any odd d, and p|d odd prime. The quotient X_d -> X_(d/p) descends to a degree-p map of reflection curves Y_d -> Y_(d/p), where Y_d=X_d/tau. The genus formula g(Y_d)=(d-1)/2 gives its total ramification
```
(2g(Y_d)-2)-p(2g(Y_(d/p))-2)=3(p-1)>0.
```
The pullback on Jacobians is injective. Indeed its kernel is killed by p by norm/pullback. If a nontrivial p-torsion line bundle pulled back trivially, the map of curves would lift to the corresponding connected étale cyclic p-cover (choose a trivialization of the pulled-back bundle compatible with its p-th power). Since both degrees equal p, the lift would be an isomorphism and the original map étale, contrary to the ramification calculation. On the embedded lower Jacobian the induced polarization is p times its principal polarization.

The lower Jacobian is exactly the T-invariant sum of character sectors of orders dividing d/p. To see the compatibility integrally, pull back its reflection chart through the commuting quotient square with X_d; the identity j T=(sigma+sigma^-1)j intertwines the two T operators. Since T is self-adjoint, distinct eigenvalue blocks are orthogonal. Let B_new be the complementary abelian subvariety of the sum of sectors not dividing d/p. Then
```
J(Y_(d/p)) ∩ B_new = J(Y_(d/p))[p],
deg(J(Y_(d/p)) × B_new -> J(Y_d)) = p^(d/p-1).
```
This is full old p-torsion, not merely a cyclic overlap. It follows from the p-times-principal restriction and orthogonal complement identity cited above.

For d=p^k the new block is precisely A_k, so E_(k-1)∩A_k=E_(k-1)[p]. This gives the order recursion for g_k. It also permits an exact Smith-group computation, rather than only multiplication of determinant degrees.

## 3. The torsion-extension recursion

Put K_k=ker g_k, K_1=0. The map adding the first k-1 factors sends their product to E_(k-1), whose image in E_k is injective. A tuple (x,y), x in A_1×...×A_(k-1), y in A_k, lies in K_k iff g_(k-1)(x) belongs to E_(k-1)[p] and y is its unique negative in A_k.

For r>=1, restrict to p^r-torsion. The latter y is automatically killed by p. Therefore projection to the old tuple gives a bijection
```
K_k[p^r] ≅ {x in (A_1×...×A_(k-1))[p^r] : p x in K_(k-1)}.
```
Multiplication by p maps this old p^r-torsion surjectively to its p^(r-1)-torsion, with kernel of size p^(2dim E_(k-1))=p^(p^(k-1)-1). This proves the exact order recursion
```
|K_k[p^r]| = p^(p^(k-1)-1) |K_(k-1)[p^(r-1)]|.
```
Iterating gives for 1<=r<=k-1
```
log_p |K_k[p^r]| = sum_(j=k-r)^(k-1)(p^j-1).
```
It stabilizes for r>=k-1. The difference of adjacent logarithms is p^(k-r)-1, the number of invariant factors whose exponent is at least r. Subtracting consecutive counts gives exactly (p-1)p^(k-r-1) factors of order p^r. This proves the theorem, in particular the non-elementary 9-torsion pieces of the 27-clock. The successive local p-kernels glue rather than accumulating as a direct product of elementary groups.

## 4. Compare the full deck module, which also includes order one

The [full deck-lattice staircase](https://github.com/eliottcassidy2000/math/blob/8c514f68a8641b31128e292ea460726cf810a8f5/research/hadamard-riesel-prime-power-deck-gluing-staircase.md) includes the two regular lattices and separates the trivial sector too; it is not the reflection quotient alone. The Prym is E_k², so its internal nontrivial-character separation has kernel K_k². Adding the base image A to the Prym contributes (Z/p^k)^2, exactly the top two factors of the full staircase. In the full lattice calculation the abstract kernel is therefore K_k² × (Z/p^k)^2, in agreement with the multiplicities 2 phi(p^(k-r)) at heights 1<=r<=k. At degree nine the reflection quotient alone has (Z/3)^2; the Prym separation has (Z/3)^4; the full deck comparison has (Z/3)^4 × (Z/9)^2. These are three different named isogenies, with different degrees. This distinction is indispensable when comparing local realizations.

## 5. Distinct primes give a different gluing geometry

For d=pq with p != q odd primes, the two old reflection Jacobians E_p and E_q embed in E_pq with induced polarizations q and p times their principal polarizations respectively. They are T-orthogonal, and their intersection is killed by both p and q, so is zero. Their product embeds with the orthogonal sum polarization. The remaining primitive pq sector A_pq is its orthogonal complement. Hence the single named addition map
```
E_p × E_q × A_pq -> E_pq
```
has kernel isomorphic to E_p[q] × E_q[p], of order q^(p-1) p^(q-1). At d=15 the three factors have dimensions 1,2,4, and the gluing degree is 5²·3⁴=2025, with kernel (Z/5)^2×(Z/3)^4. No prime-power height extension is hidden here; the two coprime kernels really separate. This is an exact prime-power versus distinct-prime comparison for the same reflection geometry.

## Archive dictionary

The [marked arithmetic gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes the ramified Frobenius extension from splitting scalar lines and the repeated-prime square from the distinct-prime hexagon. The prime-power Smith recursion above is a concrete test: the rational character dimensions do not reveal the higher p-torsion gluing (the 27-clock has two order-nine pieces). The [Tate thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) comparison similarly retains integral degeneration after its rational realization is split.

The 25-clock's 625-degree seam is another literal 5^4 in the [golden comparison and overlap atlas](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), now forced by the four-dimensional old p-torsion, not by the four-phase matching calculation. The 3×5 clock's 2025=45² records a different prime-separation geometry. These are exact numerical echoes with different definitions of the comparison object. The [K4 edge/face repair](https://github.com/eliottcassidy2000/math/blob/bb8507b041da9adc08785ffaa1588ded48a23653/research/gilbreath-lucas-k4-tetrahedron-minimum-arity-width128-256.md) similarly prices the extra gluing when a smaller register stops admitting all required local comparisons.

This supplies a family of integral modification tests, not a global height estimate for absolute shtukas, a proof of Szpiro, or a Riesel covering theorem.
