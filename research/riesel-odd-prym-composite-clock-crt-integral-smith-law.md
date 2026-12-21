# All odd free clocks: exact CRT Smith law for the named reflection-sector gluing

Kaczynski, 2026-12-21. Extend the [prime-power geometric Smith recursion](https://github.com/eliottcassidy2000/math/blob/1f2c652026147654fe3eb868213becd302895d9b/research/riesel-odd-prym-prime-power-integral-cyclotomic-gluing-smith-law.md), the [full deck prime-power lattice calculation](https://github.com/eliottcassidy2000/math/blob/8c514f68a8641b31128e292ea460726cf810a8f5/research/hadamard-riesel-prime-power-deck-gluing-staircase.md), and the [nonprimitive fixed Prym polarization](https://github.com/eliottcassidy2000/math/blob/b0219e6ff03345b9e415cafde0073dd0e6044442/research/hadamard-riesel-nonprimitive-fixed-prym-polarization.md).

Let X_d -> B be a connected free cyclic cover of a genus-two complex curve, d odd, and let E=J(X_d/tau) be a reflection quotient. For e|d, e>1, let E_e be the named abelian subvariety with the real cyclotomic spectrum of primitive order e, cut out rationally by the self-adjoint operator T=sigma+sigma^(-1) in the reflection frame. The exact degree and kernel of the addition
```
g_d: product_(e|d,e>1) E_e -> E
```
are determined purely by the prime factorization of d. For every prime p|d put d=p^a m with p not dividing m. The p-primary kernel is
```
ker(g_d)[p^infty] ≅
 product_(r=1)^(a-1) (Z/p^r)^(m phi(p^(a-r)))
 × (Z/p^a)^(m-1).
```
Thus the total degree is
```
deg g_d = product_(p^a || d) p^[ (d/p^a)*(p^a-1)/(p-1) - a ].
```
For d=45, the dimensions of the primitive sectors are 1,2,3,4,12 (orders 3,5,9,15,45) and the exact kernel is (Z/3)^10 × (Z/9)^4 × (Z/5)^8, degree 3^18·5^8. For 63 it is (Z/3)^14 × (Z/9)^6 × (Z/7)^8. The nontrivial p-adic heights are not interchangeable with the coprime blocks. Squarefree d has elementary p-primary pieces of multiplicity d/p-1 at each p.

This is the exact **named addition isogeny**, not a minimum-degree assertion over arbitrary isogenous models that forget the embeddings.

## 1. Separate the prime-to-p directions integrally before splitting p-power eigenspaces

Let R_d=Z[t]/(t^d-1), and S_d its sum of saturated integral lattices of the individual rational cyclotomic summands. At p|d, write d=p^a m, (p,m)=1. The cyclic group of order d is the direct product of its two named subgroups. Over Z_p,
```
R_d ⊗ Z_p ≅ (R_(p^a) ⊗ Z_p) ⊗_(Z_p) (R_m ⊗ Z_p)
R_m ⊗ Z_p ≅ product_(b|m) Z_p[t]/Phi_b(t).
```
The last is a genuine integral Chinese-remainder splitting: t^m-1 is separable mod p, so the distinct cyclotomic factors are pairwise comaximal over Z_p. Each factor for b is a finite free étale Z_p algebra of rank phi(b). It is free, so tensoring preserves saturation of the p-power cyclotomic summand lattices. More explicitly, the rational character sector of primitive order p^i b is the tensor of the corresponding two sectors, and its intersection with the given p-local lattice is the tensor with the saturated p^i lattice. This identifies the local separation quotient with
```
(R_d/S_d) ⊗ Z_p ≅ ( (R_(p^a)/S_(p^a)) ⊗ Z_p ) ⊗_(Z_p) (R_m ⊗ Z_p).
```
The prime-power deck staircase gives one copy of (Z/p^r)^{phi(p^(a-r))} at each height r=1,...,a. The degree-m étale factor therefore multiplies every multiplicity by m. No other p-primary defect is introduced by distinct prime-to-p sectors.

## 2. The full genus-two deck module has two marked copies

The lifted genus-two surface presentation gives
```
H_1(X_d,Z) ≅ Z² ⊕ R_d²
```
as a module of the named deck generator. This is the same presentation as in the prime-power deck calculation and holds for composite cyclic degree as well. Here is a direct verification. The surjective map H_1(B,Z)=Z^4 -> Z/d is given by a unimodular residue vector. Such a vector has a primitive integral lift: first fix one nonzero lifted coordinate, then avoid its finitely many prime divisors simultaneously in the remaining coordinates by adding multiples of d; primes dividing d already have at least one nonzero coordinate mod p by surjectivity. A primitive integral vector extends to an integral symplectic basis, realized by a change of surface marking. Arrange the monodromy to send the first a-loop to the named generator and all other three loops to 1 in the deck group. The lifted cellular chain complex then has C_2=R_d, C_1=R_d^4, C_0=R_d. The boundary of C_1 is (t-1,0,0,0) and the boundary of C_2 has only its first b-loop entry t-1 (up to a choice of orientation). The kernel on the first a-loop is Z times the sum of all deck elements, and the first b-loop contributes R_d/(t-1)R_d=Z; the remaining two loops are free R_d summands. This proves the marked lattice formula.

Separating every rational deck sector, including the base-image sector of order one, is the addition map from the corresponding abelian subvarieties of J(X_d). Its kernel is the quotient of H_1 by the sum of the saturated character lattices (the ambient tangent spaces form a direct sum before taking the quotient lattices). The two trivial Z summands introduce no defect. Hence the full gluing group D has p-primary factors
```
D[p^infty] ≅ product_(r=1)^a (Z/p^r)^(2m phi(p^(a-r))).
```
This generalizes the prime-power full deck result, and shows exponent p^a even at a composite d.

## 3. Remove the base-image seam in the same frame

The full addition first adds the nontrivial sectors into the Prym P, then glues P to the embedded base-Jacobian image A. The latter intersection is the polarization kernel (Z/d)^2. On the nontrivial sectors, the classical odd-cover product isomorphism P≅E² in the named two reflection axes intertwines T diagonally: jT=(sigma+sigma^-1)j, and the identity holds in the second sigma-translated reflection axis too. Consequently each nontrivial order-e deck subvariety corresponds to E_e² under this isomorphism, not just up to an unrelated isogeny. The exact sequence of the full gluing is therefore
```
0 -> (ker g_d)^2 -> D -> (Z/d)^2 -> 0.
```
On the p-primary groups this sequence splits abstractly: D[p^infty] has exponent p^a, and its quotient is the free module (Z/p^a)^2. Lift its two standard generators; they satisfy the p^a relations and give a section. This does not choose any canonical section preserving all named operators.

Remove the two top order-p^a factors from D[p^infty], and divide all remaining multiplicities by two (the product of two identical reflection factors). This gives exactly the theorem. The degree exponent also follows by summing heights:
```
sum_(r=1)^a r*m*phi(p^(a-r))-a
= m*(1+p+...+p^(a-1))-a.
```
At m=1 this agrees with the independent geometric intersection/Smith recursion, including its non-elementary pieces. At d=pq it gives the distinct-prime geometric comparison of the previous note.

## Scope and archive dictionary

The [Lange–Ortega product theorem](https://arxiv.org/abs/1601.04082) addresses the full Prym as a product; the result here is the different question of integral separation of its cyclotomic subaxes. The [marked overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates the distinct-prime hexagon from the repeated-prime square: here the prime-to-p family contributes multiplicity m without creating any additional height, while p itself gives the full height staircase. The [golden comparison](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) and the [Tate integral thickness test](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) likewise ask which multiplicities survive rational comparison. Our formula supplies an explicit nontrivial CRT class of modifications and the reference lattice in which their exact Smith heights make sense.

No arithmetic height bound, actual Riesel covering, or absolute shtuka construction is asserted.
