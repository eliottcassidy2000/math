# Inert semilinear Smith transfer: arbitrary-rank exact local automorphism and integral-image counts

This completes the [split two-shore automorphism count](hadamard-split-two-shore-smith-order-all-precision-aut-count-20261223.md) by genuine unramified descent. It extends Shannon's odd-prime minimal-rank last-slope law and Fermat's all-even-slope semilinear module classification to all multiplicities of the classified integral elementary modules.

Let O/Z_p be the unramified quadratic ring with sigma. J is a sigma-semilinear map of an O-free rank r lattice, with J²=c=p^t u, u a base-field unit. In the normal forms, elementary paired Smith exponents are (a,t−a), a<t/2, and if t is even there are middle singleton exponents t/2 with normalized norm-one involution (after unit normalization and descent). Write m_a for multiplicities, m_a=m_(t−a). Put
 F_s(q)=prod_(j=1)^s(1−q^-j),
 E_h=Σ_(i,j) min(h,a_i,a_j,t−a_i,t−a_j),
 M_h=Σ_(h≤a≤t−h)m_a.
An empty interval contributes zero.

**Theorem.** The reduced O-linear endomorphisms commuting with J mod p^h have cardinality p^(h r²+E_h). Their units have order that count times
 F_(M_h)(p²) · prod_(a<t/2, a<h) F_(m_a)(p²) · F_(m_(t/2))(p)^(epsilon),
where epsilon=1 if t is even and h>t/2, otherwise zero (omit the unavailable center).
The exact integral-image order is
 p^(h r²) · prod_(a<t/2) F_(m_a)(p²) · F_(m_(t/2))(p)^(1[t even]).
As in the split case, for h>t/2 their ratio is p^(Σ_(i,j) min(a_i,a_j,t−a_i,t−a_j)). Notice the middle local band now has ONE factor over F_(p²), not two independent factors over F_p. Exact same Smith depth ledger, different involution.

## 1. Base change of the actual endomorphism equations

Extend scalars from Z_p to O. The quadratic ring splits as O⊗O=O⊕O via the two embeddings; semilinearity makes J exchange these two shores, with opposite compositions c. The two-shore Smith form has the given exponents a_i (on the conjugate shore exponents are t−a_i). The endomorphism equations are linear in the base-field coordinates, so their kernel commutes with this flat scalar extension, also at every finite precision. The split formula gives cardinality (p²)^(h r²+E_h) after extension. Since the underlying finite Z_p-module has twice its length after extension as a Z_p-module, the original cardinality is the square root, p^(h r²+E_h). This is a count of actual integral-compatible maps, not independent choices of local conjugators.

The same reasoning on the exact integral kernel gives a free rank-r² Z_p-endomorphism lattice. It injects modulo p^h into the full finite kernel (divide a vanishing pair by p^h in the same frame), hence its image has p^(h r²) total elements.

## 2. The unit factors must be descended, not square-rooted

Work first after extension. For finite precision the reduction image consists of two opposite block-triangular matrices with common same-exponent diagonal blocks for outside exponents and independent middle-band diagonal matrices. Its surjective semisimple diagonal quotient is exactly the product of those full matrix algebras over F_(p²). Invertibility is detected on these factors (the discarded upper or lower triangular entries form a nilpotent kernel in the reduction image).

Galois conjugation exchanges the shores and sends exponent a to t−a. Consequently two outside exponent factors with a<t/2 and t−a descend together to Mat_(m_a)(F_(p²)) as an F_p-algebra. The two independent middle-band factors are exchanged, so together descend to Mat_(M_h)(F_(p²)). If a singleton middle-exponent factor is outside at h>t/2, it is shared between the two shores and fixed by the involution; the normalized semilinear involution descends it to Mat_(m_(t/2))(F_p). This last case is the one where merely taking a formal square root of unit counts would be wrong.

These assertions can be read directly in each paired normal block (J sends x to p^a y and y to c p^-a x), and in a central block use unramified descent to a basis where the normalized involution is sigma up to a scalar unit. The diagonal quotient and its surjection descend by faithful flat Galois descent; all its fibers have the same cardinality. Thus the fraction of units is precisely the product of the listed GL unit fractions, proving the formula for full finite automorphisms. Applying the same argument to the integral endomorphism lattice, where no middle collapse occurs, gives the claimed integral-image fraction. At h>t/2 all fractions cancel and only the stabilized additive Smith excess survives.

## 3. Finite checks

Exact enumeration over O/p^h using basis theta satisfying theta²+theta+1 at p=2 and theta²+1 at p=3. For each rank-two paired block (a,t−a), 0≤a≤t/2, 0≤t≤5; for even t also checked one middle singleton. At p=2,h=1,2 and p=3,h=1, enumerate all O-matrices P, check P J=J sigma(P) and whether det P mod p is nonzero. All 45 parameter checks match BOTH the endomorphism and the unit cardinality.

Example: r=2,t=3,a=(1,2). At h=1 the middle M_h=2, E_h=4, so full group is GL_2(F_(p²)), order p^8 F_2(p²). Integral image has p^4 F_1(p²) units (diagonal leading behavior with a two-dimensional radical over F_p). For h≥2 the excess index is exactly p^4. This illustrates the same delayed conductor but an intrinsically different unit fraction from the split ring.

Example: a singleton t=2a. At h≤a the semilinear J vanishes, so every O-unit is allowed. At h>a the residue diagonal factor becomes F_p^*, even though both full and integral modules remain in the same fixed frame. The exact count is p^(h+min(h,a))·F_1(p or p²) as dictated by the gate.

## Archive crosswalk

- [Split Smith conductor count](hadamard-split-two-shore-smith-order-all-precision-aut-count-20261223.md) is the actual scalar extension, not just a similar formula.
- [All-precision common marked Smith fork](https://github.com/eliottcassidy2000/math/commit/720a7a0ca90222e659698607f46fa96cf5570cb2) and the peers' late mod8/odd-prime gates motivate retaining lengths before reduction.
- [Four-sheet centralizer exact capacity](hadamard-four-sheet-cross-ratio-centralizer-exact-capacity-20261223.md): the semiclassical block lengths and rank now determine a full finite transport group count rather than a maximum bank alone.
- [Integral golden prime-power height-one gluing](hadamard-prime-power-cyclotomic-global-height-one-marked-bank-20261223.md) is a contrasting case with a successful fixed global lift; local observability here counts the missing map degrees exactly.

These are formulas for the reductions of the actual classified integral semilinear modules. Other finite modules not liftable to an integral module are not being classified here. No claimed general arithmetic shtuka construction.
