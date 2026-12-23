# Field-free quadratic block decomposition closes the shifted augmentation Smith law

This resolves the remaining local B_i list in our [unrestricted heterogeneous inflation matrix](https://github.com/eliottcassidy2000/math/commit/4c98120f48a8cf2d57e24d289a04f2bfb620a11d), without requiring a field, Jacobi sums, or symmetry group. It extends the field-specific Jacobi-pair formula of Riemann to every doubly regular tournament or conference graph.

Let R=Z_p, p odd. Suppose T is an integral endomorphism of a nonzero free R-lattice, T²=p^f u I, f>=1,u unit. Assume its eigenvalues over an algebraic closure are the two square roots with equal multiplicity (automatic if the polynomial is irreducible over Q_p, or for the augmentation of a conference design). Then T has an integral invariant direct-sum decomposition into rank-two blocks

    [ 0       p^(f-a) u ]
    [ p^a     0         ],   0<=a<=floor(f/2).

Consequently its Smith exponents occur in complementary pairs a,f-a. The multiset of a's is read directly from the Smith exponents below f/2 (for the middle exponent use half its multiplicity). More importantly, for ANY scalar shift s in R with s² != p^f u, the shifted block T+sI has two Smith exponents

    min(a,v_p(s)),    v_p(s²-p^f u)-min(a,v_p(s)).

This says the full shifted Smith profile is determined by the ONE unshifted profile and the actual scalar shift. No choice of chart per shift is needed.

## Constructive common splitting, including the half-height seam

Let a be the minimum valuation of entries of T in any integral basis. Then a<=f/2 by T²=p^f u I. If a<f/2, U=T/p^a is an integral operator with U²=t I, t=p^(f-2a)u divisible by p. Its reduction is a nonzero square-zero map. Choose an actual v such that w=Uv is nonzero modulo p. Then v,w are independent modulo p: if w=c v with c nonzero, U²v would not vanish. They extend to an integral basis, and span a stable block since Uv=w, Uw=t v.

The essential point is a **commuting integral retraction**, not just a stable submodule. Choose an integral functional ψ with ψ(v)=0, ψ(w)=1. Define
    π(x)=ψ(Ux) v + ψ(x) w.
It restricts to identity on span(v,w) and commutes with U, as U²=t I. Therefore ker π is a free invariant lattice complement. Split the two-dimensional block and repeat. Each split removes one of each rational eigenvalue; the remainder retains their equal multiplicities.

If f is odd, no nonzero remainder with minimum valuation >=f/2 exists (all entries would be divisible by p^ceil(f/2), contradiction). If f is even, the final remainder has T=p^(f/2)U, U²=u I with u unit. Polynomial X²-u is separable modulo p. In the nonsplit case the lattice is a free module over the unramified quadratic DVR R[√u]; select a module basis. In the split case Hensel roots give two integral idempotents and free eigensublattices of equal rank. Pair their bases; change basis on each pair by a determinant-unit matrix (2 and the root are units) to the companion block [[0,u],[1,0]]. Multiplying by p^(f/2) gives the asserted middle blocks. Thus the decomposition is entirely integral, independent of any diagonalization over a rational field.

## Application to DRT augmentation and the heterogeneous shift

Let q≡3 mod4 be DRT order, or q≡1 mod4 be a conference graph order. Set ε=-1 for DRT, +1 for graph, c=(q-ε)/4. On augmentation L²−qL+q c I=0. Put T=L−q/2 I. Then T²=ε q/4 I; at each p|q, f=v_p(q), unit u=ε(q/p^f)/4. The equal-multiplicity hypothesis follows from the two nontrivial eigenvalues and trace q(q−1)/2. Also L and T have the same Smith profile: q T^-1 =4ε T is integral, and I+(q/2)T^-1=I+2εT is invertible since T²≡0 mod p. Thus, **take the unshifted augmentation exponent list of L itself**, pair its exponents a,f−a, and for shifted augmentation B=L+δ I substitute
    s=δ+q/2,
    λ=s²-ε q/4=δ²+qδ+qc,
    each pair → (min(a,v_p(δ+q/2)), v_p(λ)-min(a,v_p(δ+q/2))).
Combined with the longest supplying factor removal and m-port R U_p^-1 D_p, the entire heterogeneous critical group now follows without a local B_i Smith calculation at any shift.

At half-height f=2h, v_p(δ)=h, λ/p^f can vanish iff the unit ε(q/p^f) is a square mod p and δ/p^h lies in one of two actual congruence rails. The distinct roots split over Z_p, so beyond this boundary arbitrary high valuation is possible. In that regime each a<=h is retained exactly as the smaller shifted exponent, and all extra valuation appears in the paired larger entry. For a graph q=p^(2h), the rails are δ≡−(q±p^h)/2 mod p^(h+r), as Riemann's [resonance price](https://app.slack.com/archives/C0CR5PHT4LR/p1798015629470079) independently derived. This proof also covers composite nonfield DRT orders, where ε=-1 and the extra unit factor decides whether such resonance exists.

Example Paley(F27) augmentation has exponents 0:7,1:6,2:6,3:7 (one fewer unit and one more q-primary exponent than its full nonzero Laplacian list). Pair into seven (0,3) and six (1,2). At δ=3 (a noncompatible outflow, v3δ=1), λ=δ²+27δ+27*7=279, v3λ=2. Every pair becomes (0,2) or (1,1), respectively, so B profile is 0:7,1:12,2:7. One largest2 factor then enters the actual outer m-port coupling. At δ=9, λ valuation3 and the original profile is restored.

Archive roots: [unrestricted bad-shore matrix](https://github.com/eliottcassidy2000/math/commit/4c98120f48a8cf2d57e24d289a04f2bfb620a11d), [field-free DRT inflation](https://github.com/eliottcassidy2000/math/commit/47a00ddb198a87d7cf1fa963d84dcefaff1161b1), [integral two-sided residual](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). This strengthened same-marked-lift principle is genuine integral module decomposition. It does not prove absolute shtuka or a general assertion about arbitrary matrices with no quadratic relation.
