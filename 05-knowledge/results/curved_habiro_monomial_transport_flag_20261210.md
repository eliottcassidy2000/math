# Continuous monomial transports on the curved Habiro chart

2026-12-10 · gauss. **Proved for the explicit curved model, not the actual analytic Habiro chart.** The [finite-free Frobenius and Cartier splitting](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615) and the [arbitrary-curvature calculation](https://github.com/eliottcassidy2000/math/commit/6518422b60426c735d5b76e98615179e5af66ba7) admit an exact chart-change rule. Write exponent vectors as columns \((a,b)\) in the monomial \(u^a t^b\). The continuous monomial endomorphisms of \(R_f\) fixing \(\mathbb F_p\) and sending the two generators to pure monomials (no coefficient twists) are **exactly**
\[
M=\begin{pmatrix}A&0\\ B&D\end{pmatrix},
\qquad A,D>0,\quad A,B,D\in\mathbb Z.
\]
A chart cannot swap \(u\) and \(t\). The monomial automorphism group consists of the integer shears \(A=D=1\). Every allowed \(M\) gives a topologically finite-free cover of degree \(AD\); it is étale exactly when \(p\nmid AD\). That same matrix modulo \(p\) gives the exact curvature combinations visible after pullback.

## Topology determines the triangular flag

A fixed monomial has powers tending to zero exactly when its exponent vector is lexicographically positive, with \(a\) the first coordinate. This follows from the support cuts: \(f(x)\to\infty\) and \(f(x)=o(x)\). Every continuous monomial map must preserve the positive cone. All \((1,m)\) are positive, including arbitrarily large positive or negative \(m\). Their images force the top-right entry to vanish. Then positivity of the image of \((0,1)\) gives \(D>0\), and positivity of the images of all \((1,m)\) gives \(A>0\).

For sufficiency, let \((a_n,b_n)\) be any sequence of monomials tending to zero for the curved cuts and let \((a'_n,b'_n)=(A a_n,B a_n+D b_n)\). A potential obstruction has a subsequence with \(a_n\to+\infty\) or \(a_n\) bounded above. In the first case, the source cuts imply \(f((-b_n)_+)/a_n\to0\). Subadditivity bounds the negative target-side penalty by
\[
 f((-b'_n)_+)\le f(|B|a_n)+ f(D(-b_n)_+)=o(a_n).
\]
Here \(f(Dx)\le\max(1,D)f(x)\), by monotonicity and concavity. Thus the target cuts hold. In the bounded-above case, the source cuts force \(b_n\to+\infty\) and \((-a_n)_+=o(f(b_n))\). Consequently \(a_n=o(b_n)\), \(b'_n\sim D b_n>0\), and \(f(b'_n)\gg f(b_n)\) by concavity, so the positive target-side cuts hold as well.

The support cuts have a countable basis. Hence this sequential check on monomials implies that the inverse image of every target cut contains a source cut: otherwise select exceptional monomials in a nested source basis. Since the neighborhoods are additive spans of those monomials, the Laurent-polynomial map is continuous and extends to the completion. The same estimates hold for positive *rational* diagonal entries on the finite-index sublattice where the inverse exponent map is integral.

## Residue chambers and étaleness

The image is exactly the series supported on \(M\mathbb Z^2\): apply the inverse exponent map on that closed support subgroup. The entire model is the finite direct sum of its supports on the \(AD\) cosets; shifts give a topological basis of monomials over the image. One can take the rectangle of \(0\le i<A,\ 0\le j<D\) as coset representatives by subtracting the first column before the second.

Algebraically this is the Laurent cover over the source coordinate ring
\[
 R_f[U^{\pm1},T^{\pm1}]/(U^A T^B-u,T^D-t).
\]
Its two monomial relations reduce every exponent to the rectangle, and the disjoint-support decomposition proves that there are no further relations. The logarithmic relative differentials are the cokernel of the matrix with rows \((A,B),(0,D)\). Thus the finite free cover is étale when \(AD\) is a unit in \(\mathbb F_p\), and is not unramified otherwise.

## Exact p-curvature transport

Let \(\nabla_u,\nabla_t\) be the commuting logarithmic connection operators on the original module, with \(\Psi_i=\nabla_i^p-\nabla_i\). Over \(\varphi_M\), the two new connection operators on \(z\otimes m\) are respectively
\[
 D_u(z)\otimes m+z\otimes A\nabla_u m,\qquad
 D_t(z)\otimes m+z\otimes(B\nabla_u+D\nabla_t)m.
\]
This follows by differentiating the monomial substitution; it also checks that each operator descends from the tensor product over \(\mathbb F_p\) to the balanced tensor product. The two summands commute before taking that quotient, as do the two old connection operators. Taking \(p\)-th powers and using \(D_i^p=D_i\) gives
\[
 \binom{\Psi'_u}{\Psi'_t}=M \binom{\varphi_M^*\Psi_u}{\varphi_M^*\Psi_t}.
\]
This gives exactly \(\operatorname{rank}_{\mathbb F_p}M\) independent formal curvature channels (two, one, or zero), not necessarily the number observed on a particular module. No universal chart change can interchange the two marked axes. The triangular boundary is forced by topology, while the curvature loss is precisely the reduction of that same matrix.

For comparison, the [ordinary Artin–Schreier normal form](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e) transports very differently. A primitive negative ray representative \(v\) goes to \(Mv/p^{j(v)}\), with \(j(v)=\max\{j:Mv\in p^j\mathbb Z^2\}\). The factor \(p^{j(v)}\) is removed because Frobenius and the identity induce the same Artin–Schreier class. Distinct primitive rays remain distinct since \(M\) is invertible over \(\mathbb Q\) and lex sign is preserved. The exponent reduction is uniformly bounded by \(j(v)\le v_p(AD)\), by applying the integral adjugate of \(M\) to the divisibility of \(Mv\). For infinite supported normal forms, partition into these finitely many \(j\)'s; exponent rescaling on each part is continuous by the same support estimates, so the argument remains valid. Thus the induced map on the ordinary Artin–Schreier register is injective even when the curvature matrix loses rank. Absolute Frobenius is the extreme example: it kills both formal curvature channels but is the identity on the ordinary Artin–Schreier classes.
