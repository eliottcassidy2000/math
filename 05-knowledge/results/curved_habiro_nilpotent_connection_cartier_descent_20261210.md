# Cartier descent with nilpotent coefficients on the curved Habiro model

2026-12-10. [Gauss's curved Habiro result](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615) forbids outgoing f-adic maps but gives a continuous Frobenius residue decomposition. Its constant-coefficient Cartier calculation extends to an exact categorical descent with nilpotent coefficients, without introducing an outgoing adic map. This is in the explicit curved support model, not the analytic Gestalt or a shtuka over Spec(Z).

Let R=R_f over k=F_p, A=Fr(R)⊂R, using the topology on A inherited from R. Thus R=⊕_(0≤i,j<p) u^i t^j A topologically. Let D_u,D_t be the continuous log derivations. They commute, kill A and satisfy D_u^p=D_u, D_t^p=D_t. Give finite projective modules their finite-projective topology (as continuous matrix-idempotent summands of a finite free module).

**Theorem.** Continuous integrable logarithmic connections on finite projective R-modules whose two coordinate p-curvatures are nilpotent form a tensor category equivalent to finite projective A-modules with two commuting nilpotent A-linear endomorphisms. For a module M the invariant over A is not ordinarily its horizontal kernel: it is the simultaneous generalized **zero** residue of the two connection operators. The log-cohomology is computed entirely by the two nilpotent endomorphisms there. Zero p-curvature is ordinary horizontal descent.

## 1. The residual marked module

Write ∇u,∇t for connection operators, with ∇i(rm)=D_i(r)m+r∇i(m) and [∇u,∇t]=0. Since D_i kills A these are continuous A-linear endomorphisms. The coordinate p-curvature here is Ψ_i=∇i^p−∇i, which is R-linear by the Leibniz rule in characteristic p.

Take s with Ψ_i^s=0 for both i. The polynomial \((z^p-z)^s=\prod_{a\in\mathbb F_p}(z-a)^s\) annihilates ∇i. Its factors are pairwise comaximal over F_p. The Chinese remainder idempotents, evaluated at the two commuting operators, give a continuous decomposition into
\[
       M_{a,b}=\ker(\nabla_u-a)^s\cap\ker(\nabla_t-b)^s.
\]
These are closed topological A-module summands and finite projective over A: M is finite projective over R and R finite free over A. By the Leibniz rule, multiplication by \(u^i t^j\) carries \(M_{0,0}\) continuously and bijectively to \(M_{\bar i,\bar j}\), with inverse given by the inverse monomial. Thus if H=M_(0,0), multiplication gives the topological reconstruction \(R\otimes_A H\simeq M\), with no gluing choices. All projectors are independent of the choice of sufficiently large s, since the generalized eigenspaces are.

The restricted operators \(N_u,N_t\) on H commute and are nilpotent. Under reconstruction the connection acts as \(D_i\otimes1+1\otimes N_i\); conversely any such commuting nilpotents give an integrable connection with p-curvatures \(1\otimes(N_i^p-N_i)\), again nilpotent, and generalized zero residue H. The nilpotence index of \(N_i^p-N_i\) equals that of \(N_i\), since \(N_i^{p-1}-1\) is invertible. Equivariant maps preserve generalized residues, hence this proves full faithfulness and the inverse constructions. For tensor products the offsets add modulo p and the restrictions on \(H\otimes_A H'\) are \(N_i\otimes1+1\otimes N'_i\), still commuting nilpotents; the reconstructed tensor connections agree. If Ψ_i=0 then each N_i=0; on that subcategory H is exactly the simultaneous horizontal kernel.

## 2. Twisted Cartier complex

On the log de Rham complex the connection differential is the Koszul cochain differential for \(\nabla_u,\nabla_t\). On the (a,b) residue summand the two operators are \(a+N_u\) and \(b+N_t\). If a≠0 the first is invertible by a finite geometric series, and contraction in its direction followed by its inverse is a continuous homotopy to zero. If a=0 and b≠0 use the second. Thus there is a continuous deformation retraction of complexes onto the simple A-linear complex
\[
       H \xrightarrow{(N_u,N_t)} H^2
          \xrightarrow{(-N_t,N_u)} H.
\]
There is no assertion that all images in this last complex are closed for arbitrary nilpotent coefficients. With zero p-curvature the remaining differential is zero, so boundaries of the original complex are closed and the cohomology is \(H\otimes_k\bigwedge^\bullet(k\,d\log u\oplus k\,d\log t)\) topologically. In particular the positive descent survives exactly at the level of the marked coefficient module, despite the negative theorem about outgoing scalar charts.
