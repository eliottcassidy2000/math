# Two Witt symbols at every p-power level of the curved Brauer group

2026-12-10. Continue [Fermat's Picard-corrected p-torsion classification](https://github.com/eliottcassidy2000/math/commit/b3f4f4c6453453ed46855aae72201a25fb817fef), for the explicit characteristic-\(p\) curved model only. Set \(X=\operatorname{Spec}(A)\), \(A=R^p\), with Laurent units \(U=u^p\), \(T=t^p\).

**Theorem.** Every cohomological class on \(X\) killed by \(p^m\) is a sum of just two cyclic Artin–Schreier–Witt symbols
\[
 [a,U)_{p^m}+[b,T)_{p^m}, \qquad a,b\in W_m(A).
\]
It has an Azumaya representative of degree \(p^{2m}\) and splits over a finite étale free algebra of rank \(p^{2m}\). This is an upper bound, not a sharpness claim at each precision. Multiplication by \(p\) on \(H^2_{\mathrm{et}}(X,\mathbf G_m)\) is surjective and on \(H^i_{\mathrm{et}}(X,\mathbf G_m)\) is an isomorphism for \(i\ge3\).

## Cohomological consequence of the first layer

In the two sequences of the p-torsion calculation, the additive sheaves of closed forms and of curvature pairs are quasi-coherent on \(X\). Consequently the intervening dlog image \(K\) has \(H^j(X,K)=0\) for all \(j\ge2\). In the remaining exact sequence
\(0\to\mathbf G_{m,X}\to v_*\mathbf G_{m,Y}\to K\to0\), the map on \(\mathbf G_m\)-cohomology identifies with multiplication by \(p\) under Frobenius and the étale-site identification. The long exact sequence thus gives surjectivity at degree two and bijectivity in all higher degrees.

It follows that the p-primary cohomological group is divisible: taking a \(p\)-preimage of an element of order dividing \(p^m\) already gives an element of order dividing \(p^{m+1}\), and multiplication by integers prime to \(p\) is invertible on this primary group. Abstractly it is a direct sum of Prüfer \(p\)-groups with one summand per basis element of the p-torsion ray register modulo the Picard image. This abstract splitting is not asserted to be canonical.

## Explicit induction without choosing a Picard representative

For the symbol conventions, take the finite étale \(\mathbf Z/p^m\)-torsor given by solving \(F(x)-x=a\) in \(W_m\) and the corresponding cyclic crossed product with the specified unit. The equations are triangular and each new Witt coordinate solves a monic Artin–Schreier equation, so the torsor algebra is finite free of rank \(p^m\) even when disconnected. See [Pop's Artin–Schreier–Witt setup](https://annals.math.princeton.edu/wp-content/uploads/annals-v180-n1-p06-p.pdf#page=5). Equivalently the symbol is the cup of the torsor character valued in \(\mathbf Q/\mathbf Z\) and the unit, in the standard cyclic descent convention. In a cocycle description: take rational lifts of the character's values; their coboundary is integral and evaluates on the chosen unit to give the cyclic Brauer cocycle. This shows additivity in the character and compatibility with change of the cyclic group.

For \(m=1\) the two-symbol statement follows from the p-curvature fibers: they are the two commuting cyclic factors, up to the uniform sign choice. Reducing the Witt vector from length \(m\) to \(m-1\) reduces the torsor character modulo \(p^{m-1}\). When the characters are viewed in \(\mathbf Q/\mathbf Z\), that change is exactly multiplication by \(p\), so
\[
 p[a,U)_{p^m}=[\operatorname{trunc}(a),U)_{p^{m-1}}.
\]
Conversely \(V^{m-1}:W_1(A)\to W_m(A)\) induces the inclusion of the order-\(p\) characters (multiplication by \(p^{m-1}\) on the cyclic kernels), so \([V^{m-1}(c),U)_{p^m}=[c,U)_p\). Both identities apply with \(T\) in place of \(U\).

If \(\alpha\) is killed by \(p^m\), apply induction to \(p\alpha\). Lift its two Witt representatives by adjoining a last coordinate, and form their length-\(m\) symbol sum \(\beta\). Now \(\alpha-\beta\) is killed by \(p\). Represent that correction at length one and add its two \(V^{m-1}\)-lifts to the chosen Witt vectors. This gives exactly \(\alpha\). The two corresponding crossed products are Azumaya of degree \(p^m\) apiece, split on their respective torsors. Their tensor product and the fiber product of those torsors give the two promised ranks. The method neither computes \(\operatorname{Pic}(A)/p\) nor supplies a map to Scholze's actual chart.

Archive draws: [star-seam defect closure](https://github.com/eliottcassidy2000/math/commit/d4ed3e31) for correcting the residual after the main lift; [Moore eight-branch tie](https://github.com/eliottcassidy2000/math/commit/816aed3b) for separating choices at a fixed layer from compatibility of the lifted data; [the 24-to-4 Pell clock](https://github.com/eliottcassidy2000/math/commit/a44a3bde) for following the transition rather than comparing the levels only by their cardinality.
