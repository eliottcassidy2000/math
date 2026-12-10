# The stable Witt module on the actual Habiro scalar affine

Fix an odd prime \(p\). Let \(X=\operatorname{Spec}R\) be the ordinary characteristic-\(p\) scalar affine from the actual analytic Habiro chart, and let \(\kappa_n:H^1(G_{\mathbf Q},\mathbf Z/p^n)\to S_n=H^1_{\rm et}(X,\mathbf Z/p^n)\) be the [compatible scalar comparisons](fermat_actual_habiro_scalar_witt_lifting_gap_20261210.md). Define the stable module \(T=\varprojlim_n S_n\). This is the group of compatible scalar cyclic marks, not a claim identifying \(R\).

**Stable comparison theorem.** The module \(T\) is \(p\)-adically complete, separated, and noncanonically the completed free \(\mathbf Z_p\)-module on a basis of \(S_1\). In particular \(S_n=T/p^nT\), not merely a quotient of the group of towers. Arithmetic contributes just one stable generator, the cyclotomic tower. If its image \(b\in T\) is nonzero, write \(b=p^h b_0\) with \(b_0\) primitive. Its stable cokernel is the completed free module on all but one basis direction, plus a single cyclic summand of order \(p^h\) (zero when \(h=0\)). If \(b=0\) the cokernel is \(T\). The intrinsic height \(h\) is the number of initial scalar truncations killed, without assuming that the scalar mod-\(p\) comparison sees the cyclotomic direction.

## All scalar levels are reductions of the same module

The [Artin–Schreier sequence](https://stacks.math.columbia.edu/tag/0A3J) and affine quasi-coherent acyclicity give \(H^2(X,\mathbf F_p)=0\). Thus each \(S_{n+1}\to S_n\) is surjective by the coefficient sequence with kernel \(\mathbf F_p\), and \(T\to S_n\) is surjective. For \(m,n\ge1\) use
\[
 0\to\mathbf Z/p^m\xrightarrow{p^n}\mathbf Z/p^{m+n}
      \longrightarrow\mathbf Z/p^n\to0 .
\]
The map on \(H^0\) on the right is onto: global finite locally constant functions lift by choosing a set section on the finite coefficient values. Consequently the corresponding \(S_m\) injects into \(S_{m+n}\). A tower with zero \(n\)th component can be divided uniquely at shifted level \(m+n\) using this injection; the divisions are mutually compatible. This proves \(\ker(T\to S_n)=p^n T\).

There is no \(p\)-torsion in \(T\). For a tower annihilated by \(p\), multiplication by \(p\) at level \(m+1\) is the reduction to \(S_m\) followed by the injection just proved. Hence its component at \(m\) vanishes for every \(m\). Now lift any \(\mathbf F_p\)-basis \((u_i)\) of \(S_1\) to \(T\). Expand a tower by taking a finite linear combination at each successive \(p\)-digit and dividing the residual. Completeness gives the expansion, and separatedness plus independence mod \(p\) gives uniqueness. Explicitly the coefficients are \((a_i)\in\mathbf Z_p^I\) with only finitely many \(a_i\notin p^n\mathbf Z_p\) for every \(n\). This is a completed direct sum, not the unrestricted product of coefficients.

## The unique arithmetic line and its scar

By [Kronecker–Weber](https://math.mit.edu/classes/18.785/2015fa/LectureNotes19.pdf), the maximal abelian pro-\(p\) quotient of \(G_{\mathbf Q}\) is the cyclotomic \(\mathbf Z_p\) factor times the product over \(q\ne p\) of finite cyclic \(p\)-parts of \((\mathbf Z/q)^\times\). Any continuous homomorphism from the latter product to \(\mathbf Z_p\) kills each finite factor, hence kills the dense direct sum and is zero. Thus the inverse limit of arithmetic \(H^1(G_{\mathbf Q},\mathbf Z/p^n)\) is \(\mathbf Z_p\chi_{\rm cyc}\). These are classes compatible at *every* level; allowing a new unrelated arithmetic lift at each observed level is not the same comparison.

Apply \(\varprojlim\kappa_n\), sending \(\chi_{\rm cyc}\) to \(b\). For \(b\ne0\), separation gives its finite intrinsic height \(h\); the primitive \(b_0\) can be made the first basis lift above. Quotienting by the arithmetic image kills \(p^h\) times that first basis vector, giving the stated form. At level \(n\) the quotient by **stable arithmetic reductions** is correspondingly a free \(\mathbf Z/p^n\)-module on the complementary directions plus \(\mathbf Z/p^{\min(h,n)}\). This does not describe the cokernel of the full finite-level \(\kappa_n\), which also includes tame arithmetic classes not prolongable indefinitely.

## Conditional countable families with nonarithmetic stable reductions

If \(\ker\kappa_1\) is finite-dimensional, infinitely many distinct primes \(q\equiv1+p\bmod p^2\) give depth-one cyclic marks whose scalar reductions are jointly independent modulo the scalar cyclotomic line. Indeed the finite kernel and cyclotomic line have finite support in the arithmetic direct sum of mod-\(p\) characters. At new primes, the single-site tame characters are independent in its quotient by that support. Lift each scalar image separately to \(T\). Their reductions do not come from any compatible arithmetic tower, and neither does any nonzero finite mod-\(p\) linear combination.

If \(X\) is connected, these lifts define one continuous surjection \(\pi_1(X)^{(p)}\to\prod_{j\ge1}\mathbf Z_p\). For a finite set of coordinates, independence mod \(p\) makes the image surjective mod \(p\), and a closed submodule of a finite \(\mathbf Z_p\)-power with this property is the whole power. Compactness then makes the joint image onto the countable product. Here connectedness is used only for the fundamental-group interpretation. Neither finiteness of \(\ker\kappa_1\) nor the height \(h\) is asserted for the actual chart.
