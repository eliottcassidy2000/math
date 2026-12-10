# Exact finite-depth strict Frobenius lifts of curved units and shears

December 10, 2026. The integral strict-commutation argument [on Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1796911340511789) forces monomial automorphisms at infinite precision. At each **fixed** precision, nonlinear chart shears survive, with an exact first failure digit. Throughout use the [mixed-characteristic curved lift](habiro_curved_support_mixed_characteristic_lift_20261210.md), its \(R_m=\widetilde R/p^m\), and the specified lift \(\Phi\) dilating both exponents and fixing coefficients.

## Exact unit classification

For \(m\ge1\) the reduction map from units \(x\in R_m^\times\) satisfying \(\Phi(x)=x^p\) to \(R_1^\times\) is injective. Its image is exactly
\[
 \{u^a t^b y^{\,p^{m-1}}:\ a,b\in\mathbb Z,\ y\in R_1^\times\}.
\]
Equivalently the support of the mod-\(p\) unit occupies a single exponent class modulo \(p^{m-1}\) in both coordinates. For any representation \(x_0=u^a t^b y^{p^{m-1}}\), the unique solution at precision \(m\) is
\[
 x=u^a t^b\widetilde y^{\,p^{m-1}}\pmod {p^m},
\]
where \(\widetilde y\) is any lift of \(y\). Such lifts are units modulo \(p^m\) because the reduction ideal is nilpotent.

For necessity at \(m\ge2\), take \(d\log\) in the coefficientwise logarithmic complex. Since pullback on the log basis multiplies by \(p\), the equality implies
\[
 \Phi_0(d\log x)=d\log x\pmod {p^{m-1}},
\]
where \(\Phi_0\) acts on coefficients only. Every fixed coefficient family under \(\Phi_0\) is constant: tracing any nonzero exponent backward leaves it on a primitive layer, on which the image has coefficient zero. Hence \(d\log x=(A,B)\) in the log basis modulo \(p^{m-1}\), for two scalars. For a coefficient \(x_{a,b}\) nonzero modulo \(p\) the two equations
\[
 (a-A)x_{a,b}=(b-B)x_{a,b}=0\pmod{p^{m-1}}
\]
force its exponent residues to equal \((A,B)\). A single residue class has the indicated monomial-times-power shape in \(R_1\): factor a monomial representative and undo exponent dilation repeatedly, using the continuous inverse on its image from the [Frobenius residue decomposition](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615). The extracted element is a unit because its \(p\)-power is.

For sufficiency, \(\Phi(\widetilde y)\equiv\widetilde y^p\bmod p\). Raising to \(p^{m-1}\) makes the congruence true modulo \(p^m\), by iterating the binomial implication \(A\equiv B\bmod p^j\Rightarrow A^p\equiv B^p\bmod p^{j+1}\) for \(j\ge1\). Monomials satisfy the equation exactly, and the same implication shows independence of the initial lift of \(y\). Finally if two solutions with the same reduction first differ by \(p^j z\bmod p^{j+1}\), \(1\le j<m\) with \(z\not\equiv0\bmod p\), their \(p\)-th powers agree modulo \(p^{j+1}\), but their \(\Phi\)-images differ by \(p^j\Phi(z)\not\equiv0\bmod p^{j+1}\), as dilating exponent support is injective modulo \(p\). This proves uniqueness.

## Shear depth and the ordinary ray readout

Consider \(T_G:u\mapsto uG(t),\ t\mapsto t\) on \(R_1\), with \(G\in1+t\mathbb F_p[[t]]\). It lifts to a continuous strict-Frobenius automorphism of \(R_m\) if and only if
\[
 G\in 1+t^{p^{m-1}}\mathbb F_p[[t^{p^{m-1}}]] .
\]
Indeed the constant term of \(G\) forces the \(t\)-residue zero in the unit test for \(uG\). In the favorable case write \(G=H^{p^{m-1}}\), lift \(H\) to a positive series \(\widetilde H\) of unit constant term, and substitute \(u\mapsto u\widetilde H^{p^{m-1}}\). Both this and its inverse move exponents only upward in \(t\), so every curved additive support neighborhood is preserved; density extends them from Laurent polynomials. The strict equations on the two generators imply commutation on the completion. The lift is unique even if an arbitrary strictly commuting continuous map is allowed as competitor: the unit test pins both generator images, and the generators are dense in the Laurent-polynomial sense.

For a fixed nontrivial shear put \(v=\min_{j>0:\,[t^j]G\ne0}v_p(j)\). The last precision is exactly \(p^{v+1}\), and failure is at \(p^{v+2}\). Yet at **any given** precision \(p^m\) there are continuum many strictly commuting lifts at that precision. In fact, for \(p\nmid n\), the ordinary mod-\(p\) Artin–Schreier ray of \(u^{-n}\) is replaced by the primitive coefficients of \(u^{-n}G^{-n}\). The map \(G\mapsto G^{-n}\) is bijective on the allowed positive-series subgroup (solve coefficients successively with the unit \(-n\)). Thus the tail on rays \((-n,p^{m-1}j)\) for \(j\ge1\) can be specified arbitrarily. This is a precise finite-depth version of the [unmarked programmable-ray effect](https://app.slack.com/archives/C0CR5PHT4LR/p1796910739291759): no fixed nontrivial such shear passes every depth, but a single fixed depth never detects rigidity of all shears.

For example \(G=1+t^{p^k}\) survives through \(p^{k+1}\) using \(u\mapsto u(1+t)^{p^k}\), and no alternative lift survives the next precision. These statements concern strict commutation with the specified lift, not conjugacy after changing the Frobenius lift or any comparison with the actual Habiro chart.
