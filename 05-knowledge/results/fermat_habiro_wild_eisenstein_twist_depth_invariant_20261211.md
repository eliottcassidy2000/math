# Two wild towers have depth-invariant but unequal Habiro jump laws

The [fixed-field law](./fermat_habiro_fixed_field_jump_haar_law_20261211.md) compared two fields at \(p=3,J=1\). Here are two towers giving the same contrast at every depth and every odd prime. Their normalized distributions do not change with depth, although their absolute ramification grows exponentially. Only a terminal atom differs. This is an ordinary local-field calculation, not a realization result on the analytic Habiro space.

Normalize \(v(p)=1\). Fix an odd prime \(p\), let \(\eta\) be primitive of order \(p\), put \(K=\mathbf Q_p(\eta)\), and write \(b=1/(p-1)\). At level \(J\ge1\), set \(a=b/p^J\) and compare:

* \(F_{\rm Eis}=K(t)\), with \(t^{p^J}=\eta-1\).
* \(F_{\rm diag}=(EU)^{\langle(\sigma,\mathrm{Frob})\rangle}\), where \(E=\mathbf Q_p(\mu_{p^{J+1}})\), \(\sigma\) acts by \(1+p\), and \(U/\mathbf Q_p\) is unramified of degree \(p^J\).

Both are totally ramified of degree \(e=(p-1)p^J\) over \(\mathbf Q_p\), with residue field \(\mathbf F_p\) and exactly \(\mu_p\) in their \(p\)-power roots of unity. A compatible choice of the radicals \(t\) gives one tower, and restriction of the diagonal subgroups gives the other. Sample \(q\) from the Haar shell \(v(q-1)=a\) and set \(D=v(q^{p^{J+1}}-1)-pb\). On each field the common atoms are
\[
 \Pr\!\left(D=\frac{k-1}{p-1}\right)=(1-p^{-1})p^{2-k},
 \qquad k=2,\ldots,p-1.
\]
The remaining mass \(p^{2-p}\) is at **\(1-1/p\)** on the Eisenstein tower and at **\(1\)** on the diagonal tower. Consequently the total variation distance is exactly \(p^{2-p}\); the expectations differ by \(p^{1-p}\). Both are independent of \(J\).

## The missing fraction in the pure Eisenstein tower

Let \(\zeta^{p^J}=\eta\), write \(y=\zeta-1\), so \(v(y)=a\). Then
\[
 t^{p^J}-y^{p^J}=\sum_{k=1}^{p^J-1}\binom{p^J}{k}y^k .
\]
The valuation of the binomial coefficient is \(J-v_p(k)\), using \(\binom{p^J}{k}=(p^J/k)\binom{p^J-1}{k-1}\), whose second factor is prime to \(p\) by \((1+X)^{p^J-1}=\sum_{j=0}^{p^J-1}(-X)^j\bmod p\). Among terms with \(v_p(k)=J-1\) the unique lowest is \(k=p^{J-1}\), of valuation \(1+b/p\). All terms of smaller \(v_p(k)\) have valuation at least 2. The product \(\prod_{\xi\in\mu_{p^J}}(y-t\xi)\) thus has valuation \(1+b/p\).

Any two distinct roots \(t\xi,t\xi'\) have contact valuation at least \((p+1)a\), since the minimum on nontrivial \(\mu_{p^J}\) is \(b/p^{J-1}\). If one contact with \(y\) were at least \((p+1)a\), all would be, and the product valuation would be at least \((p+1)b>1+b/p\). Otherwise all contacts are equal by the ultrametric inequality. Hence
\[
 v(\zeta-(1+t))=\frac{1+b/p}{p^J}
                =(p-1+1/p)a .
\]
This lies outside \(v(F_{\rm Eis}^\times)=a\mathbf Z\), because \(X^{p^J}-(\eta-1)\) is Eisenstein. No point of \(F_{\rm Eis}\) can improve upon \(1+t\): its difference from \(1+t\) would have exactly the displayed nonlattice valuation. This gives the best approximation radius \(R\), and also proves \(\zeta\notin F_{\rm Eis}\), so its cyclotomic depth is 1.

For \(F_{\rm diag}\), the [diagonal trace construction](./fermat_habiro_cyclotomic_jump_rational_spectrum_20261211.md) gives \(R=pa\) exactly. Its field invariants follow from \(F_{\rm diag}U=EU\) and unramified base change, and \(\mu_{p^2}\) is missing because \(F_{\rm diag}\cap E=K\).

In both cases \(a<R\le pa\), the first cyclotomic contact interval. There the jump is \(p^Jx-b\) for best contact \(x\), and the exact shell tail for \(a<x\le R\) is \(p^{2-\lceil x/a\rceil}\) by counting the \(p-1\) distinct balls. Taking differences gives the law. In particular the fields agree on every tail test at jump threshold at most \(1-1/p\); for thresholds strictly above that value through \(1\), only the diagonal tower still has surviving mass. Cauchy's exceptional 3-adic witness branch was a useful cue to isolate the full contribution of a single final set rather than compare only leading terms.

## An independent distinction via the relative different

Over \(K\), the pure Eisenstein tower has different exponent \(Je+p^J-1\), measured by the uniformizer of \(F_{\rm Eis}\), while the diagonal tower has exponent \(Je\). The former follows by evaluating the derivative \(p^Jt^{p^J-1}\). For the latter, pass to \(EU/KU\) by the unramified extension on both sides; transitivity of the different and triviality for the two vertical unramified extensions preserve the exponent. Over \(KU\), the Eisenstein generator \(\zeta-1\) has polynomial \((1+X)^{p^J}-\eta\) with derivative \(p^J\zeta^{p^J-1}\). For the derivative and tower formulas see the [MIT algebraic number theory notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes12.pdf).

The unequal jump laws are not explained by the shared degree, residue size or cyclotomic depth. These two examples also share the entire lower jump law, so recovering the best radius requires measuring the last surviving mass.
