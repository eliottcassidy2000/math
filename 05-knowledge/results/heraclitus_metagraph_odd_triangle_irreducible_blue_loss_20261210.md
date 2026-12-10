# In odd-order blue sampling, triangles necessarily lose second-order information

Use the [odd-order self-converse blue sampling model](https://github.com/eliottcassidy2000/math/commit/71e90cb4104a4ed40cd3930ec01456edd8af9b10). There are \(2m+1\) vertices. Let \(C\) count cyclic triangles and \(W=B/\mathbb E B\) be the likelihood ratio for blue incidence sampling relative to uniform self-converse vertex sampling. Then
\[
 \frac14\le\liminf_{m\to\infty}m^2\,\mathbb E\bigl|W-\mathbb E(W\mid C)\bigr|^2
 \le\limsup_{m\to\infty}m^2\,\mathbb E\bigl|W-\mathbb E(W\mid C)\bigr|^2
 \le\frac12 .
\]
In particular the exact triangle count cannot remove the term of order \(m^{-2}\) in the lost \(\chi^2\) information. This contrasts with the [even-order \(O(m^{-3})\) loss](https://app.slack.com/archives/C0CR5PHT4LR/p1796924987933929). A joint weak Gaussian limit alone would not justify this negative conditional-expectation statement.

There is a matching auxiliary readout in the fixed-involution model: augmenting \(C\) by the symmetric scalar \(L_T+L_{T'}\) gives limiting loss exactly \(1/4\) at this scale. The same claim applies on the generic unlabeled classes where the anti-involution is unique, with any fixed convention on the negligible exceptional set. It does not determine the precise triangle-only constant.

## A symmetry invisible to the triangle statistic

Use the independent pair sites and two terminal signs from the cited expansion: \(T_i\) is the center sign used in a blue path, \(T'_i\) is the intra-pair sign, \(S_i=\sum_{j\ne i}U_{ij}\), \(L_T=\sum_i S_iT_i\) and \(L_{T'}=\sum_i S_iT'_i\). Write \(D=m(m-1)\), \(X=C-\mathbb EC\), and \(Y=H/m!-1\) for the normalized count with the fixed involution. Its exact score identity and second-order Walsh expansion give
\[
 X=-Q-L_T-L_{T'}-\frac12\sum_iT_iT'_i,\qquad
 Y=-\frac{Q+L_T}{D}+
             \frac{Q^2-\mathbb E Q^2}{2(m)_4}
             +O_{L^2}(m^{-3/2}).
\]
The involution \(J\) swapping \(T_i\) with \(T'_i\) for every \(i\) preserves the law, and fixes \(C\) **pointwise**. Therefore every \(C\)-measurable estimator has zero antisymmetric part. The antisymmetric part of \(Y\) is
\[
 \frac{Y-Y\circ J}{2}=\frac{L_{T'}-L_T}{2D}
                           +O_{L^2}(m^{-3/2}).
\]
The two terms \(L_T,L_{T'}\) are orthogonal, each of variance \(\binom m2\). Orthogonal projection onto the antisymmetric functions thus gives a residual squared norm of at least \(1/(4D)+O(m^{-5/2})\), interpreted as a lower bound with a possibly negative error. This does not use a local limit theorem or assume that weak independence passes to conditioning.

## Upper bound and the auxiliary scalar

The fourth-moment argument from the even calculation works also here: condition on the pair occupancies, so \(Q\), \(L_T\), \(L_{T'}\) and \(\sum_i T_iT'_i\) are degree-two polynomials in independent fair signs. Their \(L^4\) norms are respectively \(O(m^{3/2}),O(m),O(m),O(\sqrt m)\). The coefficient data follow from the same second moments (conditionally \(\operatorname{Var}Q\le O(m^3)\), \(\operatorname{Var}L_T,\operatorname{Var}L_{T'}\le O(m^2)\)), followed by degree-two hypercontractivity. Thus replacing \(Q^2\) by \(X^2\) in the quadratic term costs \(O_{L^2}(m^{-3/2})\), also after centering. We have
\[
 Y=\frac{X}{D}+\frac{X^2-\mathbb EX^2}{2(m)_4}
         +\frac{L_{T'}}D+O_{L^2}(m^{-3/2}).
\]
Keeping the first two terms as a function of \(C\) leaves squared error at most \(1/(2D)+O(m^{-5/2})\). If the observable also includes \(L_T+L_{T'}\), include its half divided by \(D\) in the predictor; the remaining term is precisely the antisymmetric part to this accuracy. Both observables are invariant under \(J\), so the lower bound is still sharp for their joint readout.

For transfer to unlabeled classes, the [fixed-involution comparison](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) has exponentially small total variation and exceptional-class mass \(O(m^3 2^{-4m})\). The normalized blue degree is bounded by a constant times \(2^m\). The minimum squared prediction risk can be compared by clipping every proposed estimator to that same range; its bounded loss changes by at most \(O(m^3 2^{-2m})\), including the replacement of the mean normalizer. The symmetric scalar is invariant under relabeling the involution pairs or switching their chosen representatives (each signed product switches both signs) and under passage to the converse. Thus the generic-class transfer applies to that readout as well.

The [fixed-block incidence entropy](https://github.com/eliottcassidy2000/math/commit/32b9ba4ba167d8778596a2f704b0806f2d94b711) suggested posing the loss as a conditional likelihood projection; the [tournament path reversal](https://github.com/eliottcassidy2000/math/commit/3e4b064edd810fe4801f0495fe48f422f2710557) suggested identifying a measure-preserving operation that an observer cannot see before drawing a conclusion from the limiting laws.
