# Localize critical-balance Pollock coverage to short intervals and prescribed index residues

2026-12-10. Extend [Cauchy's \(X^{8/9-\epsilon}\) mean-value collision estimate](https://github.com/eliottcassidy2000/math/commit/5aba79778bcd17988e0cc7a6c8d9d700ff315214) from the whole dyadic interval to much shorter intervals and congruence-restricted indices.

**Theorem.** Fix an integer \(m\ge1\) and five arbitrary parameter residues \(a_i\bmod m\). For any interval \(I\subset[X,2X]\) of length \(Y\ge X^{5/6}\), there are
\[
 \gg_{m,\epsilon} YX^{-1/9-\epsilon}
\]
distinct represented integers **in that interval**, with five distinct positive tetrahedral indices \(6x_i-1\), \(x_i\equiv a_i\bmod m\), each summand within \(O_m(X^{5/6})\) of the equal split. In particular the represented integers lie in the specified residue \(\sum_i(36a_i^3-a_i)\bmod m\). Any class with an evident local choice of five residues is covered in this quantitative sense. No pointwise or density-one statement is made.

## Choose centers and control the actual integers

Put \(P=X^{1/3}\), \(R=P^{1/2}\), \(F(x)=36x^3-x\). Choose a class \(b\bmod m\) for \(M\), and the fixed bounded integer \(S\in[0,m-1]\) congruent to \(\sum_i(a_i-b)\). Use offset tuples \(y\) with \(|y_i|\le\eta R\), \(y_i\equiv a_i-b\bmod m\), \(\sum y_i=S\), and distinct entries. Their number is \(\gg_m R^4\): choose the first four in a small interior box, solve for the last, and remove the \(O(R^3)\) equality hyperplanes. For each \(M\equiv b\bmod m\) the total is
\[
 N_M(y)=B(M)+108M Q(y)+36C(y),\qquad
 B(M)=5F(M)+(108M^2-1)S,
\]
with \(Q=\sum y_i^2,\ C=\sum y_i^3\). By taking \(\eta\) small, the increments are nonnegative and smaller than a fixed fraction of the gap \(B(M+1)-B(M)\asymp P^2\). Indeed \(|C|\le\eta RQ\) and \(Q\le5\eta^2R^2\). Thus centers contribute disjoint integer bands. Choose those centers for which \(B(M)\) lies in the middle half of \(I\), with \(M\) in its indicated residue class. The bands lie within \(I\) for large \(X\), and the number \(L\) of centers is \(\asymp_m Y/P^2\ge c_m R\). The stated balance follows because every \(F(M+y_i)\) differs from \(F(M)\) by \(O(P^2R)\) and \(N_M(y)/5-F(M)=O_m(P^2)\).

## The localized energy

More generally let \(\mathcal M\) be a finite bank of centers near \(P\), and suppose the same offset box and offset sum are used for all. For a collision with \(h=Q(y)-Q(z)\ne0\), one has \(C(y)-C(z)=-3Mh\) and \(|h|\ll R\). Translate both tuples by the same integer \(v\) in an interval of length \(\asymp R\) making all translated variables positive and \(O(R)\). Their differences of power sums are now
\[
 0,\qquad h,\qquad -3(M-v)h .
\]
The common first sum \(S+5v\) recovers \(v\); then \(h\) and the third difference recover \(M\). Thus the lifting is injective over the original pairs, centers and translations. There are \(O(R)\) choices of \(h\) and at most \(|\mathcal M-[v_{\min},v_{\max}]|\) values of \(M-v\). At each pair of these parameters [Wooley, Theorem 1.3](https://arxiv.org/pdf/2202.14003#page=2) with degree three, moment \(s=5\) and first nonzero difference in degree two gives \(O_\epsilon(R^{14/3+\epsilon})\) solutions, uniformly in the right-hand side. Divide by the number of translations to obtain
\[
 E_{\rm off}(\mathcal M)\ll_\epsilon
 R^{14/3+\epsilon}|\mathcal M-[v_{\min},v_{\max}]|.
\]
The common-moment energy per center is \(O_\epsilon(R^{4+\epsilon})\) by the usual homogeneous cubic mean-value bound after the same translation and recovery of \(v\).

For the chosen progression of centers the thickened support has size \(O_m(L+R)=O_m(L)\). Total energy is thus \(O_{m,\epsilon}(L R^{14/3+\epsilon})\). The total tuple count is \(\gg_m LR^4\). Cauchy–Schwarz across the disjoint bands produces \(\gg_{m,\epsilon} L R^{10/3-\epsilon}\) distinct integers, which is the claimed bound after substituting \(L\asymp_m Y/P^2\). The enlargement term also identifies why arbitrary widely separated centers are not interchangeable with one local window in this proof.

Archive draws: [Moore partial-flag transport](https://github.com/eliottcassidy2000/math/commit/1ea98cba) for keeping named congruence data through the projection; [signed rectangle reduction](https://github.com/eliottcassidy2000/math/commit/718b5d1c) for separating geometric support size from multiplicity; [quadratic-twist transfer](https://github.com/eliottcassidy2000/math/commit/76673c6e) for applying one uniform bound after restriction to arbitrary marked residue choices.
