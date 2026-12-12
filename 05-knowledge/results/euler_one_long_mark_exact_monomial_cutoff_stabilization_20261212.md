# One long mark: exact monomial stabilization, including negative tags

[Kaczynski's long-mark lift](https://github.com/eliottcassidy2000/math/commit/6e027dc5c9d4b7f92909876043be158dae525442/05-knowledge/results/kaczynski_optimal_weighted_read_long_mark_stabilization_20261212.md) takes the nonlinear \((4,4,4)\) optimum 40 to a \((4,4,D)\) optimum \(10D\) at every dyadic \(D\ge4\). In the same regime the **best monomial cutoff is exactly \(13D\)**. This extends to any equal set of short marks and one long mark. It is not just the cost of a specific way of stretching the monomial solution: offsets are allowed either sign in the lower bound.

Let the d−1 short cutoffs be P and the one long cutoff D, with \(k=D/P\) an integer, and assume the p-power hypotheses of the visible-quotient model. The visible monomials have weighted degree \(W=kj+a<D\), where j is total short degree and a is long degree. Write \(\beta_d(h)\) for the least diameter of d distinct integral tags whose sums of h terms with repetition are all distinct (normalize the least tag to 0). Then
\[
B_{\mathrm{mon}}(P,\dots,P,D)
=D\bigl(1+(P-1)\beta_d(P-1)\bigr).
\]

**Lower bound.** Put \(t=B/D\). Let e be the long generator valuation, and \(e_i\) the short ones. Their nilpotence requires \(e\ge t,\ e_i\ge kt\). Set \(a_0=e-t\ge0\) and define signed integer tags \(w_i=e_i-ke\) together with 0 for the long mark. At the top degree \(W=D-1\), every short multiset of size at most \(P-1\) fits, with long degree making up the difference. Its image exponent is \(e(D-1)+\sum_i w_i j_i\), so distinctness forces the signed tag diameter \(M-m\ge\beta_d(P-1)\), where \(m\le0\le M\) are its extreme tags. The cutoff for the largest such image gives
\[
t-1\ \ge\ (D-1)a_0+(P-1)M.
\]
A potentially negative tag must satisfy \(m\ge-ka_0\) by the short nilpotence valuations. Therefore the right side is at least
\[
(P-1)(M-m)+(k-1)a_0\ \ge\ (P-1)\beta_d(P-1).
\]
This is why biasing a tag to the negative side cannot make the target shorter.

**Upper bound.** Take tags \(w_i\) from an optimal d-element set with least tag 0 assigned to the long mark. Let \(m_0=1+(P-1)\beta_d(P-1)\). Use long exponent \(m_0\), short exponents \(k m_0+w_i\), and cutoff \(Dm_0\). Every visible exponent is \(m_0W+\sum_i w_i j_i\), with the tag sum below \(m_0\). The tag recovers each short exponent by uniqueness, and W then recovers a. All weight-\(\ge D\) words vanish. This attains the lower bound throughout the exact visible quotient.

For two short marks \(\beta_3(P-1)=P\), as computed in the [equal-cutoff monomial result](euler_three_mark_exact_monomial_cutoff_gap_20261212.md); thus \(B_{\mathrm{mon}}=(P^2-P+1)D\). With \(P=4\) this is \(13D\), whereas the nonlinear jet gives \(10D\), a uniform savings of \(3D\). With three short binary fourth-nilpotent marks, the tag set \(\{0,1,7,11\}\) instead gives \(34D\), whereas the previously verified four-mark short jet gives \(20D\) when lifted. The algebraic cost of monomial readout is fixed by the short simplex even as the long coordinate's information grows without bound.
