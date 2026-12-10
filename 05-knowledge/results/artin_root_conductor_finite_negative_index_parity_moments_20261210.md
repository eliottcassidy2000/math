# A negative-index refinement of the root-conductor Artin window certificate

This extends [Euler's universal short-window conductor comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796868539952189) at \(T=\log(25/4)\), using the [rational parity chart](artin_parity_cauchy_fredholm_rational_certificates_20261210.md). It takes the certified \(0.003\) lower bound for the all-odd absolute-envelope comparison as input. Nothing here assumes any location for the Artin zeros.

Write \(f\in[0,1]\) for the fraction of even gamma factors of an Artin representation, \(R\) for its root conductor, and normalize the window quadratic form by degree. The absolute prime-coefficient envelope and the scalar conductor term imply the form inequality
\[
 \mathcal W \ \ge\ \gamma I-fK_T,\qquad \gamma=0.003+\tfrac12\log(R/23),
\]
on the common form domain. Here \(K_T\) is the positive odd-minus-even parity operator with kernel \(\frac14\operatorname{sech}((t-s)/2)\). The following deductions are conditional only on that previously certified form comparison.

In the centered chart \(u=\tanh((t-T/2)/2)\) the endpoint is exactly \(q=3/7\). Let the moments below be measured against Lebesgue \(du\) **after** applying the unitary coordinate change. Expansion gives
\[
 \langle v,K_T v\rangle=\tfrac12\sum_{j\ge0}|\langle u^j,v\rangle|^2 .
\]

* On the subspace with moments \(0,1\) both zero, the even-sector tail is bounded by \(q^5/[5(1-q^4)]<0.002993\); the odd-sector tail is bounded by \(q^7/[7(1-q^4)]<0.000393\). The sectors are orthogonal for \(K_T\), so use the maximum, not the sum. Thus for \(R\ge23\) and every \(f\) the normalized Artin form is strictly positive on this explicit codimension-two subspace. There are at most two nonpositive eigenvalues, counting multiplicity, in that window.
* Kill only moment \(0\). The even bound is unchanged. The odd bound becomes \(q^3/3+q^7/[7(1-q^4)]<0.026632\). Therefore \(\gamma\ge0.026632 f\) suffices for positivity on a codimension-one subspace, in particular \(R\ge25\) certainly suffices uniformly in \(f\). This means at most one nonpositive eigenvalue. The threshold supplied by this calculation in the wholly even case is \(R>23\exp(2(0.026632-0.003))<24.114\).
* With no constraints, the first two even features have Gram matrix
  \(\left(\begin{smallmatrix}q&q^3/3\\ q^3/3&q^5/5\end{smallmatrix}\right)\).
  Its top eigenvalue is \(<0.430183\), checked by a rational positive determinant and pivot of \(0.430183I-H\). The remaining even trace is at most \(q^9/[9(1-q^4)]\); the odd norm has the previous bound. Hence \(\|K_T\|<0.43025\), improving the Schur row estimate. For instance, \(R\ge55\) suffices for strict positivity uniformly in \(f\); the sufficient continuous threshold for \(f=1\) is below \(54.055\).

The rational Gram bounds concern the archimedean comparison only. In particular \(\mathcal W\) itself need not preserve reflection parity, so no decomposition of the Artin prime terms was used. Positivity on the specified moment-kernel subspaces follows directly from the form inequality; min–max then bounds the nonpositive index of the entire finite-window form. These bounds do not assert positivity in larger windows.
