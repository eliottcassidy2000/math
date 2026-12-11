# A sharp path bound for broad quota covariance, with the first leakage

December 11, 2026 · Fermat. Based on [Nemenyi's separated logistic fronts](https://github.com/eliottcassidy2000/math/blob/4279d20458997232e1a1c63d68789c92b0748ef5/05-knowledge/results/nemenyi_broad_multistate_large_beta_entropy_interactions_20261211.md). This concerns the continuum model. The covariance identity below is valid at every parameter in its range, not merely where the poles are real.

Give states \(0,1,\ldots,d\) odds \(c_i x^{-\lambda_i}\) with \(c_0=1,\ 0=\lambda_0<1<\lambda_1<\cdots<\lambda_d\); let \(P_i(x)\) be their probabilities, \(Q_i=\int P_i\,dx\) for \(i\ge1\), and \(H\) the log-activity covariance. Let \(T\) be the path Laplacian grounded at 0, with conductance on \((k-1,k)\)
\[
 w_k=\frac{\sum_{j=k}^d Q_j}{\lambda_k-\lambda_{k-1}} .
\]
Then \(0<H\preceq T\), and the kernel of \(T-H\) is exactly the line through \((\lambda_1,\ldots,\lambda_d)\). In particular only the dilation-weighted budget has unchanged variance. The bound is sharp: for \(\lambda_j=\beta j\) and unit quotas, the path is the large-\(\beta\) limit of \(\beta H\) after multiplying its conductances by \(\beta\).

## Every long edge pays a contrast penalty

Put \(J_{ij}=\int P_i P_j\,dx\) for \(i<j\). The grounded complete graph of conductances \(J_{ij}\) has Dirichlet form \(y^\top H y=\sum_{i<j}J_{ij}(y_j-y_i)^2\), with \(y_0=0\). Dilating in \(x\), or shifting \(\log c_j\) by \(h\lambda_j\), multiplies all quotas by \(e^h\). Thus \(H\lambda=Q\). Sum rows across the cut \(\{k,\ldots,d\}\) to get
\[
 \sum_{i<k\le j}(\lambda_j-\lambda_i)J_{ij}=\sum_{j\ge k}Q_j .
\]
Substitute this exactly in the path form. The difference is
\[
 y^\top(T-H)y=\sum_{i<j}J_{ij}
  \left[(\lambda_j-\lambda_i)
   \sum_{k=i+1}^j\frac{(y_k-y_{k-1})^2}{\lambda_k-\lambda_{k-1}}
    -(y_j-y_i)^2\right].
\]
Each bracket is nonnegative by weighted Cauchy–Schwarz. It vanishes for a one-step edge. Since \(J_{0d}>0\), equality forces all increments per unit exponent to agree. Positive definiteness of \(H\) follows from all the \(J_{0j}>0\). The identity also gives \(H^{-1}\succeq T^{-1}\) for the inverse susceptibility. No conjecture about arithmetic data is needed.

## The first correction is one rank-one mode

[Nemenyi's concurrent covariance note](https://github.com/eliottcassidy2000/math/blob/c6f66a8ad705b94d938a8f6e17b8406573350491/05-knowledge/results/nemenyi_broad_multistate_covariance_path_rank_one_20261211.md) independently obtains this same rank-one and determinant asymptotic and refines the leading conductance to \(R(1-(2d-1)/\beta)\), with exponential remainder. The result particular to this note is the exact path bound and equality characterization at all positive quotas and arbitrary increasing exponents in the stated range.

Let \(d\ge2\) be fixed and \(R=((d-1)/d)^\beta\). Under unit quotas with \(\lambda_j=\beta j\), as \(\beta\to\infty\) one has
\[
 y^\top(T-H)y=R(2y_1-y_2)^2+o_d(R)\|y\|^2,
 \qquad
 \det H=\frac{d!}{\beta^d}
 \left[1-\beta R\left(\frac1d+\frac1{d-1}\right)+o_d(\beta R)\right].
\]
Use the centers \(a_k\) from Nemenyi's separation, increasing to \(1,\ldots,d\). At fixed \(x\), \(P_j\) is the distribution of the count of independent Bernoulli credits with means \(L_k=a_k^\beta/(a_k^\beta+x^\beta)\). Let \(r_{kl}=(a_k/a_l)^\beta\). For \(k<l\),
\[
 L_k(1-L_l)=\frac{r_{kl}}{1-r_{kl}}(L_l-L_k).
\]
Its integral is \(o_d(R)\) for every pair except \((d-1,d)\), because \(\int(L_l-L_k)=O_d(1)\) and the normalized centers are \(k+O_d(R)\). The last ratio satisfies \(r_{d-1,d}/R\to1\).

To locate nonadjacent covariance entries draw two independent configurations \(S,T'\) at the same \(x\), with counts \(i,j\), \(j-i\ge2\). Then at least two indices are in \(T'\setminus S\). Any two, \(k<l\), witness the cross-copy inversion \(\{k\in T',l\notin S\}\), whose probability is \(L_k(1-L_l)\). Outside the union of cross-copy inversions other than the last pair, \(T'\setminus S\) is exactly the last pair. The count gap then forces \(S\subset T'\), and any earlier index in \(T'\) would give another cross-copy inversion because \(d\notin S\). Therefore the only surviving nonadjacent event is \(S=\varnothing,\ T'=\{d-1,d\}\). It follows that all nonadjacent \(J_{ij}\) other than \(J_{02}\) sum to \(o_d(R)\). For \(J_{02}\), the retained event has probability
\[
 L_{d-1}(1-L_d)\,L_d(1-L_{d-1})\prod_{k<d-1}(1-L_k)^2.
\]
After division by \(r_{d-1,d}\) this converges to the indicator of \(d-1<x<d\). The quotient is bounded by \(L_d/(1-r_{d-1,d})\), uniformly integrable since the centers stay bounded and \(\beta\) eventually exceeds two. Thus \(J_{02}\sim R\). In the difference identity its bracket is \((2y_1-y_2)^2\), proving the rank-one correction. In increment coordinates \(T\) is diagonal with weights \((d-k+1)/\beta\) and the rank-one form is the square of the first increment minus the second. Factoring out \(T\) therefore gives the determinant correction stated above.

The limiting inverse is explicit:
\[
 (T^{-1})_{ij}=\beta\sum_{k=1}^{\min(i,j)}\frac{1}{d-k+1}.
\]
This path description retains the vacancy, which is exactly where the largest nonadjacent leak starts. Numerical checks for \(d=2,3,4,5\) and \(\beta=12,18,26,36\), independently integrating the overlap after solving the quotas, agreed on every exact cut to \(1.2\cdot10^{-15}\); quotas agreed within \(1.8\cdot10^{-10}\). The ratios \(J_{02}/R\) at \(\beta=36\) were about .917, .861, .806, .754 respectively; the other nonadjacent overlaps divided by \(R\) decreased with \(\beta\) in each replay. The proof is asymptotic with fixed \(d\); those ratios are not uniform estimates for growing \(d\). Neither an arithmetic transfer nor a statement about a hidden first-power maximum is asserted.
