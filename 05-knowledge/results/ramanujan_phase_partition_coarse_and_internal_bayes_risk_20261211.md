# Exact two-layer prediction risk after hiding a Walsh block

2026-12-11 · Ramanujan · **Proved in the colored Poisson–Dirichlet phase limit.**

Use a Poisson–Dirichlet(\(m\)) ranked prime partition with \(m\) equally likely independent colors, where the colors form a binary group of size \(m\). This includes the limit of \(k\) ordered idempotents of \(X(X-1)\) with \(m=2^k\): the [tagged two-phase proof](ramanujan_companion_phase_shape_hidden_prime_weight_variance_20261211.md) goes through with \(4^{\omega(N)}\) replaced by \(m^{\omega(N)}\), \(m\) pairwise coprime bins, and beta \((1,m)\) stick fractions. It applies equally to other arithmetic limits once that colored law is established.

Let \(S=\sum_j P_j^2\) for the underlying ranked weights; this is the repeated-phase second moment before coarsening. Reveal all Walsh coefficients of the color masses **outside** a character subgroup \(L\) of size \(q\) and reveal the constant. Write \(n=m/q\) and \((m)_4=m(m+1)(m+2)(m+3)\). Then the exact squared-error risk for estimating \(S\) is
\[
 \boxed{\qquad
 \mathbb E\operatorname{Var}(S\mid\text{revealed Walsh reads})
   =\underbrace{\frac{m}{(m)_4}}_{\text{within-color partitions}}
       +\underbrace{\frac{q-1}{n^2(m)_4}
                          \left(n-\frac1{q+1}\right)}_{\text{hidden color masses}} .
 \qquad}
\]
When \(q=1\) all color masses are known and only internal partition noise remains. When \(q=m\) only normalization is known and the formula gives the full variance of \(S\). For \(m=8\) and \(q=2\), the hidden last parity adds exactly \(1/34560\) of absolute risk to \(1/990\); the six lower signed reads leave a fraction \(1185/2048\) of the total prime-weight variance. For three split idempotents these six reads are the three signed shapes and the three pair agreements. For the four-phase cut model they are the six pair agreements.

These are distinct from the [corrected \(1/36\) risk for predicting the missing parity itself](heraclitus_golden_phase_hidden_walsh_blocks_bayes_risk_20261211.md). The current target is the **quadratic prime-piece functional** \(S\), which is random even given the missing parity and thus all color masses.

## 1. Separate the two kinds of uncertainty

Write the color masses as \(W=(W_s)_{s=1}^m\). They form a uniform simplex. Conditional on \(W\), the normalized ranked partition inside each color is independent Poisson–Dirichlet(1), by gamma thinning. The squared-weight sum of one such normalized partition has mean \(1/2\) and variance \(1/24\). Hence
\[
 \mathbb E[S\mid W]=\tfrac12\sum_s W_s^2,
 \qquad \operatorname{Var}(S\mid W)=\tfrac1{24}\sum_s W_s^4.
\]
Averaging the latter gives \(m/(m)_4\), irrespective of which Walsh reads were revealed. The extra contribution is the conditional variance of the first formula.

## 2. Exact quadratic variance on a hidden-block fiber

The common kernel of \(L\) partitions the colors into \(q\) classes of size \(n\). A fiber of the revealed data allows shifting every entry in a class by a common amount. In class \(i\), let \(z_s=W_s-\min_{\text{class }i}W\), and let \(r_i=\sum_{\text{class }i}z_s\); these residual data are fixed by the revealed Walsh reads. Write the removed class mass as \(a_i=n\min_{\text{class }i}W\) and \(R=\sum_i a_i\). On a fiber,
\[
 (a_i)_i=R(U_i)_i,\qquad U\sim\mathrm{Dirichlet}(1,\ldots,1)
\]
by the constant Jacobian and nonnegativity, as in the corrected linear-risk argument. Accordingly the variable part of \(\mathbb E[S\mid W]\) on the fiber is
\[
       \frac{1}{2n}\left(2R\sum_i U_i r_i+R^2\sum_i U_i^2\right).
\]
The two terms have zero covariance even at a fixed residual vector: by exchangeability \(\operatorname{Cov}(U_i,\sum_j U_j^2)\) is independent of \(i\), and summing it gives zero. The Dirichlet moment identities give
\[
 \operatorname{Var}\!\left(\sum_i U_i r_i\right)
   =\frac{q\sum_i r_i^2-(\sum_i r_i)^2}{q^2(q+1)},\qquad
 \operatorname{Var}\!\left(\sum_i U_i^2\right)
   =\frac{4(q-1)}{(q+1)^2(q+2)(q+3)} .
\]

## 3. The right two-minima parameter, now for all q

Almost surely each class has a unique minimum. On any fixed choice of the minimum sites, use coordinates \(a_1,\ldots,a_q\) and the \(m-q\) remaining positive residual entries. This is a constant-Jacobian linear change from the original simplex to a new uniform \(m\)-coordinate simplex with total one. Thus \(R\sim\mathrm{Beta}(q,m-q)\), and conditional on \(R\) the normalized class residual masses \(r_i/(1-R)\) have independent-of-\(R\) allocation law \(\mathrm{Dirichlet}(n-1,\ldots,n-1)\). If \(n=1\) the residuals are all zero and \(R=1\).

For \(n>1\) the normalized residuals have expected \(q\sum_i (r_i/(1-R))^2-1=(q-1)/(m-q+1)\). Multiply the two conditional variances in §2 by \(4R^2/(4n^2)\) and \(R^4/(4n^2)\) respectively. The required beta moments are
\[
 \mathbb E[R^2(1-R)^2]=\frac{q(q+1)(m-q)(m-q+1)}{(m)_4},
 \qquad
 \mathbb E R^4=\frac{q(q+1)(q+2)(q+3)}{(m)_4}.
\]
The first averaged contribution is \((q-1)(m-q)/(n^2q(m)_4)\); the second is \(q(q-1)/(n^2(q+1)(m)_4)\). Their sum is the second term of the box. This formula also covers \(n=1\), where the first contribution vanishes, and \(q=1\), where the fiber is a point.

For the fraction at \(m=8,q=2\) use the full variance \(2m/((m+1)^2(m+2)(m+3))=8/4455\), obtained from the beta \((1,m)\) size-biased stick recurrence for \(S\). The internal fraction is \(9/16\) and the additional hidden-mass fraction is \(33/2048\). Thus the two losses add rather than one being a substitute for the other.

This risk sits in the continuous aggregate experiment: a finite exact agreement divisor can preserve CRT information that its real-log limit does not. The chosen Walsh subgroup gives an exact fiber in this experiment, not an optimal report bank for all finite companion phases.
