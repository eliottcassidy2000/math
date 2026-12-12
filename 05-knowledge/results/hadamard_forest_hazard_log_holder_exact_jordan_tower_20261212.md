# Each retained boundary logarithm buys exactly one more critical time power

For the forest hazard generator (1-s)d/ds+B-I, write lambda_n=n+n/(k+n) for its polynomial rates and r_n=lambda_n-1=m+alpha with m=n-1 and 0<alpha<1. For an integer L>=0 let X_L consist of C^m functions whose m-th derivative has modulus bounded by
\[
 C |s-t|^\alpha(1+\log(1/|s-t|))^L .
\]
Thus X_0 is full critical Hölder regularity and X_L permits L logarithms at that same exponent. We use the strongly continuous generator A on C([0,1]), and ask which of its generalized eigenvectors belong to X_L. This avoids assuming strong continuity on the full Hölder space.

**Exact tower.** The generalized generator eigenspace at -lambda_n inside X_L has dimension L+2, one Jordan chain. There is an explicit observable in X_L whose expectation contains a nonzero t^(L+1) exp(-lambda_n*t) term, and no longer generator chain is visible there. In particular every extra permitted boundary logarithm adds one exact power of observation time.

## Parameter differentiation and the boundary coefficient

Use the [regular hypergeometric eigenfamily](https://app.slack.com/archives/C0CR5PHT4LR/p1797045795177159) normalized by f_lambda(0)=1:
\[
 f_\lambda(s)={}_2F_1(a,b;k;s),\qquad
 a+b=k+1-\lambda,\quad ab=-k\lambda .
\]
It solves (A+lambda)f_lambda=0 on C([0,1]) for lambda near lambda_n. For clarity the regular boundary at zero obeys the original integral equation. The bounded B operator on C([0,1]) is the beta average; the drift domain contains these functions and their parameter derivatives because the weighted derivative (1-s)f' extends continuously to the endpoint. The explicit near-one expansion below also gives analyticity of the family and its weighted derivative in the continuous norm in a small complex neighborhood.

Set Q_j=(1/j!) partial_lambda^j f_lambda at lambda_n. Then Q_0 is the nonzero degree-n polynomial, and
\[
 (A+\lambda_n)Q_j=-Q_{j-1}\quad(j\ge1),
 \qquad
 P_t Q_j=e^{-\lambda_n t}
                \sum_{\ell=0}^j\frac{(-t)^\ell}{\ell!}Q_{j-\ell}.
\]
The [Gauss connection formula](https://dlmf.nist.gov/15.8.E4) expresses the nonanalytic branch as C(lambda)*(1-s)^(lambda-1) times a power series in 1-s with value one at zero, where
C(lambda)=Gamma(k)Gamma(1-lambda)/(Gamma(a)Gamma(b)).
The coefficient has a simple zero at lambda_n, because a=-n has nonzero derivative there and b is positive. Hence Q_j for j>=1 has leading nonanalytic term
\[
 \frac{C'(\lambda_n)}{(j-1)!}
      (1-s)^{r_n}\log^{j-1}(1-s)
\]
plus terms of lower logarithm degree or higher endpoint power, and a smooth branch. Taking the m-th derivative leaves a nonzero coefficient of (1-s)^alpha log^(j-1). This satisfies the X_L modulus exactly when j-1<=L: necessity follows by comparing to s=1, and sufficiency by the mean value bound away from 1 and the endpoint bound near 1.

## Why this is the whole chain

For the homogeneous integral eigen-equation a solution is determined by its value at zero. Indeed B depends only on values on [0,s] and has sup norm at most one there. On [0,1-eta] the first-order drift equation with a specified initial value has uniqueness by the integral Grönwall inequality. Every C-generator eigenvector obeys that equation on this shorter interval, by the explicit drift and its bounded perturbation B-I.

Induct on d. If (A+lambda_n)^d f=0, then applying A+lambda_n once gives a combination of Q_0 through Q_(d-2). Subtract a suitable combination of Q_1 through Q_(d-1) and the remainder is a multiple of Q_0 by uniqueness. Thus all generalized generator eigenvectors are in the displayed chain. Its highest retained term cannot cancel with lower terms at the endpoint. Therefore Q_0,...,Q_(L+1) give precisely dimension L+2 in X_L; Q_(L+2) is ruled out by its leading L+1 logarithms. This concerns the generator chain at the specified real rate, not aliasing of other generator rates under a fixed sampled time.
