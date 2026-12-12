# The lower forest endpoint uses a logarithmic stick, not a linear peel

Use the [bounded Lambert forest mark](https://github.com/eliottcassidy2000/math/commit/64e36fe337c252483f1cccfced9d7444eac4d147), in dimensionless units 0<H<e, with concentration k>0. The size-biased first-stick decomposition is
\[
 H=(1-W)Y+WR,\qquad W\sim\mathrm{Beta}(k,1),
\]
where Y is the Lambert angular base value and R is an independent copy of H. All three are independent. The [lower endpoint law](https://github.com/eliottcassidy2000/math/commit/6abfdef50fc54dfd6e881bcddc74ee3a16ed0057) gives Pr(H<=epsilon)~epsilon^k log(1/epsilon)^(k-1).

**Conditional law.** Put L=log(1/epsilon). Given H<=epsilon,
\[
 \left(\frac{\log(1/Y)}L,\ 
       \frac{\log(1/R)}L,\ 
       \frac{WR}{\epsilon}\right)
 \Longrightarrow (A,B,C),
\]
independently, where A has Pareto tail Pr(A>=r)=1/r for r>=1 and B,C both have Beta(k,1) law. In particular H/epsilon converges to C, and log(1/W)/L converges to 1-B. A single angle still takes almost all the stick, but the residual mass now has a random power of epsilon, rather than the linear epsilon scale of the upper endpoint.

## Proof on informative rectangles

For the base mark Y=(sin v/v)exp(v cot v), with v uniform on (0,pi), one has log Y~ -pi/(pi-v) as v tends to pi. Hence Pr(Y<=epsilon^r)~1/(rL), for fixed r>0.

Take fixed 0<a<b<1, 0<d<f<1 and r>1. On the rectangle
\[
 Y\le\epsilon^r,\quad
 \epsilon^b\le R\le\epsilon^a,\quad
 d\le WR/\epsilon\le f
\]
the bound H<=epsilon automatically holds for small epsilon: the first term contributes at most epsilon^r and the second at most f*epsilon. Also W<=f*epsilon^(1-b)<1, so its beta density is available without any truncation at the right endpoint. The probability of this rectangle is the product
\[
 \Pr(Y\le\epsilon^r)\ \epsilon^k(f^k-d^k)
                 \int_{\epsilon^b}^{\epsilon^a} z^{-k}\,dF_H(z).
\]
By integration by parts and the lower endpoint asymptotic, the last integral is (b^k-a^k)L^k(1+o(1)). The boundary terms are of order L^(k-1); the integral of the derivative is k times the integral of t^(k-1) on [aL,bL]. Divide by the endpoint mass epsilon^k L^(k-1). The limiting conditional rectangle probability is
\[
 r^{-1}(b^k-a^k)(f^k-d^k).
\]
These rectangles exhaust mass one as their boundaries approach the edges of the limiting domain; they therefore prove the stated joint convergence and independence. The two further statements follow because Y/epsilon tends to zero in probability and log(1/W)/L=1-log(1/R)/L-log(WR/epsilon)/L.

At the [upper endpoint](https://github.com/eliottcassidy2000/math/commit/975e3765b9666847fb7cbce6c5ba4c498bff75f5) the residual tilt is integrable at the critical Lambert point and the split is an ordinary Dirichlet simplex. At the lower endpoint the formal tilt R^(-k) is not integrable: the truncated tilt spreads the residual across logarithmic scales. The two endpoint exponents thus correspond to different physical decompositions of exactly the same bounded random mean.
