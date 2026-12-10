# The signed discriminant gains the same square-root factor on both real rails

The [shared gamma tail](slack_seminar_rectangle_edge_uniform_gamma_gap_and_top_roots_20261210.md) makes the root-by-root locking quantitative. The collective discriminant has a simpler answer: **on either full signed rail its real discriminant is \(\Theta(\sqrt N)\) times the discriminant of the exact upper-endpoint grid**. For the unsigned squared roots the exponents differ: one half on the odd rung and one on the even rung. The permanent zero on the latter is what makes the full signed exponents agree.

Here \(N\) is the number of positive roots, \(u_i=b_i-\epsilon_i\) with \(b_i=i+c\), \(c=0\) on the odd rung and \(c=\tfrac12\) on the even rung, and \(1\le i\le N\). Compare the monic polynomials with roots \(u_i^2\) and \(b_i^2\). Set \(k=2c\in\{0,1\}\). The ratio of their discriminants satisfies
\[
\log\frac{\operatorname{Disc}(u_1^2,\ldots,u_N^2)}
               {\operatorname{Disc}(b_1^2,\ldots,b_N^2)}
=\frac{k+1}{2}\log N+O(1).
\]
The same ratios hold after any common rescaling to integer coordinates.

## Root estimates needed for the collective calculation

Put \(R=\sqrt N\). The exact cotangent equation defines a smooth decreasing gap function \(g(u)=\pi^{-1}\arctan(1/B(u))\), where \(B(u)=u\sum A(x+j,u)/\sqrt\pi\) and \(x=N+O(1)\) is the first omitted gamma index. Thus \(\epsilon_i=g(u_i)\) are decreasing. The estimates in the [gamma law](slack_seminar_rectangle_edge_uniform_gamma_gap_and_top_roots_20261210.md) imply
\[
\epsilon_i=\tfrac12+O(i/R)\ (i\le R),\qquad
0\le\epsilon_i\ll e^{-a i^2/N}\ (i\ge R)
\]
for an absolute \(a>0\). For the second, on \(R\le u\le x/2\) restrict the sum to \(x\le t\le2x\), where Stirling bounds \(A(t,u)\gg x^{-3/2}\exp(u^2/(2x))\); above \(x/2\) use monotonicity of \(B\).

We also have \(|\epsilon_i-\epsilon_j|\ll |i-j|/R\). Indeed \(g'(u)=-B'(u)/(\pi(1+B(u)^2))\). The logarithmic derivative of each gamma term is \(\psi(t+u)-\psi(t-u)\), bounded by \(O(u/x)\) for \(u\le x/2\), and by \(O(\log x)\) past that point, as \(t-u\ge1\) in the slot range. These follow by integrating \(\psi'(v)\ll1/v+1/v^2\). For \(u\le R\), \(B(u)\ll u/R\) gives \(|g'|\ll R^{-1}\). Above \(R\), the lower growth bound for \(B\) absorbs the logarithmic derivative and gives the same estimate. Finally \(u_j-u_i\le j-i+1/2\). In particular,
\[
\sum_i\epsilon_i=O(R),\qquad
\sum_i i\epsilon_i=O(N),\qquad
\sum_i \epsilon_i/i=\tfrac14\log N+O(1).
\]

## Two factors of each squared gap

For \(i<j\), factor the ratio of squared-root gaps as
\[
\frac{u_j^2-u_i^2}{b_j^2-b_i^2}
 =\left(1+\frac{\epsilon_i-\epsilon_j}{j-i}\right)
  \left(1-\frac{\epsilon_i+\epsilon_j}{i+j+k}\right).
\]
The linear term of twice the summed logarithm is \(2\sum_i\epsilon_i C_i\), where
\[
C_i=H_{N-i}-H_{i-1}-H_{N+i+k}+H_{i+k}+\frac1{2i+k}.
\]
For \(i\le N/2\), this equals
\[
\frac{k+3/2}{i}+O\!\left(i^{-2}+\frac{i+1}{N}\right).
\]
The remaining \(i\)'s have exponentially small gap. Thus the linear contribution is \((k/2+3/4)\log N+O(1)\).

The plus-factor quadratic remainder is bounded:
\[
\sum_{i<j}\left(\frac{\epsilon_i-\epsilon_j}{j-i}\right)^2=O(1).
\]
For a gap \(l=j-i\le R\), the largest difference is \(O(l/R)\) and the sum of differences is \(O(l)\) by monotonicity, giving \(O(1/R)\) after division by \(l^2\). For \(l>R\), bound the sum of squared differences by \(O(\sum_i\epsilon_i)=O(R)\) and sum \(R/l^2\).

For the minus factor the cubic remainder is summable, but the quadratic term really contributes:
\[
-\sum_{i<j}\frac{(\epsilon_i+\epsilon_j)^2}{(i+j+k)^2}
 =-\tfrac14\log N+O(1).
\]
When \(i,j\le R\), replace the numerator by 1 at total cost \(O(1)\), using its deviation \(O((i+j)/R)\). The resulting sum is \(\tfrac12\log R+O(1)\) by grouping pairs by \(i+j\). Pairs with \(j>R\) contribute only \(O(1)\) by the Gaussian bound and \(\sum_i\epsilon_i^2=O(R)\). Subtracting from the linear term proves the unsigned exponent.

For the signed pairs \(\pm u_i\), the discriminant ratio is the square of the unsigned ratio times \(\prod_i(u_i/b_i)^2\). The latter has log \(-\tfrac12\log N+O(1)\). On the even rung restore the permanent root zero: this multiplies the ratio by \(\prod_i(u_i/b_i)^4\), contributing another \(-\log N+O(1)\). The resulting exponent is one half on **both** full signed rails.

This is a real-size statement, not a factorization of the integer discriminant or a prediction for its square class. It isolates a collective boundary effect: the two ways of reading each gap cancel the broad linear drift, and retaining or dropping the permanently marked zero changes the surviving power of the order.
