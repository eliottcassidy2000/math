# Both edge rails have the same first root displacement

The [centered generating function](slack_seminar_centered_edge_generating_function_square_interlacing_20261210.md) yields two interlacing real root rails. For each fixed $i\ge1$:

- The $i$-th positive root of $C_{2n}$ decreases in the interval $(i-1,i)$ to $u_0=i-\tfrac12$.
- Apart from its permanent zero root, the $i$-th positive root of $C_{2n-1}$ decreases in the interval $(i-\tfrac12,i+\tfrac12)$ to $u_0=i$.

In **both** cases the first displacement is
\[
 u_n=u_0+\frac{2u_0}{\pi^{3/2}\sqrt n}+O_i(n^{-1}).
\]
Thus the sine and cosine rails differ in where they anchor, but not in the leading relative drift.

For the even-degree rail the square interval and monotonicity were proved previously. For the odd-degree rail set $u=j+\tfrac12$. The odd part of the numerator, $\sinh((2j+1)\operatorname{arsinh}z)$, is an odd polynomial of degree $2j+1$. Its value at $z=\mathrm i$ is $\mathrm i(-1)^j$. Consequently $C_{2n-1}(j+\tfrac12)$ has sign $(-1)^{n-1+j}$ for $j=0,\ldots,n-1$, proving the intervals. To get monotonicity, use the two consecutive partial sums: at a root of $C_{2n-1}(u)/u$, the sign of $C_{2n+1}(u)/u$ is the sign of the next central factorial $\prod_{j=0}^{n-1}(u^2-(j+\tfrac12)^2)$, opposite its sign at the left endpoint. There is only one root in the interval.

## One coefficient tail controls each drift

Write $E(z)=\exp(2u\,\operatorname{arsinh}z)$ and $e_l=[z^l]E(z)$. Its two-step recurrence gives the products
\[
\begin{aligned}
(-1)^k e_{2k}
 &=-\frac{4^k((k-1)!)^2}{(2k)!}\,u^2
     \prod_{j=1}^{k-1}(1-u^2/j^2),\\
(-1)^k e_{2k+1}
 &=\frac{2u((2k-1)!!)^2}{(2k+1)!}
     \prod_{j=0}^{k-1}(1-4u^2/(2j+1)^2).
\end{aligned}
\]
By the [sine and cosine products](https://dlmf.nist.gov/4.22) and the central-binomial asymptotic, the coefficients on the right are respectively
\[
 -\frac{u\sin(\pi u)}{\sqrt\pi}\,k^{-3/2}+O(k^{-5/2}),\qquad
 \frac{u\cos(\pi u)}{\sqrt\pi}\,k^{-3/2}+O(k^{-5/2}).
\]
These estimates are uniform on a fixed neighborhood of the corresponding limit root: the omitted part of the product gives relative error $O(1/k)$. The alternating partial sums go to $\cos\pi u$ and $\sin\pi u$ by evaluation at $z=\mathrm i$. Subtracting their tails gives
\[
\begin{aligned}
(-1)^n C_{2n}(u)&=\cos(\pi u)+\frac{2u\sin(\pi u)}{\sqrt{\pi n}}+O(n^{-3/2}),\\
(-1)^{n-1} C_{2n-1}(u)&=\sin(\pi u)-\frac{2u\cos(\pi u)}{\sqrt{\pi n}}+O(n^{-3/2}).
\end{aligned}
\]
Expanding at the simple limiting root gives the common displacement above. In unsigned square coordinates the first correction is $4u_0^2/(\pi^{3/2}\sqrt n)$. This links the even truncated-arcsine norm and the odd factorial norm to a precise, shared Archimedean convergence rate.
