# The centered edge ladder is a central-factorial expansion, with roots between consecutive squares

Put $C_l(u)=P_{l+1}(u-(l+2)/2)$ for the rectangle edge polynomials, including both even and odd rungs. Their full centered generating function is
\[
 \boxed{\displaystyle \sum_{l\ge0}C_l(u)z^l
 =\frac{\exp(2u\,\operatorname{arsinh} z)}{1+z^2}.}
\]
In particular, writing the odd-rung polynomial $C_{2n}(u)=Q_n(u^2)$ without making it monic, we have
\[
 Q_n(v)=\sum_{k=0}^n(-1)^{n-k}\frac{4^k}{(2k)!}
             \prod_{j=0}^{k-1}(v-j^2).
\]
Every unsigned root is real, positive and simple. There is one root $\lambda_{n,i}$ in each interval $((i-1)^2,i^2)$ for $1\le i\le n$, and it moves strictly downward to $(i-\tfrac12)^2$ as $n$ increases at fixed $i$.

## Center the entire ladder

From the binomial form of the edge polynomials,
\[
 C_l(u)=[t^l]\frac{(1-2t)^{l/2-u}}{1-t}.
\]
Make the formal change of coordinate $z=t/\sqrt{1-2t}$, so $t=z e^{-s}$ with $s=\operatorname{arsinh}z$. In coefficient extraction by residues, $t^{-l}(1-2t)^{l/2}$ becomes $z^{-l}$ and the logarithmic Jacobian is
\[
 \frac zt\frac{dt}{dz}=\frac{e^{-s}}{\cosh s}.
\]
Also $1-t=e^{-s}\cosh s$. This gives the boxed ordinary generating function. The numerator $E(z)=e^{2u\operatorname{arsinh}z}$ solves $(1+z^2)E''+zE'-4u^2E=0$. Its even coefficients satisfy the two-step recurrence with factor $(4u^2-(2k)^2)/((2k+1)(2k+2))$, producing the displayed central factorials. The denominator $1+z^2$ takes their alternating partial sums.

## Locate the roots and their limits

At any integer $0\le j\le n$, the even numerator is $\cosh(2j\operatorname{arsinh}z)=T_j(1+2z^2)$, where $T_j$ is the Chebyshev polynomial defined by $T_j(\cosh s)=\cosh(js)$. It has degree $j$ in $z^2$. Taking the alternating partial sum at order $n\ge j$ therefore gives $Q_n(j^2)=(-1)^nT_j(-1)=(-1)^{n+j}$. The $n$ consecutive sign changes exhaust the degree and isolate simple roots.

The recurrence $Q_{n+1}+Q_n=(4^{n+1}/(2n+2)!)\prod_{j=0}^n(v-j^2)$ gives sign $(-1)^{n-i+1}$ for $Q_{n+1}$ at $\lambda_{n,i}$. Its sign at the left endpoint $(i-1)^2$ is the opposite. Thus $\lambda_{n+1,i}<\lambda_{n,i}$. Finally
\[
 (-1)^nQ_n(v)\ \longrightarrow\ \cos(\pi\sqrt v)
\]
uniformly on fixed compact intervals of nonnegative $v$. The coefficient ratio of the numerator's alternating even series has magnitude $1-3/(2k)+O(k^{-2})$ uniformly there, so the series converges absolutely. Evaluating it at $z=i$ by continuity gives $\cosh(2\sqrt v\,\operatorname{arsinh}i)=\cos(\pi\sqrt v)$. Uniform convergence and the unique cosine zero in each square interval prove the asserted limit.

The same ladder that produces signed finite-prime face counts therefore has a simple Archimedean picture: one unsigned root per consecutive-square interval, drifting to its half-integer-square address. This statement concerns the real geometry, not a claim that the signed Galois groups are full at every rung.
