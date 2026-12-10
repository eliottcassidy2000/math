# Isolate the two-edge response inside the mixed second Camion difference

The [top-even Mahler formula](slack_seminar_camion_top_even_mahller_heat_flow_20261210.md) reads disjoint pairs. The quadratic **base** response of the second difference sees one more configuration. This separates it from the transport terms in the [numeric residual](slack_seminar_camion_third_digit_small_control_20261210.md).

Fix $p\ge5$, $m\ge5$, $\tau=p-1$, and vary the base as $a=\omega(2)(1+pt)$ with $t\in\mathbb Z_p$. Define $D_a(n)$ by replacing 2 with $a$ in both the tournament total-count series and the circulant subtraction. Let $a_2^{[t]}(m)$ be the second normalized $l$-difference of $D_a(m+\tau l)$. Work modulo $p^3$ in this base family. Put
\[
\begin{aligned}
 Z_3(s)&=s![x^s]\frac{3T'''(x)}{T(x)^2},\\
 Z_4(s)&=s![x^s]\left(\frac{3T^{(4)}(x)}{T(x)^2}
           -\frac{6(T''(x))^2}{T(x)^3}\right),
\end{aligned}
\]
with divided-power coefficients and the original base-2 total series $T$. Then
\[
 [t^2]\,a_2^{[t]}(m)\equiv p^2
 \left((m-2)Z_3(m-3)+\binom{m-2}{2}Z_4(m-4)
 -[m\text{ odd}]\frac{2^{(m-1)/2}}4\right)\pmod {p^3}.
\]
The notation $[t^2]$ means the coefficient of the degree-at-most-two polynomial representing this family modulo $p^3$. No division by a potentially zero Fermat quotient is needed.

**Proof.** At order $(pt)^2$ the total series marks two distinct unordered pairs. A triple of incident endpoints contributes $3\binom n3$ possibilities; four disjoint endpoints contribute $3\binom n4$. Thus the second coefficient of the total series is $x^3 A'''/2+x^4 A^{(4)}/8$, where $A=T_{\omega(2)}$. Its first coefficient is $x^2 A''/2$. Inversion to the strong series gives
\[
 \frac{x^3}{3!}\frac{3A'''}{A^2}
 +\frac{x^4}{4!}\left(\frac{3A^{(4)}}{A^2}
                         -\frac{6(A'')^2}{A^3}\right)
\]
in the $p^2t^2$ term. Along the normalized $l$ progression the residual shifted Hurwitz coefficients are constant mod $p$, by the same unit-node argument as the archived first curvature; $m-4\ge1$ removes nonunit nodes. The second difference of $\binom{m-l}{r}$ at zero is $\binom{m-2}{r-2}$. This gives the two displayed statistics, with $A\equiv T\bmod p$. The circulant term is absent for even $m$. For odd $m$ its order-$p^2t^2$ term is the constant Teichmüller weight times $\binom{(m-1+\tau l)/2}{2}$, whose second difference is $\tau^2/4\equiv1/4$. Subtract it to finish.

Thus the top fourth difference sees only the matching statistic $Z_4$, but the second-difference base response sees $Z_3$ as well. The base-zero and base-linear terms are separate transport data. Equivalently, evaluations at $t=0,1,2$ isolate the response with $(a_2^{[2]}-2a_2^{[1]}+a_2^{[0]})/(2p^2)\bmod p$; those evaluations cannot confuse the mixed terms with a Bernoulli correction.
