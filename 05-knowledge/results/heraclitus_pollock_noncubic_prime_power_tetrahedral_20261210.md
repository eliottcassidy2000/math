# The noncubic tetrahedral prime-power exceptions are finite and explicit

After the [large-base balanced-divisor exclusion](https://github.com/eliottcassidy2000/math/commit/0431e98d) and the [Pell description at cubic exponents](https://github.com/eliottcassidy2000/math/commit/41db24088273630406ea1d9116e6d6bc734041d2), consider $N=p^k$ with $p\ge5$, $k\ge2$ and $3\nmid k$. On **T+T** the exact list is
\[
                       11^2,\quad 13^2,\quad 23^2,\quad 11^4.
\]
On **T+D** only $11^2$ remains, and on **D+D** none remain. This resolves the noncubic exponent lane, not the prime-power values of the cubic-exponent Pell sequence.

## The only possible scales

Write $x,y$ for the depressed coordinates (tetrahedral $x=a+1$, dodecahedral $x=3a-1$). Set $s=x+y,d=|x-y|$, so $24N=s(s^2+3d^2-4)$, $d\le s+2$. At such a positive target $s>0$ and divides $6N$. Write $s=A u$, $A\mid6$, $u=p^e$. When $e=0$, check $A=1,2,3,6$ and the finitely many index pairs $x,y\ge-1$ in the actual families: at $s=6$ the possible positive values are $8,11,20,35,56$ (allowing all $x,y\ge-1$), and at smaller permitted $s$ none is a prime power in the stated range either. For $e\ge1$ the scale bound from $0\le d\le s+2$ is
\[
 \frac{A^3}{24}-\frac{A}{6u^2}
       \le p^{k-3e}
       \le \frac{A^3}{6}+\frac{A^2}{2u}+\frac{A}{3u^2}.
\]
For $A=2$ only exponent zero fits, not our lane. For $A=3$ only $p=5$, exponent one, fits; it gives $3d^2=31u^2+4$, impossible modulo 3. For $A=1$, exponent $-2$ can only be at $p=5$, where $3d^2=4-5^{2(e-1)}$ gives $e=1,k=1$, out of scope. Exponent $-1$ requires $p\le23$. Modulo $p$ it requires 3 square, leaving 11, 13, 23. The resulting equation, with $v=p^{e-1}$, is
\[
                  (3d)^2-3p(24-p)v^2=12.
\]
For $A=6$, exponent two can only be at 5, where $3d^2=64u^2+4$ is impossible mod 3. Exponent one gives $3d^2=(4p-36)u^2+4$: modulo 3 requires $p\equiv2\bmod3$, and modulo $p$ again 3 square. The scale bound gives $11\le p\le37$; only 11 and 23 survive these two tests.

## Close the three Pell equations for $A=1$

Write $D=3p(24-p)$ and $X=3d$, so $D=429$ or 69. In each case there is a seed $\gamma=X_0+\sqrt D$ of norm 12, with $X_0=21$ or 9. The number $\epsilon=\gamma^2/12$ is an integer or half-integer quadratic unit of norm one ($\epsilon=(145+7\sqrt{429})/2$ or $(25+3\sqrt{69})/2$). Multiplication by it preserves the integer norm-12 lattice: $X,v$ have the same parity, and the resulting coordinates do too by the norm equation modulo four.

Multiply any positive norm-12 solution by a power of $\epsilon$, and conjugate if necessary, so that its positive algebraic value lies in $[\sqrt{12},\sqrt{12\epsilon}]$. The coordinate $v$ there is nonnegative and at most one, since the upper endpoint is $\gamma$. It cannot be zero, so the resulting value is $\gamma$. Thus the original positive $v$ is a term
\[
    V_m=\frac{\alpha^m-\alpha^{-m}}{\alpha-\alpha^{-1}},
       \qquad \alpha=\gamma/\sqrt{12}, \quad m\ge1\text{ odd}.
\]
The odd terms have the divisibility property $V_a\mid V_m$ for odd $a\mid m$: the quotient is an even polynomial with integer coefficients in $\alpha^a+\alpha^{-a}$, whose square is $X_a^2/3\in\mathbb Z$ by the norm equation. Put $x=(\alpha+\alpha^{-1})/2$, $y=(\alpha-\alpha^{-1})/2$. In the odd binomial expansion of $V_m$, the term of degree zero in $y^2$ is $m x^{m-1}$. Here $x^2$ is a $p$-adic unit and $y^2$ has valuation one, so $p\mid V_m$ forces $p\mid m$. Moreover the first term of $V_p$ has valuation one and every later term has valuation at least two (binomial divisibility, with the last term having exponent $(p-1)/2$ in $y^2$). Thus $v_p(V_p)=1$. Since $V_p>p$ (already $V_3$ is 146 or 26), it has another prime divisor and cannot divide a pure power of $p$. Therefore $v=1$, yielding exactly the three squares $11^2,13^2,23^2$.

## Close $A=6$

Putting $d=2w$ gives $3w^2=(p-9)u^2+1$. At $p=23$ reduction modulo 7 gives $w^2=5$, impossible. At $p=11$ this is the [tetrahedral Pell equation](https://app.slack.com/archives/C0CR5PHT4LR/p1796935143123879); the coordinate $u$ runs over the odd terms $U_m=(\eta^m-\eta^{-m})/(\eta-\eta^{-1})$, $\eta=\sqrt3+\sqrt2$. The unit $\eta^2=5+2\sqrt6$ has order three modulo 11 (it is not the identity, and $U_3=11$). Thus $11\mid U_m$ exactly when $3\mid m$. For $m=3h$, $U_m/U_3$ reduces to a unit times $h$ mod 11, by the even Chebyshev quotient at $(\eta^3+\eta^{-3})^2=4\bmod11$. If a power of 11 has exponent greater than one this forces $11\mid h$ and hence $U_{11}\mid U_m$, impossible because $U_{11}>1$ and $11\nmid U_{11}$. Therefore $u=11$ and $k=4$.

The actual depressed coordinate pairs are $(9,2)$, $(10,3)$, $(13,10)$ and $(42,24)$ respectively. The only occurrence of a coordinate equal to $2\bmod3$ is the 2 in the first pair, which gives $121=T(8)+D(1)$.
