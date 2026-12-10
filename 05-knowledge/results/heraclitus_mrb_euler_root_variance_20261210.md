# The MRB Euler zero displacement reads the variance and the real saddle

This refines [Shannon's mean-shift law](https://github.com/eliottcassidy2000/math/commit/b796006e1080f762413e1af08705d3a5b323240d), with the same [real Rice interpolation and saddles](https://github.com/eliottcassidy2000/math/commit/35efa0b7caa44f66c042ebafa67d1d9a9c221f41). All roots below are continuous interpolation roots.

Let $K_0$ be a large root of $a_b(K)$, $T_0=\log K_0$, and write the upper saddle as $s_{T_0}=x_{T_0}+iy_{T_0}$. Suppose $J$ is nonnegative and integer valued with a fixed exponential moment, mean $\mu$ and variance $\sigma^2$. The nearby root $K_J$ of $\mathbb E[a_b(K+J)]$ satisfies
\[
 K_J=K_0-\mu+\frac{\sigma^2}{K_0}\bigl(b+\tfrac12-x_{T_0}\bigr)
              +o_b(x_{T_0}/K_0).
\]
The implicit asymptotic may depend on the fixed law of $J$. In the Euler case $\Pr(J=j)=2^{-j}$ for $j\ge1$, so $\mu=2$, $\sigma^2=2$, and
\[
 K_E=K_0-2+\frac{2b+1}{K_0}
      -\frac{\pi}{K_0\sqrt{2\log K_0\,\log\log K_0}}
      +o_b\!\left(\frac1{K_0\sqrt{\log K_0\,\log\log K_0}}\right).
\]
For $b=1$ the Euler root lies above $K_0-2$ by asymptotically $3/K_0$; the next saddle correction is negative.

## Derivative estimate at the crossing

Use $A(T)=e^{bT}a_b(e^T)$, $C_b$ and $\epsilon_T$ from the linked two-saddle note. For each fixed $1\le m\le 3$,
\[
 A^{(m)}(T)=\sqrt{2/\pi}\,\Re(s_T^m C_b(T))
                 +O_b(\epsilon_T y_T^m |C_b(T)|).
\]
Indeed, differentiate on a fixed Rice line using the beta recurrence in that note. Up to order three the differentiated beta integral is bounded by the same fixed-line majorant: a fixed power of $K\log(1-t)$ is absorbed by lowering the exponent of $(1-t)$ to half its original value. In the saddle windows, the scaled gamma ratio is $\Gamma(b-s)e^{sT}(1+O_b(e^{-T}))$. The ratio error and its first three $T$-derivatives have the same bound by applying Cauchy's estimates on a fixed small complex $T$-disk, where $e^T$ stays in a right-half-plane sector. Thus multiplying by $s^m$ gives the leading differentiated amplitude. Its relative variation is $O_m(h/y_T)$ over a window of half-width $h$, and the same Gaussian loss as in the original proof gives the displayed error. The off-window exponential saving is stronger than any fixed power of $1/y_T$.

At $T_0$, $\Re C_b(T_0)=O_b(\epsilon_{T_0}|C_b(T_0)|)$ and $|A'(T_0)|\asymp_b y_{T_0}|C_b(T_0)|$. The identity
\[
 \Re(s_T^2 C_b)=2x_T\Re(s_TC_b)-|s_T|^2\Re C_b
\]
then yields $A''(T_0)/A'(T_0)=2x_{T_0}+O_b(\epsilon_{T_0}y_{T_0})=2x_{T_0}+o_b(x_{T_0})$, because $y_T/x_T=O(\log T)$. In the original index this gives
\[
 \frac{a_b''(K_0)}{a_b'(K_0)}
   =\frac{2x_{T_0}-2b-1+o_b(x_{T_0})}{K_0}.
\]
The coefficient $2b+1$ comes from both the factor $K^{-b}$ and changing derivatives from $T$ to $K$.

## Averaging

On $|K-K_0|\le 2T_0^2$, the estimates above and $A(T_0)=0$ give $|a_b'''(K)|=O_b(|a_b'(K_0)|/K_0^2)$: the term involving $A$ itself is bounded by integrating $A'$ over the corresponding short log-index interval. The same derivative bounds give $a_b'(K)/a_b'(K_0)=1+O_b(T_0^2/K_0)$ there. Truncate $J$ at $T_0^2$; the fixed-line polynomial bounds and the exponential moment make the omitted contribution and first derivative smaller than $|a_b'(K_0)|/K_0^N$ for any fixed $N$.

For bounded $d$, Taylor expansion, divided by $a_b'(K_0)$, now gives
\[
 \frac{\mathbb E[a_b(K_0-\mu+d+J)]}{a_b'(K_0)}
 =d+\frac{a_b''(K_0)}{2a_b'(K_0)}(\sigma^2+d^2)+O_b(K_0^{-2}).
\]
The normalized derivative is $1+o_b(1)$ locally, so there is a unique root with $d=O_b(K_0^{-1})$. Substituting that root and the derivative ratio proves the formula. The saddle asymptotic $x_T\sim\pi/(2\sqrt{2T\log T})$ gives the stated Euler specialization. No assertion about integer zeros or the arithmetic nature of MRB follows.
