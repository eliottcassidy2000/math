# The alternating height error is exponentially small relative to the peak

The [sharp second-order comparison-height proof](https://github.com/eliottcassidy2000/math/blob/3ed9092d0ccbe1d90014a00cad5e1a5627287160/research/gilbreath-first-comparison-height-sharp-second-order.md) pays an $O(M/\sqrt m)$ error for averaging the binomial gradient over two phases. Pascal's identity replaces that average by an exact potential, leaving only a tail error. Put $N=m+1$, $q=N+1$, $M=\binom{N}{\lfloor N/2\rfloor}$, and let $U$ be the minimum sum of auxiliary heights in that problem. For even $m$, for some absolute $c>0$,
$$
0\le U_{\mathrm{alt}}-U=O(M e^{-cm}),\qquad
U_{\mathrm{alt}}=2^m+q/2+M-1.
$$
Thus the explicit alternating orientation is exponentially accurate in relative peak units. It need not be exactly optimal at finite width.

Use $w_i=1+\binom Ni$ and $\Delta_j=w_{j+1}-w_j$, and use the source/through/sink charge identity from the linked proof. Define
$$
L_i=\binom{N-1}{i}-\binom{N-1}{i-1},\quad 0\le i\le N,
$$
with zero coefficients outside their row. Then $\Delta_j=L_j+L_{j+1}$ exactly. If $\varepsilon_j=+1$ for a right arrow and $-1$ for left, the gradient contribution becomes
$$
\sum_{j=0}^{N-1}\varepsilon_j\Delta_j
=\varepsilon_0L_0+\varepsilon_{N-1}L_N+
\sum_{i=1}^{N-1}(\varepsilon_{i-1}+\varepsilon_i)L_i.
$$
Here $L_0=1$, $L_N=-1$; every nonendpoint term vanishes except at through vertices. The lower bound for source weights is consequently $W-3-\sum_{\rm through}|L_i|$, where $W=\sum_i w_i$. The end edges' gradients, which may lack an internal sink, total at most $2(N-1)$, not a central $O(\max|\Delta|)$ loss.

As in the cited proof, an internal sink with two source neighbors pays both adjacent absolute gradients, because no triple crosses the flat central maximum in both directions. Charge the missing gradients to through vertices within distance two, or to the two end edges. This gives, for each orientation,
$$
2\sum_i v_i\ \ge\
W+2(M-1)-3-2(N-1)+
\sum_{\rm through\ i}\left(2v_i-|L_i|-\sum_{j=i-2}^{i+1}|\Delta_j|\right).
$$
Use only valid edge indices in the inner sum. The new potential satisfies $L_i=(1-2i/N)\binom Ni$, so in a small fixed band about the center it and the nearby gradients are an arbitrarily small constant times $w_i$. Meanwhile $v_i$ is at least its incoming neighbor's weight, comparable to $w_i$ there. Thus every bracket in that band is nonnegative. Outside the band the sum of absolute potentials and gradients is exponentially small compared to $M$, by the binomial weight ratios or a Chernoff bound; a gradient can be charged at most four times. The polynomial endpoint term is absorbed into this exponential error after decreasing $c$ if needed. Since $W=2^{m+1}+q$, and the alternating orientation gives the stated upper bound, the result follows.

In terms of the exact common terminal, the relaxed minimum is $2^{m+2}+2M+3q+1-O(M e^{-cm})$. This uses only matched first gap comparisons, not deeper comparisons, apices, or primes. The structural step is an exact Pascal phase change: each edge gradient is split into two named vertex terms, and around an alternating vertex those terms cancel.
