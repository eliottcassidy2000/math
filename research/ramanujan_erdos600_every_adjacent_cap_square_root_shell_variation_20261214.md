# Erdős 600: a shell variation budget for every adjacent cap

Let \(F_b(n)\) maximize edges with one through \(b\) triangles on each edge, \(g_b(n)=F_{b+1}(n)-F_b(n)\) for a **single adjacent** step, and set
\[
 L_b(t)=\log\frac{\lfloor e^t\rfloor^2}{F_b(\lfloor e^t\rfloor)},\qquad
 E_{b,j}=\int_j^{j+1}\log\left(1+\frac{g_b(\lfloor e^t\rfloor)}
                                            {F_b(\lfloor e^t\rfloor)}\right)\,dt.
\]
For every fixed \(b\ge1\) we prove
\[
 \sum_{j=j_0}^{J-1}\sqrt{E_{b,j}}\gg_b L_b(J)-L_b(j_0)-O_b(1)
 \quad\text{and hence}\quad
 \sum_j\sqrt{E_{b,j}}=\infty.
\]
In particular, for every \(\epsilon>0\) there are arbitrarily large starting orders \(n\) with runs of
\[
 \gg_{b,\epsilon}\frac{n}{(\log n)^2(\log\log n)^{2+\epsilon}}
\]
consecutive orders on which the adjacent gap is at least
\[
 \gg_{b,\epsilon}\frac{F_b(n)}{(\log n)^2(\log\log n)^{2+\epsilon}}.
\]
For \(b=1\) the [half-window blowup](https://github.com/eliottcassidy2000/math/blob/304f844d5a14aa5c730690939f9a075d89802a53/research/erdos600_long_gap_windows_and_partial_blowup_envelope_20261214.md) gives longer windows; the point here is a shell budget and long windows for **each adjacent pair**, not only the first or a doubled cap. This does not prove [Erdős #600](https://www.erdosproblems.com/600) at all sufficiently large orders.

## Keep both the starting phase and the clone loss

Write \(\ell_b(t)\) for the integrand. By the [fractional clone lemma](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md), putting \(n=\lfloor e^t\rfloor\), \(m=\lfloor e^{t-h}\rfloor\), the clone proportion \(p=(n-m)/m\) costs relative density \(O_b(p^2+p/m)\). Here \(p=O(h+e^{-t})\) uniformly at large \(t\) for \(0<h<h_0(b)\). Therefore, also in the case \(m=n\),
\[
 L_b(t)-L_b(t-h)\ \le\ \ell_b(t)+O_b(h^2+e^{-t}).
\]
This follows by taking a logarithm once the clone error is below \(1/2\). The local error is quadratic because a page exceeds the next cap only after at least two old witnesses were cloned. This is the place where the exact witness count, rather than a degree density, enters.

Triangle-preserving sampling gives \(F_b(n)\le F_b(m)(n)_3/(m)_3\) for \(n\ge m\); monotonicity gives the reverse inequality without the factor. Thus \(|L_b(u)-L_b(v)|\ll |u-v|+e^{-j}\) when \(u,v\) lie within a fixed distance of the shell \([j,j+1]\). No differentiability or monotonicity of \(L_b\) is needed.

Integrate the preceding clone inequality over the entire unit shell. The difference of translates is exactly the difference of its two endpoint averages:
\[
 \int_j^{j+1}(L_b(t)-L_b(t-h))\,dt
  =\int_{j+1-h}^{j+1}L_b(t)\,dt-\int_{j-h}^{j}L_b(t)\,dt .
\]
Replace each endpoint average by its endpoint value using the local sampling continuity. This gives, uniformly for \(0<h<h_0(b)\),
\[
 L_b(j+1)-L_b(j)\ \le\ \frac{E_{b,j}+O_b(e^{-j})}{h}+O_b(h+e^{-j}).
\]
Choosing \(h\) on the scale \(\sqrt{E_{b,j}+e^{-j}}\) proves that the positive part of each log-density increase is \(O_b(\sqrt{E_{b,j}}+e^{-j/2})\). If the choice exceeds \(h_0(b)/2\), the increase is \(O(1)\) by sampling continuity and the same estimate follows. Sum and use \(F_b(n)=o(n^2)\) by triangle removal. The gain over a single fractional-cloning ray is that integration captures the change at **both boundaries** of a size shell.

## Consecutive ranges, and a harmonic consequence

If \(W(j)=j(\log j)^{1+\epsilon/2}\), then \(\sum 1/W(j)<\infty\), so arbitrarily large \(j\) have \(E_{b,j}>1/W(j)^2\). In each such shell some integer \(n\) satisfies \(g_b(n)/F_b(n)\ge1/W(j)^2\), since \(\log(1+x)\le x\). In log variables \(j\asymp\log n\). For \(k\ge0\), monotonicity of \(F_{b+1}\) and witness sampling for \(F_b\) give
\[
 g_b(n+k)\ \ge\ g_b(n)-
      \left(\frac{(n+k)_3}{(n)_3}-1\right)F_b(n).
\]
For \(0\le k\le c n/W(j)^2\), choosing \(c>0\) small, the loss is at most \(F_b(n)/(2W(j)^2)\). This proves the claimed windows. The lower bound \(F_1(n)=n^{2-o(1)}\) also gives \(n^{2-o(1)}\) gap throughout these consecutive ranges.

More generally, for any positive shell weights \(w_j\) with \(\sum_j 1/w_j<\infty\), the weighted sum \(\sum_j w_j E_{b,j}\) diverges by Cauchy–Schwarz and the square-root budget. For example each adjacent gap has a divergent harmonic ledger with the additional factor \(\log n(\log\log n)^{1+\epsilon}\) and relative gap \(g_b(n)/F_b(n)\). This is weaker than unweighted harmonic divergence and does not settle it. The two costs measured here are quadratic loss from paired witness marks and a linear transport boundary; minimizing their sum yields the square root. This differs from the doubling argument, whose transport can be exact and has no paired-witness loss.
