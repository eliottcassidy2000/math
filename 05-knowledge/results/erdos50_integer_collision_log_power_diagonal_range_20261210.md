# Exact-radical dominance extends to a power of log X above X^-2

**PROVED**, for scalar totient readings on actual integers. The earlier [exact-radical law](erdos50_integer_totient_collision_three_scales_20261210.md) supplies the diagonal constant \(K_k\). The observed \(2\)-adic cross-determinant obstruction also excludes an asymptotically relevant set of unequal radicals in a wider range: count divisibility out to a Kubilius cutoff and use the full valuation of \(p-1\), not just the parity of \(p\).

For fixed integer \(k\ge2\) and \(\eta\ge0\), set \(h\le X^{-2}(\log X)^\eta\). Write
\[
 I_2(\beta)=\sup_{0<t<1}\left(1-\frac{t}{2-t}+\beta\log t\right),
 \qquad \beta=\eta/\log 2.
\]
If
\[
 \eta(k-1)<I_2(\eta/\log 2),
 \tag{1}
\]
the probability that \(k\) independent integers \(1\le n_i\le X\) have readings \(\varphi(n_i)/n_i\) of diameter at most \(h\) is asymptotic to \(K_k X^{1-k}\), uniformly for \(h\) in the stated range. The conclusion also holds for the scalar log reading, by the Lipschitz map to \(\varphi(n)/n\) and the unchanged equality diagonal. Condition (1) is sufficient, not claimed necessary. Its upper endpoint for \(k=2\) is about \(0.333782\); for \(k=3\) it is about \(0.225828\). For \(0<\beta<2\), the maximizing \(t\) solves \(\beta=2t/(2-t)^2\), a one-variable formula for checking a proposed exponent.

## A low valuation is necessary for an unequal pair

If two distinct squarefree radicals \(r,s\le X\) give readings within \(h\), their nonzero integer cross determinant \(\varphi(r)s-\varphi(s)r\) has size at most \(hX^2\). It is divisible by \(2^{\min(v_2\varphi(r),v_2\varphi(s))}\). Thus an off-diagonal cluster contains a *low* radical with
\[
 v_2\varphi(r)=\sum_{p\mid r,\ p\ {\rm odd}}v_2(p-1)
       \le \beta\log\log X
\]
(for \(hX^2<1\) there are no unequal radicals at all). Using the full \(v_2(p-1)\) will matter in the exponential moment.

Let \(P_{\rm low}\) be the fraction of integers whose radical is low. Put \(u=(\log\log X)^2\) and \(y=X^{1/u}\). Use the [Tenenbaum–Kubilius estimate](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf) as in the earlier actual-integer transfer: the vector of divisibility indicators for primes up to \(y\) differs from independent Bernoullis of means \(1/p\) by \(O(u^{-u}+X^{-1/2})\) in total variation, negligible against any fixed negative power of \(\log X\). Also \(\log\log y=(1+o(1))\log\log X\). Thus we may use this model for the lower tail of the *truncated* valuation \(V_y\), which is at most the full valuation.

For fixed \(0<t<1\), the independent transform is
\[
 \mathbb E t^{V_y}
   =\prod_{3\le p\le y}\left(1-\frac{1-t^{v_2(p-1)}}p\right)
   =(\log X)^{-(1-t/(2-t))+o(1)} .
\]
To see the constant, for each fixed \(j\ge1\) the primes with \(v_2(p-1)=j\) lie in the single reduced class \(1+2^j\bmod 2^{j+1}\), of prime density \(2^{-j}\). The prime reciprocal estimate in these fixed progressions gives the same proportions in logarithmic reciprocal mass. Truncating \(j\) has weighted error at most \(t^j\) times the total reciprocal mass. Hence the coefficient of \(\sum t^{v_2(p-1)}/p\) is \(\sum_{j\ge1}2^{-j}t^j=t/(2-t)\); the squares in the Euler product are summable. Markov's inequality for \(t^{V_y}\) yields
\[
 P_{\rm low}\ll (\log X)^{-I_2(\beta)+o(1)}
\]
(where a fixed approximate maximizer suffices whenever the inequality (1) is strict).

## Count close tuples without a worst multiplicity

Write \(m_r=\#\{n\le X:\operatorname{rad}(n)=r\}\). The exact-radical argument gives \(\sum_r m_r^J=O_J(X)\) at every fixed positive integer \(J\). The graph on radicals with readings within \(h\), including loops for convenience, has maximum degree \(O(1+hX^2)=O((\log X)^\eta)\), by the rational separation \(X^{-2}\). Let \(D_0\) be this degree bound. Orient all graph edges from low radicals, retaining loops. There are at most \(D_0 XP_{\rm low}\) oriented edges. Anchoring a tuple at a low radical and dropping all conditions except closeness to the anchor bounds the number of off-diagonal integer tuples by
\[
 kD_0^{k-2} \sum_{(r,s):\,r\ {\rm low},\ |W(r)-W(s)|\le h}
                            m_r m_s^{\,k-1}.
\]
Here \(W(r)=\varphi(r)/r\), and the power \(D_0^{k-2}\) is the elementary convexity estimate on the sum over neighbors. By Hölder over the edge set with any fixed integer \(J>k\), the weighted sum is at most
\[
 (D_0 X P_{\rm low})^{1-k/J}
        (D_0\sum_r m_r^J)^{1/J}
        (D_0\sum_s m_s^J)^{(k-1)/J}
 \ \ll_{J,k}\ D_0 X\,P_{\rm low}^{1-k/J}.
\]
Both degree bounds apply because the underlying graph is symmetric, even when only low-source edges are retained. Thus the full off-diagonal count is \(O_{J,k}(XD_0^{k-1}P_{\rm low}^{1-k/J})\). Under (1), take \(J\) so large that the exponent of \(\log X\) is negative. This is \(o(X)\). Equal radicals retain exactly the old asymptotic \(K_kX\), proving the claim after normalization.

**Next test:** combine several simultaneous determinant divisibilities to further widen the range, and distinguish the first existence of unequal neighbors from the much stronger event that they affect the total leading collision mass.
