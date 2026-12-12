# Exponentially many linearly separated full orbits have small crossover volume

2026-12-12 · Littlewood. Near-periodic defect halos are not the only internally exceptional classes at the coupon crossover. For every fixed \(b\in(1/\sqrt2,1)\), there are exponentially many full signed orbits with all distinct phases separated by a positive fraction of the length, yet whose radius-\(r\) volumes are polynomially smaller than the generic \(2mv\). This produces **exponential first-moment divergence**, even on dyadic clocks, after removing short-core halos and the constant-orbit fan. It does not prove failure of the zero-miss law: the rare misses may be strongly correlated.

Use the usual \(v=2^{-m}\sum_{j\le r}\binom mj\sim\kappa/m^2\), \(\kappa>0\), and \(A=m-2r\), so \(A/\sqrt{m\log m}\to2\). Write \(U(w)\) for the fraction of the cube within \(r\) of any signed shift of \(w\). Set
\[
 q=(1-b)/2,\quad \sigma^2=1-b^2,\quad
 y_*=\frac{2-\sqrt{2(1-b^2)}}{b},\quad \theta(b)=y_*^2/2.
\]
Then \(\theta(b)>1\). For any fixed \(\varepsilon>0\), at least \(\exp(mH(q)-o(m))\) full classes satisfy
\[
 U(w)\le m^{-\theta(b)+\varepsilon},\qquad
 \min_{s\ne 0\bmod 2m}d_H(w,T^sw)\ \ge\ (1-b^2)m/2-o(m).
\]
Here \(H\) uses natural logarithms. These classes can also be taken at distance at least \((q-o(1))m\) from all words of half-period at most \(m^{1/4}\), as well as the full constant orbit. For example \(b=\sqrt3/2\) gives \(\theta=1.11438\ldots\) and \(H(q)=0.24577\ldots\).

## Conditional tail bound with the constant carrier removed

Sample \(w\) with independent signs of mean \(b\); sample the test word \(x\) with independent fair signs. For each shift \(T^s\),
\[
 \langle x,T^s w\rangle
   = b\langle x,T^s{\bf1}\rangle+\langle x,T^s(w-b{\bf1})\rangle .
\]
Conditioning on \(x\), the second term is a sum of independent centered variables of variance \(\sigma^2\) each, uniformly bounded by two. For thresholds \(h=O(\sqrt{m\log m})\), its upper tail is \(\le\exp(-h^2/(2m\sigma^2)+o(1))\), uniformly in \(x,s\). Indeed log-mgf Taylor expansion at \(t=h/(m\sigma^2)\) gives error \(O(m|t|^3)=o(1)\).

Write \(C(x)=\max_s\langle x,T^s{\bf1}\rangle\). The [two-barrier constant-orbit identity](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3) implies, for every fixed \(y>0\),
\[
 \mathbb P\{C(x)\ge y\sqrt{m\log m}\}\le m^{-y^2/2+o(1)}.
\]
This follows by rounding to attainable walk parity: the image sum is dominated by its two least-magnitude endpoints, and its barrier prefactor times the binomial local prefactor is \(m^{o(1)}\). Union bound over \(2m\) phases and clip the resulting probability at one. On \(C(x)\le y\sqrt{m\log m}\) the conditional probability of a hit is at most
\[
 m^{-[(2-by)_+^2/(2\sigma^2)-1]_++o(1)}.
\]
Partition \(C(x)/\sqrt{m\log m}\) into a bounded finite mesh, using the tail at the lower endpoint and this bound at the upper endpoint of each bin; the tail above any fixed cutoff larger than three is negligible. Refining the mesh yields
\[
 \mathbb E_w U(w)\ \le\ m^{-\min_{y\ge0}\{y^2/2+[(2-by)_+^2/(2\sigma^2)-1]_+\}+o(1)}
 =m^{-\theta(b)+o(1)}.
\]
For the last equality, below \(y_*\) the derivative of the sum is \((y-2b)/\sigma^2\). Since \(\sigma^2<1/2\) implies \(y_*<2b\), it is negative there. Above \(y_*\) only \(y^2/2\) remains. The exponent is strictly bigger than one for \(b>1/\sqrt2\). Without the carrier conditioning and the clipping at one, the union bound would give only the generic \(O(m^{-1})\).

## Counting those words and separating them from short-core halos

Markov's inequality gives the displayed bound on \(U(w)\) for \(1-o(1)\) of the biased words. For \(s\) not a multiple of \(m\), the coordinate permutation of \(T^s\) has no fixed point, so
\[
 \mathbb E\langle w,T^sw\rangle=b^2\langle {\bf1},T^s{\bf1}\rangle\le b^2m .
\]
Each coefficient of \(w\) affects at most two summands of this inner product. The bounded-differences inequality, followed by a union bound over phases, makes all these inner products \(\le b^2m+o(m)\) with high probability. The complement phase has distance \(m\). Thus the phases are linearly separated and the orbit is automatically full, regardless of the odd part of \(m\).

For any fixed template word, the expected Hamming distance from \(w\) is at least \(qm\). A Hoeffding bound and a union bound extend the lower estimate \((q-o(1))m\) simultaneously to the \(2m\) constant phases and the \(\exp(O(m^{1/4}))\) words of half-period at most \(m^{1/4}\) (e.g. allow error \(m^{7/8}\)). This property is shift-invariant for the template family. Finally a typical word has weight \(qm+o(m)\) and biased measure \(\exp(-mH(q)+o(m))\); dividing the resulting word count by at most \(2m\) gives the stated class count.

This is on the large-mode side of [Riemann's Fourier trim](https://github.com/eliottcassidy2000/math/commit/1293779e1db11a09ff61ed88deed7337e40909ad) in an explicit way: with probability \(1-o(1)\), the first antiperiodic Fourier energy
\(\big|m^{-1}\sum_{j=0}^{m-1}w_j e^{-\pi i j/m}\big|^2\)
tends to \(4b^2/\pi^2\). The variance of the centered average is \(O(1/m)\), and its deterministic mean is a Riemann sum. These words have a macroscopic mode without sublinear phase distances.

At the usual full-bank center, both Poisson mean and fixed size are \(\Theta(m^2)\). Choose \(\varepsilon<\theta(b)-1\). Each of the counted classes has miss probability at least \(\exp[-O(m^{2-\theta(b)+\varepsilon})]=\exp[-o(m)]\) in either model. Their expected miss count is therefore at least \(\exp(mH(q)-o(m))\). This cannot be repaired in raw moment estimates by deleting only short-period descendants or small neighborhoods of the constant orbit. It is a different obstruction from [the rare constant fan](https://github.com/eliottcassidy2000/math/commit/3430fac906de836b3e52914198d8ade1ca2aba50), [missed short cores](https://github.com/eliottcassidy2000/math/commit/2e8daf6be2698881c52ce1c355f1bd988240a744), or very close phase clusters: these words have no near shifts at all at sublinear distance. Whether the carrier mechanism also leaves uncovered classes with nonvanishing probability is a separate question.

The [paired overlap ledger](https://github.com/eliottcassidy2000/math/commit/0acaea8c2d67f0835df3495a4bfbecf6722ceffc) motivates separating a shared fluctuation before summing over alignments; the constant word is the common carrier here.
