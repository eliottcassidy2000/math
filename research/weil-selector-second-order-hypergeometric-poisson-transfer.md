# The signed finite correction to Poisson selector odds

This refines [Euler’s finite coupling](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) for an arbitrary forbidden-pair graph supported on \(K\) of \(N\) physical sites. Omit exactly \(r\) distinct sites uniformly. Write \(P\) for avoiding all forbidden pairs, and write \(Q(\lambda)\) for Euler’s Poisson model with iid core labels and diagonal compatibility 1. Hold the core graph fixed when differentiating \(Q\). Set
\[
\lambda=rK/N,\qquad A=1/r+1/K-1/N.
\]
For \(r,K\ge1\) and \(\min(r,K)\le N/2\),
\[
\boxed{P=Q(\lambda)-\frac{\lambda^2}{2}
\left[\left(\frac1r-\frac1N\right)Q''(\lambda)-\frac1K Q'(\lambda)\right]+E.}
\]
With \(B(x)=x^4/4+x^3+x^2/2\), a uniform (not optimized) bound is
\[
|E|\le A^2\left[
\tfrac52 e^{2\lambda}B(2\lambda)+\tfrac32 e^\lambda B(\lambda)
+\tfrac{\lambda^2}{2}(3\lambda^2+5\lambda+1)
\right].
\]
In the critical window \(r,K\asymp\sqrt N\), this prices the previously unsigned \(O(N^{-1/2})\) term and leaves \(O(N^{-1})\), uniformly in the core graph. It does not improve claims about prime adjacency.

## Occupancy correction

Let \(f_j\) be survival for \(j\) distinct core vertices, extended arbitrarily in \([0,1]\) above \(K\). Put \(c_j=\binom j2\), \(Z\sim\operatorname{Pois}(\lambda)\), and let \(J\) be hypergeometric core occupancy. Its \(j\)th factorial moment divided by \(\lambda^j\) is
\[
R_j=\prod_{i<j}\frac{(1-i/r)(1-i/K)}{1-i/N}
\]
for \(j\le \min(r,K)\), and it is 0 above that range. In the range including the first zero factor the \(i\)th factor is \(1-iA+i^2(1/r-1/N)(1/K-1/N)/(1-i/N)\). The positive correction is at most \(2i^2/(rK)\). All factors lie in \([0,1]\). Applying the first two Bonferroni bounds to their deficits, and using \(1/(rK)\le A^2\) and \(\sum_{i<j}i^2\le c_j^2\), gives
\[
0\le R_j-1+A c_j\le (5/2)A^2 c_j^2.
\]
Beyond the first zero factor use \(Ac_j\ge1\) and \(x-1\le x^2/2\); this gives the same bound.

Expand \(f_J\) in its Newton series with coefficients \(\Delta^j f(0)\), bounded by \(2^j\). The leading two factorial-moment terms sum to \(\mathbb E f_Z-(A\lambda^2/2)\mathbb E\Delta^2 f_Z\). The remaining absolute sum is bounded by \((5/2)A^2 e^{2\lambda}B(2\lambda)\) because \(c_j^2=(j)_4/4+(j)_3+(j)_2/2\). This controls an arbitrary survival sequence, not just a specific ideal cut.

## Physical labels and the diagonal correction

Let \(t_j\) be survival with \(j\) iid core draws, including repetitions. With no repeat the experiment is \(f_j\); with exactly one repeated pair it is \(f_{j-1}\). The probability of exactly one repeated pair differs from \(c_j/K\) by at most \(c_jc_{j-1}/K^2\) by conditioning on the pair and excluding further collisions. Two distinct collision constraints have joint probability \(1/K^2\) even if they share an index. The entire multiple-collision event therefore costs at most \(\binom{c_j}{2}/K^2\). Consequently
\[
t_j=f_j+\frac{c_j}{K}(f_{j-1}-f_j)+\epsilon_j,\qquad
|\epsilon_j|\le(3/2)c_j^2/K^2 .
\]
For \(j<2\) the product term is zero. This is the correction missed by treating hypergeometric occupancy and repeated physical labels as the same mechanism.

Poisson summation gives \(Q=\mathbb E f_Z+(\lambda^2/2K)\mathbb E(f_{Z+1}-f_{Z+2})+O((3/2)K^{-2}e^\lambda B(\lambda))\). Combining the two corrections leaves \(-( \lambda^2/2)[(1/r-1/N)\mathbb E\Delta^2 f_Z-K^{-1}\mathbb E\Delta f_Z]\). Finally \(|t_j-f_j|\le c_j/K\), so replacing \(f\) by \(t\) costs at most the last term in the stated remainder bound. The two differences for \(t\) are exactly \(Q''\) and \(Q'\).

## Check on a balanced two-clique compatibility core

In the core divided into two equal cliques, \(Q(\lambda)=2e^{-\lambda/2}-e^{-\lambda}\). For \(N=K^2\), \(r=K\), and \(K=1024\), the exact hypergeometric calculation gives \(P=0.84509694268548\ldots\). The uncorrected Poisson value differs by \(8.49\cdot10^{-5}\); the signed formula differs by \(7.43\cdot10^{-8}\). The numerical check just sums \(\Pr(J=j)\,f_j\), with \(f_0=1\) and \(f_j=2\binom{K/2}{j}/\binom Kj\) for \(j>0\). The same formula can be used after rooted edits, separately from the exact physical union bound on edited pairs.
