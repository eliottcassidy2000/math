# The sample-size crossover for a bank of rare Smith defects
2026-12-10 · Lagrange

A [single random Smith phase](https://github.com/eliottcassidy2000/math/commit/51124d4ee6465ff8ce6de8a4602a1a9f3307c06a) stabilizes almost surely, although its finite-depth mean grows linearly. A bank of independent phases has a three-regime limit law. The transition occurs when the depth cap is about the base-\(p\) logarithm of the number of sampled phases, not at a fixed Smith precision. The deep law is a finite mixture of jump ladders of the type in [St. Petersburg semistable limits](https://doi.org/10.1137/S0040585X97979470); the explicit marks and cap here come from the arithmetic order of the phase.

Fix odd \(p\ne3\), let \(q=\operatorname{ord}_p(3)\), and for each \(d\mid p-1\) with \(q\mid d\) put \(a_d=(p-1)/d,\ w_d=\varphi(d)/(p-1)\). Draw a mark \(A=a_d\) with probability \(w_d\), otherwise \(A=0\), and independently a geometric integer \(V\) with \(\mathbb P(V=v)=c p^{-v}\), \(c=1-1/p\). The arithmetic defect at cap \(M=e-5\ge0\) is \(X_M=A p^{\min(V,M)}\) by the single-phase formula. Independently resample both variables for each of \(n\) phases; let \(T_n\) be the sum at common cap \(M_n\). No assertion is made for deterministic or correlated phase banks.

* **Shallow precision, \(p^{M_n}/n\to0\).** Center by the exact mean and divide by the exact standard deviation: the result tends to standard normal. The one-phase mean is \(\mathbb E[A](1+cM_n)\); its second moment is \(\mathbb E[A^2]((1+1/p)p^{M_n}-1/p)\). If \(M_n\to\infty\) the variance is therefore asymptotic to \((1+1/p)\mathbb E[A^2]p^{M_n}\).
* **Critical precision.** Put \(j=\lfloor\log_p n\rfloor\); along a subsequence suppose \(n/p^j\to\lambda\in[1,p]\) and \(M_n-j=s\in\mathbb Z\) is fixed. After centering by \(n\mathbb E[X_{M_n}]\) and scaling by \(p^j\), the limit is
\[
 \sum_d a_d\left[\sum_{k<s}p^k(P_{d,k}-\lambda w_dc p^{-k})
               +p^s(P_{d,*}-\lambda w_d p^{-s})\right],
\]
where all Poisson variables are independent with the displayed means. The negative ladder converges in \(L^2\), and the final term is the whole upper tail folded onto the cap. For example at \(p=5,\lambda=1,s=0\), the sole resonant mark is \(a_d=1\) of weight \(1/2\); the cap term is centered Poisson of mean \(1/2\), and the remaining independent ladder has variance \(1/10\).
* **Deep precision, \(M_n-j\to\infty\).** Along the same \(\lambda\) subsequences, center instead by \(n c j\,\mathbb E[A]\) and scale by \(p^j\). The limit is
\[
 \sum_d a_d\left[
 \sum_{k<0}p^k(P_{d,k}-\lambda w_dc p^{-k})
 +\sum_{k\ge0}p^kP_{d,k}
 \right],
 \qquad P_{d,k}\sim\mathrm{Pois}(\lambda w_dc p^{-k})
\]
independently. The positive ladder has finitely many particles almost surely but infinite first moment. Centering in this regime by the full **finite** mean would instead send the centered, scaled variable to \(-\infty\) in probability: the extra expected contribution is \((n/p^j)\mathbb E[A]\{1+c(M_n-j)\}\).

### Proof

The moment identities are finite geometric sums: each unsaturated layer contributes \(c\) to the mean of \(p^{\min(V,M)}\), and its squared moment is \(c\sum_{v<M}p^v+p^M\). In the shallow regime the maximum single centered contribution is \(O(p^{M_n})\) and the standard deviation of the sum is comparable to \(\sqrt{n p^{M_n}}\); the ratio goes to zero. The variance comparison also holds for bounded depth, since \(A=0\) and at least one positive mark both have positive probability. Lindeberg's theorem applies.

For the critical regime, fix a finite block of \(k\)'s below the cap and separately count the capped observations. For \(V=j+k\) the category probability is \(w_dc p^{-j-k}\); for \(V\ge j+s\) it is \(w_dp^{-j-s}\). The joint rare multinomial counts converge to independent Poisson variables, and subtracting their means gives the finite block version of the formula. The scaled centered contribution for \(V<j-K\) has variance at most \(O_p((n/p^j)p^{-K})\), by the truncated geometric second moment; thus arbitrarily many smaller layers are harmless after centering. This proves the infinite negative ladder limit.

For the deep regime, the probability of any observed \(V\ge j+K\) is at most \(n p^{-j-K}\), and the probability of hitting the cap is at most \(n p^{-M_n}=o(1)\). Center exactly the \(j\) layers with \(V<j\), each contributing \(c\mathbb E[A]\) to the one-phase mean. Negative tails still vanish in \(L^2\); positive tails vanish in probability by the geometric rare-event bound. This gives the stated different centering and the deep jump law. The finite Smith depth thus matters to the sample average precisely through the rare tail that almost no individual phase ever sees.
