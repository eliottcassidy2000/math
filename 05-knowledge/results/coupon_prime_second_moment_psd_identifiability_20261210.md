# What a one-board prime second moment loses if it must stay positive

The [exact one-board overlapping-window correction](https://github.com/eliottcassidy2000/math/commit/a61f3f38544af6820d48e7eabfaba6c73235f92d) recovers the arithmetic second moment with signed weights. The signs are sometimes forced. A positive semidefinite unbiased answer needs an observation that identifies the hidden prime census completely. What identifies it can be much smaller than the full census, but depends on the allowed hidden windows.

Consider a library of possible hidden nonempty sets \(S\) of prime labels, with indicator \(z_S\); the target second disintegrated moment is \(G_S=z_Sz_S^{T}\). The coupon board shows the subset \(T\subseteq S\) of labels missed by its coefficient draws. In a fixed \(j\)-coupon tier the labels have disjoint coupon sets. Assume their unions leave a filler coupon available, and \(n\) is at least the maximal possible set size. Thus every \(T\subseteq S\) has positive conditional probability: hit one coupon from each \(S\setminus T\) and use filler draws for the rest.

## The unique signed inverse

Let \(a=(1-j/B)^n\), \(b=(1-2j/B)^n\). The unbiased matrix estimator for all possible subsets has entries
\[
 \widehat G_{pp}=\mathbf1_{p\in T}/a,\qquad
 \widehat G_{pq}=\mathbf1_{p,q\in T}/b\quad (p\ne q).
\]
Each entry is unbiased by the actual one- or two-coupon miss probability. It is the unique deterministic unbiased inverse on the complete subset model, since the conditional expectation equations are triangular in inclusion with positive diagonal \(\Pr(T=S\mid S)\). On an observed mask of size \(k\ge2\), its active block has one positive eigenvalue \(a^{-1}+(k-1)b^{-1}\) and \(k-1\) negative eigenvalues \(a^{-1}-b^{-1}\). This is not numerical error: it is the exact correction that aligns one- and two-label sampling probabilities. The relative mean-square Frobenius error at \(|S|=m\) is
\[
 \frac{m(a^{-1}-1)+m(m-1)(b^{-1}-1)}{m^2}.
\]

## An exact criterion for positive reconstruction

For any observation channel and finite library of distinct nonempty sets \(S\), a PSD estimator unbiased for every \(G_S\) can be nonzero only on observations that are possible for just one \(S\) (up to null events). Indeed the mean of PSD matrices is the rank-one \(G_S\); testing any vector perpendicular to \(z_S\) forces every individual PSD matrix to have image inside \(\mathbb R z_S\) almost surely. Two different indicator lines intersect only in zero. This remains valid with extra estimator randomness that depends only on the observation.

Conversely let \(\delta_S\) be the conditional probability that the observation identifies \(S\) uniquely. If every \(\delta_S>0\), output \(G_S/\delta_S\) on those exclusive observations and zero otherwise. This is PSD and unbiased. It also minimizes the conditional mean-square Frobenius error among such PSD estimators, with relative error \(1/\delta_S-1\): on the exclusive event the scalar multiple of \(G_S\) has prescribed mean \(1/\delta_S\), and Jensen is sharp for a constant.

Three cases show the role of the actual comparison information:

* **Unknown size and all subsets allowed:** no PSD unbiased inverse exists. A singleton's full observation also occurs on a larger set, and the empty observation is shared, so a singleton has no exclusive event.
* **Known size \(m\), unrestricted masks in a universe larger than \(m\):** only \(T=S\) identifies \(S\). The best PSD estimator has relative error \((1-jm/B)^{-n}-1\), exponentially larger in \(m\) than the signed inverse in the regime where \(a\) is bounded away from zero and one.
* **Known size \(m\ge2\), consecutive prime-index windows:** an interior window is identified by observing both extreme labels. If an extreme is absent, moving the window one step in that direction leaves an alternative admissible hidden window containing \(T\). Thus \(\delta_S=b\) for interior windows, giving a PSD estimator on the same pair-probability scale as the signed inverse. Only two endpoints need to be exposed; the implied order fills in the other coordinates.

The positive estimator of the third case uses an actual relational witness, not extra independent arithmetic sampling. The obstruction and the repair are about exact finite-board second-moment recovery, not a bound on the true prime covariance.
