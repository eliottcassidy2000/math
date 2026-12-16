# The exact constant term in the balanced half-guard shuffle mean

Let \(M_n\) be the minimum half-guard cost over heights realizing a prescribed word of \(n\) pass/failure symbols. Let \(F_n\) count the failures. This is the finite-word optimization studied in the [five-state typical-cost paper](https://github.com/eliottcassidy2000/math/blob/05c16a3b3307c150bdf8362aad723c8b107de572/research/gilbreath-half-guard-typical-ordered-pattern-cost.md) and its [joint independent-word calculation](https://github.com/eliottcassidy2000/math/blob/0f5003bff09b650d04e193f3cb902424ba38950f/research/gilbreath-half-guard-shuffled-word-cost-law.md). The two independent exact-count CLTs linked below agree on the variance. The new result here computes the constant-order mean correction.

For an even \(n\) and a **uniform balanced shuffle** of \(n/2\) passes and \(n/2\) failures,
\[
\frac{M_n-8n/11}{\sqrt n}\ \Longrightarrow\ {\cal N}\!\left(0,\frac{2394}{14641}\right),
\qquad
\mathbf E M_n=\frac{8n}{11}+\frac{610}{1331}+O(n^{-1}).
\]
For counts \(f_n\) with \((f_n-n/2)/\sqrt n\to y\), the same limiting variance holds and the limiting mean of the displayed centered variable becomes \(84y/121\). No probability law for prime failures is assumed.

## Transfer matrix and credited fluctuation law

Use the five states and rewards in the pinned sources: pass successors \(b,b,a,e,b\), with costs \(0,0,1,2,0\); failure successors \(c,d,a,a,e\), each of cost 1. Start at \(a\) and include terminal cost \(\phi=(0,0,1,2,0)\). Give each pass transition of reward \(r\) a factor \(e^{sr}/2\), each failure a factor \(e^{s+z}/2\), and sum parallel entries. Call the resulting matrix \(T(s,z)\). The transform of \((M_n,F_n)\) is the \(a\)-coordinate of \(T(s,z)^n e^{s\phi}\).

The [exact-count CLT of Ramanujan](https://github.com/eliottcassidy2000/math/blob/eeadc91a89a937a84f08e461b5e7ebc10e005351/research/ramanujan_gilbreath_half_guard_fixed_count_gaussian_variance.md) and [Tate's concurrent extension](https://github.com/eliottcassidy2000/math/blob/983434922d59aeeec0fd03df551d13bb742f1ac3/research/gilbreath-half-guard-typical-ordered-pattern-cost.md#conditioning-on-exact-counts-the-shuffle-also-has-a-clt-with-smaller-variance) give conditional variance \(2394/14641\). In their Fourier coefficient calculation, if \((f_n-n/2)/\sqrt n\to y\), the limiting Gaussian integral has the additional phase \(e^{-ivy}\). Completing the square shifts its mean by \(Ky/W=84y/121\), where \(K=21/121,W=1/4\) are the independent count covariance and variance rates. This is the nearby-count version, not a new claim about the balanced variance.

## The exact additive correction to the balanced mean

In count-Fourier coefficient extraction, differentiate the transfer-matrix transform once with respect to \(s\) at \(s=0\). For small complex \(z\), the matrix \(T(0,z)\) is \(\lambda(0,z)\) times the stochastic formula with complex failure weight \(q=e^z/(1+e^z)\), and its principal right eigenvector is the constant vector. The derivative of the principal term has the form
\[
\lambda(0,z)^n\big[n m(q)+b(q)\big],
\quad
m(q)=q+\frac{(1-q)(q^3+2q(1-q))}{1+q-q^2+q^3}.
\]
Here \(b(q)\) is analytic near \(1/2\), and \(b(1/2)=36/121\) is the boundary correction for start \(a\) and terminal \(\phi\) computed in the [independent-word note](https://github.com/eliottcassidy2000/math/blob/0f5003bff09b650d04e193f3cb902424ba38950f/research/gilbreath-half-guard-shuffled-word-cost-law.md). After Fourier centering for \(f=n/2\), the scalar weight is exactly \(\cos(\theta/2)^n\). The logistic argument satisfies \(q=1/2+i\theta/4+O(\theta^3)\). Odd terms integrate to zero; the quadratic term of \(m(q)\) is \(-m''(1/2)\theta^2/32\). The normalized second moment of \(\theta\) under this weight is \(4/n+O(n^{-2})\) by expanding \(\log\cos(\theta/2)=-\theta^2/8+O(\theta^4)\); the fourth moment is \(O(n^{-2})\). The tail and its derivative outside the small neighborhood are exponentially small by the cited spectral gap (the differently labeled pass and failure self-loops rule out any other Fourier peak). Thus the additive correction is \(b(1/2)-m''(1/2)/8\). Direct differentiation gives \(m''(1/2)=-1712/1331\), hence \(610/1331\).

A forward dynamic program over state and exact failure count gives these finite checks (rounded, not used in the proof):

| n | mean minus 8n/11 | variance/n |
|---:|---:|---:|
| 80 | 0.460306 | 0.167812 |
| 320 | 0.458802 | 0.164585 |
| 1200 | 0.458435 | 0.163799 |
| limit constants | 0.458302 | 0.163513 |

The tilted transfer matrix is also a concrete instance of the archive's word-clock versus index-clock distinction: conditioning fixes the number of failure letters but does not erase order or the state correlations.
