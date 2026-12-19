# Uniform bulk large deviations for the Rule 126 lag exponent

The [exact lag histogram and local Gaussian law](https://github.com/eliottcassidy2000/math/blob/c75fd0f70d8d7a9fe862ff0a819ca2aff6e69a97/research/rule126-stable-lag-histogram-parity-local-limit.md) also give a uniform bulk asymptotic outside the central Gaussian window. Let $K$ be the exponent in the stable crossing count $3^K$ for a uniformly chosen odd lag with $n$-bit positive address. For $\alpha=k/n$ in any fixed compact subinterval of $(0,1)$ put
$$
u=(1-\alpha)/2,\qquad v=(1+\alpha)/2,\qquad \epsilon=(n-k)\bmod2.
$$
Then uniformly over those integers,
$$
\Pr(K=k)=
\frac{\sqrt{u/(v\alpha)}\,(2v/u)^{\epsilon/2}}{\sqrt{2\pi n}}
  e^{-n I(\alpha)}\bigl(1+O(n^{-1})\bigr),
$$
where the rate, with natural logarithms, is
$$
I(\alpha)=v\log2-v\log v+\alpha\log\alpha+u\log u.
$$
Its unique zero is $\alpha=1/3$ and $I''(\alpha)=1/[\alpha(1-\alpha^2)]>0$. Thus the two-parity effect persists for a rare fractional exponent, not just near the peak: relative to the even mismatch prefactor at the same fractional exponent, the odd one is larger by $\sqrt{2(1+\alpha)/(1-\alpha)}$.

**Proof.** Divide the exact histogram by $2^{n-1}$, and write $b=(n-k-\epsilon)/2$. The answer is $2^{b+\epsilon-n}\binom{k+b+\epsilon-1}{k}$. Put $l=b+\epsilon=nu+\epsilon/2$. Then $\binom{k+l-1}{k}=\frac{l}{k+l}\binom{k+l}{k}$. Stirling's formula with fixed shifts gives a factor $(v/u)^{\epsilon/2}$ in the binomial relative to unshifted $nu,nv$, and the power of two supplies another $2^{\epsilon/2}$. Its unshifted prefactor is $\sqrt{v/(\alpha u)}/\sqrt{2\pi n}$; the ratio $l/(k+l)$ changes it to the displayed result. The exponent is the displayed rate, and differentiation gives $I'(\alpha)=\log(\sqrt2\,\alpha/\sqrt{uv})$ and the claimed curvature. Compactness away from both endpoints makes the error in Stirling uniform.

At the uniform center the prefactor ratio is two, matching the earlier Gaussian law. If lags are weighted by crossings (factor $3^k$), the rate shifts to $I(\alpha)-\alpha\log3+\log((3+\sqrt{17})/4)$ and the minimizer becomes $3/\sqrt{17}$. The edge regimes $\alpha\to0,1$ require their own scaling. This is a fixed public Rule 126 calculation, not a result about Rule 30 or the prime gaps.
