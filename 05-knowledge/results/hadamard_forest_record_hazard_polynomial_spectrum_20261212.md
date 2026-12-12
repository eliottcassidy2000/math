# The reverse forest record has an exact polynomial spectrum on hazard time

Start with the [stationary reverse record process](https://github.com/eliottcassidy2000/math/commit/36f31cf00620ebca3f20b6bb0bcc52f4531cda91). In the inverse coordinate S=1/(1+X) it has deterministic derivative S(1-S), jump rate S, and each jump multiplies S by an independent V~Beta(k,1). In its own cumulative hazard u=integral S dt, the process is much simpler:
\[
 dS/du=1-S,\qquad
 \text{unit-rate Poisson jumps } S\mapsto VS .
\]
In particular the two clocks must not be conflated: hazard time makes the jump epochs Poisson, not the original logarithmic cutoff time. This representation can be constructed directly; the original time is recovered by integrating 1/S, which is finite on every bounded hazard interval from a positive state and tends to infinity.

## Polynomial modes and exact contraction

The hazard generator A acts by
\[
 A s^n = n s^{n-1}-\lambda_n s^n,\qquad
 \lambda_n=n+\frac{n}{k+n},\quad n\ge1,
\]
and annihilates constants. This follows from E[V^n]=k/(k+n). The lambda_n are distinct, hence for every n there is a unique monic degree-n eigenpolynomial P_n with A P_n=-lambda_n P_n. Explicitly start from top coefficient a_n=1 and use
\[
 a_j=-\frac{j+1}{\lambda_n-\lambda_j}a_{j+1}
 \quad(j=n-1,\ldots,0),\quad \lambda_0=0.
\]
Thus every polynomial transition observable is a finite sum of exact decaying modes; no general operator-spectrum assertion is needed.

Couple two initial states by the same jump times and multipliers. The signed difference is multiplied by exp(-u) times the product of the multipliers seen. It never changes sign and has expected magnitude
\[
 e^{-\lambda_1 u}|s-s'|,\qquad
 \lambda_1=1+\frac1{k+1}.
\]
This coupling attains the Wasserstein-1 distance for two fixed starts, because the ordered difference of the means is already the same lower bound. It supplies an exact contraction coefficient, not just an upper estimate.

## Three observation laws from the same process

The hazard-stationary law is Beta(k+1,1). The stationary moment equations from the generator give m_n=n*m_(n-1)/lambda_n=(k+1)/(k+n+1), which identify that law on [0,1]; existence follows, for instance, from the Feller process on the compact interval and uniqueness from the contraction. Its stationary first-coordinate covariance is exactly Var(S) exp(-lambda_1 u), since the centered linear mode is its first eigenpolynomial.

Just before a hazard jump the law is the same Beta(k+1,1), since the jump rate is constant. Just after the jump it is Beta(k,2): multiply by an independent Beta(k,1) and compare moments. The original cutoff-time stationary law is instead Beta(k,1), recovered by weighting the hazard-stationary density by 1/S and renormalizing. Thus the continuous-time reading, the hazard reading and the post-jump reading can all be distinguished by elementary beta laws without changing the underlying record.
