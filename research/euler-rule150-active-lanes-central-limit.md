# Gaussian fluctuations of Rule 150 log activity at uniform distance

The [typical-rate proof](https://github.com/eliottcassidy2000/math/blob/a8f24d53b6d1c2f4452944ff1690beb0089d9f80/research/rule150-typical-active-lane-lyapunov-rate.md) gives a log growth rate λ<log φ, with a uniform expected contraction from positive five-bit words. The same contraction yields a central limit theorem with *strictly positive* variance. If N is uniform on 0,…,2^k−1, then
```
(log(1+M(N)) − kλ)/sqrt(k)  converges in law to Normal(0,σ²),
σ²>0.
```
This is a fixed column of Rule 150, not a central limit claim for Rule 30.

## Projective chain and martingale

Use the two maps F_0(x,z,y)=(2x,x+y,z), F_1(x,z,y)=(z,x+y,2y). Let W=x+y+z/φ, normalize to the compact simplex W=1, and write T_b v=F_b v/W(F_b v). Let P f(v) be the fair average of f(T_b v). The four positive words in the typical-rate proof give an exponentially decaying *expected diameter* of images of the entire simplex, by coupling the same future bits. Indeed prior to the first positive word the simplex has bounded Euclidean diameter; after it coordinate ratios are bounded and further positive blocks contract their range. It follows that P^k f has exponentially small oscillation for Lipschitz f. For continuous f it has vanishing oscillation by uniform continuity. A stationary law π exists by compactness and Cesàro averaging of this continuous chain; the coupling gives uniqueness and uniform convergence of P^k f to π f.

Define g(v,b)=log W(F_b v) and `gbar(v)=mean_b g(v,b)`. Then g is bounded and Lipschitz, even at the boundary. Consequently λ=π gbar (the same rate by the uniform mean contraction and the typical-rate result), and
```
u = sum_(j>=0) P^j (gbar−λ)
```
is a uniformly convergent series of continuous functions, with (I−P)u=gbar−λ. For V_i=T_(b_i) V_(i−1), the variables
```
D_i = g(V_(i−1),b_i) − λ + u(V_i) − u(V_(i−1))
```
are bounded martingale differences. Their conditional variance is the continuous function h(v)=mean_b [g(v,b)−λ+u(T_b v)−u(v)]². The average of h(V_i) tends in L² to π h: uniform convergence of P^j h makes distant covariances uniformly small, and the mean converges by the same uniform mixing. Thus the bounded-increment martingale central limit theorem gives variance σ²=π h. The bounded coboundary does not affect the limit for log W.

## Why the variance cannot vanish

The support of π is invariant under both T_0 and T_1: each transition has probability 1/2, and each map is continuous. Apply a positive word to any supported state, then T_0 repeatedly. Because the x coordinate is now positive, this converges to the fixed projective point v_* proportional to (1,2/3,1/3). Therefore v_* is in the support. At v_* the zero branch has W multiplier exactly 2 and its coboundary is zero, so h(v_*)≥(log 2−λ)²/2>0. Continuity gives positive π h.

Finally, a positive word in the last O(log k) bits makes every component at that point a fixed fraction of W. Each subsequent step cannot decrease the minimum component, while W grows at most by φ² per bit. The probability that no such word occurs in that window tends to zero by using independent five-bit blocks. Hence log(1+M(N))−log W is O(log k) with probability tending to one (W is bounded below since the integer lane register is nonzero). This transfers the CLT to the observed lane count. The variance is the stated stationary expectation, not a fit to simulated columns.
