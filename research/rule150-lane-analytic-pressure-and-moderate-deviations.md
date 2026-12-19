# Analytic pressure and moderate deviations in Rule 150 lane activity

The [typical exponent](https://github.com/eliottcassidy2000/math/blob/a8f24d53b6d1c2f4452944ff1690beb0089d9f80/research/rule150-typical-active-lane-lyapunov-rate.md) and [positive-variance CLT](https://github.com/eliottcassidy2000/math/blob/72dd5f8f23fde442efe03aa37675df5d95ab7c96/research/euler-rule150-active-lanes-central-limit.md) extend to a full moderate-deviation window. For uniform N<2^k, let Y_k=log(1+M(N)) with M the active-lane count. For every a_k->infinity with a_k=o(sqrt(k)), and u>0,
```
lim a_k^(-2) log Pr(Y_k-k lambda >= u a_k sqrt(k)) = -u²/(2 sigma²),
lim a_k^(-2) log Pr(Y_k-k lambda <= -u a_k sqrt(k)) = -u²/(2 sigma²).
```
The exponent and variance are the same lambda and sigma²>0 as in the CLT. The additional input is a Hölder spectral gap, not merely contraction of the average diameter.

## A distance-sensitive contraction

Use the source's positive linear weight W and normalize the projective state to W=1. Each of the two one-step maps is Lipschitz there with a uniform constant K>=1. Split into independent blocks of five digits. A block is positive with probability p=1/8 (the four listed positive words); its entries are between one and five. Under the same digits, compare two states started at v,v'. Until the first positive block their Euclidean distance is at most K to the number of steps times |v-v'|.

At the first positive block normalize the two output states; both land in a uniformly interior simplex and their coordinate-ratio spread is bounded by a constant times their Euclidean separation. Use these normalized vectors as raw inputs to the rest of the products. The ratios remain in a fixed compact part of (0,infinity); nonnegative further maps replace ratios by convex averages, and each further positive block contracts the spread by at most 4/5, as in the typical-rate proof. The final projective distance is bounded by a constant times that raw spread.

Choose gamma>0 so small that (1-p)K^(5 gamma)<1. Conditioning on the first positive block (or no positive block at all) gives
```
E |V_k(v)-V_k(v')|^gamma <= C beta^k |v-v'|^gamma
```
for some beta<1. Indeed the first-hit geometric sum is bounded by the convolution of powers of (1-p)K^(5 gamma) and 1-p+p(4/5)^gamma, both strictly below one. Replace beta by a slightly larger number to absorb the polynomial factor. Thus the Markov operator P contracts the Hölder seminorm exponentially, and the sup norm of P^k f−pi(f) follows by averaging against the stationary law. On the Hölder space the constant eigenfunction at eigenvalue one is isolated and simple, while the rest of the spectrum is in a smaller disk.

## Analytic tilt and tails

Let g(v,b)=log W(F_b v) at W(v)=1. The tilted operator
```
P_s f(v) = (1/2) sum_b exp(s g(v,b)) f(T_b v)
```
is analytic in s as a bounded operator on this Hölder space because g is bounded Lipschitz. For complex s close to zero, the spectral projection on a small circle about one is analytic by the resolvent Neumann series and remains rank one. A second circle with radius less than one bounds the complementary powers uniformly, again by the resolvent integral. Write gamma(s) for the leading eigenvalue, with gamma(0)=1. For S_k=log(W_k/W_0) one obtains
```
E exp(s S_k) = gamma(s)^k (A(s)+O(tau^k)),   A(0)=1, tau<1.
```
Here A is analytic, and the expansion and error hold in a fixed complex neighborhood of zero after shrinking it if necessary. Taylor expansion gives log gamma(s)=lambda s+sigma²s²/2+O(s³). The coefficients agree with the earlier rate and positive-variance CLT (equivalently compare the centered characteristic functions at s=i u/sqrt(k)). This proves analytic pressure near zero for the linear-weight observable, with an exponentially small finite-horizon spectral remainder.

Substituting s=theta a_k/sqrt(k) gives a scaled log Laplace transform tending to sigma² theta²/2 for (S_k-k lambda)/(a_k sqrt(k)) with speed a_k². Chernoff gives the upper tail exponent. For the lower exponent, tilt by theta=v/sigma² for a point v just beyond the desired tail threshold. Under this tilt the same log Laplace formula shows exponential concentration in any fixed interval around v (apply Chernoff on both sides after subtracting the tilted mean v). Unweight the mass in that interval and let v tend to the threshold. The left tail is identical with a negative tilt.

Finally a positive block in the last l digits makes x/W at least c phi^(-2l), since the post-block minimum coordinate is a fixed fraction of W and later coordinates cannot all fall below that minimum. The chance there is no such block is O(exp(-c' l)). Also log(1+x)-log W is bounded above by a constant because the nonzero integer lane registers give W bounded below. Hence the difference between Y_k and log W_k has an exponential tail uniformly on deviations o(k). At scale a_k sqrt(k) this error is superexponentially small relative to speed a_k². The moderate-deviation law passes to the physical lane count, without needing analyticity of a terminal observable at x=0.

This is a logarithmic variation theorem for Rule 150. It is not a large-deviation claim at speed k for arbitrary magnitudes, nor a result about the Rule 30 center.
