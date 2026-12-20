# An explicit size law at the descending ledger's critical star scale

The [cubic majority-star crossover](https://github.com/eliottcassidy2000/math/blob/305514a02a92bcc6b669081fc7a9bef17cffa6d8/research/gilbreath-descending-ledger-growing-cut-cubic-crossover.md) gives the conditional limit of the total small-block size S/k² as an exponential tilt of the Borel stable limit. When k/n^(1/3)→c>0, write a=c³. The conditional limit has the explicit density
```
f_a(y)= [exp(sqrt(2a))/sqrt(2π)] y^(−3/2)
        exp(−1/(2y)−ay),  y>0.
```
It is inverse Gaussian with mean 1/sqrt(2a) and shape parameter 1. Its variance is (2a)^(−3/2). These are moments of the limiting law; no claim of finite-n moment convergence follows without additional uniform integrability.

Indeed the untilted density y^(−3/2)exp(−1/(2y))/sqrt(2π) has Laplace transform exp(−sqrt(2t)), by the Gaussian integral (or the ordinary Brownian first-passage density at level one). Multiplication by exp(−ay) and division by exp(−sqrt(2a)) gives the formula. Thus the explicit conditional Laplace transform is
```
exp(sqrt(2a)−sqrt(2(a+t))).
```
Its derivatives give the moments above. There is an equivalent interpretation: the first hitting time of level one by Brownian motion with positive drift sqrt(2a). This follows as well by multiplying the driftless hitting-time density by exp(drift−drift²y/2). The driftless crossover limit had infinite mean; conditioning on the star changes the whole tail, not just the mean.

With the [fixed-k joint clock](https://github.com/eliottcassidy2000/math/blob/67e58f4fd7bcc6180cf3e96d3684299acb96d8d6/research/euler-permutation-ledger-last-cut-joint-clock.md), this distinguishes two cuts: fixed k samples discrete Borel blocks, while the growing critical cut measures an inverse-Gaussian total after selecting a topology. The exact name-independence in the source survives this explicit transformation. Abstract ledger model only, not prime adjacency.