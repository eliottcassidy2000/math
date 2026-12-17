# The rare cyclic simplex alias has a log-periodic leading exponent

The [single-shell dominance theorem](https://github.com/eliottcassidy2000/math/blob/0112e50215257883b0ba9acdb651d301578040fa/research/circulant-prime-power-shell-isolation-dominates-metric-exceptions.md) makes the [sharp rarity order](https://github.com/eliottcassidy2000/math/blob/82ea2d435a87dd8c7c4723a881a4e7b4a469a049/research/circulant-prime-power-metric-exception-sharp-sqrt-n-log-n-rate.md) more precise: the leading exponent depends on where the optimal shell depth lands between integers. There is **no single leading constant**, even with p fixed.

Fix an odd prime p, put n=p^e, and let q_e be the probability that the labelled cyclic simplex has an alias beyond converse. All logs below are natural unless a base is displayed. Set
```
A=(p−1)log 2/2,           B=(p−1)log p/(8p),
t_e=(e−log_p e+log_p(A/B))/2,   δ_e=dist(t_e,Z).
```
Then
```
−log q_e / √(e p^e) = 2√(AB) cosh((log p) δ_e) + o_p(1).
```
In particular its lower and upper subsequential limits are respectively 2√(AB) and 2√(AB)cosh((log p)/2); every intermediate value occurs. To normalize by √(n log n) instead, divide both endpoints by √(log p).

## Reduction to the two nearest depths

The cited dominance theorem gives q_e=(1+o(1))Σ_t exp(−C_e(t)), where the singleton cost is
```
C_e(t) = A(p^(e−t)−1) + ((p^(t−1)−1)/2) (−log β_p(p^(e−t))).
```
Here β_p(L) is the equality probability for p independent binomial counts. The elementary bounds from the earlier rarity proof give −log β_p(L)=((p−1)/2)log L+O_p(1): the largest atom bounds the sum above and a √L-sized central interval with fixed mass bounds the sum below. The logarithm of the singleton sum differs from the minimum cost by at most log e+o(1).

Every minimizing depth lies within O_p(1) of t_e. Indeed the value at the nearest integer to t_e is O_p(√(e p^e)); far outside [e/4,3e/4] one cost term is already Ω_p(p^(3e/4)), and in the central range the two terms bound constant multiples of p^(e−t) and e·p^t from below. Once |t−t_e| is bounded, e−t=e/2+O_p(log e) and the cost is uniformly
```
A p^(e−t) + B e p^t + o_p(√(e p^e)).
```
The two main terms equal √(AB e p^e) times p^(t_e−t)+p^(t−t_e). Their minimum over integer t occurs at the nearest integer to t_e, giving the claimed cosh factor. This assertion concerns the leading exponent: lower-order terms can decide which of two nearly tied depths actually dominates.

To see all subsequential phases already on the even-depth subsequence, t_(2m) modulo 1 equals a constant minus (1/2)log_p(2m) modulo 1. The latter logarithm is unbounded, and its increments tend to zero, so it crosses every prescribed phase with errors tending to zero along a subsequence. Thus δ_e has all subsequential values in [0,1/2]. The lattice effect survives in the leading rate. This is a probability over signed tournament charts, not a density statement about primes or a claim about tiling.
