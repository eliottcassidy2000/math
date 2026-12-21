# Signed phase banks have the same post-Gamma minimax order

[Hadamard’s bounded cancellation band](https://github.com/eliottcassidy2000/math/blob/2614692df3c93ec58ae73b28bb0401e6455f5845/research/hadamard-pell-post-gamma-positive-bank-minimax.md) and [Hardy’s matching uniform-bank upper bound](https://github.com/eliottcassidy2000/math/blob/276ba05fc9f6c152d299e4ba7693d62bb3a00922/research/hardy-erdos367-uniform-bank-post-gamma-joint-window.md) give the same minimax order even for **real signed** banks with total mass one, without a total variation bound. The key is to avoid the missing frequencies before taking matrix rank, instead of estimating the bank's coefficients at those frequencies.

## Sparse moment matrix lemma

Suppose at most J positive frequency labels in 1,…,L are bad, and L+1≥2M(2J+1). On integers 0,…,L join two if their absolute difference is a bad label. Its maximum degree is at most 2J. Greedy deletion chooses an independent set S of size n=2M, so all its nonzero differences are good.

For a bank μ supported on at most M shifts, with signed weights summing to one, form T=(μ̂(i−j)) indexed by i,j∈S. It has rank at most M, as each atom contributes a rank-one matrix regardless of sign, and its diagonal is one. On its kernel T−I acts as minus identity, so ||T−I||_F²≥n−M. Each given signed difference occurs in at most n ordered pairs. Thus
```
Σ_(good 0<|k|≤L) |μ̂(k)|² ≥ (n−M)/n = 1/2.
```
No control of μ̂ on the deleted band is needed. The same proof works for complex weights if both signs of the listed labels are counted. This is a general bounded-hole moment-matrix substitute for Fejér positivity.

## Application

In Hadamard’s notation, assume M→∞, hM→0, and M≥((κ+1)/a+δ)log(1/h) for fixed δ>0. The cancellation band has uniformly bounded J. Take L=2M(2J+1)−1, still with hL→0. At every good nonzero label through L the transfer is at least c h^(κ+1)L^(κ−3/2) for 0<κ<3/2, with the constants and normalization of the cited proof. Apply Parseval to the lemma to get the signed-bank lower bound Ω(h^(κ+1)M^(κ−3/2)). For 0<κ<1/2 the known equally spaced positive bank matches the order, so signed weights do not help in this window. This concerns the marked model, not the unrestricted Erdős problem.
