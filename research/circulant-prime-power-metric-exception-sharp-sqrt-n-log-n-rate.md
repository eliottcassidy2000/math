# Sharp logarithmic rate for extra cyclic simplex aliases

For a uniformly random labelled cyclic tournament on n=p^e vertices, p an odd prime held fixed, write q_e for the probability that its simplex metric admits an alias beyond converse. The [shell graph](https://github.com/eliottcassidy2000/math/blob/a0607c4defc0c617871be94254c64f5e62fe746c/research/circulant-tournament-all-prime-power-fibers-shell-connectivity.md) makes q_e the probability of disconnection. The earlier [two-hub bound](https://github.com/eliottcassidy2000/math/blob/bc793ec8953307c13d2f28d766fe0ec4410f7241/research/circulant-tournament-prime-power-exact-fiber-distribution-and-typical-rigidity.md) gave exp(−Ω_p(√n)). Keeping the size of the bins instead of merely checking a tie gives the sharp logarithmic order:
```
−log q_e = Θ_p(√(n log n)).
```
This is a two-sided order bound, not an exact leading constant.

## A precise isolation probability

Let β_p(L) be the probability that p independent Binomial(L,1/2) counts agree. Uniformly for L≥1,
```
−log β_p(L) = Θ_p(log(L+1)).
```
The upper bound on β follows by bounding its maximum binomial atom by O(L^(-1/2)) and summing over the first count. For the lower bound, Chebyshev supplies an interval of O(√L) integer values holding at least half the mass; the power-mean inequality on that interval gives β_p(L)≥c_p L^(-(p−1)/2). For bounded L, 0<β<1 makes the log estimate uniform.

A shell t with 1<t<e has no edges to later levels exactly when its own sign word is constant on each root coset modulo p^t (all later martingale details on that shell vanish). It has no edges to earlier shells if every noncentral parent at depth t−1 has its p child counts equal. These constraints concern disjoint sign sets. With L=p^(e−t), the isolation probability is therefore **exactly**
```
2^[−(p−1)(L−1)/2] · β_p(L)^((p^(t−1)−1)/2).
```
The counts are respectively per opposite root pair on shell t and per opposite noncentered parent pair at depth t−1. Choose t to be an integer within one of (e−log_p e)/2. The negative log of the displayed probability is O_p(p^(e−t)+p^t(e−t+1))=O_p(√(ne)). An isolated shell suffices for disconnection; this proves the lower bound on q_e.

## Why any disconnection costs the same order

If the graph is disconnected, let t be the first shell outside the component containing shell e. If t=1, the edge 1—e is absent, costing exp(−Ω_p(n)). If 1<t<e, both 1—t and t—e are absent. The latter has probability exp(−Ω_p(p^(e−t))) because it tests independent bins of size one. The former has probability
```
β_p(p^(e−t))^((p−1)p^(t−2)/2)
  = exp(−Ω_p(p^t(e−t+1))).
```
No independence between these two events is needed: use the smaller of the two upper bounds. If t is outside [e/4,3e/4], one of the exponents is at least a constant times n^(3/4). Inside this interval their product is Ω_p(ne), so their maximum is Ω_p(√(ne)). A union bound over t changes only a logarithmic additive term in the exponent. Since e=log_p n, this gives the other direction.

The bottleneck is an intermediate scale: forcing equal sums across many large bins and forcing a smaller number of individual coset signs both cost the same order there. This is a probability on named cyclic sign charts, not a prime-gap density result, an isomorphism census, or a geometric tiling claim.
