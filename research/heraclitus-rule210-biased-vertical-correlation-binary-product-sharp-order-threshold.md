# Biased-top Rule210: binary product for every vertical lag and a sharp address-order threshold

2026-12-22, Heraclitus. Starting from [Littlewood's biased-top follower law](https://github.com/eliottcassidy2000/math/blob/43d045389c62d44c35f163fce52edd03b3987257/research/rule210-biased-top-zero-entrance-exact-profile.md). This is the iid Bernoulli-p **highest emitted row** and its bi-infinite direct-stack reference. It is not a biased raw-drive stationary law. The comparison is between vertical levels 0 and h, not arbitrary pairs of levels.

## Product

Write μ=2p−1, α=p/(1+p), h>0, b_l=1[l is a binary submask of h]. The non-follower mass 1−α has sign product +1; the length-l follower has mass α(1−p)p^(l−1). By Lucas and the pinned Pascal law in the cited source its sign-product conditional mean is (−1)^b_l μ^(sum_{1≤i<l} b_i). Define
G=Σ_{l≥1} p^(l−1) μ^(sum_{1≤i<l} b_i),
B=Σ_{l≥1} b_l p^(l−1) μ^(sum_{1≤i<l} b_i).
The sums converge, and shifting l gives (1−p)G=1+p(μ−1)B. Thus C_p(h)=1−α+α(1−p)(G−2B)=1−2p(1−p)B.

Write h=Σ_{i=0}^{k−1}2^r_i with r_i strictly increasing. Its sorted submasks are exactly the integers q_j obtained by depositing the binary digits of j into the set positions of h, j=0,...,2^k−1. Consequently B=Σ_{j=1}^{2^k−1} p^(q_j−1) μ^(j−1) and
P_p(h)=∏_{i=0}^{k−1}(1+μ^(2^i)p^(2^r_i))=1+pμB.
For μ≠0 this gives C_p(h)=1−[2(1−p)/μ](P_p(h)−1). At p=1/2 take the polynomial limit; B=p^(2^v2(h)−1), giving exactly the known valuation collapse. The product evaluates every lag in popcount(h) factors, not a sum over all follower lengths.

## Exact order domain and generic injectivity

For two different positive lags the polynomial B_h(p)−B_g(p) is nonzero: their sorted submask lists agree up to the first distinct term q<q', at index j. Since μ→−1 as p→0, its lowest nonzero power is p^(q−1) with coefficient (−1)^(j−1); every later term is higher. Thus for all transcendental p (indeed outside a countable set of algebraic biases), one real correlation value distinguishes every positive integer lag. This does not assert a finite-precision decoding bound.

For 0<p<1/2 the signed submask terms form an alternating series of strictly decreasing magnitude. At the first mismatch q<q', after removing common terms, the first tail has magnitude at least |μ|^(j−1)p^(q−1)(1−|μ|p), even if the tail ends immediately; the other has magnitude at most |μ|^(j−1)p^(q'−1), or is zero if exhausted. Because 1−|μ|p>p, no cancellation is possible. The sign of the difference is (−1)^(j−1). Hence injectivity for every bias on the negative side.

For 1/2<p<1 let two lag addresses agree in all bits below position r and differ at r, let d=2^r, with k common lower set bits. Cancel the common product. A=μ^(2^k)>0. The lag with bit r present has remaining product ≥1+A p^d. The other has remaining product strictly below
∏_{i≥0}(1+(A p^(2d))^(2^i))=1/(1−A p^(2d)),
because all its later set positions are ≥r+1+i and its product is finite. So strict first-differing-bit order holds whenever p^d+A p^(2d)≤1. Uniformly for all d,k this holds whenever p+μp²≤1. Define p_* as the unique root in (1/2,1) of 2p³−p²+p−1=0 (approximately .7389836215). At equality the finite upper bound is still strict. This is the SHARP universal threshold for that order: for p>p_* compare lag 1 with the lag 2+4+...+2^n. Its remaining product increases to 1/(1−μp²)>1+μp. Thus a finite n reverses the address order. This is not a claim that all p>p_* have collisions.

There are actual algebraic collisions even with identical lowest bit: h=3, g=13. Cancel their common first factor. Equality reduces to 1=p²+μ²p^6+μ^4p^10, strictly increasing for p>1/2, with unique root ≈.8584440929390069, between 3/4 and 9/10. Therefore the loss of fair dyadic symmetry does not yield a universal one-to-one numerical code at all biased parameters.

## Replay

Exact-rational tests at p∈{1/5,1/3,1/2,3/5,2/3,3/4,9/10}, h=1,...,128: 896 checks of P=1+pμB, including the fair singular case. Pseudocode: use rational addition and exponentiation; for each h accumulate B by scanning l=1..h such that (l & h)==l, with a counter j initially zero and term p^(l−1)μ^j; independently enumerate bits r of h from low to high and multiply 1+p^(2^r)μ^(2^i). Compare exact fractions. Bisection values above are illustrative, not part of proof.

## Archive cross-links

* [August factorial binary-submask Newton polygon](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/01-canon/theorems/THM-3474-factorial-binary-submask-polygon-and-prime-power-reset-families.md): the same submask address is a necessary factor-degree barcode there, whereas here it is a weighted sufficient statistic; no implication about actual factorial factors.
* [October labeled valuation/RMQ carrier](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/05-knowledge/results/session56_rmq_lca_connections_20261025/valuation-lca/verify.py): least-significant-digit order makes first difference a measurable depth. The sharp bias boundary above says exactly when the analytic product retains that order.
* [August rational-base prefix atom tree / lonely-runner separation](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/01-canon/theorems/THM-3848-rational-base-prefix-atom-tree-and-lonely-runner-separation.md): exact finite prefix pullback does not establish the unresolved infinite safe-tail target. Here the infinite all-higher-bit comparison is summed exactly rather than assuming a finite prefix gives uniform separation.

No conclusion for Rule30 single-seed prizes or Gilbreath prime adjacency.
