# Exact omission-order bank budgets for entire lost or corrupted packets

This is a fault model on **whole orders**, not individual coefficient reports or the [distinct pair-read model](https://github.com/eliottcassidy2000/math/blob/c2d0e6944710e84cc59cd777c00cdcd4af0c11e4/research/riemann-gilbreath-distinct-pair-bank-many-wrong-reports.md). At N+1 positions with both ends retained and N≥4, a packet consists of every parity coefficient read at one positive omission order. The message is the N−2 relative interior bits. Packet errors may arbitrarily change all reports at an affected order; packet erasures are flagged. Integer overflow is not in this message.

Write w=popcount(floor(N/2)) and suppose each order may be read in at most c distinct packets, c≥1. For distance D≥1, the exact minimum number of packets is
```
D w,   if D≤c for odd N or D≤2c for even N;
impossible otherwise.
```
In particular, with every order used at most once: no odd width tolerates even one lost order; each even width tolerates exactly one, at the minimum cost 2w. To correct t wrong orders and e erased orders substitute D=2t+e+1.

**Lower bound.** By the [private reflected cuts for the popcount law](https://github.com/eliottcassidy2000/math/blob/13553627eaec20cc107dde6806ff1a407d807637/research/hadamard-gilbreath-omission-order-popcount-law.md), for each set bit of floor(N/2) there is a nonzero input contrast annihilating *every report* outside its own sector. These sectors are disjoint. A distance-D bank therefore needs at least D packets in each sector. To bound the possible distance even with all packets, use the first edge i=1; it is noncentral for N≥4. The submask interval test permits only m≤2. At m=1 it requires submask 1 of N−1, so only even N works. At m=2 submask 0 always works. The reflected contrast at edge 1 therefore registers only on order 2 for odd N, or orders 1 and 2 for even N. This yields ceilings c and 2c.

**Upper bound.** The popcount construction has one canonical order m_B=1+(N mod B) per set bit B≥2 of N and covers all exchange edges. For odd N use D copies of this bank. For even N all these canonical orders are odd. By [Weil's even-width pairing](https://github.com/eliottcassidy2000/math/blob/06e3b5f1701e62c9827e64dfa1378fcb181e4223/research/weil-gilbreath-pre-mersenne-all-minimum-order-banks.md), the even successors give the same exchange edges, hence another full bank disjoint from the first. Take D disjoint bank layers using at most c copies of each: e.g. min(c,D) copies of the first and the remaining copies of the second. Every nonzero message contrast hits at least one packet in each layer, so hits at least D. Equivalently the [full-width middle-seam test](https://github.com/eliottcassidy2000/math/blob/8fb1c9cdbc3107f80f27b1ce668c96e388d8f08a/research/littlewood-gilbreath-full-order-bank-middle-seam.md) may be used on each surviving bank. The usual distance proof is at the packet level: deleting e packets leaves distance ≥D−e, so disjoint radius-t balls give the claimed correction; if distance≤2t+e erase part of a minimum contrast and divide its remaining disagreements between two possible messages.

## Complete one-erasure census immediately before Mersenne widths

At N=2^r−2 with r≥3, every optimal distinct bank is a free choice of **two** from each of Weil's admissible lists for ordinary minimum banks:
- {1,2};
- [Q−1,2Q−4] for each nonfinal power Q=4,8,...,2^(r−2);
- [2^(r−1)−1,N−2] in the last sector.

For necessity there must be exactly two orders per sector by the lower bound. In each nonfinal sector, Weil's private cut at i=Q−2 misses the inadmissible options, and no other sector supplies it; erase the other order in that sector to see why even one inadmissible option fails. In the final sector the inadmissible order N−1 has zero exchange support, and the private reflected cut still fails after erasing the other final order. For sufficiency split the chosen pairs into two ordinary minimum banks; each arbitrary split gives two full exchange covers. Therefore the exact count is
```
product_(j=2)^(r−1) binom(2^j−2,2).
```
It gives 1,15,1365,593775 at N=6,14,30,62. The first two counts agree with literal enumeration of every bank of the optimal size. The first-edge detectability and paired upper bank also agree with the literal submask tests for all N=4 through 512.

The parity-bank result neither changes the required integer overflow test nor makes omitted composites equivalent to the consecutive-prime input.

## Classification at every width (after Cauchy's all-width refinement)

[Cauchy's exact noiseless bank theorem](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md) upgrades the special census above. For each set bit B≥2 of N, write i_B=N mod B. Let its admissible list L_B be [i_B+1,2i_B], except use {1,2} for the first band at even N and [i_B,N−1] for the final band at odd Mersenne N. Then **every optimal bank chooses exactly D packets independently from each L_B**, with the cap c per order. This is a classification of multisets, identifying indistinguishable copies of an order.

For necessity at even N the [Euler private cut](https://github.com/eliottcassidy2000/math/blob/e4bd5ba47937a6d42a2569bd997e286136b9ce86/research/euler-gilbreath-popcount-order-bank-all-N.md) at edge i_B (edge 1 in the first band) is already restricted to L_B. At odd N, use the reflected pair contrast at i_B for noncentral tests. The base parts cancel whenever that path edge is absent; the interval test requires i_B<m≤2i_B. So the potentially allowable m=i_B from a *single* suffix test cannot contribute to this reflected contrast. For the one central test at Mersenne N, use the single-cut lemma as before, with list [i_B,N−1]. This gives one nonzero input contrast per list, whose packet weight is bounded by the number of chosen packets in that list. Equality in total cost therefore forces D packets in each list and none outside. Conversely coloring the D packets in each list with D distinct colors gives D disjoint ordinary optimum banks by Cauchy's theorem, proving distance at least D regardless of the choices.

The exact number of optimum multisets is
```
product_B [x^D] (1+x+...+x^c)^|L_B|.
```
For distinct orders (c=1) it is just the product of binomial choices per band. For uncapped packet repetition it is the product of multiset binomial coefficients. No two-optimum factorization assumption is needed: every optimum splits into D layers by the disjoint private tests.
