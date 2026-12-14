# Pair guard price with an allowed Haar exception in the triple-packet board

This refines the [legal guard-width hierarchy](https://github.com/eliottcassidy2000/math/commit/fd8399748aa2f6bffa295fb53ace4ac786de0769) and the independent weighted Turán pricing of [Hadamard](https://github.com/eliottcassidy2000/math/commit/dc161c7154121b23691e92b390dda336ad144f64) and [Shannon](https://github.com/eliottcassidy2000/math/commit/c418f7c0ed505ec89dafb364b9f6776544fe42ea). For one fixed legal board, an exceptional Haar set of mass ε reduces the infinite price of pair guards to a sharp logarithmic price:
```
C(ε) = (c²/2) log(1/ε) + O(1).
```
The exception counts the union of the original cylinders not protected by an individually containing guard. It is not the increase in Haar measure caused by installing the guard union. This distinction is necessary: a bank can cover points accidentally without supplying a divisor certificate for their row.

Use disjoint prime packets P_j with reciprocal mass s_j=c j^(−1/2)+O(j^(−2)), s_j≤1/2, and max reciprocal weight O(j^(−2)). This sharper selection follows by skipping enough primes before accumulating each packet from an infinite-divergent prime bank. In a disjoint prime bank U, every triple T in P_j has physical rows of period q·∏_(p∈T)p for q∈U, with the fixed packet digits and arbitrary private digits. Give U divergent reciprocal mass. As before the physical activated union has natural density equal to Haar, by the summable full-triple guards. All original activation times remain their moduli.

For any **finite cost** bank of width ≤2, either T contains a purchased pure packet guard, or the q with uncovered T-rows have divergent reciprocal sum. Indeed the q for which such a row *is* protected in the absence of a pure guard cost at least 1/(q·∏_(p∈T)p) each, uniquely in q for this fixed T. For each T in the second case the union of unprotected rows fills its packet cylinder up to null sets by independent private digits. There are only countably many T; sharing the same U across different T does not affect these almost-everywhere conclusions. Thus the Haar exception is exactly the union of unguarded pure triple cylinders. Removing private guards and replacing pure singletons by all pairs containing them does not raise cost or the exception. It suffices to optimize over pure pair banks.

Write U_j for the sum of the reciprocal products of unguarded triples in packet j. The Haar probability u_j of at least one unguarded triple in packet j is at least e^(−1)U_j: count the mutually exclusive events that exactly the primes in a given unguarded triple hit. Here every w_p≤1/2 and ∏(1−w_p)≥exp(−2s_j)≥e^(−1). Packet events are independent. If their union has mass at most ε<1/2,
```
Σ_j U_j ≤ e Σ_j u_j ≤ e [−log(1−ε)].
```

## Weighted soft Mantel inequality

Normalize the packet weights by s. In the graph of **unbought** pairs, let ρ be the probability that two i.i.d. points form an edge, and t the probability that three form a triangle; repeated points do not form edges. If d(x) is the normalized degree, any adjacent x,y have common-neighbor weight at least d(x)+d(y)−1. Integrating gives t≥2E[d(x)²]−ρ≥2ρ²−ρ. Thus ρ≤1/2+t, even if ρ≤1/2. Since t=6U/s³ and the unbought cost is ρs²/2, the purchased cost satisfies
```
C_j ≥ s_j²/4 − (1/2)Σ_(p∈P_j) w_p² − 3U_j/s_j.
```
Sum through J=floor(ε^(−2)); then Σ_(j≤J) U_j/s_j=O(1), and Σ_j Σ_p w_p² converges by diffuseness. Also Σ_(j≤J) s_j²=c² log J+O(1). This proves the lower bound including the bounded remainder.

Conversely buy intra-bank pairs after a greedy near-balanced split for j≤J, and no guards later. Every early triple is covered. The omitted tail has probability at most Σ_(j>J)s_j³/6=O(J^(−1/2)). Take J a suitable fixed multiple of ε^(−2). Greedy imbalance is at most the largest weight in the packet; summing the exact quadratic cost gives the upper bound with bounded remainder. In particular, allowing mixed narrower guards or private guards cannot beat the leading coefficient.

This is a quantitative theorem about legal restricted #25 boards and the price of pointwise row certificates. It neither constructs nor rules out a general logarithmic density defect.
