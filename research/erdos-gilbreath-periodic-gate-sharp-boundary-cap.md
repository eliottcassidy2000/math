# Sharp cap for a prescribed dyadic Gilbreath cycle

[Euclid's order-one Markov theorem](https://github.com/eliottcassidy2000/math/blob/0cf143066351e991362d470b1dc85f7eb815507e/research/euclid-gilbreath-markov-binary-lane-sharp-exponent.md) uses three periodic witnesses. An arbitrary dyadic cycle also has a witness, with an exact cap if the rest of the height lane is binary. This gives a sufficient condition for attaining the maximum cycle exponent of a finite-memory Markov source, without assuming that every cycle of that source is dyadic.

Write b_i for the gate between height entries H_i and H_(i+1); it evolves by Δb_i=b_i XOR b_(i+1) at every double step. The height update is
`H'_i=||H_i−b_i|−|H_(i+1)−b_i||`.
This is [the exact binary-lane update](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). Start on a one-sided lane, and require H_i∈{0,1} for i≥1; allow H_0 to be high. Its binary background stays binary, since it evolves by XOR.

## Matching the background to the named gates

For a given gate tape b, put H_(i+1)(0)=b_i(0) for all i≥0. Induction yields H_(i+1)(k)=b_i(k). Consequently H_0(k+1)=|H_0(k)−b_0(k)|. Put
`W_T(b)=sum_(k=0)^(T−1) (Δ^k b)_0`
with the summands treated as integers. Initial height 2+W_T survives at height exactly two after T double steps. Conversely, with *any* binary background the left spike cannot be replaced by its binary neighbor. While it stays at least two, open gates never increase it and charged gates cost at least one. Once binary it stays binary. So **2+W_T is the least cap in the binary-background class**, not just a sufficient bound. This construction differs from taking zero background, which can spend two at a charged gate.

For a word of period P=2^r, Δ^P b=0, so W_T stabilizes at W_P. Therefore the same cap and the same initial tape certify survival at *every* depth. The cost can be computed by the Pascal subset transform:
`(Δ^k b)_0=XOR_{j subset of k} b_j`, 0≤k<P.
This transform is invertible (indeed involutive over F₂), so across all P-bit period-dividing-P patterns the exact cap 2+j occurs binom(P,j) times at a fixed phase. The unique maximal cap P+2 occurs when the transformed column is all ones, namely for the input pattern with b_0=1 and all other period entries zero. A cyclic rotation may change the cap: the sparse boundary is a named perspective, not an unmarked period class. If the least period has an odd factor, the [periodic cooling theorem](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-binary-gate-periodic-and-fair-cooling.md) already excludes every fixed-cap witness, even with a nonbinary background.

## Finite-memory Markov application

For an order-r stationary binary Markov source on its finite history-state graph, weight edges by conditional probabilities. Discard unreachable zero-probability states and edges. Let ρ be the largest geometric-mean edge product of a cycle in the positive-probability graph. For fixed height cap M, the [one-gate sumset bound](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md) is polynomial in depth. Erasing cycles from any history path leaves at most a bounded number of edges and bounds each word's probability by O(ρ^T). Thus the survival exponent is at most ρ. If a maximizing cycle emits a dyadic-period tape with W_P≤M−2 at some phase, the matched background witnesses it for every T, so the survival exponent equals ρ. The cap can be minimized over the phases of that cycle. If a maximizing cycle has a nondyadic period, this sufficient condition gives no conclusion about the optimum: low-cost paths may pass through its states without reading that exact periodic tape.

No distribution assumption about consecutive prime gaps is used or implied. The input remains the certified binary gate lane, not a proof that the actual prime border acquires such a lane.
