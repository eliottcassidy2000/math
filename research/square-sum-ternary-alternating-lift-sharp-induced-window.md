# The alternating ternary lift has a sharp induced square-sum window

The [7–21–63 ladder proof](https://github.com/eliottcassidy2000/math/blob/4e39fec571e46e0490ce43e07493d0bf23db34d8/research/collatz-seven-ternary-ladder-square-sum-births-and-zsigmondy-clock.md) lifts a three-edge square-sum path through two rungs by preserving its alternating signs. The same map gives a sharp *induced* lift for any marked bipartite bank.

Let m=3^h with h≥1, c=(m²−1)/2. On two named copies of the positive integers (or any subsets with marks), put
`F_+(x)=m²x+c,  F_−(y)=m²y−c.`
These positive labels are injective within each shore and disjoint across shores. Across shores the sum is m²(x+y), so it is a square iff x+y was a square. On the plus shore the sum is −1 mod 3, so no new edges appear.

On the minus shore the sum is m²(x+y−1)+1. If square, its positive root is ±1 mod m²: the two factors of z²−1 are coprime at 3, so one absorbs all 2h digits. Conversely for each k≥1 the possibilities z=m²k±1 produce precisely the false-edge sums
`x+y = 1+m²k²±2k.`
The smallest is m²−1, yielding a sharp induced window: for all distinct source labels ≤H no within-shore edge appears iff H≤(m²−1)/2. At the first larger order H=(m²+1)/2, the two minus labels with source values H and H−2 have sum m²−1 and create the edge. If sources are a specified subset one can test its actual marked pair sums against the full displayed list instead of using this uniform cutoff.

In particular an arbitrary finite marked bipartite square-sum graph, keeping all cross-shore incidences and ignoring the same-shore edges in the original square-sum graph, embeds as an induced subgraph of the positive square-sum graph at suitable ternary square scale. This is an exact closed form for the previously used alternating lift; it does not provide a Hamilton path visiting unused labels, settle square-sum Hamiltonicity, or claim the input graph was induced with respect to same-shore edges.

The missing root phase plays the same role as the extra digit in the Zsigmondy clock: plus and minus have identical cross-shore scaling, but only the minus shore can create a fake contact after quotienting. Compare [opposite-index parity square-sum embeddings](https://github.com/eliottcassidy2000/math/blob/d616add5c2390ae3100868bd484fe92df40547a7/research/square_sum_bipartite_subdivision_parity_scale_20261214.md), which solve a different prescribed-label problem by a prime/parity lift.
