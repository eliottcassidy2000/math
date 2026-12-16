# Exact precision and error tradeoff for ternary Collatz packet reads

Use the named buffered packet construction of [Shannon](https://github.com/eliottcassidy2000/math/blob/595f032d0548a42157e6793d244cd3d45c1306a4/research/collatz-interior-ternary-checkpoints-exact-gap-bit-slots.md), which is a different observer from [Hardy's arbitrary-time fixed wheel](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9fb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md). The alphabet and known buffers are supplied; the \(n\) packet choices are independent bits. A query is a packet-boundary residue modulo a power \(3^h\), with \(h\le H\) when capped. A wrong answer means an arbitrary whole residue is wrong. Repeated queries, when used, are separately reported and can fail independently; no claim of robustness to corruption of the underlying integer is made.

Put \(r_i=2+t_i\), where \(t_i\) is the known buffer length, and \(R=\sum r_i\). For \(e\) wrong replies and \(s\) erased replies put \(d=2e+s+1\). The required fixed number of queries under a common cap \(H\) is exactly
\[
d\,G(H+1),
\]
where \(G(B)\) is the number of blocks in the greedy partition into longest consecutive intervals of weight at most \(B\) with individual weights \(r_i\). If any packet weight exceeds \(B\), recovery is impossible. In particular for equal weights \(r\), the exact number is \(d\lceil n/\lfloor(H+1)/r\rfloor\rceil\). Without any errors or erasures the same read lower bound holds adaptively, even to detect whether any break exists. Without a cap, **one** residue at precision \(R-1\) recovers all packet bits, and no shallower single ternary checkpoint does.

## Why these are precisely weighted interval reads

At boundary \(j\), the last bits within the precision budget are a suffix. The slot of bit \(i\le j\) is
\[
t_i+\sum_{i<l\le j}r_l=\sum_{i\le l\le j}r_l-2.
\]
It is visible exactly when this valuation is strictly below \(h\), so \([i,j]\) is visible iff its weight is at most \(h+1\). The latest differing bit gives a unique lowest valuation, making the report injective on its visible bits. Fixed precision greater than the seed slot contributes no additional distinctions in the lower-bound family: realize each of the finitely many candidate words with the same initial 3-adic residue to at least the greatest precision used, using CRT. Thus every capped query is exactly a sufficient statistic for a weighted interval, not merely an upper bound on its information.

## Lower and upper bounds with report faults

For two assignments, the report distance is the number of query intervals meeting their set of differing coordinates. Consequently the code's minimum distance is exactly the minimum coverage of any coordinate. Correction of \(e\) errors and \(s\) erasures is therefore equivalent to covering every bit at least \(d\) times. This remains a necessary condition even for detection of any break: compare the all-zero assignment with a single-flip assignment and split their differing coordinates among allowed corruptions and erasures.

Mark the first coordinate of each greedy block. An allowed interval cannot meet two marked coordinates: the greedy block that begins at the first one stopped immediately before the next because adding that next coordinate exceeded \(B\). Any cover, therefore, requires at least \(d G(B)\) queries. Conversely, repeat each greedy-block query \(d\) times; every packet is covered at least \(d\) times. For adaptive noiseless detection, follow the all-zero transcript: every marked coordinate must have been seen or flipping an unseen one produces the same transcript. The proof does not give a sharp adaptive noisy bound.

## An exact total-trit tradeoff

For any bank with \(q\) nonempty queries and minimum distance \(d\), its sum of requested precisions is at least \(dR-q\): each query spends at least its interval weight minus one, and weights on covered coordinates count at least \(d\) times. If \(dG(B)\le q\le dn\), split the \(d\) copies of the greedy partition into exactly \(q\) intervals, without changing covered multiplicities. At the minimal precision of each interval this **attains** \(dR-q\), all while obeying the same cap. In the noiseless model and with any \(1\le q\le n\) uncapped reads, the Pareto boundary is \(R-q\). This quantifies when a growing mark can safely aggregate guarded packets and how much precision trades for one more checkpoint; it is not a lower bound on exact-height queries or a claim about recurrence.
