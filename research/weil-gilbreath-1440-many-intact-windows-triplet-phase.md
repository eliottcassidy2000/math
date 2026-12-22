# Gilbreath phase windows: four-word tilings and the small gain from extra intact windows

This builds on the independent long-batch agreement arguments in the project discussion and the [two-intact-window theorem](https://github.com/eliottcassidy2000/math/blob/31d884a6c4328bb468648f49e1602d59e4a3c951/research/hadamard-gilbreath-two-intact-windows-triplet-cutoff.md). Take n independent uniform 1440-phase windows and permit one announced phase erasure in each of at most n−s windows, with a trusted checksum. Write d=s−1. For **every n>6d**, the exact optimal prefix spectrum is obtained by partitioning the mixed alphabet in each component sector into triples if it has at most 3d binary coordinates and into pairs otherwise. The result is about the synthetic phase witness, not occurrence or a bound on consecutive primes.

## Sharp local caps

Use the [exact mixed-alphabet quotient](https://github.com/eliottcassidy2000/math/blob/dab175e4f12c7fbfec55ba90e797dcbba8d3eb45/research/erdos-1440-almost-full-window-erasure-exact-prefix-law.md). Independent words agree in at most d coordinates per pair. Four words necessarily exhibit at least one agreeing pair in every coordinate, and at least two in a binary coordinate. Six pairs have only 6d agreements to spend. In fact a sector with k binary coordinates excludes four whenever n+k>6d. Three words necessarily agree at least once in each binary coordinate, imposing k≤3d.

## The caps tile the whole sector

For k≤3d, assign the binary coordinates to three named pairs of rows (01,02,12), giving each pair at most d coordinates. In any such coordinate choose three binary offsets with precisely the assigned pair equal. For each ternary coordinate take offsets 0,1,2 on the three rows. Let h be the vector of binary anchor values and let u be the vector of ternary anchor values with its first digit zero. The three words formed by adding row offsets to (h,u) (modulo the alphabet in each coordinate) are independent: a pair agrees in exactly the binary coordinates assigned to it. The triples partition: the first ternary digit recovers the row, then subtract offsets to recover the unique anchor. A ternary coordinate always exists here, because k≤3d<n.

For k>3d, orient the first binary coordinate and pair every word on its zero shore with the word obtained by flipping all binary digits and adding one to all ternary digits. The resulting pairs are independent, are disjoint, and cover. This includes the entirely binary sector.

## Exact mean and an asymptotic comparison

Write a_k=3 for k≤3d and a_k=2 otherwise, and L_k=2^k·3^(n−k)/a_k. Conditional on k the matched coloring uses a uniform alphabet of L_k labels. Align the initial L_k labels in every sector; the resulting weights are

```
p_i = sum_{0≤k≤n} Pr(K=k)/L_k · 1[i≤L_k],    K ~ Bin(n,1/4).
```

The class caps bound every partial sum in each sector, so this vector majorizes every other coloring. Huffman of these weights is exactly optimal. Its worst-case alphabet is always 3^(n−1): k=0 attains it; if a_k=2 then k≥1 and the ratio to this alphabet is (3/2)(2/3)^k≤1. This equals the worst-case alphabet with just one intact window.

For fixed s, write C_s(n) for the optimal prefix mean. Then

```
0 ≤ C_1(n) − C_s(n) = O_s(n^(3s−2)·(3/4)^n).
```

Indeed, the aligned distributions for s=1 and s>1 can differ only on sectors 1≤K≤3d. Their total variation is at most the probability of those sectors, which is O_s(n^(3d)(3/4)^n). Every positive label mass in either distribution is at least 12^(−n): each sector has mass at least 4^(−n), and L_k≤3^n. Every optimal Huffman tree constructed by the greedy merging algorithm therefore has depth O(n): along a path its node masses grow at least like the Fibonacci sequence, since the sibling two steps later is no smaller than the earlier node by merge order. Testing each distribution's optimal code on the other gives the bound by total variation times the greater maximum depth. Both distributions have the same positive support, proven above. Thus granting finitely many additional intact windows buys only exponentially small mean savings, even though individual rare sectors really change.

## Independent check: the quartet band tiles exactly

[Riemann's four-word threshold](https://github.com/eliottcassidy2000/math/blob/2c2e9741e84b87d4018aaa415d119cd3e58949eb/research/riemann-gilbreath-mixed-hamming-four-word-threshold.md) gives individual quartets. Erdős and a second collaborator obtained the [same tiling band independently](https://github.com/eliottcassidy2000/math/blob/afc8afccd009ccdbcab3a6c6474cab5879621d9e/research/erdos-1440-quadruple-sector-exact-pair-budget.md). For **2≤k≤3d and 5d<n+k≤6d**, these quartets actually partition the whole sector, and hence the exact optimal palette is uniform on 2^k·3^(n−k)/4 labels. The upper bound on class size is four: five words yield at least two agreeing pairs in each ternary column and at least four in each binary column, but their ten pairs have capacity only 10d.

To obtain the partition, fill the k binary offset columns by cycling through the three perfect matchings of the four row labels. The agreement loads of all pairs are then at most d, and total residual capacity is 6d−2k≥n−k. Fill the ternary columns with one residual pair each, giving that pair the same offset and the other two rows different offsets. As k≥2, the first two binary columns use different matchings. Together they identify the row by two bits. Anchor these two bits at zero, leave all other anchor bits and trits free, and translate the four-row offsets by the anchor. Recover the row from the first two bits and subtract its offsets to recover the anchor. Thus there is no overlap. At (n,k,d)=(8,3,2), for example, this partitions the sector into exactly 486 four-word classes. The cases k=0,1 with quartet witnesses cannot have a partition into all quartets, since the sector size is not divisible by four.

The construction was checked for all 7,685 parameter triples in this band with d≤20, including the load bound and the two-coordinate row inverse.

## Mechanism and checks

The [round-robin collision bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6b2c610ab8238bc94ec45aaaa910f12b57972f06/marked-matching-walk/pair-pool-overlap-and-round-robin-score-recovery.md) budgets named pair coincidences; here a binary coordinate of a triple pays one exactly, so capacity is counted by the named pairs. The [observation atlas A06](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes individual compatibility from gluing: achieving a largest class does not in general give a partition, but the first trit gives the needed inverse here. The [recent weighted framing theorem](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md) preserves the count of sectors instead of their positions; this law identifies exactly the tail of that count where additional intact windows matter. There is no assertion that prime-generated words have this count distribution.

For the triplet construction, the three pair-agreement counts are exactly the allocation sizes by inspection of each offset column. The argument for n+k>6d also gives sector-local sharp pair/triple thresholds below the uniform n>6d cutoff when the relevant number of trits is positive.
