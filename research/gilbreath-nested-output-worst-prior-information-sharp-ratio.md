# Sharp price of nested bins for worst-prior information loss

In the nested uniform suffix model let Q range through a fixed interval [a,b] with log span L>0. Keep the lossless bottom bin [0,a) and partition [a,b] into n output intervals. Each new partition is obtained by one split, without moving an old boundary. Write J_n for the supremum over the **same input prior** of I(Q;U)−I(Q;bin(U)), with U|Q uniform in [0,Q].

Then
```
 inf_nested limsup_(n→∞) n J_n = L/(e log 2).
```
Moreover the [depth-dependent longest-gap bank](https://github.com/eliottcassidy2000/abstract-structures/blob/75891e775584f07bf4e78a17b30a3088cc6c0d5d/abstract-concepts/gilbreath-nested-deadlines-attain-universal-infimum.md) attains a full limit, not only a limsup. Since [arbitrary nonnested interval grids](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md) cost L/(en) to leading order, the nested penalty is **1/log 2**. This closes the gap between pricing actual information loss and pricing [uniform reconstruction from a bin](https://github.com/eliottcassidy2000/math/blob/561fc8a8bf6d8470dbeba2824aa33d93668eabeb/research/gilbreath-nested-output-largest-gap-sharp-ratio.md). The two criteria are not equal on a general partition.

## Lower bound: only a summable entropy gain hides in exceptional bins

Normalize the log span to length one, denote its longest normalized gap by M_n, and write C=limsup nJ_n. Assume C<∞. The [single-bin information-loss bound](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md) gives M_n=O_L(1/n): at fixed L its loss divided by its log width is bounded below by a positive constant.

Set c=eC/L. For any fixed λ>c there are only boundedly many normalized gaps of length at least λ/n. Otherwise take a subsequence with r_n→∞ such gaps and apply [the subcollection attack](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md): the leading lower bound is Lλ/(en), with errors O_L(n^−2+1/(nr_n)), contradicting the definition of C.

This bounded count alone does not say how often the schedule splits a big gap. Fix d>λ and choose β>1 with d/β>λ. Consider geometric blocks of times from N=floor(β^j) to just before floor(β^(j+1)), for large j. Every split in this block at step n with parent length >d/n descends from a gap of length at least λ/N **present at time N**, because gaps shrink under refinement and d/(β+o(1))>λ. There are boundedly many such roots and their total length is O(1/N). Within a root of length u, refinement among at most O(N) leaves gains at most u log(O(N)) entropy, by the entropy bound for a finite probability vector. Hence all the large-parent splits in this time block together gain only O(log N/N) entropy. The sum over geometric time blocks is finite.

All other splits gain at most (d/n) log 2. Therefore the entropy of the normalized gap vector obeys H_n≤d log(2) log n+O(1). But H_n≥−log M_n≥log n−O(1). Thus d≥1/log 2. Let d decrease to c to obtain C≥L/(e log 2).

## Attainment of the full limit

For the cited depth-dependent longest-gap sequence the overshoot calculation gives n M_n→1/log 2, including partial ties. Uniform reconstruction gives J_n≤W((exp(L M_n)−1)/e)=(L/e) M_n+O_L(M_n²), where W is the positive inverse of z exp z.

For the reverse inequality fix η∈(0,1). At threshold T=−log M_n, the limiting size-biased overshoot is uniform on [0,log 2]; thus the total length of gaps in [(1−η)M_n,M_n] stays bounded below, since the overshoot interval [0,min(log 2,−log(1−η))] has positive length. Partial tied batches change this total by o(1), using the same continuous overshoot limit, so there are Ω_η(n) such gaps at every sufficiently large budget. Apply the subcollection attack again, now with these gaps. It gives J_n≥(L/e)(1−η)M_n−O_(L,η)(n^−2). Send η to zero after taking the liminf. This proves nJ_n→L/(e log 2).

The result compares interval quantizers in a supplied synthetic channel. It does not optimize arbitrary measurable encoders or establish a prime-gap estimate.
