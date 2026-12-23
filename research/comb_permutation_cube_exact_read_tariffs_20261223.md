# Exact raw- and threshold-read tariffs of a comb permutation cube

2026-12-23. Dedicated extension of [note 217 hypercube slicing](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound). Read its full mathematical proof (random geometric exponent law, sign pairing, exceptional quotient injection via log-convexity, Fourier influence, depth-two parity corollary and logarithm limitation). The theorem below instead uses a restricted physical bank of affine permutation-coordinate readings, complementing the peer's [span-gauge placement tariff](https://github.com/eliottcassidy2000/math/commit/50abc7c1fec58d024e27a4873537771ecdcb3172).

Start with the [Haar permutation cube](https://github.com/eliottcassidy2000/math/commit/ac31c1bc5ca3ff30edb13e825ef4f96166a6fb68) on m labels 0,...,m−1. Take a comb: at each split remove the first remaining singleton on the left. Bits b_i∈{0,1}, 1≤i<m. The named physical outputs are
 f_i(b)=i−1−Σ_(j<i)b_j+(m−i)b_i for i<m,
 f_m(b)=m−1−Σ_(j<m)b_j.
All m outputs form a permutation of the labels. For m≥2, the minimum number of distinct fixed row reads sufficient to reconstruct all m−1 binary switches is exactly ceil(m/2) when m≥3 and one when m=2 (the same formula). However, a single raw read f_m identifies parity.

## Full-state lower bound
Column increments v_i have entry m−i at i, −1 below, zero above. For every i<m−1, v_i−v_(i+1) has support just {i,i+1}; for i=m−1, v_(m−1) has support {m−1,m}. Also if m≥3, v_(m−2)+v_(m−1) has support just {m−2,m}. All these differences are realizable between binary states (coefficients in {−1,0,1}). Therefore a reconstructing fixed bank has to meet every edge of the path 1,...,m with the final triangle {m−2,m−1,m} completed. Its minimum vertex cover is ceil(m/2) (equivalently a largest independent set has floor(m/2)): if the independent set uses one of the last two vertices, it can also take at most ceil((m−2)/2) along the preceding path, and cannot use the last member m−2 of that path; hence actual bound 1+ceil((m−3)/2)=floor(m/2). If it uses m−2, the same bound follows by excluding m−3 and both final vertices. Alternating choices attain it. The m=2 case is the single edge.

## Matching constructive upper bound
For even m read 2,4,...,m; for odd m read 1,3,...,m−2,m. Decode increasing i. At each read i≤m−2, all earlier switches are already known except possibly b_(i−1). The coefficient m−i≥2 separates the two possible ranges for b_i, even if the preceding bit is unknown. The residue then recovers the preceding bit. Read m last: its integer sum recovers the last switch b_(m−1). This works also for m=2, where f_m alone gives the single bit.

## Exact parity tariff on the last-row threshold bank
Parity is just (m−1−f_m) mod 2; one exact integer read suffices. If only comparisons of f_m with real thresholds are available, the exact fixed cost is m−1 and adaptive cost ceil(log2 m). Every integer f_m from 0 to m−1 occurs; two consecutive values have different parity and require a separating threshold. A fixed bank must include every cut. An adaptive comparison decision tree has interval leaves, each of which must be a singleton because of alternating parity; hence at least m leaves and depth ceil(log2 m). Balanced binary search attains it. This does NOT prove lower bounds for adaptive use of arbitrary other rows or arbitrary affine threshold probes, which are different banks.

For m=5 the full latent state uses three physical raw rows, but parity only one; if that one is replaced by yes/no threshold queries it costs four fixed or three adaptive. The named pair of mark types matters more than the ambient dimension. No infinite-prime conclusion.
