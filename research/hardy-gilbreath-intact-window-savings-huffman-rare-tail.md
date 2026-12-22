# Extra intact windows: a logarithmic, not linear, Huffman-depth penalty

Improve the fixed-s tail bound in [Weil's triplet phase](https://github.com/eliottcassidy2000/math/blob/fa3bb904cfc49ad58f259e5dbc4a9cd32fdbb841/research/weil-gilbreath-1440-many-intact-windows-triplet-phase.md). For a batch of n uniform windows with at least s intact windows (s fixed), let C_s(n) be the optimum mean for the synthetic 1440 witness. For n>6(s−1),
```
0 ≤ C_1(n)−C_s(n) = O_s(n^(3s−3) log(n+1) (3/4)^n).
```
The earlier bound used an O(n) worst-case depth penalty. On the affected rare sectors the *averaged* relevant depth gap costs only O_s(log n).

Set S=3^(n−1), K~Bin(n,1/4), and f=(3/4)^n/S. The exact nested label law for s has masses p_i, 1≤i≤S, with every p_i≥f from sector k=0. Its sector alphabet lengths satisfy L_k≤(3/2)(2/3)^k S, so a rank i occurs only for k≤O(1+log(S/i)). The ratio of sector k's per-label mass to f is (a_k/3) binom(n,k) 2^(−k), where a_k is its class size (two or three). Therefore
```
log(p_i/p_S) ≤ log(p_i/f) = O([1+log(S/i)] log(n+1)).
```
For a uniform rank on 1,...,L where L≥cS with fixed c>0, the expectation of log(S/i) is bounded in terms of c alone, by summing or integrating −log(i/L).

**Tree fact.** In an optimal binary Huffman tree with leaves ordered by nonincreasing probability and nondecreasing depth l_i, one has
```
l_S−l_i = O(1+log(p_i/p_S)).
```
Follow ancestors of the deepest leaf, of initial weight p_S. Along this path, every sibling two steps later weighs at least the earlier path node (greedy merges extract nondecreasing weights). Hence ancestor weights are bounded below by successive Fibonacci multiples of p_S. If l_S>l_i, its ancestor at depth l_i+1 must have weight ≤p_i: swapping that subtree with the leaf at depth l_i would otherwise strictly lower the mean. These two observations give the claimed depth comparison. Ties may be sorted after constructing the tree.

Use the tree optimal for s as a candidate for s=1 (the supports coincide). Only 1≤k≤3(s−1) can change their alphabet. In those sectors both support lengths are ≥c_s S, and s has the smaller alphabet. Let A(L) be the average of the first L leaf depths. The penalty in a changed sector is
```
A(L_k^(1))−A(L_k^(s)) ≤ l_S−A(L_k^(s)) = O_s(log(n+1))
```
by averaging the previous two bounds. Multiply by the total probability of the changed sectors, O_s(n^(3s−3)(3/4)^n). This establishes the result without comparing fragile individual Huffman trees or assuming rounding phases are uniformly distributed on these rare sectors. It is an upper bound on the saving, not a sharp asymptotic or a statement about actual prime windows.
