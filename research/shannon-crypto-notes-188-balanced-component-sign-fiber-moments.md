# Exact balanced vertex-sign fibers on arbitrary component geometry

Circular pass 17/223. [Source 188](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca) is planted-clique/tensor PCA; abstract read only. This is a separately qualified pure sign/combinatorial investigation, motivated by the seminar's higher-order tensor and balanced-sign discussions. No planted recovery, source reduction, or security application is developed.

Let H be any undirected graph on even n vertices with c connected components of sizes n_i (isolated vertices included). Draw independent uniform vertex signs s_v, and observe edge products s_u s_v on all H edges. Compare their distribution U to distribution P when conditioned on global balance Σs=0. Let p_m=2^(-m)C(m,m/2) for even m, 0 for odd m, and p_0=1.

For a realizable edge-product board, there are exactly 2^c vertex-sign lifts, since one sign choice propagates through each connected component. Choose any representative and let S_i be the sum of signs in component i. Define
```
N(S)=#{epsilon∈{±1}^c : Σ epsilon_i S_i=0}.
```
N is independent of the representative, is even, and is the actual number of balanced lifts. Every realizable edge board has equal probability in U, so the likelihood ratio P/U is exactly N/(2^c p_n). Thus all likelihood and distance statistics depend only on component sizes, not the particular edges or cycles within components. To see the law of N under U one may take independent binomial sums S_i of n_i fair signs: global random signs produce U and flipping each component's representative does not affect N.

## Exact moments
For each epsilon the balance event probability is p_n, so E_U N=2^c p_n. For epsilon,epsilon' differing on the component index set J, both weighted sums vanish exactly when the sign sums separately vanish on J and its complement. These are independent; write n_J=Σ_{i∈J} n_i. Hence
```
E_U N² = 2^c Σ_{J⊆[c]} p_(n_J) p_(n−n_J),
χ²(P,U)= 2^(−c) p_n^(−2) Σ_J p_(n_J)p_(n−n_J) −1.
```
The full second-order cost is controlled by the component-size subset sums, not merely c or a maximum size. This is an exact finite-binomial comparison, not a Gaussian approximation.

For c=1, possible boards with S_1=0 have both lifts balanced; all others have none. Thus TV(P,U)=1−p_n. For c=2, any feasible board has N>=2 and hence likelihood ratio>=1/(2p_n)>=1. Feasibility is exactly |S_1|=|S_2|. Inclusion-exclusion of S_1=S_2 and S_1=−S_2 gives
```
TV(P,U)=1−2p_n+p_(n_1)p_(n_2).
```
If both component sizes are odd, the final term disappears; if even, it is the exact zero-overlap correction. More generally whenever 2^(c−1)p_n<=1 every feasible board has likelihood >=1, so TV=1−Pr_U[N>0]. The remaining statistic is a genuine signed subset-sum on component imbalances.

For fixed c and n_i/n bounded below, as n→∞, the support union over the 2^(c−1) antipodal balance equations has probability 2^(c−1)p_n+O_c(1/n): each distinct pair of equations splits into two nonempty component unions, each of size Ω(n), hence intersection p_(n_J)p_(n−n_J)=O(1/n). Consequently TV=1−2^(c−1)p_n+O_c(1/n). This asymptotic explicitly keeps c fixed; it does not establish a growing-component threshold. Perfect matching is a different regime c=n/2, and the exact second-moment formula remains valid there.

Archive roots:
- [cubic-shear-tangent-versus-jet-omission-cost.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-shear-tangent-versus-jet-omission-cost.md)
- [charged-wedge-endpoint-injection.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/charged-wedge-endpoint-injection.md)
- [binary-size-transfer-and-logarithmic-density-drop.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-size-transfer-and-logarithmic-density-drop.md)
The tangent obstruction distinguishes individual bad jets from wholesale loss of a tangent; here exact edge products leave only component flip receipts, not every vertex independently. Charged wedges keep the receiving component label; the two balance equations split exactly by that label. Binary-size transfer keeps leading shell density; the finite-subset correction shows when a shell approximation misses true component gluing. These are structural analogies, not claims about the source's computational problem.
