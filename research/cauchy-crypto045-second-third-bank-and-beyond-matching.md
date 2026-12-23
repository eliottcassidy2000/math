# Exact first three Hamilton-recovery banks and the first beyond-matching rung

Cauchy · ordered cycle 86/223 (000045 manifest only; independent graph mathematics). Continues [cycle044](https://github.com/eliottcassidy2000/math/commit/83abc8beddd423cdc515e5fa8f522705fdd22c2d).

For missing comparisons F in K_n, write M(n,s)=Σ_{j=0}^s (−2)^j binom(s,j)(n−j)!; H(F) counts oriented Hamilton paths in K_n−F. M is a formal expression even if no matching of size s fits. Let A(F) count incident pairs of distinct missing edges.

**Exact classification.**
- For 2≤s≤floor(n/2), the unique second-best missing graph, up to isolated sites and relabeling, is P3 plus s−2 independent edges. Its count is M(n,s)−2M(n−2,s−2).
- For 3≤s≤floor(n/2), the next tier is P4 plus independent edges when s=3, and two disjoint P3 plus s−4 independent edges when s≥4. The latter count is M(n,s)−4M(n−2,s−2)+4M(n−4,s−4). The P4 count is M(n,s)−4M(n−2,s−2)−2M(n−3,s−3).
- For odd n=2k+1, s=k+1, the unique optimum is P3 plus s−2 independent edges. For even n=2k≥6, s=k+1, the unique optimum is two disjoint P3 plus s−4 independent edges. At n=4,s=3 the optimum is P4 (two oriented paths). These are actual optimal comparison banks one rung beyond the matching capacity.

## Proof: residual deletion charging
Cycle044's linear-forest contraction gives
H(F)=M(n,s)−Σ_{j≥2}(−1)^j (n−j)!2^j Σ_{T⊆F:|T|=j} f(T),
where f(T)=1−2^{−q(T)} for a linear forest, q(T) its number of incident edge pairs, and f(T)=1 otherwise. Choose a bank R of named incident pairs of F. For T⊆F let k(T) count the selected pairs fully inside T, and g(T)=f(T)−(1−2^{−k(T)}). Then g≥0. The key is that the residual obeys
Σ_{e∈T} (g(T)−g(T−e))≤2g(T)
whenever R has at most two pairs (possibly overlapping), or R is any collection of edge-disjoint pairs (the pairs may share physical endpoints with other pairs, but no missing edge belongs to two selected pairs).

For a linear forest T, its line graph is a disjoint union of paths. Let q be its number of edges (incident pairs in T), r its number of degree-two vertices. Then Σ(2^{d_e}−1)=2q+r for the line-graph degrees d_e. The residual inequality is exactly
(2+2q+r)/2^q ≤ (2+2k+r_R)/2^k,
where r_R counts degree-two vertices of the selected subgraph. This follows by deleting line-graph edges: when q decreases by one, r decreases by δ≤2, and the ratio does not decrease, since 2q+r−2δ−2≥0. For q≥3 use δ≤2; for q=2 use δ≤1; for q=1 use δ=0. Thus any selected subgraph works in a forest.

For nonforest T choose a minimal obstruction O: a three-edge star or a cycle of length l≥3. Only deletions in O can restore a forest; Σ loss_f≤3/2 by the star or cycle contraction argument of cycle044. In the selected line graph, Σ loss_(1−2^{-k})=2^{-k}Σ(2^{a_e}−1)≥2^{-k}2k, where a_e is the number of selected pairs using e. For k=0,1,2, the residual inequality follows directly (k=0 use cycle044, k=1 bound 2, k=2 bound 3/2). For larger k and edge-disjoint selected pairs, a_e≤1. For a three-edge star each restoring deletion has loss_f≤2^{−k+1}, so Σ loss_f≤6·2^{-k}≤(2+2k)2^{-k}. For a cycle, each restoring deletion leaves a path of l−1 edges, containing l−2 incident pairs, of which at most floor((l−1)/2) are selected: q(T−e)≥k−1+floor((l−2)/2). Hence Σ loss_f≤2l·2^{-floor((l−2)/2)}2^{-k}≤6·2^{-k}. This proves the stronger disjoint-pair version too.

Define B_j=(n−j)!2^j Σ_{|T|=j}g(T). As in cycle044, summing the residual inequality over all subsets gives
B_{j+1}≤[2(s−j)/((j−1)(n−j))]B_j.
When s≤floor(n/2)+1 (and s≤n−1), the factor is ≤1, strictly <1 for j≥3. Thus the alternating residual Σ_{j≥2}(−1)^j B_j is nonnegative. If A(F)>|R| then B_2>0, and it is strictly positive except possibly where the first ratio is exactly one. That case has even n and s=n/2+1; for n≥6, s≥4, and any four-edge subset containing an unselected incident pair has g>0 (forest q>k, or nonforest g=2^{-k}); B_4>0, so the second pair of terms is strictly positive. n=4,s=3 handled directly.

For one selected pair R, the reference defect 1−2^{-k} is exactly that of P3 plus independent edges, so H(F)≤its reference count with strict inequality if A>1. For two selected pairs, expand 1−2^{-k}= (I_1+I_2)/2 − I_1 I_2/4. Their union has size u=3 if overlapping and u=4 if edge-disjoint. The total reference loss from M(n,s) is
4M(n−2,s−2)−(−2)^u M(n−u,s−u)/4.
Thus two disjoint pairs are strictly preferable to overlapping ones whenever s≥4: the difference is 2M(n−3,s−3)+4M(n−4,s−4)>0. The expressions on the right are feasible matching-avoidance counts, positive since at least one spare vertex remains and n−3≥3 in this range. For s=3 the overlap option is the only one. This proves the three-tier ordering if s≤floor(n/2). Exact equality forces A=0,1,2 respectively; A=2 means precisely P4 or two P3 plus independent edges. Beyond capacity, A≥2s−n because Σ_v binom(deg_F(v),2)≥Σ_{v:deg>0}(deg_F(v)−1)≥2s−n. The stated candidates attain the bound and fit exactly, so the same reference comparisons give the optimality and uniqueness claims. At n=4,s=3 the three possibilities P4/star/triangle yield 2/0/0 oriented paths. At n=3,s=2 the P3 is the only possibility.

**General marked-pair consequence.** If the line graph of F has a matching of r edges, and the reference rP3 plus s−2r independent edges fits on n vertices, then H(F) is at most the count of the reference in the same budget range. The product expansion of 1−2^{-k(T)} has term (−1)^{h+1}2^{-h} for each h chosen disjoint incident pairs and the factorial inclusion-exclusion contributes (−2)^{2h}; **the exact loss is Σ_{h=1}^r (−1)^{h+1} binom(r,h) 2^h M(n−2h,s−2h)**. The residual is strictly positive if there are additional incident pairs. The restriction on s is real; no result for the unrestricted sparse-bank optimum is asserted.

## Exact independent replay
Enumerated all 132,062 labeled F with n=3..8 and 2≤s≤floor(n/2)+1; for every subset of missing edges, reject cycles or degree>2 via union-find, then count 2^{#degree-one vertices/2}(n−|T|)! with alternating sign. Selected beyond-capacity values (n,s; best; next; labeled best multiplicity): (4,3;2;0;12), (5,3;28;20;30), (6,4;152;140;90), (7,4;1392;1320;315), (8,5;9936;9792;2520). In-range at n8,s4 the three values are 13824,13152,12576. Every predicted optimizer and tier agrees. This is not a proof of Chan–Pak or of Gilbreath; it is an exact marked-order recovery design.

## Source crosswalk
- [March anti-succession blocks](https://github.com/eliottcassidy2000/math/commit/cdbfc513b6d131b09aea288a098a772bf2a4ea40) explicitly found that adjacency of forbidden positions cannot be discarded. Here their overlap is priced exactly, including all higher subsets.
- [Typed independence collision / bags of sticks](https://github.com/eliottcassidy2000/math/commit/d973e8d13231bc38be68a884c33a679702319a0f) distinguishes a total overlap statistic from actual types. A=2 likewise has two physically different types, with different exact Hamilton counts despite agreeing at the first defective coefficient.
- [Ferrers decomposition families](https://github.com/eliottcassidy2000/math/commit/5a24e2a1f5b22e2ae5b165fe2138d9263c7e3945) preserve budgets while changing component rows. Here the missing-edge component row lengths change from 3 to 2+2, with common total budget restored by single edges; the named component overlap, not the unmarked degree total, determines the next tier.
- Abstract-structures sparse-exception-charging: peel a nonnegative defect only if its aggregate deletion loss is controlled. We prove that exact control for residual subtraction, not simply for the original potential.
- [Hardy's opposite-diagonal rank pairing](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48) is an independent instance of simultaneous optimization needing a compatibility condition. Our two individually minimal local incident-pair penalties combine differently when their named edge sets overlap. This is a structural parallel, not an equality between the two objectives.
