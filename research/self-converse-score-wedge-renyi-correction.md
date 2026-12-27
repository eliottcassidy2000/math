# Second-order Rényi correction for the self-converse score observer

Fix an anti-involution with m=floor(n/2) pairs and e=n mod 2 fixed labels. Let P be the uniform tournament law with that anti-involution, and S be its sum of squared signed scores. Put W=2−S/[n(n−1)], the constant plus the physical degree-two Hamilton Walsh term. Define Q by the density max(W,1/2)/E_P[max(W,1/2)]. Then for every fixed positive Rényi order a (with the KL limit at one),
```
D_a(Q || P) = 2a/n + a(56+6e−40a)/(3n²) + O_a(n^−5/2).
```
In particular forward KL is 2/n+(16+6e)/(3n²)+O(n^−5/2); reverse KL is 2/n+(56+6e)/(3n²)+O(n^−5/2). This is an exact asymptotic of a **score-based reweighting**, not of the full Hamilton-tiling bias or the bias by paths fixed under reflection.

## Proof

The [conditional score representation and cumulants](https://github.com/eliottcassidy2000/math/blob/3828fe0b45e274eb0101162c8de9313961d228fe/research/anti-converse-score-normal-law-third-cumulant.md) give E W=1+e/n. Set X=W/E W−1. The variance and third centered moment yield
```
E X²=4/n+v/n²+O(n^−3), v=−8+4e,
E X³=−32/n²+O(n^−3).
```
For the fourth moment, conditional on the auxiliary tournament the m squared scores are independent, the conditional mean of their sum is deterministic, and each score is a sum of at most n independent centered signs of size at most 2. The fourth cumulant of each centered square is O(n⁴), so their conditional sum is O(n⁵). The variance of the conditional variance is O(n³), by the same auxiliary-score calculation in the linked note. The unconditional fourth cumulant is therefore O(n⁵) before scaling by [n(n−1)]⁴, and E X⁴=48/n²+O(n^−3).

For every fixed integer r, the conditional 2r-th moment of the centered sum of squares is O_r(n^(3r)): each term in its expansion has at most r distinct summand positions, because singleton positions have conditional mean zero, and the score moment bounds give O_r(n^(2r)) per term. It follows that E|X|^k=O_k(n^(-k/2)) at each fixed k, and clipping changes the normalization and smooth moments by O_A(n^−A) for any fixed A. W is bounded above by 2; on |X|≤1/4 all needed derivatives are uniformly bounded. Apply the fourth-order Taylor expansion of the power, log, or density times log as appropriate. For a≠1 the coefficient at n^−2 is
```
a[v/2 − (16/3)(a−2) + 2(a−2)(a−3) − 2a(a−1)].
```
The last term is from taking the logarithm, not from a higher Hamilton shell. This gives the stated formula, with the KL cases obtained by their own Taylor expansions.

## What would transfer to actual tilings?

For all paths, write H for the Hamilton count and use density H/E H in the fixed-involution model. It has an exact integer-order replica formula: draw r independent uniform orders of the n named sites. If their directed adjacency demands conflict in any orbit of physical arcs under the anti-involution, contribute zero. Otherwise contribute 2^(r(n−1)−k), where k is the number of occupied arc-orbits. The mean of this weight is E[(H/μ_n)^r] for μ_n=n!/2^(n−1). In particular the r=2 expansion must keep both path orders and all occupied orbits, not just their individual score sums. Subset path DP over all 70,224 orientation choices for n=4 through 8 gives nonzero Var(H/μ_n−W) at each n=5 through 8, about 0.022222, 0.019259, 0.032955, 0.034119. Those values alone do not settle which terms survive at order n^−2.

For reflection-fixed paths on marked pairs (T,J) the count instead is H_J; when counting fixed-path encodings modulo a centralizer the stabilizer is Aut(T)∩C(J). Neither the score calculation nor the unreflected replica formula identifies that different likelihood. No Hamilton coverage or full tiling information asymptotic is claimed.
