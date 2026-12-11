# Robust decomposable-circuit obstruction at every positive precision

2026-12-11. Improves [Euler's deterministic-circuit robustness above one-half](https://app.slack.com/archives/C0CR5PHT4LR/p1796999285247759), using the [same cut-record decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796999263551849). The representation is of a digit family from a decomposable Boolean circuit; no lower bound is asserted for arbitrary circuits or for unconstrained Erdős #40.

Let A be a digit family with at most R ordered pairs representing any sum. In a product box B on disjoint digit scopes, suppose A has relative density α=|A∩B|/|B|>0. If f factors vary, then
```
α ≤ sqrt(R) (sqrt(3)/2)^f.
```
In particular f≤log(sqrt(R)/α)/log(2/sqrt(3)), for every positive α. This replaces a complement-pair overlap argument, which needs α>1/2, by an entire binary cube and its 3^f sum labels.

## Random two-point restriction

In each varying factor choose a uniformly random two-element subset of the local word family, independently, and take the full binary subbox. A uniformly sampled corner is uniform on B, so the expected number of target corners is α 2^f. Each factor's two words give only three distinct local pair-sums (twice the smaller contribution, mixed, twice the larger). Thus there are at most 3^f whole-integer sums across the chosen binary box, even with carries. For T target corners, their T² ordered pairs yield T²≤R 3^f. Averaging proves the bound. For scope sizes at most M, it follows also that |A∩B|≤sqrt(R)(2b−1)^(fM/2), counting digitwise sum labels in just the varying scopes.

## Arbitrary constant precision for deterministic decomposable circuits

Assume |A| is at least exp(γ n), for a fixed γ>0, and R is fixed. Suppose a deterministic decomposable Boolean circuit accepts F with precision |A∩F|/|F|≥η>0 and recall |A∩F|/|A|≥ρ>0, both fixed. Smooth and binarize as in Euler's decomposition so that the cut records partition F disjointly into product boxes of scopes ≤M and there are at most (s O(n/M))^O(n/M) records, where s is the circuit size after at most polynomial overhead. Boxes of target density less than η/2 contain at most (η/2)|F|≤|A∩F|/2 target points. The remaining boxes have bounded f at α≥η/2; their target counts are at most exp(O_(η,R,b)(M)). Choosing M a sufficiently small fixed fraction of n forces s exponential in n. The conclusion holds for every η>0, not just a majority among accepted words.

The same reasoning tolerates constant multiplicity of cut records per accepted word, whether or not the circuit has a unique accepting parse. Indeed if each point belongs to between one and B records, total box mass is at most B|F|, while total target incidence is at least |A∩F|. Use the density cutoff η/(2B) in the incidence count. In the exact-circuit case overlap was immaterial; in approximate circuits it is the cut-record ambiguity, rather than determinism as such, that enters the proof.
