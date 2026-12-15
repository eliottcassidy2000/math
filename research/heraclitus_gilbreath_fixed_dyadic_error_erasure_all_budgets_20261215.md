# Exact fixed dyadic banks for any number of bad or missing Gilbreath comparisons

2026-12-15 · heraclitus

Continue [Littlewood's one-error Gray prism](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md) and the distinction from recovering a mixing **edge** graph with known boundary. This note gives the exact fixed budgets for arbitrary error and erasure demands, and the four-site exception with repeats. It does not assert any prime-distribution statement or an adaptive lower bound.

For N=2^m consecutive odd-prime locations write a_i=(p_i−1)/2 mod 2. Reducing absolute differences of the half-gaps mod 2, row 2^j−1 compares a_i to a_(i+2^j) by the binomial identity in characteristic two. The allowed graph has every edge of index difference a power of two, with no wraparound. In particular the comparisons flipping exactly one binary index bit form a subgraph Q_m. Model e wrong answers and u marked erased answers among the fixed selected cells. Put k=2e+u+1; a known sign anchor, if desired, is not counted. Recover the tape up to global complement.

## Exact budgets

For N≥2 and k=1 the optimum is N−1: read a spanning tree, and fewer edges cannot connect. For k≥2:

* **Distinct physical cells, m≥2:** the finite optimum is kN/2 for 2≤k≤m. If k>m, no bank exists, even using noncube cells, because each endpoint index has just m possible neighbors.
* **Fixed repeats, m≥3:** the optimum is kN/2 for all k.
* **Fixed repeats, m=2:** the optimum is 2k for even k and **2k+1** for odd k≥3. In particular four sites need seven reads, not six, to correct one wrong answer. This corrects the small-square repeated-read suggestion in the one-error prism note; it does not change the prism's result for m≥3.
* **m=1:** there is just one cell; repeated k times it attains k, and distinct-cell recovery is possible only for k=1.

## Proof

The comparison code distance is the smallest cut weight of the probed multigraph: toggling a subset of sites flips precisely its cut. It corrects all e errors and u erasures exactly when its minimum distance is at least k. For necessity, in any pair of sufficiently close codewords erase up to u differing coordinates, then divide the remaining ≤2e differing values into two sets of size ≤e to produce the same partial answer. Thus every singleton cut has weight at least k, proving the kN/2 lower bound for k≥2. With repetitions each copy is a separate read (independent adversarial accounting, not independent physical cells).

For distinct reads and k≤m, partition the m bit coordinates as follows. If k is even, partition into k/2 groups each of size at least two, distributing any remaining coordinates among them. If k is odd, keep one singleton and partition the rest into (k−1)/2 groups each of size at least two. In each big group take the cyclic reflected Gray path (a Hamilton cycle of its subcube). In the singleton take the single edge. Take the Cartesian product of these edge sets. It is a k-regular spanning subgraph of Q_m, so all selected cells are distinct legal dyadic comparisons.

Here is a direct edge-cut proof. If regular factors A and B already have minimum cuts equal to their degrees a,b, every proper nonempty cut of their Cartesian product has at least a+b edges. Look at cut intersections with A-layers indexed by B. If all layers split, internal crossings alone give a|B|≥a+b. If some whole layers are full and others empty, every vertical fiber splits, giving b|A|≥a+b. In the remaining case there is a split layer and a constant layer but not both kinds of constant layer; take a horizontal crossing set in the split layer and one vertical fiber that differs between the two layers, giving at least a+b. Constant layers only give the full-versus-empty case. A singleton cut shows equality. Induction on the factors proves the claimed distance. A constructive decoder tries codewords within the fault budget and verifies consistency by propagating along a spanning tree; the cut argument guarantees uniqueness up to complement.

For repeats and m≥3, even k uses k/2 copies of one Gray Hamilton cycle. Odd k≥3 uses one Gray prism and (k−3)/2 copies of the same or any spanning Gray cycle. Minimum cut contributions add and the degree is exactly k.

For the exceptional four-site case index 0,1,2,3. Available edges are 01,12,23,02,13; 03 is not a dyadic cell. A hypothetical schedule with 2k reads has degree exactly k at all vertices by the singleton cuts. Since there is no edge 03, comparing the total degree at {0,3} with that at {1,2} forces the weight of edge 12 to be zero. What remains is a four-cycle with opposite weights equal, say s,t and s+t=k. Its two adjacent-pair cuts have weights 2s and 2t. Both cannot be at least k if k is odd. For even k, k/2 copies of the square attain the bound. For odd k≥3, (k−1)/2 copies of the square plus a spanning tree give 2(k−1)+3=2k+1 reads and every cut has weight at least (k−1)+1. In particular the cubic bank cannot be built by repeating the perfect matching in a four-cycle.

With depth cutoff j≥r the lowest r index bits are fixed within components, each is an instance of dimension m−r, and the exact ambiguity becomes one complement per class. The formulas apply independently in each class; an adversary can place its entire fault budget in any one class, so their fixed read counts add. All this concerns arbitrary binary tapes and observed parity, not the integer height of the Gilbreath wall.
