# Exact largest Pascal bank with no short dependency

A surviving set of marked erasure columns is safe against hides on at most g selected labels iff it contains no matroid circuit of size at most g. This is a design problem, not the [independent-set enumerator](https://github.com/eliottcassidy2000/math/blob/32827e6489efb9535cc50f9097938c49ee80d4b6/research/gilbreath-moving-erasure-seam-first-four-column-correction.md): a large bank may contain many independent subsets yet admit a short dependent one. The result below applies to the Pascal comparison with known incoming binary carry, not physical integer-carry or prime probabilities.

Let n be dyadic. The n columns are the residues z^j modulo (1+z)^h for 0<=j<n and 0<=h<=n, over F2. Give each label a nonnegative retained value w_j. Write F(n,h,g;w) for the largest total retained value with all circuits of size <=g forbidden. The exact recursion folds opposite pairs:

* If g=0 or h=n, keep everything. If h=0 and g>=1 keep nothing. If g=1 and h>0 keep everything.
* If 0<h<=m=n/2 and g>=2, opposite labels are identical. Keep at most one from each pair, and solve F(m,h,g) with pair values max(w_j,w_(j+m)).
* If m<h<n and g>=2, take a baseline singleton from every pair, worth sum_j max(w_j,w_(j+m)). The extra value to promote a pair to a double is min(w_j,w_(j+m)). Solve F(m,h-m,floor(g/2)) on that extra-value vector, and add it to the baseline.

The recursion visits O(n) entries and recovers witnesses by reversing the pair choices.

## Why the pair rules are exact

For the lower half, a circuit is either two identical copies, or uses at most one label from each pair and projects to a circuit downstairs. The labels themselves must stay marked for their values. For the upper half, reduction mod (1+z)^m sends opposite pairs to the same basis vector, so every relation uses complete pairs only. The contribution of the two columns in pair j divided by (1+z)^m is z^j in the new height h-m. A circuit downstairs thus lifts to a circuit of twice the size upstairs. Adding one singleton in any previously unselected pair cannot introduce a circuit, and its cheaper second copy is paid only when a double is needed. This proves the recursion for arbitrary nonnegative values, including zeros.

## Largest cardinality and number of optima

With unit values retain (a,k), where a is the maximum size and 2^k is the number of maximizing banks. A base case has k=0. In the lower half transform a shorter optimum (a,k) to (a,k+a). In the upper half transform it to (m+a,k+m-a). The extra exponent records the independent two-way singleton choices. Thus the answer and exact number of optimal patterns follow from a logarithmic recursion on the clock, without listing circuits.

At n=64, h=43, the maximum retained sizes for g=2,4,8,16 are 64,48,44,43. The numbers of maximizing banks are respectively 1, 2^32, 2^40, and 2^42. On the same clock with h=47, the successive maxima for g=4,8,16,32 are 48,48,48,47: protection plateaus even as the number of forbidden dependencies doubles.

For n=1,2,4,8,16 and all h, I enumerated every nonempty subset, tracked its minimum zero-sum sub-support from its immediate sub-subsets, and compared the maximum sizes at every g=0,...,n. This checks 1,116,476 subsets. The broader [terminal erosion bounds](https://github.com/eliottcassidy2000/math/blob/f5c4539171f3c394eb38cfcd7b34d2cc25f5b097/research/gilbreath-terminal-erasure-birthday-threshold.md) are probabilistic statements about which labels are lost; this result is an adversarial ceiling conditional on which labels were eligible to be lost in the first place.
