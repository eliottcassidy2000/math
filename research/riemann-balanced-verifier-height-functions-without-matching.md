# One-extra-read spectra without a perfect matching

The [matched-pair deletion rule](https://github.com/eliottcassidy2000/math/blob/a6f25820cdfeae3875187b4c8e7e035795c769fe/research/hardy-balanced-verifier-matched-deletion-one-bit-spectrum.md) identifies a single active component under a strong-connectivity hypothesis. There is a different exact count that works for every balanced paired-exchange bank, even when a connected comparison component has no perfect matching. The objects are finite normalized height functions with a signed shore charge. In this generality several components can be active: positive and negative charges can cancel.

## Exact series

Take an arbitrary bipartite comparison graph with shores X,Y. A comparison xy installs the swap Y−{y}+{x} and its complement, as well as the reference shores. Assume each connected component i is balanced with s_i vertices of each shore. For that component use the following finite set of profiles:
```
a_v ≥0 integral,  min_v a_v=0,
0 ≤ a_x−a_y ≤1 on every comparison.
```
Write
```
A_i(z,u) = sum_profiles z^(sum_(y in i) a_y) u^(sum_(x in i) a_x−sum_(y in i) a_y).
```
Let A_i^op be the same definition after exchanging the shores. The series enumerating all labeled covers of cost **exactly** 2k+1 (not necessarily minimum cost) is
```
sum_k N(k) z^k
  = ([u^1] product_i A_i(z,u) + [u^1] product_i A_i^op(z,u))
      / product_i (1−z^s_i).
```
At exact levels E=<s_i> the defect is zero. Otherwise it is one if N(k)>0 and two if N(k)=0. The last bound also follows from the [sharp two-edit rounding theorem](https://github.com/eliottcassidy2000/math/blob/c5179f8b7ed2503c2e436f07617cbc0a638c82ff/research/riemann-singleton-shore-two-edits-sharp-defect.md).

If X has the extra read, its total is k+1 and Y's is k. The two swap tests give precisely a_x−a_y between zero and one. Subtract the minimum weight in each connected component separately. This preserves the comparison conditions and the shore charge, and subtracts s_i times that minimum from the light-shore total. Conversely add any nonnegative integral minima to a tuple of normalized profiles with total charge one. This constructs all covers for that heavy side without repetitions. Reverse the shores for the other heavy side. At exact total cost, every comparison forces equality, so weights are constant on each component, giving E. Finiteness follows from the diameter: normalized coordinates differ by at most one across an edge, so every coordinate is at most the component diameter. In particular the numerator has z-degree at most sum_i s_i diam(i), independently of the optimal deficit. This bound and the exact-level conductor give an explicit quadratic onset estimate for the full balanced defect sequence.

## Literal point of contact with graph height functions

Put h_x=2a_x and h_y=2a_y+1. Each comparison becomes exactly |h_x−h_y|=1, so profiles are graph homomorphisms into the integer path, normalized and with fixed vertex parities. The extra-read condition is a specified signed shore sum of these heights. The charge is not a count of components and cannot be inferred from their sizes.

If a component has a perfect matching, summing differences across its matched pairs shows its charge is nonnegative. In a tuple of total charge one, exactly one component can then carry charge one; the others have charge zero, though even those can have internal profiles if their comparison orientation is not strongly connected. Under the stronger hypothesis of the matched-pair paper, charge zero forces uniformity and charge one reduces to the deletion formula.

Without a perfect matching, even the one-active conclusion fails. Take one connected component with three probes on each shore and edges x1-y1, x2-y1, and x3-y1,y2,y3. The binary profile with y2,y3,x3 at 1 and all other weights zero passes every comparison and has charge −1. The binary profile with x1,x2 at 1 and all other weights zero has charge +2. Put these on two copies of that component. Together they give a bona fide one-extra cover with light total k=2, but both components are active and neither has charge one. This is the smallest conceptual difference between counting through a matching and keeping the full signed height read.

The result describes repeatable singleton comparisons, not Rule 30's fixed arc probes or the actual time evolution of a cellular automaton.
