# The minimum monochromatic test order for balanced split recovery

On a set of 2b labels, assign signed rational weights to the unordered b|b splits. A read indexed by a subset U sums the weights of splits on which U is monochromatic. The read at U empty returns the total. These include pair cuts by subtraction from the total. This extends the [six-route Petersen readout](erdos600_petersen_outer_pentad_integral_readout.md); it says nothing about which splits a cover can realize.

**The least order r for the family of all reads |U| ≤ r to determine every signed histogram is the largest even integer e ≤ b.**

Represent a split by signs t_i = ±1, defined up to simultaneous reversal. For nonempty U the test polynomial is
```
1{U is monochromatic} = 2^(1−|U|) sum_{A subset U, |A| even} product_{i in A} t_i.
```
The empty read represents the constant. Therefore every read through order r has even degree at most the largest even integer ≤ r. Conversely every even monomial of degree ≤ r is in the span of these reads, by inductively subtracting the lower terms of the read on its support. A monochromatic read on any b-set is the weight of the unique split with that b-set as a side. It has degree at most e, so all weights are determined by reads through order e. In particular odd b needs no order-b read.

For necessity, choose e disjoint pairs. Let the signs on each pair be opposite, controlled by an independent epsilon_j = ±1. Of the 2b−2e unused vertices, assign half each sign permanently. Assign weight product_j epsilon_j to the resulting split, adding when two assignments describe the same unordered split. This histogram is nonzero: if there are unused vertices, no global reversal preserves their signs, and if there are not, e is even so the two opposite assignments have equal weight. For every monomial of degree strictly less than e, at least one of the e pairs is untouched, and the sum against the assigned weights cancels by changing that epsilon_j. Hence the entire read bank through e−1 is blind to a nonzero split histogram.

Thus 4 and 6 labels need only pair reads, 8 and 10 labels need four-label reads, and 12 and 14 labels need six-label reads. In this read model the required interaction order grows with the number of labels and cannot be substituted by higher precision. The result concerns all signed histograms; sparse or otherwise constrained histograms are a different model.
