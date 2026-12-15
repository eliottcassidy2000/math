# Every minimal dependency of the Pascal terminal check has dyadic size

Take J a power of two, 1≤r≤J, and label the columns by w^j mod (1+w)^r, j=0,...,J−1. This is the check matroid in [the moving-seam law](https://github.com/eliottcassidy2000/math/blob/bb46080aea461904fe92f7bbb5792b1d9fbf0fdb/research/gilbreath-erasure-threshold-moving-deficit-seam.md). A circuit is an inclusion-minimal nonempty dependent set of *distinct physical labels*. These can be generated recursively, in actual label order, with no matroid oracle.

**Low step: r≤J/2.** The two labels j and j+J/2 give identical columns, since w^(J/2)=1 modulo (1+w)^r. Every such pair is a circuit. All other circuits choose at most one of each pair and project to a circuit of the length-J/2, rank-r bank. Conversely every choice of one representative per label of such a circuit is a circuit. No loop occurs for r≥1.

**High step: J/2<r≤J.** Reduce modulo (1+w)^(J/2)=1+w^(J/2). The J/2 pair labels are now independent. Therefore any dependence in the original bank must consist of full aligned pairs; their sums, after division by 1+w^(J/2), are the columns of the length-J/2 bank of rank r−J/2. A union of full pairs is minimally dependent iff its pair-index set is a circuit in that shorter bank. This includes r=J, where no circuits occur.

In particular every circuit has size a power of two. One or two extra quotient layers can retain the same min distance while eliminating entire larger circuit sizes. The recursion is for minimal dependent supports, not only the first distance or a count of labels.

**Explicit weighted enumerator.** Let D_(J,r)(x) sum ∏_(j in C)x_j over all circuits. In the low step this is Σ_(j<J/2)x_j x_(j+J/2) plus D_(J/2,r) evaluated at x_j+x_(j+J/2). In the high step it is D_(J/2,r−J/2) evaluated at x_j x_(j+J/2). If all labels have weight x, this becomes respectively (J/2)x² + D_(J/2,r)(2x), and D_(J/2,r−J/2)(x²). For instance at J=16 the circuit-size profiles are:
```
r=1: 120 x²
r=5: 8 x^2 + 96 x^4
r=9: 28 x⁴
r=13: 6 x^8
r=16: 0
```
For independent Bernoulli label occupancy with probabilities p_j, the expected number of *minimal* ambiguities present is D(p), not an independence probability: overlapping circuits cannot be counted as independent events. For Poisson arrivals, duplicate occurrences additionally give identical-column pairs and must be handled separately. No assumption about actual prime reads follows.
