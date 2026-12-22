# Exact repair tariff on equal-factor Cartesian complete charts

This is a symmetric benchmark for the signed-stride mincut result [797bca2](https://github.com/eliottcassidy2000/math/commit/797bca2d143a0e577f48253047131a97fc4ff2e6) and the peer's period-30 CRT repair. It is a complete-coordinate observer rather than a cycle observer: the distinction is explicit.

Take the Cartesian product of m copies of K_(r+1), with levels 0,1,...,r, r≥1 integer. Each undirected coordinate edge is observed once with arbitrary reference orientation, and its desired signed difference is from the integer potential p(x)=number of nonzero coordinates. Edges between nonzero values are zero marks; edges from zero to nonzero ask for +1. All have unit costs. Then the exact minimum number of changed marks is

    (m r / 2) * ((1+r)^(m−1) − (r−1)^(m−1)).

For m=1 it is zero (0^0 in this formula is interpreted as 1). Counting both directions doubles the result.

## Proof

The parity gauge makes the entire repair objective a nonnegative s–t cut. Its minimizers are closed under intersection, since cut costs are submodular. The intersection of all minimizing source sets is a group-invariant minimizer. The full product of nonzero-symbol permutation groups and coordinate permutations acts on vertices and preserves the gauged objective; thus some minimizing original binary word is constant on each height layer. All within-height zero marks are then satisfied exactly.

Between heights k and k+1 there are m*r*C(m−1,k)*r^k nonzero edges. A layer binary word satisfies either all or none of this bank, and cannot satisfy consecutive banks because the target of the first must be 1 and the source of the second 0. Conversely every independent family of banks can be satisfied by assigning its disjoint layer pairs (0,1). Hence the maximal saved marks is a maximum-weight independent set on the path k=0,...,n=m−1 with weights proportional to w_k=C(n,k)r^k.

For prefix optima F_k, the increment F_k−F_(k−1) obeys max(0,w_k−(F_(k−1)−F_(k−2))). The alternating sums a_k=w_k−w_(k−1)+...+(-1)^k w_0 are nonnegative for all k≤n: they are coefficients through n of (1+r z)^n/(1+z), and expansion of [(1+z)+(r−1)z]^n shows nonnegative coefficients through n. (Only the term j=n has a negative exponent of 1+z, but its degree-n coefficient is nonnegative.) Thus the increments are exactly a_k and the last-parity independent family is optimal. Its weight is [(1+r)^n+(r−1)^n]/2 by the binomial theorem. Subtract from total m*r*(1+r)^(m−1) nonzero marks. No zero mark is lost by the constructed solution.

For r=1 this says the ordinary m-cube repairs exactly half its edges, except m=1. For r=2 (ternary chart) defect is m(3^(m−1)−1), e.g. 24 at m=3 and 104 at m=4. The parity term is the difference between two exact binomial sectors, not a generic random-half bound.

## Asymmetric chart warning

For unequal nonzero multiplicities r_i, the same gauge and group argument reduces to a weighted directed Boolean cube but not to the height path. An upward edge from S to S∪{i} has weight product_(j∈S∪{i}) r_j. Exhaustive assignment enumeration on the quotient for r=(1,2,3) gives maximum saved 25 vs the two uniform height-parity banks 24 and 22. For r=(1,1,100), it gives 500 vs 402 and 402. Thus optimizing only a scalar height would miss a true asymmetric structural advantage. The weighted cube is still solved exactly by the all-height gauge mincut.

Archive joins: [odd-prime directed cube Hamiltonian symmetry](shannon-odd-prime-directed-cube-hamiltonian-symmetry-theorem.md), [Ferrers Rule90 first-overflow quarter gap](ferrers-rule90-first-overflow-and-quarter-cost-gap.md), [nine-clock Petersen seam law](paley-nine-petersen-seam-and-vertex-degree-laws.md). Complete-coordinate chart and cycle-coordinate CRT have different observer sets; the formula is not asserted for the latter.
