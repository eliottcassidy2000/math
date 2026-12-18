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

## Bounded treewidth removes the unary-level restriction in the balanced class

The normalized profile theorem converts the [bounded-treewidth pseudopolynomial test](https://github.com/eliottcassidy2000/math/blob/e3e023a9a5723aa0f5fd7b368b36c8761e45b688/research/paired-two-edit-bounded-treewidth-defect-one.md) into a polynomial algorithm for **binary k** when each component is balanced and a bounded-width decomposition is supplied.

First compute the possible (light total, charge) pairs for each component by tree-decomposition DP. Heights range only between zero and the component diameter; a bag records those bounded integer heights, two shore totals of forgotten vertices, and a flag that some coordinate equals zero. Enforce each edge when both endpoints are in a bag, and count each vertex into its own shore sum once when forgetting it. At joins the forgotten sets are disjoint, so their totals add and their zero flags are ORed. Enumerate both heavy choices this way. For fixed width all these state spaces and operations are polynomial in the probe count, since each shore total is O(P²), independently of k.

Then convolve the finite sets of pairs across components, taking only total charge 1. This produces a polynomial-size list of light totals b=O(P²). A one-extra cover exists if and only if k−b lies in E for some such b. Membership in E=<s_i> at a binary level v is polynomial: on the residues modulo the smallest s_i, take shortest paths from zero with edges adding s_i at weight s_i. The distance to v's residue is its smallest attainable value, and all larger values in that residue are obtained by adding the smallest generator. The residue graph has at most P vertices, and negative inputs are immediately rejected. This also tests exact cost, so together with the universal defect-two bound it obtains the entire value B(k).

Thus the large binary demand is carried by the common component minima, not the treewidth state. The conclusion does not cover unbalanced connected components, where adding a uniform layer changes the charge as well as the light total.

## Binary levels on bounded-treewidth swap graphs, even with unbalanced components

The balance restriction can also be removed. A component with p_i probes on X and q_i on Y carries an arbitrary common minimum t_i. That minimum contributes the two-dimensional vector t_i(p_i,q_i), not just a scalar. The normalized profiles and both of their shore totals still fit in O(P²) per coordinate. In particular the previous series becomes bivariate: the factor for component i is its profile polynomial in the two shore totals, divided by 1−z^(p_i)w^(q_i). Extract the coefficient for shore totals (k+1,k) and add the reversed-heavy case. For exact covers the profiles are zero and one extracts (k,k).

Compute possible normalized shore totals by the same bounded-treewidth DP, and convolve their finite sets across components to obtain a polynomial-size list of pairs (b_X,b_Y). For each, subtract it from the desired totals and test membership in the monoid generated by g_i=(p_i,q_i). The following elementary two-dimensional membership test remains polynomial even when the target coordinates are supplied in binary.

Discard zero generators and, if all generators are collinear, divide by the primitive direction and use the one-dimensional shortest-residue method above. Otherwise choose the two generators u,v on the extreme rays of their nonnegative cone, ordered so D=det(u,v)>0. Since all coordinates are at most P, D≤P². Every other generator g has a relation
```
D g = det(g,v) u + det(u,g) v
```
with nonnegative **integer** coefficients. Thus any feasible expression can reduce the multiplicity of each nonextreme generator below D, paying only in the two extreme generators. The sum of the remaining generators has coordinates at most (D−1)P², since there are at most P generators. List all reachable residual sums inside this polynomial box by standard two-coordinate unbounded-knapsack DP (allowing all generators just adds valid expressions). For each residual r, use Cramer's rule to check whether target−r is a nonnegative integral combination of u and v. The bounded-remainder relation gives completeness, and any successful test constructs a genuine expression. Negative targets are immediately rejected. No enumeration up to the binary demand is required.

This gives polynomial-time tests for costs 2k and 2k+1 on paired swap banks of fixed treewidth with a supplied decomposition, whether or not their components are balanced, and even when the level is binary. At slope two these tests determine the whole optimum by the two-edit bound; without slope two no assertion is made about the optimum once both tests fail. The two bounded pieces are the normalized height profiles and the determinant-bounded residue box; the potentially huge common minima live only in the final two-generator test. This does not assert tractability for unrestricted swap graphs or arbitrary unpaired edits.
