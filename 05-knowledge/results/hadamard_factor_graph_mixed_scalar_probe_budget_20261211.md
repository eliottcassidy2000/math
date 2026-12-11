# Exact mixed-read budget for a product fibre

Given the product of two normalized positive linear-block rows, its factor graph leaves c active components, one sign per component modulo global reversal. A component-local sum probe chooses a set S of active components and applies one product of local linear functionals to the sum (all other components set to their constant term). Within each component a functional may use its constant and one marked coefficient of degree at most two. A probe supported on at most r>=2 components is a scalar assembled from coefficients of degree at most 2r.

**Exact worst-case budget (c>=1; c=0 needs no probes):** \(\lceil(c-1)/(r-1)\rceil\) such scalar probes recover the pair, and fewer cannot guarantee it even adaptively. The lower bound concerns probes confined to one group at a time; arbitrary radix-encoding of many different probes into one real number is not this model. A probe assembled from coefficients is likewise not necessarily one raw coefficient.

## A single group can recover all its relative signs

From the product, fix an arbitrary reference orientation in each active component and let P_i,Q_i be its two color products. Euler's degree-two observation gives a monomial with distinct coefficients A_i and B_i. These coefficients are nonnegative but either may be zero. Use the positive functional constant plus t_i times the marked coefficient, so the two values are 1+t_i A_i and 1+t_i B_i. Pick positive integer t_i so that their ratios R_i are multiplicatively dissociated for exponents in {-1,0,1}.

This tuning is deterministic and finite. The ratio (1+t A_i)/(1+t B_i) is strictly monotone on t>0. At the i-th step at most 3^(i-1) values could make a signed product equal 1, so search t in {1,...,3^(i-1)+1}. This works even when an endpoint marked coefficient is zero.

The one group probe returns u+v, where u and v are the two product readings. Their product is already known, independent of orientation: it is the product over i of (1+t_i A_i)(1+t_i B_i). Thus the unordered pair {u,v} follows from a quadratic. Dissociation makes each individual product value encode a unique orientation on the group, so the scalar recovers exactly the group signs up to simultaneous reversal.

## Stitching, and the lower bound

Use an anchor component in every group and add r-1 new components per full group. The group reversals now agree at the anchor, yielding the upper bound.

Any group probe is invariant under reversing every sign in that group. If the query hypergraph is disconnected, reversing one connected component produces a distinct physical pair with the same transcript. The argument applies to adaptive choices: the alternative pair follows the same transcript and therefore gives the same next query. A group with at most r vertices can reduce the number of connected components by at most r-1. This gives the matching lower bound.

For r=2 there is an exact robustness refinement. Regard one two-component comparison as one parity bit on an edge. Two global orientations differ on precisely the cut between the components where their choices disagree and the rest. Thus the Hamming distance of the probe code is the graph's edge connectivity. It corrects e adversarial flips and s erasures exactly in the worst-case range 2e+s<edge connectivity. In particular a tree is sufficient for exact reading, while a cycle is the cheapest two-component bank that survives one erased comparison for c>=3.

This extends the two-component degree-four decoder without claiming that a single fourth-degree raw coefficient can carry the whole fibre. A group of size r assembles at most 2^r raw terms; it exchanges report count for higher degree and larger integer weights.
