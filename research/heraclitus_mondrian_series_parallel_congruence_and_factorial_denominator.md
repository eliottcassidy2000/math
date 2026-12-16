# Series–parallel seam modules force congruence; their universal grid is exactly k!

The [abstract seam-graph recovery](https://github.com/eliottcassidy2000/math/blob/b4d2f27c17a925ce10a05dec0afc70fa36b0b097/research/mondrian-one-abstract-axis-graph-polynomial-layout-test.md) separates dimensions from the choice of a planar embedding. Here are a local forbidden module for the remaining graph search and an exact arithmetic statement for the class excluded.

## Module law and a forbidden graph

Represent a tile of area a by a directed edge from its lower seam to its upper seam. Its voltage drop h is its height, and its positive current w=a/h is its width. Interior horizontal seams conserve current. In any two-terminal module with internal vertices incident to no outside edge, let H be the terminal height difference and W the total current. If the module contains m equal-area edges, then
```
H W = sum_edges h w = m a.
```
The first equality is summation by parts: each internal seam has coefficient incoming current minus outgoing current, hence zero. The formula requires neither an embedding of the module nor that the outer layout visibly split at a straight cut.

A series composition shares current, so child heights are proportional to child edge counts. A parallel composition shares height, so child currents are proportional to child edge counts. In any two-terminal series–parallel module of at least two edges, choose a deepest binary decomposition node. Its children are single tiles. Their edge counts are both one, so they have identical heights and widths, in either series or parallel. Therefore a perfect equal-area Mondrian candidate cannot contain such a module, even inside a non-guillotine embedding, and this rejection needs no integrality calculation.

At the smallest scale this forbids parallel edges and any interior seam with indegree one and outdegree one. The module statement also explains why collapsing a proposed slicing gadget to one edge is unsound as a way to hide congruent tiles. It does not exclude non-series–parallel gadgets or settle the graph search.

## The universal integer scale is exactly k!

For any prescribed recursive slicing tree with k equal-area leaves, start with the unit square. At every split, divide the relevant coordinate length in the ratio of the two leaf counts. The child fraction along that axis is m_child/m_parent. This gives a rational geometry for every tree; it may have congruent pieces. Along any root-to-leaf path the parent counts decrease strictly, so the product of denominators of any single width or height divides k!. Relative offsets are sums of widths or heights from the same type of path product, hence all absolute coordinates have denominators dividing k!. Consequently side k! clears **every** k-leaf slicing profile.

This is the least *universal* side. Fix a prime p≤k. Take a comb tree that recursively splits off one leaf at each parent count m=k,k−1,…,2, retaining the child m−1 on the spine. Use a height split exactly at the counts m divisible by p and a width split otherwise. The last leaf has normalized height
```
product_(2≤m≤k, p|m) (m-1)/m.
```
Its numerator is prime to p, and its reduced denominator has p-adic valuation exactly v_p(k!). Any side that clears all k-leaf profiles must handle this profile, separately for every prime p. Hence it is divisible by k!, proving exactness. The argument does not assert one tree realizes the full factorial denominator at every prime simultaneously.

For example, k=6 and p=2 yield the terminal height (5/6)(3/4)(1/2)=5/16, so lcm(1,…,6)=60 does not clear every profile. This is why the denominators of separate local cuts cannot be combined just by taking the lcm of their local split counts: repeated cuts can multiply powers of the same prime. The factorial result is about the union of all slicing profiles, not the minimum scale for the published nonslicing 42-piece witness, and not an integer perfect partition construction.
