# Two saturated axes: exact cycle structure and census of minimum arrays

The [unequal-axis mass law](https://github.com/eliottcassidy2000/math/commit/2196f8b48b492a284d268b798642c5682d8c8138) has a finer equality statement where exactly two axes tie for the maximum. The odd deficit can live on a cycle of any allowed length, not necessarily a triangle. Precise capacities force the triangle when a third axis is nearly saturated.

Work with balanced \(\mathbb F_p\)-arrays in \(n\ge3\) dimensions and fixed labeled level sets of sizes
\((L,L,m_1,\ldots,m_{n-2})\), \(2\le m_j\le L\). A balanced array has zero sums on each line, and the mass is the sum of its least nonnegative residues. Put \(B=p2^{n-2}\). All arrays with mass \(LB\) and precisely these occupied levels are classified as follows.

1. Pick a labeled simple bipartite 2-regular graph on the first two level sets. A component with \(\ell\) vertices on each shore, \(\ell\ge2\), is one cyclic component of size \(\ell\).
2. For each component pick one unordered two-point set on each remaining axis. For each axis the component pairs collectively must cover its whole level set.
3. On each component choose one nonzero coefficient. The array consists of alternating signs around the bipartite cycle, tensored with the binary differences on the assigned pairs. Orienting a cycle or a two-point difference differently merely changes the sign convention of that coefficient.

The choice is unique up to those sign conventions. Thus **exactly** the partitions of \(L\) into parts \(\ell\ge2\) whose number \(c\) satisfies \(2c\ge\max_j m_j\) can occur as the component sizes. In particular, if \(L\) is odd and \(\max_jm_j=L-1\), every minimum consists of one size-three cycle and otherwise size-two cycles. If \(\max_jm_j=L\) and \(L\) is odd, no mass-\(LB\) array exists, recovering the need for an exceptional slice.

## Proof of exact structure

Each of the \(L\) slices along the first axis costs at least \(B\), and equality forces every slice to be an alternating binary box: every other axis has at least two levels and the two-level box is the only shape with minimum mass by the slice bound. In the second axis, every level has at least two slice appearances, since a lone occurrence could not cancel along a line in the first direction. There are exactly \(2L\) appearances; each level therefore occurs in exactly two slices.

Connect the labeled first-axis slice to each of its two second-axis levels. Each vertex has degree two and the graph is simple, giving the asserted disjoint cycles. At a shared second-axis level, the two corresponding slices have equal remaining support and opposite coefficients there, since their sum is zero pointwise. Thus the two-point sets on all other axes are constant around each component. Propagating the opposite sign through shared levels, and also through the two levels within each slice, leaves one free nonzero scalar per component and is consistent because bipartite cycles have even length. Conversely these tensors balance in every direction, give \(L\) binary slices, and have the claimed profile if all the remaining levels are covered. It is possible to choose \(c\) unordered pairs covering a prescribed \(m\)-element set exactly when \(2\le m\le2c\): pairs can introduce up to two new levels at a time and can be repeated once the set is covered.

## Labeled census

For a profile \(m=(m_1,\ldots,m_{n-2})\), define
\[
P(m_j,c)=\sum_{u=0}^{m_j}(-1)^u\binom{m_j}{u}
                             \binom{m_j-u}{2}^{c},
\]
the number of ordered lists of \(c\) ordinary pairs covering all \(m_j\) labels (components are distinguishable). Let \(D(L,c)\) count derangements on \(L\) labels with \(c\) cycles. The number of **distinct supports** with \(c\) components is
\[
N_c=\frac{L!\,D(L,c)}{2^c}\prod_{j=1}^{n-2}P(m_j,c),
\]
and the number of actual nonzero arrays with these supports is \((p-1)^cN_c\).

Indeed one can color the edges in each bipartite cycle alternately, giving two named perfect matchings. There are \(L!\) choices for the first, after which the relative second matching is a derangement with \(c\) cycles. Each graph has \(2^c\) such colorings. The other pairs are independent, and can be read back from the support, so no factor is missing. To restrict to one exact cycle profile use \(D_\lambda=L!/\prod_{\ell\ge2}\ell^{m_\ell}m_\ell!\) in place of \(D(L,c)\), with \(m_\ell\) denoting the number of parts \(\ell\) of the profile rather than an axis length.

For example the profile \((5,5,4)\) has only sizes \(3+2\): \(D(5,2)=20\), so there are \(120\cdot20/4=600\) incidence graphs and there are 6 ways to assign complementary pairs on its four labeled levels. Thus there are 3,600 minimum supports and \(3,600(p-1)^2\) minimum arrays. This counts a genuine shared configuration, not independent one-axis marginal possibilities. No Frobenius invariance is imposed here; that can be added as an action preserving this exact cycle data.
