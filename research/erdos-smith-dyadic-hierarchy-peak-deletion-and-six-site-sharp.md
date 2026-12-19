# Dyadic Smith routing: same total deletion budget, smaller peak

In the anchor-free all-but-one comparison LP, with exact denominator \(D\), use the cleared comparison grid. The repair condition on site corrections in the degree loads is that their sum at every vertex be a fixed unit \(e\bmod D\). A row of corrections has a price-preserving retained graph iff its nonzero entries can be paired oppositely, and its zero sites can support a fractional perfect matching. Once this holds, the necessary and sufficient deletions in that degree are exactly its negative-sum pairs; see [the two-active-degree analysis](https://github.com/eliottcassidy2000/math/blob/ad8caeb786542718a82aa54212745b92736573a0/research/weil-erdos-smith-even-two-active-degree-exact-deletions.md). Assume the old channel masses have the usual positivity margin \(>D\).

At minimum width \(k=D=2^h\ge4\), there is a repair with **\(h\) moving degrees**, total \((D-1)(D-2)/2\) deletions (the exact two-degree minimum), and peak per-degree deletion count
\[
 \frac{5D^2}{32}-\frac D8.
\]
At \(D=16\) this is 38 deleted pairs in the busiest degree instead of at least 53 for any two-degree solution with the same total cost. No claim is made that this is the optimal peak among all repairs with more degrees, or that more degrees cannot lower the total.

## A dyadic tree on the named sites

Index sites by \(0,\ldots,D-1\). For every nonzero site \(i\), let \(s=2^{v_2(i)}\) and join it to \(i-s\). The subtree hanging from \(i\) has exactly \(s\) vertices: equivalently, assemble consecutive blocks by joining their roots at each dyadic size. Color the edge by \(s\). At each size the edges are disjoint and number \(m_s=D/(2s)\). Assign signed correction \(+se\) at the child and \(-se\) at the parent, using the same centered representative for \(se\bmod D\) throughout that degree. This feeds the prescribed \(e\) to every vertex modulo \(D\): the edge toward a subtree supplies its size times \(e\), and the smaller edges inside it distribute that quantity. At the global root, \(-(D-1)e\equiv e\).

In a size-\(s\) row, all nonzero corrections have the same magnitude. There are \(m_s\) pluses, \(m_s\) minuses, and an even number \(D-2m_s\) of zeros. The colored edges pair the opposites, and the zeros can be matched among themselves. Hence exactly
\[
 f(m_s)=\binom{m_s}{2}+m_s(D-2m_s)
       =Dm_s-\tfrac32m_s^2-\tfrac12m_s
\]
deletions are required (minus-minus and minus-zero only). Summing over \(m_s=D/2,D/4,\ldots,1\) uses \(\sum m_s=D-1\) and \(\sum m_s^2=(D^2-1)/3\), giving the asserted total. The largest cost is at \(m_s=D/4\): for smaller dyadic counts \(f\) is increasing, and \(f(D/4)>f(D/2)\). All correction entries have absolute value at most \(D/2\), and at most \(h\) degrees move. Applying \(A^{-1}=J/D-I\) changes a site channel by at most \(D/2+h/2\le D\), so the stated margin is sufficient.

## The six-site denominator-three total is sharp even with extra active degrees

For \(D=3\) and \(k=6\), [the two-moving-degree optimum](https://github.com/eliottcassidy2000/math/blob/7623970b02ea8f8b30d5efbab8cd9947c9d6d3aa/research/gauss-erdos-degree-specific-denominator-three-ten-deletions.md) is ten. It remains ten even if all comparison degrees may move.

If a row has \(m\) positive and \(m\) negative entries, then it costs at least \(f(m)\), with equality only if all nonzero magnitudes coincide; unequal opposite-sign magnitudes force extra negative pairs. Here \(f(1),f(2),f(3)=4,5,3\). Four active rows therefore cost at least twelve. Three rows would have to cost exactly nine to beat ten, so each must have three equal-magnitude opposite pairs and no zeros. Reduce each row modulo 3. Ignoring rows whose common magnitude is zero modulo 3, each remaining row has three \(+1\)'s and three \(-1\)'s. With no such row the target fails; with one it fails at half the sites; with two, reaching the same nonzero residue everywhere would force the two signs at every site to have one fixed common sign. With three rows and target \(+1\), each site needs exactly two positive signs, for a total of twelve, but balanced rows have only nine; target \(-1\) is the sign reverse. Thus nine is impossible. One active row cannot clear an odd denominator because each transfer component is a pair. The two-degree construction attains ten, proving the unrestricted optimum at this width.

Both statements price deletions in the finite comparison model. They do not assert integer realizability of the threshold stratum or settle Erdős #935.
