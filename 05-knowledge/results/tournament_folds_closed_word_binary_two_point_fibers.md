# Full fold-and-closure ambiguity is exactly one reversible Eulerian cut

[The closed-word classification](https://github.com/eliottcassidy2000/abstract-structures/commit/1cf28ec87739ff7b884fe14b36692fb3ff02975f) says that all traces of words made of repeated copies of a matrix A and arbitrary registered permutation joints determine just its two diagonal blocks a,D on the constant line and its complement, together with the mixed rank-one product cb. Combine it with [the two-fold checkerboard quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/01a11f43eec4f32317b9d7fb629b80c9045d068b). The combined observation is much sharper than either one by itself.

**Theorem.** Every joint fiber on rational matrices has size at most two. The only possible second matrix is obtained by transposing the two off-diagonal blocks between the constant line and its orthogonal complement, leaving the diagonal blocks unchanged. On binary n×n matrices a nontrivial pair occurs exactly when the ports split into two nonempty mirror-stable groups, the cross entries form one complete directed cut, and both induced binary blocks are Eulerian (at each port their row and column sums agree). The mate reverses the cut and keeps the two induced blocks unchanged.

## Mixed block proof

Use the real orthogonal split with a unit constant vector; the eventual formula is rational. Write A=[[a,b],[c,D]]. Equality of the two folds implies that A'−A is skew-symmetric and commutes with the reversal J. Thus a,D are unchanged and the mixed sum b+c^T is unchanged. Equality of all word traces is exactly equality of cb given the diagonal data, by the linked classification.

If cb≠0, every factorization of it into a column and a row is c'=t c and b'=t^(-1)b, with t≠0. If t≠1, keeping b+c^T unchanged forces b=t c^T, hence (b',c')=(c^T,b^T). If cb=0 then one of c,b is zero; the mixed sum determines the other, up to exchanging these placements. This proves the two-point limit and the unique candidate. For this mate the difference is skew automatically, and commutation with J is precisely that its nonzero mixed difference lies on the reflection-even complement of the constant line.

For an explicit formula let r,c0 be the row- and column-sum vectors of A, and put v=c0−r. The mate is
    A'_ij = A_ij + (v_i−v_j)/n.
Indeed the projection onto the constant line is 11^T/n, so the two changed blocks are the open transports of A^T−A to and from that line. The reversal condition is Jv=v (because v has sum zero). This is the exact potential from the linear closure test, now subject also to all nonlinear closed words.

## Binary form and exact count

If A'≠A is binary, every v_i−v_j is 0 or ±n. Thus v has exactly two levels, with high set H and low complement L. For i∈H,j∈L the entry A_ij must be zero and A_ji must be one: the cut is completely directed L→H. Since v has sum zero its values are |L| on H and −|H| on L. These are already entirely contributed by the cut, so the induced blocks have zero internal divergence. The condition Jv=v says exactly that each set is a union of mirror orbits. Conversely any such directed cut and two Eulerian blocks give those levels of v, and the formula reverses precisely the cut. It preserves both folds and a,D,cb exactly. A single open cross arc distinguishes the surviving two points. No longer collection of closed words can do so.

If E_j denotes the number of Eulerian j×j binary boards with the chosen loop convention, the number of unordered ambiguous pairs is the sum of E_|H| E_|L| over unordered nontrivial bipartitions into mirror-stable sets. Each pair has a unique such partition, recovered from v. At width four there is just one such partition into two mirror pairs; with loops allowed, E_2=8 (two free loop bits and one common opposite-arc bit), giving exactly **64 ambiguous pairs**, not an arbitrary family of 64 folds. If loops are forbidden, the same count is four.

This is a local information theorem for a registered finite matrix carrier. Its surviving directed-cut orientation illustrates why closed trace, even all registered word traces, need not recover open transport integral data.
