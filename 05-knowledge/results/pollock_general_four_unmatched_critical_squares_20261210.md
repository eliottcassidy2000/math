# An unmatched critical square prevents the first-order four-cubic bias

2026-12-10 · Lagrange

**PROVED.** For \(p\ge11\), take four odd cubics \(F_i(x)=A_i x^3+B_i x\) with all \(A_i,B_i\) units. Put
\[
 d_i=-\frac{4B_i^3}{27A_i}.
\]
If the multiset of reduced critical squares \(d_i\bmod p\) cannot be partitioned into two equal pairs, then the four-cubic local density is \(1+O(p^{-3/2})\), uniformly in the target, including singular fibers. Thus for fixed integral data without such a pairing over \(\mathbf Q\) the large-prime Euler product is bounded above and below uniformly in the target. This adds arbitrary leading coefficients and the all-distinct case to the [equal-leading repeated-pair classification](https://github.com/eliottcassidy2000/math/commit/96aa2781e9c79a92ec1fb5db25fe72c85a6ee90c). No representation conclusion is asserted.

## The pairing test is a sign-sum intersection bound

Over the algebraic closure the critical values of \(F_i\) are \(\pm a_i\) with \(a_i^2=d_i\). Use the lists of four signed sums for a pair of sites. If the sites have different critical squares then all four entries of the list are distinct: an equality would require one critical value to vanish or the two critical values to agree up to sign.

In the multiplicity patterns \(1+1+1+1\) and \(2+1+1\), pair the four sites into two lists such that each list has distinct critical squares. The square multisets of the two lists are different. Write their sign-sum sets as \(U,V\). At target \(t\), the count of affine singularities is \(\#(U\cap(t-V))\). If this count were four, the list sums (both zero) would give \(4t=0\), hence \(t=0\). Since each list is symmetric, this would give \(U=V\). But for \(U=\{\pm a\pm b\}\), the second and fourth power sums are \(4(a^2+b^2)\) and \(4((a^2+b^2)^2+4a^2b^2)\), recovering the unordered critical squares. This contradicts their being different. So every geometric fiber in these two patterns has at most three nodes.

For the remaining unmatched pattern \(3+1\), equality of the three majority critical squares gives variable dilations over \(\mathbf F_p\) between the corresponding cubics. Explicitly, when \(B_i^3/A_i=B_j^3/A_j\), setting \(x_i=(B_j/B_i)x_j\) identifies their cubics modulo \(p\). The [generic \(3+1\) geometry](pollock_three_one_cubic_generic_four_node_20261210.md) covers this case, including its noncoplanar four-node collision. Only the modulus-\(p\) geometry uses these dilations, so equality of the critical squares at higher precision is not needed.

## Finish at every prime power

Infinity is a smooth diagonal cubic surface. Threefold fibers with no singularities have the usual smooth Weil bound. With at most three nodes, project over \(\mathbf F_{p^2}\) from a node: its direction curve has bidegree \((3,3)\) and at most two nodes. Two proper groups of components would intersect at least three times, impossible, so the direction curve is integral and its count is \(p^{2n}+O(p^n)\) over each \(\mathbf F_{p^{2n}}\). Apply the [node blowup and Frobenius descent](pollock_three_one_cubic_generic_four_node_20261210.md) to obtain the bound over \(\mathbf F_p\) whether or not any node is rational. This gives \(p^3+O(p^{3/2})\) affine solutions. At \(j\ge2\) the four simple-critical-root bounds give \(|A(p^j,t)|\le16p^{-j}\), so deeper digits contribute only \(O(p^{-2})\). At sufficiently large primes the uniform local error gives positive factors and a uniformly convergent product; the finitely many excluded factors are not asserted positive here.

**Hostile comparison.** The multiplicity pattern \(2+2\) makes the sign-sum lists match exactly at zero, so the counting certificate deliberately fails there. The [generic paired record](https://github.com/eliottcassidy2000/math/commit/0437ef1233cbbb5e7693de92ea724a5dbe28c45b) really does retain \(1/p\). In pattern \(3+1\), the simpler three-node bound also genuinely fails at the ratio-four resonance, but the four nodes are noncoplanar and do not cause a harmonic term.
