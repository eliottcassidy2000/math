# Both orientations fail in logarithmic consecutive Pollock windows

December 10, 2026. Complements [the one-orientation logarithmic lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796934674400649) and the [square-root upper bound](slack_seminar_pollock_consecutive_pinned_height_fourier_20261210.md). For the octahedral–icosahedral pair and sufficiently large good primes p, even when the pin may switch families there is a run of at least
\[
 \left(\frac{1}{4\log6}-o(1)\right)\log p
\]
consecutive failed heights, for all but \(O((\log p)^2)\) targets mod p. This is a modular lower bound, not a statement about integer representations.

Fix m<p. Over the algebraic closure, each of the 2m compensator cubics is obtained by pinning family f or g at x+i, 0≤i<m, and feeding the residual N−f(x+i) or N−g(x+i) to the other family. The geometric branch point candidates in x are the six roots of two equations
    f(x+i)+critical_value(g)=N
or the reversed equations. Exclude targets for which a branch equation has a repeated root or shares a root with a different branch equation in the entire bank. There are only O(m²) such exceptional targets: a repeated root is itself a critical input, while equality of two different branch polynomials in x has at most three roots. The polynomials compared are distinct. Across orientations this follows from distinct leading coefficients (excluding the finite bad primes); within an orientation different shifts differ in their quadratic coefficients, or at the same shift the two critical values are distinct.

For every other target, the branch supports of the 2m discriminants are pairwise disjoint, with all their zeros simple. Their squareclasses are therefore independent. Each compensator cubic is geometrically irreducible: a rational root would have to be affine in x (no finite poles, a simple pole at infinity), and comparing coefficients forces the two depressed cubic invariants to agree, excluded for large good p. Thus the individual geometric groups are S3. As in the one-orientation argument, the product of sign maps is onto, and the sign kernel projects onto every C3 by commutators. It is invariant under independent coordinate sign actions, so contains every C3-axis (subtract the action flipping only that sign). The full geometric group is S3^(2m), which is also the whole arithmetic group because it is already the maximum subgroup of that product.

The cover is tame, of degree 6^(2m), with at most 12m+1 branch points, so its genus is O(m·6^(2m)). For simultaneous failure the Frobenius class is the product of the three-cycle classes, in fraction 3^(−2m) of the group. The function-field Chebotarev twist count used in the [single-bank proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796934674400649) gives
\[
 \#\{\text{starts with both pin choices failing at all }m\text{ heights}\}
 =p/3^{2m}+O(m\,2^{2m}\sqrt p).
\]
This is positive when \(m6^{2m}=o(\sqrt p)\), yielding the logarithmic window and the stated exception bound. The difference from the single-orientation argument is that the rare target exclusion lets us prove literal disjointness of the branch sets, even across the two different shift systems.
