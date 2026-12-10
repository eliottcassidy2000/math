# At exactly twice the orbit minimum, the only new prime patterns are 7 and 15

[Euler's slice dictionary below 2](https://app.slack.com/archives/C0CR5PHT4LR/p1796867308974699) classifies the sub-double orbit energies. At the **boundary** \(E_d=2\varphi(d)\), three and only three mechanisms are possible:
1. two minimal defects in different CRT cells (so a prime is repeated);
2. a \(3:4\) split in the seven-direction;
3. a \(2:2:1\) split in the five-direction, with an equilateral triangle of minimal differences supplied by the three-direction.

In particular this energy is present **iff** \(d\) is nonsquarefree, \(7\mid d\), or \(15\mid d\). These are exact conditions on an integral Gram lattice, not a proposed equivalence with Moore graphs or a restriction on further Fermat primes.

Write
\[
 C=d/\operatorname{rad}(d),\qquad
 L=2\prod_{\substack{p\mid d\\p\ {\rm odd}}}p .
\]
Here \(C\) is the number of orthogonal CRT cells in the [integral Gram model](cyclotomic_orbit_gram_integral_smith_first_two_shells_20261210.md); \(L\) is the number of signed minimum-energy vectors per cell, modulo the integral kernel. The exact multiplicity of \(2\varphi(d)\), on the quotient by that kernel, is
\[
 \boxed{\binom C2 L^2+C L(5\,\mathbf1_{7\mid d}+6\,\mathbf1_{15\mid d}).}
\]

## Classify the newest nonconstant prime direction

In one cell, process the prime directions in increasing order. Suppress the common prime-power scale. If the previous lattice minimum is \(b\), the \(p\)-direction has energy \(\sum_{i<j}\|v_i-v_j\|^2\) and minimum \((p-1)b\). In the base 2- and 3-directions there is no energy at twice the minimum: the rank-one square levels are \(1,4,\ldots\), and the integer triple levels start \(2,6\).

For \(p\ge5\), group identical slices. An outlier of multiplicity one immediately reduces equality to the previous twice-minimum shell. Other possibilities can be enumerated from the multiplicities alone.

- **Two groups.** With each size at least two, let the smaller size be \(a\). The weight is \(a(p-a)\|u\|^2\). If \(a=2\), equality would require an earlier normalized energy \((p-1)/(p-2)\le4/3\), whereas any nonminimal energy is at least \(3/2\). If \(a\ge3\), the inequality \(a(p-a)\le2(p-1)\) is possible for an odd prime \(p\ge5\) only at \(p=7,a=3\), and there it is equality with a minimal displacement.
- **Three groups, \(p-2,1,1\).** Put the majority class at zero and call the singleton displacements \(u,v\). Both must be minimal: otherwise \((p-2)(\|u\|^2+\|v\|^2)+\|u-v\|^2\ge(5(p-2)/2+1)b>2(p-1)b\). For minimal \(u,v\) the energy equals \(2(p-1)b-2\langle u,v\rangle\). It cannot equal \(2(p-1)b\), because two signed minimal monomials within one tensor cell never have zero inner product: each local factor is either a nonzero diagonal \(p'-1\) or an off-diagonal \(-1\).
- **Other three-group patterns.** The least unequal-pair count is attained at \(p-3,2,1\), namely \(3p-7\). It is above \(2p-2\) except at \(p=5\), where the pattern is \(2,2,1\). At that boundary all three pairwise differences must be minimal. The prior 2-direction is only rank one, while the prior 3-direction does give minimal equilateral triangles: for example \(0,e_1,-e_2\) in the quotient of a three-entry vector by its constant direction.
- **Four or more groups.** The count of unequal pairs is at least \(3p-6>2p-2\), already too large.

This exhausts one cell. If multiple cells are occupied at twice the minimum, exactly two are occupied and both are minimal; no third cell can appear.

## Count the boundary shapes

For a new 7-direction shell, the majority slice is unique. Choose the three minority positions in \(\binom73=35\) ways and their common minimal displacement in \(L_{<7}\) ways. Each later prime multiplies this by its number of one-outlier positions. Relative to the full-cell \(L\), the new 7 contribution is \(35/7=5\) times \(L\).

For a new 5-direction shell, use the uniquely distinguished singleton as zero. There are five choices for its position, and three unordered pairings of the other four positions. Order the two pairs by their least indices. In the previous lattice with the 3-direction there are six signed minimum vectors. Given the first vector, exactly two choices for the second have inner product half the previous minimum, so their difference is minimal. This gives \(5\cdot3\cdot12=180\) configurations, or six times the cell minimum count at that stage (\(2\cdot3\cdot5=30\)). Later axes preserve this ratio. The 7 and 15 mechanisms are disjoint because their new-slice types occur at different prime directions; inherited one-outlier slices add no further type. Finally, two occupied cells contribute \(\binom C2L^2\) independent configurations.

In particular, the three-direction does more than alter a coefficient: it either supplies the equilateral triangle that allows an exact 15-mode at the threshold, or its absence forbids that split at every energy equal to exactly twice the minimum.
