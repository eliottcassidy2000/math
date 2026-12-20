# The logarithmic Hausdorff gauge for common good lobe depths

[The preceding dimension computation](https://github.com/eliottcassidy2000/math/blob/f4de82c3733005cdcb05c75c1aa510a2cfa94b86/research/erdos-935-diamond-lobe-parameter-dimension-and-phase.md) yields dimension \(r/2\) for synchronized dyadic approximation of \(r\) lobe masses. The arithmetic approximation set has a sharper zero–infinity law on any prescribed set of sampled depths.

Fix \(c>0\) and \(S\subset\mathbb N\). Let \(E\subset(0,1)^r\) be the vectors within sup-norm \(c2^{-2B}\) of the grid \(2^{-B}\mathbb Z^r\) for infinitely many \(B\in S\). With \(f_a(t)=t^{r/2}(\log(1/t))^{-a}\) as \(t\downarrow0\),
\[
 \mathcal H^{f_a}(E\cap U)=
 \begin{cases}
 0,&\sum_{B\in S} B^{-a}<\infty,\\
 \infty,&\sum_{B\in S} B^{-a}=\infty
 \end{cases}
\]
for every nonempty open \(U\subset(0,1)^r\). This also holds with a union over all finite constants \(c\) in the approximation condition. This is for the arithmetic criterion itself; passing to an entropy class additionally uses the hypotheses of the separated-lobe dictionary.

For convergence cover the level-\(B\) set with \(O(2^{rB})\) grid balls. The total \(f_a\)-cost is \(O(B^{-a})\) since constant rescaling preserves \(f_a\) up to bounded ratios.

For divergence, take Euclidean balls of radius \(c2^{-2B}\), which lie in the desired sup-norm neighborhoods. The radius required by the [Beresnevich–Velani mass transference principle](https://annals.math.princeton.edu/2006/164-3/p06) is \(f_a(c2^{-2B})^{1/r}\), of order \(2^{-B}B^{-a/r}\). To show the enlarged balls give full Lebesgue measure, require in each coordinate a block of \(\ell_B\) consecutive zeros just after position \(B\), choosing \(\ell_B=\max(0,\lceil(a/r)\log_2 B+C\rceil)\) with a fixed sufficiently large \(C\). These events lie inside enlarged balls, including the Euclidean factor \(\sqrt r\). Their probabilities \(p_B=2^{-r\ell_B}\) have divergent sum. For \(a<0\) the enlarged balls already cover the cube at all sufficiently large depths; one may thus assume \(a\ge0\).

Under Lebesgue measure the binary bits are independent. For depths \(i<j\), disjoint bit intervals give independent events. If they overlap, their union covers at least \(j-i+\ell_j\) bits per coordinate, so their intersection probability is at most \(p_j2^{-r(j-i)}\). Thus the sum of all overlapping intersection probabilities through depth \(N\) is \(O_r(\sum_{B\in S,B\le N}p_B)\). The count of occurrences has variance bounded by a constant times its expectation. Choose a sequence of depths at which that expectation first exceeds \(2^k\); Chebyshev and Borel–Cantelli show the count tends to infinity almost surely along this sequence. The enlarged limsup has full Lebesgue measure on the cube, and mass transference gives full \(f_a\)-Hausdorff measure in each open ball. The latter is infinite since \(f_a(t)/t^r\to\infty\).

Consequently all depths give critical logarithmic exponent 1, including divergence at equality. Sampling only \(B=2^j\) instead gives critical exponent 0, also with divergence at equality. Both have dimension \(r/2\); the sampling pattern is visible at the logarithmic scale, not the dimension scale.
