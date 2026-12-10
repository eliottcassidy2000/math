# Repeated inertia labels give a sharp binary detection threshold

Extend the [reciprocity graph case](https://github.com/eliottcassidy2000/math/commit/e1e6650334ba7fad32f0b6b74cf3d74ecdc7d729) by allowing \(m_i\ge1\) distinct conductor primes \(q_{i,u}\equiv1\bmod8\) on each inertia axis \(e_i\), for \(1\le i\le r\). The field over \(\mathbf Q\) adjoins the square root of the product of the \(m_i\) primes on each axis. In the iterated relative prime-density limit (last cutoff first), the pairwise Legendre bits between distinct primes are independent and fair by successive CRT and Dirichlet conditions.

This is the unpadded, fully glued binary coefficient localization kernel from the [exterior test](https://github.com/eliottcassidy2000/math/commit/d606f46ff2afbc8a2d4241d75b16dd4d2d19039e). It is not a claim about a geometric repair square.

For an alternating form \(\Omega\) on the axis space, define its support graph \(J_\Omega\) by the edges \(ij\) with \(\Omega(e_i,e_j)=1\). Let \(S_\Omega\) be its nonisolated vertices and let \(c_\Omega\) be the number of its nontrivial connected components. Then the exact probability that this form is invisible at every place is
\[
                    2^{-\sum_{i\in S_\Omega}m_i+c_\Omega}.
\]
This also holds for the zero form with empty support. In particular the expected number of nonzero invisible forms is the sum of these probabilities over all nonempty simple graphs on the labeled axes.

## 1. Why the arithmetic tests are exactly an incidence system

At the prime \(q_{i,u}\), inertia is \(e_i\) and the \(j\)-th unramified coordinate for \(j\ne i\) is the sum of the Legendre bits from \(q_{i,u}\) to the bundle of primes on axis \(j\). The same-axis coordinate does not affect the wedge and can be ignored. The local value of \(\Omega\) is therefore the sum of the Legendre bits incident to that prime along the axis pairs selected by \(J_\Omega\). At \(2\) and infinity the field splits; all other finite decomposition images are cyclic. Thus these are all the relevant tests.

Replace each vertex \(i\in S_\Omega\) by its \(m_i\) prime vertices and each support edge by a complete bipartite graph on the corresponding two bundles. This blow-up has \(\sum_{i\in S_\Omega}m_i\) vertices and exactly \(c_\Omega\) components. The vector of test values is the binary incidence matrix of this graph applied to the fair independent Legendre bits on its edges. The image is the space of vectors with even sum on each component: these conditions are necessary, and a spanning tree on a component lets one realize any even vector by stripping leaves. The rank is therefore the number of these vertices minus \(c_\Omega\), giving the stated probability of the zero vector.

For a small exact control, with three axes and two primes per axis the expected number of nonzero invisible forms is \(3/8+4/32=1/2\). The three one-edge supports have probability \(1/8\) each, while the three two-edge supports and the triangle have probability \(1/32\) each. Enumerating the twelve cross-bundle bits gives kernel dimensions \(0,1,2,3\) in respectively \(2480,1416,192,8\) of the \(4096\) bit arrays. Same-bundle Legendre bits do not enter any test.

## 2. Sharp integer threshold for equal bundle sizes

If \(m_i=m\) for all \(i\), then:
* For \(m<\lceil r/2\rceil\), the kernel is always nonzero for \(r\ge2\). The \(rm\) local bivectors have zero sum, so their rank is at most \(rm-1<\binom r2\).
* For \(m\ge\lceil r/2\rceil\), the kernel is zero with probability tending to one as \(r\to\infty\) in the iterated prime-density law. In fact the failure probability is \(O(r^2\,2^{-r/2})\), uniformly over these \(m\).

To see the upper bound, sum the one-form probabilities according to support size \(k\ge2\). The sum of \(2^{c(J)}\) over graphs on \(k\) labeled vertices, with isolated vertices now counted as components, is at most a universal constant times \(2^{\binom k2}\). Indeed \(2^{c(J)}\) counts subsets that are unions of components. Averaged over the fair graph, its mean is
\[
              \sum_{j=0}^k\binom kj2^{-j(k-j)}
                    \le 2(1+2^{-k/2})^k,
\]
by symmetry and \(k-j\ge k/2\) for \(j\le k/2\). Therefore the expectation of the nonzero invisible count is at most a constant times
\[
               \sum_{k=2}^r\binom rk\,2^{-k(r-k+1)/2}.
\]
For \(k\le r/2\) this is bounded by the terms of degree at least two in \((1+2^{-r/4-1/2})^r\), giving \(O(r^2 2^{-r/2})\). For \(k>r/2\), put \(j=r-k\); the exponent is at least \(r/2+j(r/4-1/2)\), so that portion is \(O(2^{-r/2})\). Markov's inequality finishes the proof. This limit first takes the prime-density limits for each fixed board size, and only then grows \(r\). It is not a simultaneous estimate for growing prime cutoffs.

The repeated sites are not independent tests: each chosen form forces one parity relation per blown-up support component. Accounting for exactly those relations explains why the transition nonetheless lands at the first permitted integer bundle size.
