# Why three vertices per two edges is a sharp tournament spectral boundary

Follow-up to the [Fourier spectrum of the physical-arc tournament metagraph](../a000568_fourier_metagraph_spectrum_20261202/README.md). “Even graph” here is the [Andersson orientation-sign condition used by Royle et al.](https://link.springer.com/article/10.1007/s10801-022-01197-0), not even degrees. The fraction 3/2 is a packing ratio with an exact nonnegative deficit. The deficit itself gives a new finite sequence of stable boundary multiplicities.

## The local mechanism and its stability theorem

Let an isolate-free even graph have k edges and n vertices. A single-edge component is forbidden: swapping its two vertices has negative orientation sign. The two-edge path P3 is possible: orient both edges away from the center to see that its automorphisms have positive sign. If a connected component has e edges, v vertices and cycle rank \(\beta=e-v+1\), its exact contribution to the defect is
\[
 3e-2v=(e-2)+2\beta .
\]
Thus the defect \(d=3k-2n\) is a sum of nonnegative component costs. Only P3 has cost zero. One additional edge in a tree costs one; one cycle costs two in this representation. The unique cost-one component is the three-edge star \(K_{1,3}\). This proves the sharp bound \(n\le\lfloor3k/2\rfloor\) for \(k\ge2\), and explains the floor: \(d\equiv k\pmod2\). At maximum support the shape is unique. For even k it is all P3s; for odd k it is one three-edge star and the rest P3s.

More generally delete all P3 components. The residual graph has at most \(3d\) edges, because each remaining component costs some \(d_i\ge1\) and \(e_i\le d_i+2\le3d_i\). Equality has a unique shape, d disjoint three-edge stars. So near-maximum support is not merely a size comparison: at most \(3d\) of the contacts can lie off the repeated P3 components.

## A second stabilization law, along the boundary

For fixed d let \(R_d(z)\) count isolate-free even graphs with defect d and no P3 component, by edges. It is a polynomial with degree exactly \(3d\) and leading coefficient one. Attaching any number of P3s leaves the defect unchanged and adds two edges per block. Consequently, for \(n=(3k-d)/2\) a nonnegative integer,
\[
 e_{n,k}-e_{n-1,k}=[z^k]\frac{R_d(z)}{1-z^2},
\]
with the negative-order term defined as zero. Indeed subtracting the preceding vertex count isolates the classes whose support uses all n vertices. On the allowed parity this multiplicity stabilizes at \(R_d(1)\) once \(k\ge3d\); for d≥1 the preceding same-parity value is smaller by exactly one. This is independent of the earlier statement that at fixed k the whole multiplicity stabilizes by \(n=\lfloor3k/2\rfloor\).

A component Euler transform generates the finite polynomials:
\[
 \sum_{d\ge0}R_d(z)y^d=\prod_C(1-y^{e(C)-2+2\beta(C)}z^{e(C)})^{-1},
\]
where C runs over connected even graph classes other than the isolated vertex and P3. To compute row d, only connected components with \(e\le d+2\), hence \(v\le d+3\), are needed. This is what lets a small graph census predict spectral multiplicity arbitrarily far out. In the replay the connected counts are extracted from the signed partition polynomial, with no enumeration of tournaments or graph representatives. The first rows are
\[
 R_0=1,\quad R_1=z^3,\quad R_2=3z^4+z^6,\quad
 R_3=4z^5+3z^7+z^9 .
\]
Stable increments for defects 0 through 8 are **1, 1, 4, 8, 26, 58, 168, 412, 1143**. Converse acts by \((-1)^k=(-1)^d\) on these levels, so the two sides of the converse split use separate defect parities.

The mechanism does not privilege the digits 3 and 2 in isolation. In any component-closed packing model with nontrivial components having at least s edges, the analogous cost is \((s+1)e-sv=e-s+s\beta\). An admitted s-edge tree is a repeatable zero-cost block. With only one such tree type the same fixed-defect argument gives a finite residual bank of at most \((s+1)d\) edges, and a free geometric factor \(1/(1-z^s)\). If several such tree types are allowed, the geometric factor gets the corresponding power (and constant stabilization can become polynomial growth). The actual mathematical content of 3/2 is that the first admissible tree costs two edges and the connectedness bound gives it three vertices.

## Which other 3/2 relations transfer?

* **Tournament paths.** Take the support-maximizing union of P3s, close each as a directed 3-cycle, and order the blocks by an ordinal join. For odd k replace the one star by the strongly connected four-vertex tournament with five Hamiltonian paths. The construction realizes \(3^{k/2}\) for even k and \(5\cdot3^{(k-3)/2}\) for odd k; paths concatenate, so the counts multiply. This is a literal conversion from the extremal shapes into a family of tournaments. It does not identify those Fourier supports with the constructed tournament classes, or fill the Chan–Pak gaps. Here the shared idea is a minimal repeatable block, not that a graph edge literally counts a tournament path.
* **Moore graphs.** P3 is also the minimal two-step route, but there the accounting is by *endpoint pairs*, not components. In a triangle- and square-free graph the distinct two-step routes use nonadjacent unordered pairs without repetition, so \(\sum_v\binom{\deg v}{2}\le\binom n2-|E|\). Equality leaves no uncovered pair and gives diameter at most two. For a regular graph this gives \(n=d^2+1\). Both problems profit from an exact deficit and a classification of equality; Moore's wedges overlap and cannot be replaced by disjoint P3 components.
* **Collatz and Mahler.** The odd shortcut has the affine slope 3/2 and two consecutive odd steps have slope 9/4. [Mahler's question](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6416420BFE33A5DDC3DAB6EA358C2B0B/S1446788700005371a.pdf/an-unsolved-problem-on-the-powers-of-32.pdf) iterates the slope and imposes a fractional-part guard. These are multiplicative dynamics, unlike the additive inequality for components. The transferable idea is to first identify the tight moves and measure departures from them. What makes the theorem here possible is the extra nonnegative, additive defect; it does not supply a Collatz or Mahler monotone quantity.

Replay: node replay.js checks the first nine rows by partition/Euler arithmetic, all top coefficients, and support-front values against direct signed spectrum through n=13.
