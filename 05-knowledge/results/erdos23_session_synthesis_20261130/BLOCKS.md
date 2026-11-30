# How much mass must a single block contain?

**PROVED, using the published global bound.** Let a connected triangle-free graph have \(N\) vertices. If every block has at most \(30N/31\) vertices, the graph has a cut leaving at most \(N^2/25\) edges. More generally the result holds for product vertex weights, with the same fraction of total vertex mass. This yields a necessary concentration condition on a counterexample. [Published global bound](https://arxiv.org/abs/2103.14179)

Let \(S\) be the mass of a heaviest block. Write \(s_i\) for the new mass in each block away from this root, omitting the attachment vertex. Set \(t=(N-S)/S\), using \(N\) for total mass. The pinned-independent-set bound puts the new block on either prescribed side of its parent attachment at cost at most \(s_i^2/9\), including the edges to the attachment. Because \(s_i\le S\) and \(\sum s_i=tS\), the sum of their squares is at most \(S^2\min(t^2,t)\). The heaviest block has deletion cost at most \(S^2/23.5\). That estimate transfers to product weights by blow-up and continuity. [Pinned bound and gluing proof](PENTAGON.md)

After multiplying by \(25/S^2\), it suffices to check
\[
  \frac{50}{47}+\frac{25}{9}\min(t^2,t)\le(1+t)^2 .
\]
On \([1/30,1]\) the left side minus the right side is the convex quadratic \(3/47-2t+16t^2/9\), negative at both endpoints. At \(t\ge1\) it is \(3/47+7t/9-t^2\), negative and decreasing. This proves the claim under \(S\le30N/31\). The proof actually permits the smaller threshold \(t\ge (9/16)(1-\sqrt{125/141})\). Isolated vertices, graphs of total mass zero, and components can be handled separately.

**CONDITIONAL on Ferudun's Theorem 3.2.** Replacing the published global estimate by the reported \(\beta\le(1/25+\delta/2)S^2\), with \(\delta<0.00004856\), changes the constant term of both quadratics from \(3/47\) to \(25\delta/2<607/1{,}000{,}000\) (the upper bound is strict). The first quadratic is now negative at \(1/3290\) and 1, and the second remains negative for \(t\ge1\). Thus the result holds already when \(S\le3290N/3291\). In particular, every connected graph with a cut vertex and \(N=5n\le3290\) satisfies the desired bound, subject to the preprint's certificate. Such a graph has \(S\le N-1\) and hence \(t\ge1/(N-1)\). This uses only the stated numerical inequality, whose flag-algebra certificate was not independently replayed here. A general graph with a large two-connected block can still fall outside the argument. [Ferudun, global envelope and density tails](https://arxiv.org/html/2606.28041v1)
