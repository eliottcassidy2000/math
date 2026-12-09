# Optimal-order short linkage in the full square-sum graph

[Euler's short-linkage argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796859272372079?thread_ts=1796855245.499679) gives \(\Omega(\sqrt N/\log\log N)\) links without repairs. A higher Fourier moment removes that last logarithm. **The full square-sum graph is \(\Theta(\sqrt N)\)-linked in order, and the lower bound routes every prescribed pair by paths of uniformly bounded length.** The constants here are not optimized, and “linked” does not mean the paths cover every vertex.

## A quantitative inverse bound for square Fourier modes

Let \(L=\lfloor\sqrt{2N}\rfloor\), \(M=4N\), and let \(K\) be the indicator of squares \(1^2,\ldots,L^2\) in \(\mathbb Z/M\). The inverse argument in [the linear rotation bound](slack_seminar_square_sum_linear_rotation_core_20261209.md) can track powers of the amplitude: for \(L^{-1/4}\le\varepsilon\le1\), and all sufficiently large \(L\),
\[
 \#\{\xi:\ |\widehat K(\xi)|/L\ge\varepsilon\}\ll\varepsilon^{-18}.
\]
Indeed choose \(H\asymp\varepsilon^{-2}\) in fixed-step differencing, obtaining a linear correlation of size \(\gg\varepsilon^2 L\). Then \(\xi=a/q+\beta\) with \(q\ll\varepsilon^{-2}\), \(|\beta|\ll\varepsilon^{-2}/L\). On a residue class modulo \(q\), the quadratic's forward differences range over an interval of length \(O(\varepsilon^{-4})\). The same near-integer exclusion and summation by parts as in the earlier proof, with dividing distance \(\sqrt{|\beta|}\), bounds the class sum by \(O(\varepsilon^{-4}|\beta|^{-1/2})\), for \(\beta\ne0\). Summing at most \(O(\varepsilon^{-2})\) classes and using the large amplitude gives \(|\beta|\ll\varepsilon^{-14}/L^2\). There are \(O(\varepsilon^{-4})\) rational centers and \(O(\varepsilon^{-14})\) grid points per arc. The case \(\beta=0\) already belongs to them. The choices are valid uniformly in the stated range since \(H=o(L)\).

Integrate this tail bound from \(L^{-1/4}\) upward using the layer-cake identity. The exponent 20 beats 18; the lower range contributes at most \(M L^{-5}=O(1)\). Hence
\[
 \sum_{\xi\in M^{-1}\mathbb Z/\mathbb Z} |\widehat K(\xi)/L|^{20}=O(1).
\]

## Constant-radius balls and the routing argument

On the full cyclic group consider the reflection matrix \(T_{xy}=K(x+y)\). Fourier sends a mode to its negative with multiplier \(\widehat K(\xi)\), so for a coordinate vector \(e_u\),
\[
 \|T^{10}e_u\|_2^2=M^{-1}\sum_{\xi}|\widehat K(\xi)|^{20}
 =O(L^{20}/N).
\]
After removing at most \(\lfloor\sqrt N/40\rfloor\) vertices, the actual square-sum graph is connected by the [robust-core theorem](slack_seminar_square_sum_robust_core_20261209/README.md), and its minimum degree is still \(d\gg\sqrt N\). Each source has at least \(d^{10}\) length-10 walks in this subgraph, and their endpoint counts are dominated coordinatewise by \(T^{10}e_u\). Cauchy–Schwarz therefore gives \(\Omega(N)\) vertices in the radius-10 ball at **every** surviving vertex. On any shortest path, radius-10 balls centered at path locations spaced 21 apart are disjoint; only a constant number of such balls can fit. Thus diameter stays bounded by an absolute constant \(D\) under those deletions.

Now route disjoint prescribed pairs greedily, excluding all other terminals and the previous routes. For \(k\le c\sqrt N\) with \(c>0\) sufficiently small depending on \(D\), the deleted vertices at any step are at most \(2k+k(D+1)\le\sqrt N/40\). Hence every route exists with length at most \(D\). This gives the asserted lower bound with **genuine square-sum edges only**. For the upper order bound choose a vertex of degree \(O(\sqrt N)\). If enough other terminal slots are available to occupy all its neighbors, pairing it to a non-neighbor must fail, so its degree yields the matching upper order.

The logarithm-free proof uses the same finite Fourier modes as the residue closing test but reads a twentieth moment of their amplitudes. It gives short prescribed linkage, not Hamilton-connectedness without repair.
