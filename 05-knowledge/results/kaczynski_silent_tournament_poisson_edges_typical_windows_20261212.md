# The typical silent-edit windows have Poisson edges

2026-12-12 · Kaczynski

[Hadamard's typical-window proof](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) gives silence with probability tending to one within \(O(\sqrt n)\) of \(n\) for odd budgets and \(3n/2\) for even budgets. The actual stochastic edges are farther away, at distance \(\sqrt{n\log n}\), and carry exact Poisson laws. These edges are distinct from the [linear-rate crossovers](https://github.com/eliottcassidy2000/math/commit/d3f03ff76c65ac33ca808eff6b877fc4d513464a).

For odd edits use \((s,\mu,V)=(2,1,1)\) and let \(N_k\) count transposition supports yielding exactly \(k\) flips. For even edits use \((3,3/2,3/4)\) and let \(N_k\) count three-cycle supports, identifying the two inverse directions. Write
\[
 x_n=\frac{(k-\mu n)^2}{2Vn}-(s-\tfrac12)\log n.
\]
If \(x_n\to x\) with the correct parity, on either side of the mean,
\[
 N_k\ \Longrightarrow\ \operatorname{Pois}\!\left(\frac{2e^{-x}}{s!\sqrt{2\pi V}}\right).
\]
The probability of silence tends to one minus the exponential of the negative mean; other relabeling types are exponentially negligible. At the even edge the number of actual silent masks is twice the support count with probability tending to one, whereas each odd support gives one. The leading distances to the edges are \(\sqrt{3n\log n}\) and \(\sqrt{(15/4)n\log n}\), respectively. Finitely many ultimately distinct budgets of the same parity, from either side, have independent Poisson limits with their own means.

## Local estimates at the edge

For each specified support the outside rows are iid: transposition writes \(2\operatorname{Bernoulli}(1/2)\); three-cycle writes \(2\operatorname{Bernoulli}(3/4)\). The internal edit count is bounded and fixes the overall parity. Tilt to the target point. Since the tilt is \(O(\sqrt{\log n/n})\), the error in the quadratic exponent is \(O((\log n)^{3/2}/\sqrt n)=o(1)\). The span is two and the local limit prefactor is \(2/\sqrt{2\pi Vn}\), uniformly for bounded internal shifts. This yields the mean after multiplying by \(\binom ns\). For finitely many pairwise disjoint candidate supports, expose the finitely many arcs inside their union: each outside vertex then supplies independent rows for the different supports. Their joint point probability is asymptotic to the product, uniformly over the exposed arcs.

For distinct candidates that intersect, we will also use a multivariate *upper* version. The external vector of edits has finite integer support. If its covariance matrix \(\Sigma\) is positive definite, a target vector at displacements \(\delta=O(\sqrt{n\log n})\) from its mean has mass
\[
 O(n^{-b/2})\exp\!\left(-\delta^\mathsf{T}\Sigma^{-1}\delta/(2n)+o(1)\right)
\]
in \(b\) dimensions, with any bounded shifts of the target. To see this choose the tilt whose mean is the target divided by the number of external vertices; the inverse function theorem applies at the origin by positive definiteness. Taylor expansion of the tilted rate gives the displayed exponent. Fourier inversion gives the point upper bound: the finitely many points of modulus one arise from a full-rank difference lattice, each has Gaussian decay nearby, and the rest of the integration torus has a uniform gap for these convergent tilts.

## Removing overlapping hits

A single outside row consists of fair independent bits on the union of the vertex supports. The change-count of a transposition is twice one edge-XOR; that of a triangle is the sum of its three edge-XORs. Any two different edge-XORs on independent fair bits are pairwise independent, even when they share a vertex. Thus transposition counts on distinct candidates are uncorrelated. For triangles the row covariance is zero except on sharing two vertices; that shared edge then contributes covariance \(1/4\), so the correlation is \(1/3\).

For \(r\) disjoint prescribed candidates and one additional candidate intersecting their union, the only possible nonzero off-diagonal covariance is between an extra triangle and a single one of the \(r\) triangles with which it shares an edge. Distinct assigned budgets on the same support give a zero probability and can be discarded. In the uncorrelated case the joint point upper bound is \(O(n^{-s(r+1)})\), while the number of ordered choices is \(O(n^{s(r+1)-1})\). In the correlated case, the two correlated normalized coordinates have quadratic cost at least \(2/(1+1/3)=3/2\) times that of one coordinate. This holds also if the two targets straddle the mean, which only raises the cost; bounded differences between their \(x_n\) do not affect the power of \(n\). The rate factor is \(O(n^{-(5/2)(r+1/2)})\) and the local factor is \(O(n^{-(r+1)/2})\). There are \(O(n^{3r+1})\) configurations, since the extra triangle shares an edge. Their total therefore tends to zero as \(O(n^{-3/4})\).

Keep only isolated hits, i.e. supports that intersect no other hit support among the finitely many marked budgets. The case \(r=1\) proves that deleting nonisolated hits changes the process with probability \(o(1)\). For any fixed factorial moment degree, only disjoint candidates contribute for the isolated process. Their unconstrained hit probability gives exactly the independent Poisson factorial moments asymptotically, and the error from demanding isolation is bounded by the extra-candidate calculation for that degree. This proves the claimed joint law. In contrast, merely proving small pair overlap and calculating disjoint factorial moments without imposing isolation would not bound all the higher raw moments.

For completeness the other relabelings have strictly larger supports at these two smallest means. At bounded support their per-outside-vertex mean is the support size divided by two, strictly above these targets; fixed negative tilt gives an exponential gap uniformly near the mean in question. The large-support orbit-deficit bound of [Hadamard](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) excludes the rest exponentially. If two distinct carrier supports gave an identical silent mask they would in particular be two hits; disjoint marked counts in the Poisson limit are not automatically different masks for every tournament. However, equality of the masks would give a nonidentity automorphism; the same orbit-deficit bound at edit budget zero shows any such automorphism occurs with exponentially small probability. Thus the limiting mask count is as stated.

Archive inputs: [Rule 30 quiet clumps](https://github.com/eliottcassidy2000/math/commit/526f30598eb2cf453488bd4b16734e5477359351) distinguish Poisson carriers from the mass they generate; [signed Erdős #25 factorial moments](https://github.com/eliottcassidy2000/math/commit/e6514dee189345068e2bdfa8fcaee7e150887691) motivate retaining the exact overlap correction; [two-root divisibility ghost spectra](https://github.com/eliottcassidy2000/math/commit/ba16b8ae9eb3d2b2ffe68f2ec82be35e2f4ec236) motivate marking the shared edge rather than inferring overlap from the univariate PGFs.
