# Exact depth and rare-event law of saturated affine voltage flags

December 10, 2026. The [saturated-subspace chain](https://app.slack.com/archives/C0CR5PHT4LR/p1796928302363599) and [largest-saturated-subspace recurrence](https://github.com/eliottcassidy2000/math/commit/44e1a351) count flag-free trees. Here we count the **depth** of the whole flag, including the rare tails of depth two and higher. The comparison is between line-tree certificates for the voltage lift, not a solution of the Lovász conjecture.

In the all-directions binary model, the affine lines on \(\mathbb F_2^d\) are just the edges of the complete graph on \(N=2^d\) vertices. Choose a uniform labeled tree (equivalently, a uniform Prüfer word). A linear subspace is saturated if the tree internally connects every one of its affine cosets. Let \(K_d\) be the number of saturated nonzero proper subspaces.

For every fixed integer \(m\ge1\), as \(d\to\infty\),
\[
 \Pr(K_d\ge m)
 \sim {d\brack m}_2 \left(\prod_{i=1}^{m}(2^i-1)\right)
       2^{\,2^{m+1}-mN-2}.
\]
For example,
\[
 \Pr(K_d\ge1)\sim (N-1)2^{2-N},\qquad
 \Pr(K_d\ge2)\sim 3{d\brack2}_2 2^{6-2N},
\]
and hence \(\Pr(K_d\ge2\mid K_d\ge1)\sim (N-2)2^{3-N}\). The *complete-flag* probability for any \(d\ge1\) is exactly
\[
 \Pr(K_d=d-1)=
 \left(\prod_{i=1}^{d}(2^i-1)\right)2^{(2-d)2^d-2}.
\]

## Exact chain law

For a fixed codimension-\(j\) subspace \(W\), the saturation probability is \(2^{-j(N-2^j)}\), by the Cayley count and fiber contraction as in [the preceding recurrence](https://github.com/eliottcassidy2000/math/commit/44e1a351). Conditional on saturation, all affine \(W\)-fiber trees and the quotient tree are mutually independent and uniform: for every quotient edge each endpoint has the same number of lifts, yielding a constant number of preimages per tuple of trees. The choice of lifted endpoints cannot affect saturation of subspaces inside \(W\), or saturation above \(W\) once its fibers are connected.

For any prescribed flag \(0<W_1<\cdots<W_s<V\) with \(V=\mathbb F_2^d\), put \(k=\dim W_s\). Under the conditional law above all other markings must hold within each \(W_s\)-coset. Thus the exact probability \(A_d(\mathcal F)\) of realizing the entire prescribed flag satisfies
\[
 A_d(\mathcal F)
 =2^{-(d-k)(N-2^{d-k})}\,
     A_{k}(\mathcal F\setminus\{W_s\})^{\,2^{d-k}},
 \quad A_k(\varnothing)=1 .
\]
The same recursion works for general \(p\) with all directions and equal line weights, replacing the initial saturation probability by the affine line-tree contraction ratio. For the binary formula, because saturated subspaces form a chain, the sum of \(A_d(\mathcal F)\) over length-\(s\) flags is exactly \(\mathbb E\binom{K_d}{s}\); these sums are the coefficients of \(\mathbb E(1+z)^{K_d}\). This determines the entire finite distribution, not just the probability of one marked subspace.

Let \(q_s\) be the probability of a *specified* complete flag in dimension \(s\). The last hyperplane has codimension one; both fiber trees, independently, must realize the same prescribed lower flag. Hence \(q_s=2^{2-2^s}q_{s-1}^2\), \(q_1=1\). Solving gives \(q_s=2^{(2-s)2^s-2}\). The number of complete flags in dimension \(s\) is \(\prod_{i=1}^s(2^i-1)\), by choosing the last hyperplane and then a flag inside it. Distinct complete flags cannot occur in the same tree, proving the exact complete-flag formula.

## Depth asymptotics

If \(K_d\ge m\), some proper saturated subspace has codimension at least \(m\). For a fixed saturated codimension-\(m\) subspace, the presence of all \(m-1\) possible larger proper ranks is exactly the complete-flag event in its independent \(m\)-dimensional quotient. This suffices for \(K_d\ge m\), and the events for different rank-\((d-m)\) subspaces are disjoint. Conversely if \(K_d\ge m\) and no codimension above \(m\) is saturated, those \(m\) ranks must all occur. So the error after counting this leading event is at most the probability that some subspace of codimension \(m+1\) or more is saturated.

For fixed \(m\), the codimension-\((m+1)\) union bound is \(O_m(N^{m+1}2^{-(m+1)N})\). For \(m+2\le j\le d/2\), use \(N-2^j\ge N-\sqrt N\) and the upper bound \(2^{d^2}\) for the number of subspaces at any one rank; the resulting union is \(2^{-(m+2)N+o(N)}\). For \(j>d/2\), use \(N-2^j\ge N/2\), giving \(2^{-\Omega(dN)}\). This is negligible compared with the leading event, which is of order \(N^m 2^{-mN}\) and equals \({d\brack m}_2 2^{-m(N-2^m)}q_m\prod_{i=1}^m(2^i-1)\). Combining the exponents gives the stated formula.

A Prüfer replay checks all 16 rank-two and 262,144 rank-three trees. The histograms by depth \(K_d\) are \((4,12)\) and \((231680,25088,5376)\). The rank-three count with a specified complete flag is 256; there are 21 such flags and no overlap.

## Archive connections

- [Exterior transfer flags](https://github.com/eliottcassidy2000/math/commit/6f182d0c9d776e4f7df444331f9269f1703e2cb2) distinguish an exact reduced transfer from an unverified local picture. Here fixing the top subspace leaves a product of fiber distributions; the same marked lower flag has to survive in every fiber.
- [The planar Jacobian flux/word-current comparison](https://github.com/eliottcassidy2000/math/commit/659d01c4b89420f6df6ba00fe9ab3eabc7e68396) emphasizes keeping the literal marked positions after passing to a quotient. The voltage endpoints may be summed out for the flag law only after computing the constant multiplicity for a fixed projected edge. No implication for the Jacobian conjecture is used.
- [Hamiltonian counts via the Cayley–Delannoy transform](https://github.com/eliottcassidy2000/math/commit/f87e90820a423c737921d0c9b6790ee3e741759e) separate coefficient readouts from the choice of random combinatorial object. Here binomial moments come from counting marked flags on a *single* Cayley tree, not multiplying individual rank marginals.
