# Six-step collision counting gives a quartic Moore gain-alphabet bound

December 10, 2026. The [fiber-specific Moore bound](harmonic_moore_gain_cover_maximum_fiber_alphabet_bound_20261210.md) uses collision-free paths, and the [five-path gain argument](harmonic_moore_five_path_gain_fibers_cubic_alphabet_bound_20261210.md) controls collisions in one adjacent fiber. One further layer gives a **quartic** obstruction. Rather than bound the largest gain class, bound the total six-path collisions by the short cycles that can actually appear in the gain cover.

Let \(G\) be a diameter-two Moore graph of degree \(d\ge3\), and suppose each oriented edge has an inverse-paired gain in \(\mathbb F_q^\times\), with no simple base cycle of gain 1. Put \(a=d-1\). Then
\[
 \boxed{\quad
 (q-1)(d^2+1)\ \ge\
 1+d(1+a+a^2)
 +\frac{(d a^5)^2}
 {\,d a^5+18d^2a^4+10(d-2)d^2a^2\,}.
 \quad}
\]
In particular \(q-1\ge (1/19+o(1))d^4\) as a bound in the formal large-degree range. At the hypothetical degree \(57\), this gives \(q-1\ge495391\), with **495401** the first eligible prime-power field size. This number is prime by trial division through \(\lfloor\sqrt{495401}\rfloor=703\); each of 495392 through 495400 has at least two distinct prime factors. The claim is necessary only and does not imply such a Moore graph or gain labeling exists.

A separate five-step average improves the finite bound for Hoffman–Singleton, where the quartic expression is not yet dominant. It gives
\[
 (q-1)(d^2+1)\ \ge\
       1+d(1+a+a^2+a^3)+d a^4-\frac52 d a^3 .
\]
At \(d=7\) the integer ceiling for \(q-1\) is 143, hence the first eligible field is **149**. For Petersen the exact gain check discussed in the [earlier field-alphabet work](harmonic_bicircular_moore_fiber_bound_and_theta_unit_gluing_20261210.md) remains stronger than these estimates.

## The short cycles in the lift have two rooted pieces

The regular gain cover \(\widetilde G\) has \((q-1)(d^2+1)\) vertices. Projection takes a lifted closed nonbacktracking walk to a balanced cyclically nonbacktracking base walk. If the latter is not simple, two occurrences of a repeated vertex split it into two nonempty linearly nonbacktracking closed pieces, each containing a cycle of length at least 5. Since simple base cycles do not balance, the cover has girth at least 10.

At a fixed base junction, the number of linearly nonbacktracking closed walks of length \(j\ge5\) is at most \(d a^{j-3}\). Choose the first \(j-2\) edges; there is at most one two-step continuation to the base junction by absence of triangles and four-cycles. If the first part already returns to the junction, a two-step continuation would backtrack and is excluded. On the other hand, the number of length-\(j\) closed walks from that junction with any **one prescribed gain** is at most \(d a^{j-5}\). Fix the first \(j-4\) edges. Two choices for the remaining four with the same gain would give two distinct length-four paths with identical endpoints upstairs, forbidden by the lift girth.

A lifted simple cycle of length \(\ell=10\) or 12 must project to a nonsimple base walk. Choose one repeat as junction of pieces of lengths \(j,\ell-j\), each at least 5. The first walk is counted without specifying its gain; the second must have the inverse gain. At a fixed lifted start there are therefore at most \((\ell-9)d^2a^{\ell-8}\) choices after summing the possible cut lengths. Each lifted unoriented cycle was counted at least four times in the global rooted count: either occurrence of the repeated base label can be the lifted start, and either orientation can be used. If \(N_{\rm lift}\) is the order of the cover and \(c_\ell\) is its number of simple unoriented \(\ell\)-cycles, then
\[
             c_{10}/N_{\rm lift}\le d^2a^2/4,\qquad
             c_{12}/N_{\rm lift}\le 3d^2a^4/4 .
\]

## Count six-path pairs by the cycle they witness

From a lifted root there are \(P=d a^5\) nonbacktracking paths of length six, each simple. If two distinct ones end at the same vertex, remove their common initial and terminal segments. The remaining paths have no interior vertex in common: otherwise the prefixes to such a vertex and the suffixes from it would each be distinct paths with the same endpoints, making cycles of lengths totaling at least 20 on a total path budget of at most 12. Thus the remaining paths form a simple cycle. They have equal lengths, so this is either a 12-cycle through the original root, or a 10-cycle with one extra edge attached as a common first or last step. For the latter there are at most \(20(d-2)\) ways over all roots: choose a vertex of the cycle, an off-cycle edge there, and whether the extra edge is first or last. A 12-cycle gives twelve opposite-endpoint pairs over all roots. Therefore the average collision-pair count over roots is at most
\[
 \frac{12c_{12}+20(d-2)c_{10}}{N_{\rm lift}}
      \ \le\ 9d^2 a^4+5(d-2)d^2a^2=:C.
\]
Some root has collision count at most \(C\). If its endpoint multiplicities are \(m_x\), then \(\sum_x m_x=P\) and \(\sum_xm_x^2\le P+2C\), so Cauchy–Schwarz gives at least \(P^2/(P+2C)\) distinct endpoints. These are disjoint from the radius-three ball at that root, because paths of lengths six and at most three with a shared endpoint would make a cycle of length at most nine. The ball has \(1+d(1+a+a^2)\) vertices. This proves the quartic bound.

For the finite five-step refinement, every collision of two length-five paths is a 10-cycle. At its projected junction, after the first pentagon is chosen, at most \(d-1\) inverse-gain pentagons are available for a nonbacktracking splice: the reverse of the first pentagon occupies the forbidden first edge, and for each first edge there is at most one inverse-gain pentagon. Hence \(c_{10}/N_{\rm lift}\le d a^3/4\). Some root has at most \(5d a^3/2\) collision pairs; subtracting that number from \(d a^4\) gives a lower bound on its distinct five-path endpoints, disjoint from its radius-four ball. This yields the second inequality.

This argument uses only the bounded number of closed pieces compatible with the gain, not a hypothesis that the gain cover is itself distance-regular. The price of the next visible relation is thus controlled by a collision energy rather than by a collision-free Moore tree; that change of viewpoint is what increases the degree of the alphabet bound.
