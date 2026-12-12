# Exponential-size cyclic reflection charts via simultaneous short-cycle removal

2026-12-12. The [connected cyclic prime lift](https://github.com/eliottcassidy2000/math/commit/8e74bfd994802b2516abb1ca99156a4123bf7a0d) can increase girth by almost a factor of two in one prime step, with a prime controlled by the *local cycle count*, not the total graph size. For fixed odd \(d\ge3\), the resulting physical footprint for target girth \(G\) is
\[
 d(d+1)\,(d-1)^{\,3G/2+O_d(\log G)} .
\]
This has the same exponential dependence on \(G\) as the Moore lower bound, not the sharp exponent.

## Eliminating all cycles in a doubling band

If the current girth is at least \(g\), every cyclically nonbacktracking closed walk of length less than \(2g\) is simple. Otherwise a repeated vertex splits it into two nonempty closed subwalks. Each is linearly reduced by the original no-backtracking condition and cyclically reduces to a nontrivial closed walk; a reduced nonempty word cannot cyclically reduce to the empty word. Each therefore has length at least \(g\).

Pick \(g\le L<2g\) and write one affine voltage polynomial \(V_C\) for each simple cycle of length at most \(L\). These are the voltages of the CRT bank-dependent lift, so every \(V_C\) is nonzero over any prime \(p>d\), and depends on a bank variable only if its hub is on \(C\). The product \(\prod_C V_C\) is a nonzero polynomial over \(\mathbb F_p\). If its individual degree in each variable is less than \(p\), it cannot vanish on all of \(\mathbb F_p^{2M}\): for a nonzero polynomial of degree below \(p\) in the last variable, first choose the other values to make one nonzero coefficient survive, by induction, then use the univariate root bound. Thus it suffices to take \(p\) larger than the maximum number of targeted cycles through any one hub, even if there are far more cycles globally. One chosen nonzero old cycle voltage makes the prime lift connected. If there are no targeted cycles, skip the lift.

## The local exponent

Set \(t=\lfloor(g-1)/2\rfloor\). Between two specified hubs there is at most one simple path of length \(t\), as two distinct such paths would produce a cycle of length at most \(2t<g\). To specify an oriented cycle of length \(\ell\le L\) through an indicated hub, give its first \(\ell-t\) edges; its remaining \(t\)-edge return is unique. A \(d\)-regular graph has at most \(d(d-1)^{\ell-t-1}\) choices for that prefix. Summation gives at most \(C_d(d-1)^{L-t}\) targeted cycles through any hub. Bertrand's postulate therefore supplies a prime of order at most \(C'_d(d-1)^{L-t}\), excluding previously used primes by reserving disjoint prime windows as follows.

Plan the successive girth targets backwards from \(G\), replacing a target by its ceiling half until reaching a target at most four (the base graph already has that girth). An upward step from \(g\) to \(g'\) has \(g'\in\{2g-1,2g\}\), and uses \(L=g'-1\). The exponents \(L-\lfloor(g-1)/2\rfloor\) increase by at least two at successive nontrivial steps; hence prime windows of the form
\[
 [C(d-1)^{L-t},\,2C(d-1)^{L-t}]
\]
are disjoint, for fixed sufficiently large \(C=C(d)\). The first window also avoids every prime dividing the initial bank size \(d+1\). The exponent at each step is \(3g'/4+O(1)\), since \(g=\lceil g'/2\rceil\). The sum of the increasing targets is at most \(2G+O(\log G)\), yielding the announced \(3G/2+O_d(\log G)\).

All geometric assertions of the cyclic lift remain exact: the final label group is one integer cyclic modulus, both banks partition it, every hub is an odd self-reflecting \(d\)-edge, and every color is used on both antipodal centers. This controls the size cost of raising girth without allowing additional labels or disconnected components.

## Direct deterministic assignment

Interpolation can be replaced here by a greedy routine. Assign the bank variables in any order. At the step when a targeted cycle has its last still-unassigned bank variable set, it forbids exactly one value: every bank-variable coefficient on the simple cycle is the difference of two distinct rails and is nonzero for \(p>d\). There are at most the local cycle count of such restrictions at a hub, so a valid field value always remains. Earlier completed cycles stay nonzero. This constructs an explicit lift in time polynomial in the listed short cycles, their lengths, and the field description (store only the finite set of forbidden residues, and choose from one more candidate than its cardinality). No randomized search or general polynomial identity testing is needed.
