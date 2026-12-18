# A five-site all-prime chart-bank bracket: 53/288 to 3/16

Extend [Neményi's unrestricted four-site bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6694e59ba6d5292b127aa59d690ad3048b5f1d0a/notes/unrestricted-all-prime-four-site-chart-bank-23-over-96.md). Let B₅(n) be the minimum number of physical five-site charts on 0,…,n−1 that imply all five-site integral interpolation tests at every prime. Then

    (53/288 − o(1)) n²/log n  ≤  B₅(n)  ≤  (3/16 + o(1)) n²/log n.

Unlike width four, two separate three-site duties can share one physical chart. The bracket is for unrestricted banks, not a fixed Newton pivot; the exact leading constant remains open here.

## Reduction to large-prime duties

Take primes p>max(2,sqrt(n−1)). Distinct addresses in one residue class differ with valuation exactly one. A class of size m≥5 forces m−4 wholly internal charts; a class of size 2, 3 or 4 forces one chart containing the entire class. Distinct classes (from different large primes or the same prime) intersect in at most one site: a nonzero distance below n cannot be divisible by two distinct large primes.

For the first lower bound, give a single residue class reports p³u_i. Every intersection with at most four sites passes. A five-site intersection passes only if the reduced u_i agree with a cubic in the normalized coordinates, which are distinct modulo p. The total codimension is m−4, and each internal chart tests just one condition. For sufficiency use four anchors and one chart with each extra site. The anchored polynomial and each five-site polynomial differ by a multiple of the monic product of the four anchor factors, so each residual report is divisible by p⁴ after subtracting the anchored lift. Any five residuals then interpolate integrally since normalized Vandermonde is a unit. For each smaller class the analogous witness p^(m−2)u_i proves that observing only proper subsets cannot force the full class; once it is contained, all its restrictions are forced. Separate residue classes combine by the polynomial CRT. The local witnesses can be turned into global integer reports by the same other-prime clearing argument as in the four-site source.

Write D for the number of dedicated internal charts required, C for size-four duties, T for size-three duties, and E for size-two edges. The normalized leading constants for these are

    (D,C,T,E) = (1/8, 1/60, 1/24, 1/6).

Indeed D is Σ_p (n−4p)_+, giving integral ∫_(0)^(1/4)(1−4u)du. For sizes m=2,3,4 the class count divided by n is the triangle supported on (1/(m+1),1/(m−1)) with height 1/m at 1/m, yielding area 1/[m(m²−1)]. Apply the prime number theorem as in the four-site source. Removing the primes below the square-root cutoff affects only the lower-order terms.

## Lower bound by midpoint and parity

A size-two edge (x,x+q) crosses the midpoint and has opposite parities: x<q, x+2q≥n, q odd. Thus the pair-duty graph is bipartite and each vertex can only meet the opposite half with the opposite parity. A five-site chart exclusively reserved inside a large-prime class serves no other duty. In a chart containing a size-four class, the class has two consecutive progression sites on each half, with opposite parities. The one padding site can meet at most one of them by a size-two duty; the chart cannot contain another three- or four-site duty because their union would require at least six addresses.

A size-three class also straddles the midpoint and has opposite parities at the two sites sharing a half. With two extra addresses the chart can therefore contain at most three pair duties, at most one from each extra address to the class and one between those extra addresses. If two size-three classes share a five-site chart they meet at exactly one point. The shared point has no pair-duty edge inside the chart, and edges between exclusive parts give at most **one** pair duty. If an exclusive pair is contained in one half, that half is opposite the half containing the shared vertex (otherwise its triple would not straddle). If both exclusive pairs are contained in one half, they therefore lie on the same side; if just one is, opposite parity allows at most one edge to the other pair's singleton on the opposite side.

It remains to consider two straddling exclusive pairs (l_i,h_i), low/high, with shared vertex c. Two duties must be the crossed pairs. Any pair duty (l,h) requires h>2l (no earlier member) and 2h−l≥n (no later member). If c is low it is the first or middle point of each triple. Two middle roles give the same parity at all exclusive sites, and mixed roles preclude one crossed edge by parity. With two first roles h_i=2l_i−c, incompatible with both h₂>2l₁ and h₁>2l₂. If c is high, it is middle or last. Two middle roles again give a single exclusive parity; mixed roles preclude one crossed edge. With two last roles 2h_i=c+l_i, in which case the two no-later-member inequalities force 2c≥2n. Thus the cap is one. It is attained at n=600 by the triples (0,227,454), (0,233,466) and pair (227,466) of gap 239. A chart cannot fit three size-three duties because three triples with pairwise intersections at most one have union size at least six.

Thus each chart carries total weight at most one under the duty prices

    dedicated: 1,   size four: 5/6,   size three: 5/12,   pair: 1/6.

For a chart with no larger duty, the last bound is just the maximum six edges in a bipartite graph on five vertices. This proves the lower coefficient 1/8+(5/6)/60+(5/12)/24+(1/6)/6=53/288.

## Upper bound by two different mergers

Pair the size-three duties with the same least site x, two at a time. Two distinct steps give a legal five-site union (distinct primes cannot differ by a factor two); this costs T/2+O(n) charts. Give every size-four duty starting at x a different padding prime q in (n/2,n−1−x], using its pair edge (x,x+q). Distinct x give distinct edges. Here x<n/4 and the demand prime interval has length at most (n−x)/12+O(1), whereas the supply length is n/2−x+O(1). The prime number theorem gives enough supply uniformly for large n, so these C charts also cover C different pair duties.

Then greedily remove copies of K₂,₃ from the remaining pair-duty graph and use their five sites as charts. At termination any two vertices on one side have at most two common neighbors, whence Σ binom(deg,2)≤2 binom(n,2), giving O(n^(3/2)) leftover edges. Cover those individually. The small primes add O(n^(3/2)/log n) charts by the sparse local bank. The resulting leading coefficient is

    1/8 + 1/60 + (1/2)/24 + (1/6−1/60)/6 = 3/16.

At n=1000 the exact counts above the square-root cutoff are (19320,2943,6732,25455). Same-least-site pairing uses 3443 charts for the triples, and the padding supply covers every size-four duty. The leading gap between these bounds is precisely room to reuse more pair obligations in the charts that already join two size-three duties; the lower bound does not claim the necessary local configurations can be packed globally.
