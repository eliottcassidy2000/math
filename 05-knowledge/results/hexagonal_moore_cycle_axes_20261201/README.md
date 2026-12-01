# Hexagonal slices, polygonal carries, and the odd-cycle axis

Extends [the simplex carries](../pollock_simplex_carries_20261201/README.md)
and the repo's [Pascal diagonal work](../../../07-reflections/cake-bagel-and-fibonacci-are-one-pascal-triangle-boxeph-S207.md).

## 1. Where the hexagonal row actually crosses the simplex axis

Write \(T_n=\binom{n+1}{2}\), \(U_n=\binom{n+2}{3}\), and
\(H_n=n(2n-1)\) for the ordinary (not centered) hexagonal numbers. Then
\[
H_n=T_{2n-1}=U_{2n-1}-U_{2n-2}.
\]
So the hexagonal row takes alternate **triangular** entries, or alternate
increments of the tetrahedral row, not alternate tetrahedral entries.
Indeed \(H_n\) and \(U_{2n+b}\) have different degrees. This slicing is
rigid: triangular and ordinary hexagonal are the only regular polygonal
rows all of whose entries are triangular.

To see rigidity, put \(P_s(n)=n+(s-2)\binom n2=T_{k_n}\) with \(k_n\) a
nonnegative integer. The quadratic formula gives
\(k_n=\sqrt{s-2}\,n+c+O(n^{-1})\), so the integer differences
\(k_{n+1}-k_n\) converge to \(\sqrt{s-2}\). They must be eventually
constant. Hence \(k_n=an+b\) eventually for integers \(a>0,b\), and the
polynomial identity holds everywhere. Its constant coefficient gives
\(b=0\) or \(-1\); the other coefficients give \(s-2=a^2\) and
\(2-a^2=a(2b+1)\). These yield exactly \(s=3\) and \(s=6\).

If \(B_n=\sum_{i=1}^n H_i\), the two tetrahedral phases are
\[
U_{2n}=2B_n+2T_n,\qquad U_{2n-1}=2B_n-n^2.
\]
For example, the skipped increment \(T_{2i}\) differs from \(H_i\)
by \(2i\), so adding it back on the even phase costs \(2T_n\).
The other formula then follows by subtracting \(T_{2n}\).
Also \(B_n=4U_n-3T_n\). These are exact conversions with a recorded
carry, not equalities of the two sets of denominations.

## 2. Apply the identical shift to the two axes

Reindex each simplex row from its first positive term, so row \(d\ge0\)
is \(\binom{r+d}{d}\), \(r\ge0\), with a row of ones at \(d=0\).
Shifting row \(d\) by \(kd\) places and then summing yields
\[
\sum_{d\ge0}\frac{z^{kd}}{(1-z)^{d+1}}=\frac1{1-z-z^k}\qquad(k\ge1).
\]
The coefficient of \(z^N\) is
\(\sum_d\binom{N-(k-1)d}{d}\), the number of words tiling a length-\(N\)
interval by steps of lengths 1 and \(k\). When \(k=1\) the two unit
steps are distinguished, giving \(2^N\); for \(k=2\) this gives
\(F_{N+1}\) (with \(F_0=0,F_1=1\)). See also
[Hoggatt's work on Pascal diagonals](https://www.mathstat.dal.ca/FQ/Scanned/7-4/hoggatt-a.pdf).

On the polygonal axis start at the triangular row, put \(s=3+d\), and
use the same shift \(kd\) on its series indexed by \(n-1\). The row
series is \((1+dz)/(1-z)^3\). Hence the shifted sum is
\[
\frac{1-z^k+z^{k+1}}{(1-z)^3(1-z^k)^2}.
\]
Its coefficients are quartic quasi-polynomials of period dividing \(k\),
with leading term \(N^4/(24k^2)\), not exponential. This follows either
by summing the quadratic row with its affine coefficient \(d\), or by
noting the pole of order five at 1 and poles of order at most two at
the other \(k\)-th roots. In particular, at \(k=1\) it reduces to
\((1-z+z^2)/(1-z)^5\). The diagonal trick distinguishes the two axes:
changing dimensions grows the degree of the rows; changing side count
does not.

In the additive editing problem on one row, the same difference in
degrees matters. The tetrahedral split \((c,c)\leadsto(c-1,c+1)\)
increments \(Q=\sum x_i^2\) by 2 and the height
\(\sum (x_i^3-x_i)/6\) by \(c\). Splitting exactly one of two pairs
therefore gives the difference of the centers as its weight under
identical \(S,Q\). One polygonal row is quadratic in \(x\); fixing
\(S,Q\) fixes its height. No rearrangement can recover that bit on a
single color.

**Two neighboring polygonal rows restore the bit at a four-term
cost, keeping even the whole pooled multiset fixed.** Take
\((c-r,c+r)\) and \((c-t,c+t)\), \(r>t\ge0,\ c>r\). Assign one pair
to the \(s\)-gonal row and the other to the \((s+1)\)-gonal row, then
swap the assignments. Each color keeps its term count and index sum
\(2c\). The pooled multiset does not change, so all pooled moments
are saved. Putting the larger radius in the higher row increases
the height by \(r^2-t^2\), because \(P_{s+1}(x)-P_s(x)=\binom{x}{2}\).
The change moves between the two color-specific second moments; it
does not preserve each separately.

This realizes every positive odd weight and every weight divisible by
four in one cell. Use \((r,t)=((w+1)/2,(w-1)/2)\) for odd \(w\) and
\((w/4+1,w/4-1)\) for positive \(w=0\bmod4\). For \(w=2\bmod4\)
couple cells with weights \(w-1\) and 1, which is necessary within the
single concentric-pair exchange because squares are 0 or 1 modulo 4.
Thus binary weights require just one doubled cell (the weight 2);
Fibonacci weights require it at exactly indices \(j=3\bmod6\) for
\(F_j\), by Fibonacci modulo 4. Independent cells encode every sum
in their chosen expansion with the same pooled moments. Four terms
is sharp for a nontrivial two-color trade preserving each color's
count and index sum and the full pooled multiset: if a color has
one entry it is fixed, and so is the other color's remaining multiset.
This is a two-row transfer, not a one-row Pollock construction.

## 3. The order of an odd cycle lies on the radius axis

For degree \(d\) and radius \(r\), the Moore bound is
\(M(d,r)=1+d\sum_{i=0}^{r-1}(d-1)^i\). Degree two gives
\(M(2,r)=2r+1\), attained by the cycle \(C_{2r+1}\); fixing radius two
instead gives \(M(d,2)=d^2+1\), with the separate
[Hoffman–Singleton restrictions](https://arxiv.org/abs/2611.26037).
The two operations vary different parameters.

There is a literal hexagonal and square bridge here. On the same order
\(2r+1\), fixing a Hamiltonian path in a tournament leaves
\(\binom{2r}{2}=H_r\) free tiling positions. Reversing the positions
of the path reflects those free pairs and fixes exactly \(r\) of them
(the pairs of distinct opposite positions). Thus the free positions
have \((H_r+r)/2=r^2\) reflection orbits. In particular the full and
axis-symmetric tiling counts are \(2^{H_r}\) and \(2^{r^2}\).
The orbit count is also
\(r^2=\sum_{i=0}^{r-1}M(2,i)\), the sum of preceding degree-two
Moore order budgets. This is a triple reading of an index, not
a claim that a cycle canonically determines the orientations.

## 4. The cyclic version of the binary/Fibonacci transfer

Now use an odd cycle as a **conflict graph**: its sites are marked
directed cycles, and neighboring sites are not allowed to be chosen
together. On a path, the number of ways to select \(j\) nonadjacent
sites out of \(m\) is \(\binom{m-j+1}{j}\), exactly the simplex
diagonal above with \(N=m+1\). Close the path into a ring. The weighted
independent-set count in the ring is
\[
I(C_n;z)=\operatorname{tr}\begin{pmatrix}1&z\\1&0\end{pmatrix}^{n}
=\sum_{j=0}^{\lfloor n/2\rfloor}
\frac{n}{n-j}\binom{n-j}{j}z^j .
\]
The matrix counts compatible cyclic 0/1 readings with weight \(z\)
per chosen site. For the coefficient formula, the \(j\) chosen sites
have positive gaps of unchosen sites summing to \(n-j\); mark one
chosen site, choose its position and the gaps, then divide by \(j\).
At \(z=1\) the trace is the Lucas number \(L_n\); at \(z=2\) the
eigenvalues are \(2,-1\), giving \(2^n+(-1)^n\). Thus every odd
degree-two Moore ring has a **marked** packing count \(2^n-1\) at
weight two, with the Lucas specialization on the same supports.
For length 61 the marked count is \(2305843009213693951\).

**Exact tournament host cost.** For any odd \(n\ge5\) the conflict
ring \(C_n\) can be realized by \(n\) marked directed triangles on
exactly \(\lceil3n/2\rceil\) tournament vertices. Allocate one shared
contact vertex to every ring edge. Double the contacts on the
\((n-1)/2\) edges of a maximum matching, then give the unmatched
site one private vertex. Each site now has three vertices. Every
pair of triangles with a shared edge can use the same orientation
of that edge, since each triangle shares an edge with at most one
other triangle. Orient the unspecified host arcs arbitrarily.
Conversely a triangle-free conflict graph means each host vertex
can lie on at most two marked cycles, since three sharing a vertex
would give a conflict triangle. The \(n\) cycles have at least \(3n\)
incidences, proving the lower bound even if longer directed odd cycles
are allowed. Length 61 therefore uses exactly 92 vertices.

The same contact argument gives a sharp comparison across the other
Moore degrees **in this conflict convention**. For any triangle-free
\(d\)-regular graph on \(n\) sites, with odd \(d\ge3\), each marked
cycle needs a distinct contact for each of its \(d\) neighbors, or
two neighbors would conflict. So the host needs at least \(dn/2\)
vertices. This is attained by using one vertex per edge of the graph
and orienting a \(d\)-cycle on the \(d\) contacts incident to each
site. Two supports share at most one vertex, so orientations do
not clash. This gives exact costs 15 for Petersen, 175 for
Hoffman–Singleton, and conditionally 92625 if the degree-57 Moore
graph exists. The bound is not about the **disjointness** convention,
which is the complementary graph.

These are counts of marked packs: any ambient tournament may have
additional unmarked directed odd cycles. Thus the Lucas and
Mersenne values here are not asserted to be its ordinary Hamiltonian
path counts. The distinction already appears at length 3, since its
marked weighted trace is 7. The construction transfers the exact
state recurrence, but an ordinary Chan–Pak construction would
also have to control the extra cycles.

### First exact test of the gap between marked and ordinary counts

For \(C_5\) the marked evaluation is \(31\), but the smallest ordinary
Hamiltonian-path count on a minimum-size host is **149**. The
[Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569)
counts all disjoint odd-cycle packs, not just the marked ones. In this
example the difference is already forced, regardless of how the
unfixed arcs are oriented.

To exhaust the minimum-size hosts, each vertex is used at most twice.
Five directed odd cycles on eight vertices must therefore all be
triangles (one length five would make at least 17 incidences).
The five mandatory pairwise intersections account for one contact per
ring edge. At most two edges can acquire an extra contact, because
those extra edges form a matching. The union-size constraint forces
exactly two such edges and one private vertex at the unmatched site.
All maximum matchings of \(C_5\) are equivalent by a rotation. For each
doubled edge, transposing its twin contact labels reverses the
orientation of both incident triangles; global converse also reverses
the remaining triangle. Thus it suffices to enumerate one orientation
of the prescribed triangles and all \(2^{15}\) ways to complete its
free arcs. The replay uses the standard subset recurrence for paths
ending at a given vertex. The minimum occurs at two completions of
the chosen labeled pins; one witness in outgoing masks is
\((32,5,97,55,199,18,43,111)\). This is a minimum on eight vertices
with the required supports, not a restriction on all tournaments
of count 31 or on larger hosts.

Run [the replay](replay.js) with Node to check the arithmetic slices,
weighted pairs, and explicit odd-ring constructions.
