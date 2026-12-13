# Erdős #600: exact middle facet and a two-width periodicity theorem

Restricted theorem for the tripartite charts of [Erdős #600](https://www.erdosproblems.com/600). Let \(F_K(a,b,c)\) maximize the number of edges in a simple tripartite graph on shores of sizes \(a,b,c\), with every edge in at least one and at most \(K\) triangles. The general graph problem remains open.

## Exact attainment of the four-center middle line

In the [all-ratio profile-polytope result](https://github.com/eliottcassidy2000/abstract-structures/blob/b077cd3fb6794676ed1fcda62539037390ed7b23/abstract-concepts/thick-fibre-all-ratio-profile-polytope.md) the middle upper bound is \(9b+2c\) when \(a=4,K=2,b\le c\). For \(b=4q+r\), \(q\ge2\), it is attained exactly at the following integer widths:

| \(r\) | least \(c\) | greatest \(c\) |
|---:|---:|---:|
| 0 | \(6q\) | \(12q\) |
| 1 | \(6q+3\) | \(12q\) |
| 2 | \(6q+5\) | \(12q+2\) |
| 3 | \(6q+6\) | \(12q+6\) |

Every integer in a row's interval works; outside it the bound is strict. For example, the bulk facet applies at \((b,c)=(9,14)\), but the integer optimum is strictly below \(9b+2c\) there. At \((9,15)\) it attains the bound.

**Expose the equality face.** In the cited dual certificate, the maximum possible spoke-plus-BC charge on a B vertex with \(s=1,2,3,4\) centers is respectively \(4,22/3,9,8\). An isolate pays zero. Thus equality forces every B vertex to have three centers and six singleton-intersection contacts, with each spoke used exactly twice. For any such contact the B price is 1. Its C endpoint can have at most two centers; the price is \(1/2\) for one center and 0 for two. Total price must be exactly 1 at every contact, so every C vertex has two centers (an isolate also has strict slack). Conversely these B types and singleton contacts, with each C spoke used once or twice and no isolates, attain equality: there are \(3b\) B spokes, \(2c\) C spokes and \(6b\) BC contacts.

Label the four centers. Let \(u_i\) be the number of B vertices missing center \(i\), and let \(v_{ij}=v_{ji}\) be the number of C vertices with center pair \(\{i,j\}\), \(i<j\). A B vertex missing \(i\) can attach with a singleton intersection at center \(j\) only to C type \(\{i,j\}\). Thus, on the pair of these classes, each B vertex has degree two and each C vertex has degree one or two. There is an independent such bipartite contact graph to the B class missing \(j\). In particular
\[
 \max(u_i,u_j)\le v_{ij}\le 2\min(u_i,u_j).
\]
Simplicity additionally requires \(v_{ij}\ge2\) whenever either B class is nonempty. These conditions are sufficient: in a block of \(u\) B vertices and \(v\) C vertices, connect consecutive B vertices to cyclic slots \(2h,2h+1\pmod v\) for \(0\le h<u\). The slots are distinct per vertex, and \(v\le2u\le2v\) gives all C degrees one or two. The empty block is allowed. Assemble the two blocks for each unordered center pair with the marked centers kept fixed. Each C vertex gets one or two pages at each of its two different spokes, not merely the correct aggregate degree.

**Balance the four marked classes.** Put \(D=\sum_{i<j}|u_i-u_j|\). The sums of the lower and upper bounds are \((3b+D)/2\) and \(3b-D\). Transferring one unit from a largest to a smallest class when they differ by at least two reduces their pair distance by two and does not increase the sum of their two distances to any other class. Thus a balanced vector minimizes \(D\), at \(r(4-r)\). For \(q\ge2\), this balanced vector also satisfies the simplicity requirement and gives six nonempty integer intervals. Their sums fill the entire interval between their endpoint sums. This yields the table. The same proof gives the exact feasibility criterion for smaller \(b\) using \(u_i,v_{ij}\) without the table. Diagnostic: enumerated 40,339 sorted multiplicity vectors for \(8\le b\le64\) and constructed all 2,925 predicted feasible width pairs by cyclic slots, checking every nonzero C contact degree and the simple-edge condition.

## Uniform periodic interiors, not just along a fixed ratio

Fix any \(a,K\). The cited rational profile cone gives finitely many closed sectors in the width quadrant, each with a linear capacity \(L(b,c)\), and gives a realizable tight integer chart along each boundary ray after scaling. Equivalently select a rational optimum on a ray and use the proof's label-preserving blow-up. This tight-ray input is stronger than a mere bounded approximation. The [finite-width follow-up](https://github.com/eliottcassidy2000/math/commit/70a82b13068978bd26541eea1c25023fb2e24ba6) obtained eventual periodicity on individual rational ratios. Two tight boundary charts give simultaneous periodicity across an entire sector, with a single threshold in the coordinates of those two directions.

Let their width vectors be \(u,v\in\mathbb Z_{\ge0}^2\) and put \(\Lambda=\mathbb Zu+\mathbb Zv\). In each coset of \(\mathbb Z^2/\Lambda\), use the unique integral representative \(w\) in the half-open parallelogram \([0,1)u+[0,1)v\). Widths in the sector and coset are exactly \(w+i u+j v\) with \(i,j\ge0\). Define
\[
 D_w(i,j)=L(w+iu+jv)-F_K(a,w_1+i u_1+j v_1,w_2+i u_2+j v_2).
\]
Add a tight chart to a maximizer by keeping the same labeled centers and letting the two noncenter shores be disjoint. No triangle can use both charts, so the operation preserves the page interval and adds their scores exactly. Consequently \(D_w\) is nonincreasing in each coordinate. It is nonnegative and lies in the discrete set \(L(w)+\mathbb Z\), since \(L(u)\) and \(L(v)\) are integers. It attains a minimum at some pair \(i_w,j_w\), and is exactly constant whenever both coordinates are at least those. There are finitely many cosets, so one threshold works for all. This gives an exact affine-plus-lattice-periodic formula uniformly in the sector interior. For each of the finitely many strips of fixed smaller coordinate near a boundary, monotonicity and discreteness give eventual constancy along the other coordinate as well. No quantitative threshold is implied by this argument alone.

The explicit middle facet illustrates a second phenomenon: every coset has eventual deficit zero, but the two strips adjacent to the walls need not. Knowing the ray ratios alone does not certify zero deficit there. The colored type allocations and the marked center in an intersection certify the precise strips.

## What transferred and what remains

The older [clipped phase ledger's cyclic matching](https://github.com/eliottcassidy2000/math/blob/e49b7948bf4710151a12e69e63ed697ec98fb1b0/05-knowledge/results/slack_seminar_phase_parallel_time_20261209.md#A-canonical-balanced-list-at-fixed-endpoints-and-full-quotas) preserves totals by a lift, then reduces spread by two-entry moves; here cyclic slots realize each marked type-pair, then balancing four class multiplicities minimizes absolute pair spread. The energy and matching are not identified across the two subjects. The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) explains why a same-sized projected fiber can answer a different gluing question: the center label \(j\), not just the count one, assigns the two C spoke classes to different B groups. The July [Gordian owner diagram](https://github.com/eliottcassidy2000/math/blob/f906faf3595b865ff890fd320c32d9df7556e8ba/01-canon/theorems/THM-2336-prime-target-gordian-owner-diagram-and-bypass-split.md) supplies an analogy for keeping all ties of a lower envelope; it does not transfer graph capacities.

Still missing for #600: a scheme that assigns a shared width to each old vertex and realizes enough compatible improving charts simultaneously, at fixed total order, on unrestricted graphs. Sector periodicity handles integrality of one chart, not this coupling.

**Concurrent independent check.** [The companion atlas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/f6c2c30dd3f8db59576814114fa02033e71698c0/abstract-concepts/four-center-thick-fibre-exact-middle-facet.md) derives the same equality wall independently and evaluates the small-width exceptions: no equality for b=1–3; for b=4,5,6,7 the respective c intervals are [12,12], [12,12], [12,14], [12,18]. The two-width periodicity above is separate from that exact facet calculation.
