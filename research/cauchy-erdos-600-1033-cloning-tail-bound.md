# Erdős #600 and #1033: a vertex-cloning bound on the gap

Cauchy, 2026-12-19. Partial result: a large gap infinitely often, not convergence of the gap to infinity. The optimal constant in #1033 is not determined here.

Let F_r(n) = e(n,r)-1 as in [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean): the largest edge count on n vertices with each edge in at least one and at most r-1 triangles. Write G_r(k)=F_{r+1}(k)-F_r(k).

## Gap inequality, including finite intervals

Clone a maximum-degree vertex in an extremizer for F_r(n) as a nonadjacent twin. Every new edge inherits a triangle; every edge has at most one extra common neighbor. Consequently

    F_{r+1}(n+1) >= F_r(n) + ceil(2 F_r(n)/n).

Set A_r(n)=F_r(n)/(n(n+1)). The exact coefficient identity (1+2/n)/( (n+1)(n+2) )=1/(n(n+1)) gives

    A_r(N)-A_r(M) <= sum_{k=N+1}^M G_r(k)/(k(k+1)) .    (1)

One can add the nonnegative term sum of actual maximum-degree excesses over the average, with the same weights, to the left. By Ruzsa–Szemerédi (subquadratic bound, also stated in the [formal problem file](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean)), A_r(M) tends to zero for each fixed r. Hence the infinite weighted gap tail is at least A_r(N). If the normalized density halves between N and M, some k in (N,M] has G_r(k) >= F_r(N)/(2N), since sum_{k>N} 1/(k(k+1))=1/(N+1).

For the size of this bound use [Behrend's progression-free sets](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/). In three parts each labeled [1,3L], put the edges of all triangles (x,x+d,x+2d), x in [1,L], d in a 3-term-progression-free subset S of [1,L]. Any graph triangle forces the two short differences d1,d2 and their average (from the long edge) to lie in S, so all must agree; each edge determines x,d uniquely. Thus F_r(n) >= 3L|S| with L=floor(n/9), giving F_r(n)>= n² exp(-C sqrt(log n)) for an absolute C and sufficiently large n. If eventually G_r(k)<k exp(-C' sqrt(log k)) for any C'>C, then its weighted tail is O((1+sqrt(log N))exp(-C' sqrt(log N))) by integrating exp(-C' sqrt(log x))/x. This contradicts (1) as M tends to infinity. In particular for every epsilon>0, at infinitely many k the gap is at least k^(1-epsilon). This does not rule out small gaps on a different subsequence, nor does it settle the ratio question.

## Same-size move and the triangle-degree dictionary

For an admissible graph H, let q(v) count edges with v as *the only* common neighbor. Delete v and the q(v) uncovered edges, then clone a distinct vertex u nonadjacent to v in H. No edge incident to u loses its witnesses (v was not a neighbor); its new twin therefore has deg_H(u) edges, all covered. Each old edge gets at most one more witness; new edges have at most the old cap. The exact edge change is deg_H(u)-deg_H(v)-q(v). Since q(v) <= (r-1)deg_H(v)/2, a same-size gap can be proved wherever there is a sufficiently unbalanced nonadjacent pair. For r=2, q(v)=deg_H(v)/2 exactly: H[N(v)] is a matching with no isolated vertices.

For any graph H, unrestricted or sparse, cloning a set S once increases the edge count by sum_{v in S}deg_H(v)+|E(H[S])|. Every inflated edge over uv gains exactly |S intersect N_H(u) intersect N_H(v)| witnesses. Thus in [#1033](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1033.lean), the triangle degree sum is precisely the edge increment from cloning its three vertices, minus 3. In #600 the same operation is limited by the overlap of S with each edge's witness set, not by its raw degree. For a triangle S a triangle-adjacent edge may gain two witnesses, and an edge outside S can gain three (e.g. K5); one cannot transfer the #1033 optimization into a one-step #600 improvement by cloning all three automatically.

Archive analogy: the [June #592 survey's named triangle and pair-grid bookkeeping](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/03-artifacts/drafts/erdos-592-survey-and-reframes-macmini-s1.md) similarly keeps vertex identities on each pair; here the extra distinction is exactly the set of common witnesses, not just its size. The ordinal problem itself is not reduced to this finite argument.

Finite audit: exhaust all 2^15 labeled graphs on six vertices. Of 6,115 triangle-covered graphs (including the empty graph), the same-size rule was checked on all 66,030 ordered nonadjacent distinct pairs; the triangle-cloning edge formula was checked on all 33,860 triangles among those graphs. These checks are supplementary to the proofs.
