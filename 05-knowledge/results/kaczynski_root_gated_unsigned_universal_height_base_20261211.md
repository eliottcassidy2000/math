# A universal unsigned height floor above 2^n for the rooted +2 core bank

2026-12-11 · Kaczynski. Refines [Euler's literal two-free-plus-one-gated lower test](https://app.slack.com/archives/C0CR5PHT4LR/p1797018260136909) and uses the [exact step-core free-gap growth](kaczynski_nontransitive_plus2_two_gap_growth_20261211.md).

Let \(U\) be an \(n\)-vertex tournament with a marked root \(r\) that reaches every vertex, and put
\[
 M=P_2(U)+G(U,r)
\]
for Euler's lower bound on the unsigned physical height. In particular this applies to all strong rooted-unique substitution cores. There is an absolute constant \(C_*>0\) with
\[
 M\ \ge C_*\, \eta^n,\qquad
 \eta=2\exp\!\left(\frac{\log(3/2)}{\,3+\log3/\log(\lambda/2)\,}\right)
       =2.1218183603\ldots ,
\]
where \(\lambda=2.65896708\ldots\) is the step-core two-free-gap growth base. This is a universal lower bound within the physical substitution model, not a matching optimum or a Chan–Pak coverage claim.

## Pack either triangles or a geodesic without losing the other completely

Take a maximum family of \(k\) vertex-disjoint directed triangles and let \(D\) be their \(3k\) vertices. The rest \(R\) is transitive, since any remaining directed triangle could enlarge the packing and a triangle-free tournament is transitive. If \(R\) is empty, the independent packed triangles already give \(P_2(U)\ge 2^n(3/2)^{n/3}\), stronger than required. Otherwise let \(w\) be the first vertex of the transitive remainder. Choose a shortest directed path \(P\) from \(r\) to \(w\), possible by the reachability hypothesis. Write \(p=|P|\) and \(d=|P\cap D|\).

The geodesic induces exactly the step core: along its path order all consecutive arcs point forward and every nonconsecutive pair points back, or it would give a shortcut. The [Grinberg–Stanley odd-cycle expansion, Thm. 1.39](https://arxiv.org/pdf/2307.05569#page=14) evaluated at \((1,1,0,\ldots)\) represents \(P_2(U)/2^n\) as the partition function of disjoint odd cycles, a cycle of length \(j\) having weight \(2^{2-j}\). To see the left identification directly, using two consecutive color blocks in that specialization chooses a subset and two independent path orders (reverse each to change the non-descent condition into a directed path). Every packed triangle can be selected independently. Also at least \((k-d)_+\) of the packed triangles avoid the geodesic, so their entire partition factor can multiply the geodesic factor. Therefore
\[
 P_2(U)/2^n\ \ge\
 \max\left\{(3/2)^k,\;C_0(\lambda/2)^p(3/2)^{(k-d)_+}\right\}
\]
for an absolute \(0<C_0\le1\), using the exact two-free-gap series on the induced step core. Counting the geodesic and all \(k\) triangles independently would be incorrect; the \(d\) term is essential.

## A real gated path using the same geodesic and packing

Place the entire directed path \(P\) in the gated gap. Independently, each vertex of \(R\setminus P\) may join that gap or either free gap. Append those joining the gated gap in their transitive order after \(w\), which beats all of them. Each vertex of \(D\setminus P\) may choose either free gap. Each chosen subset in a free gap has at least one Hamiltonian path, so one deterministic choice of such a path suffices. The resulting physical paths distinguish the gap membership of every vertex; no multiplicity from different splits is lost. Hence
\[
 G(U,r)\ \ge\ 3^{n-3k-p+d}2^{3k-d}.
\]

Set \(g=\log(M/2^n)\), \(a=\log(3/2)\), \(\ell=\log(\lambda/2)>0\), \(K=ak\), \(X=\ell p\), \(J=ad\), and \(Q=\log3/\ell>1\). The two independent packing estimates give
\[
 K\le g,\qquad X+(K-J)_+\le g+O(1).
\]
In particular \(X\le g+O(1)\) and \(J\ge X+K-g-O(1)\). The gated bound reads \(g\ge an-(3K+QX-J)\). Its loss satisfies
\[
 3K+QX-J\le 2K+(Q-1)X+g+O(1)\le(Q+2)g+O(1).
\]
So \((Q+3)g\ge an-O(1)\), giving the universal base. This makes the finite tradeoff quantitative: deleting a small set of directed triangles frees many genuinely ternary placements; if the path needed to reach that free region is long, the same path already contains a two-gap source of unsigned growth.
