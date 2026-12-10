# The whole reverse-seam profile has an integral cut description

December 10, 2026. The [simultaneous matching theorem](https://github.com/eliottcassidy2000/math/commit/4e986fef444998526782e30636f2fa7dbfe4251d) identifies the largest padding-growth vector. There is also an exact description of *every* attainable reverse-run profile, including profiles strictly below the maximum. The appropriate tests are cuts of arbitrary subsets of the marked blocks, not merely ordered intervals.

Fix ordered blocks \(V_1,\ldots,V_d\) and any prescribed reverse arcs. As before, split each vertex into emitter and receiver so a matching of these arcs means no emitter and no receiver is reused. A matching records \(k_i\), its number of arcs crossing ordered seam i. Put \(k_0=k_d=0\). For \(U\subseteq[d]\) define
\[
 \nu(U)=\max\{|M|:\ M\text{ a split-board matching of reverse arcs from blocks outside }U
                       \text{ to blocks inside }U\}.
\]
Then a nonnegative integer tuple k is attainable if and only if
\[
 \boxed{\quad \sum_{j\in U}(k_j-k_{j-1})\le \nu(U)
                  \qquad\text{for every } U\subseteq[d].\quad}
\]
The same inequalities describe the convex hull of attainable integer profiles over the reals. An integer profile inside that hull is always realizable; there is no extra rounding obstruction. Moreover the polytope is normal in the explicit sense that every integer point in \(\ell\) times it is a sum of \(\ell\) individual profiles. A single ordinary max-flow certifies existence, or produces a violated marked cut.

## Flow model and proof

Introduce a timeline vertex for each block j. Each timeline vertex has capacity-one arcs to all of its emitters; all of its receivers have capacity-one arcs back into it. Put the prescribed links from emitters to receivers (they may be given any capacity exceeding the total possible selection count). Finally put timeline arcs \(j\to j+1\) of **fixed flow** \(k_j\).

For a matching, every chosen reverse arc from block b to a sends one unit through emitter and receiver, returning along the ordered timeline from a to b. Their sum gives the advertised circulation. Conversely, a feasible integer circulation uses the emitter-to-receiver links as a matching. Removing the fixed-flow timeline arcs reduces to a transshipment on the remaining network, requiring net inflow \(k_j-k_{j-1}\) at timeline vertex j and zero at all splitting vertices. The sum of these requirements is zero.

The transshipment cut condition is that the required net inflow of any vertex subset is no more than its incoming capacity. For fixed timeline part \(U\), minimize the capacity over positions of the emitter and receiver vertices. Emitters belonging to timeline vertices in U can be put inside for free, and receivers of blocks outside U can be put outside for free; these choices never increase the cut. The only costly choices then are moving an emitter of an outside block to the inside (cost 1), or moving a receiver of an inside block to the outside (cost 1). To avoid a prohibitively expensive emitter-to-receiver link, those choices must cover every prescribed reverse arc from outside U to inside U. Thus the minimum is the bipartite vertex-cover size, equal to \(\nu(U)\) by König's theorem. This is exactly the displayed criterion. Standard integral max-flow gives integer circulations for integer k.

For fractional k, feasible flows give fractional bipartite matchings, each a convex combination of integral ones; the profile is their linear image. This identifies the convex hull. Finally if \(k\in\ell\mathcal P\) is integral, give the two sets of capacity-one arcs capacity \(\ell\) instead. The cut conditions scale, so find an integral circulation. Its emitter-to-receiver multigraph has maximum degree \(\ell\); bipartite edge coloring splits it into \(\ell\) matchings. Their profiles sum exactly to k.

## A four-block mixed obstruction

On four singleton blocks, prescribe just \(3\to1\) and \(4\to2\) as reverse arcs. The attainable tuples are
\[
 (0,0,0),\quad(1,1,0),\quad(0,1,1),\quad(1,2,1).
\]
The tuple \((0,1,0)\) lies below the simultaneous maximum and passes all interval tests **in both directions** (including their complements), yet is impossible. With boundary vector \(k_j-k_{j-1}=(0,1,-1,0)\), the label subset \(U=\{2,4\}\) demands one incoming unit and has \(\nu(U)=0\). The other side also gives a zero-capacity inequality, yielding the exact relation \(k_2=k_1+k_3\). To check the interval statement directly, any interval with positive boundary sum contains 2 but not 3, hence receives \(4\to2\); any interval with negative sum contains 3 but not 2 and exports \(3\to1\). The zero sums need no capacity. Thus the first nonlocal obstruction here is genuinely a two-phase marked cut and not a violation of a local slot budget.

The affine dimension of the profile polytope is \(d-c\), where c is the number of components (isolates included) of the undirected graph of available reverse links on the block labels. Indeed the difference map \(k\mapsto(k_j-k_{j-1})\) is an isomorphism to the coordinate-sum-zero hyperplane, and the image includes each single-arc incidence vector; those span the rank-\(d-c\) incidence space. This also explains why the example has a missing direction even though each ordered seam is active.

The earlier realization theorem turns every such matching profile into an auxiliary path word with ghosts bridged by padding. This result is about that exact feasible profile set, not about positivity of all inclusion–exclusion coefficients or a new Chan–Pak range.
