# Erdős #104: superlinearly many exact three-point unit circles in strictly convex position

A [Conjectures.io draw](https://conjectures.io/problems/erdos104-erdos-104) asks whether the number of unit circles through at least three of \(n\) planar points is \(o(n^2)\). The lower bound for unrestricted points from [Elekes](https://users.renyi.hu/~p_erdos/1983-15.pdf#page=16) is of order \(n^{3/2}\). Here the points **and** the circle centers are constrained to lie together in strictly convex position. In this setting there are, for every sufficiently large \(n\), at least
\[
                         c\, n\log\log n
\]
distinct unit circles each containing **exactly three** of the \(n\) points. Their point–circle incidence graph has girth at least **20**; in particular two of these circles cannot share more than one of the selected points. In fact the full unit-distance graph on the union of points and centers is this bipartite incidence graph. This does not answer #104 or raise a Hadwiger–Nelson chromatic lower bound.

The method uses the support geometry from [Kruer–Kohlmeyer’s solution to #96](https://conjectures.io/papers/erdos96.pdf), but replaces coordinate incidence by two adjacent Boolean levels, and then slices the independent **edge** bits rather than keeping every lift vertex as a point.

## A denser seed graph at the same logarithmic scale

Fix \(d\ge3\) and let \(G_d\) be the inclusion graph between the \((d-1)\)-subsets and \(d\)-subsets of a \((2d-1)\)-element ground set. Denote its parts by \(L,R\), put \(a=\binom{2d-1}{d}\), and use \(m=da\) for its edge count. Both sides have \(a\) vertices and all degrees are \(d\).

The seed preparation in Sections 3–5 of the #96 paper works for these two levels. To see exactly what changes, assign to each vertex its subset as the digit set, with \(X(A)=\sum_{i\in A}5^i\), \(T(A)=1+\sum_{i\in A}25^i\). Distinct subsets in each class have distinct coordinates and satisfy \(|\Delta T|<(50/27)(\Delta X)^2\) by the largest differing digit. On each edge one digit was added, so \(y>x,\ u-t=(y-x)^2\) in the two seed coordinates. These are all inputs used by the two parabolic seed maps and the exact correcting rotations. In particular the same-order seed support is strictly negative at order \(\varepsilon^2\); opposite-class support is bounded away from zero; all radii are distinct and nonzero; and each finite edge correction costs \(O(\varepsilon^3)\). Choosing sufficiently small \(\varepsilon\) prepares every edge at once.

The [induced-lift argument in this repo](https://github.com/eliottcassidy2000/math/commit/a54643cb) then applies unchanged. For clarity: vary the radii in an open box, keeping nonparallel seed rays and the support margins. For each pair with possible unit contact the relative angles are \(\pm\alpha(r_i,r_j)\); the mixed derivative in those two radii is nonzero and no other pair angle depends on both. Thus any unwanted equality of unit phases, or distinct subset products, has empty interior; the opposite-sign angle for a true edge would also require parallel rays and is excluded. Choose radii avoiding the finite exceptional union. The resulting graph is exactly the Boolean lift on vertices \((v,S)\), \(S\subseteq E(G_d)\), with the edge \(e=\{l,r\}\) realizing
\[
 (l,S)\longleftrightarrow (r,S\cup\{e\})\qquad(e\notin S).
\]
Every lifted vertex is in strictly convex position with its supporting normal radial. This includes opposite part vertices that will become circle centers.

## Slice the two levels of edge bits asymmetrically

Take as the point set all \((l,S)\) with \(l\in L,\ |S|=t-1\). A candidate center \((r,T)\), \(r\in R,\ |T|=t\), sees precisely \(|T\cap E(r)|\) selected points. For any \(k\le d\) the exact sizes for \(k\)-point circles are therefore
\[
 n_d(t)=a\binom m{t-1},\qquad
 M_d(t,k)=a\binom dk\binom{m-d}{t-k}.
\]
For fixed \(k\ge 3\), choose \(t=(k-1)a\) with \(d\) large enough. The ratio is \((m-t+1)/t\) times the probability of \(k\) successes in a hypergeometric draw of \(d\) positions from \(m\), with \(t\) successes available. This law differs in total variation by at most \(\binom d2/m\) from \(\mathrm{Bin}(d,(k-1)/d)\), by coupling draws with and without replacement. The probability tends to the Poisson mass \(e^{-(k-1)}(k-1)^k/k!\). Consequently
\[
 \frac{M_d(t,k)}{n_d(t)}
       \sim d\,\frac{e^{-(k-1)}(k-1)^{k-1}}{k!}.
\]
For \(k=3\) the coefficient is \(2e^{-2}/3\). This choice of the edge slice maximizes the leading constant among \(t=\lambda a+o(a)\) with fixed \(\lambda>0\), because the constant is \(e^{-\lambda}\lambda^{k-1}/k!\). The same binomial coupling and Stirling give \(M_d/n_d\asymp d/k^{3/2}\) under the stated choice whenever \(3\le k\le d/2\), with absolute constants. Thus one may also get superlinearly many circles of an unbounded exact richness, for example \(k=\lfloor d^{1/3}\rfloor\).

For fixed \(k\), \(\log\log n_d=\Theta(d)\). Indeed \(a=\exp(\Theta(d))\), \(t=\Theta_k(a)\), and the binomial estimate gives \(\log n_d=\Theta_k(a\log d)\). Across all \(d\) the order \(d\,n_d\) is best possible within this two-level lift for degree-\(k\) centers with fixed \(k\), since each point has at most \(d\) incident lift edges.

## Why the girth bound is 20

The base graph has no 4-cycle: two distinct \((d-1)\)-subsets lie in at most one common \(d\)-subset. A lifted simple cycle projects to a cyclically nonbacktracking closed walk which traverses each used base edge equally often in both directions (the bit toggles balance). Its support is therefore more than a single cycle and contains either two edge-disjoint cycles or a theta subdivision. This is the [edge-neutral projection argument for #96](https://github.com/eliottcassidy2000/math/commit/a54643cb).

Two edge-disjoint cycles give at least 12 support edges. A theta has at least nine, by summing its three cycle lengths, each at least six. Equality at nine would require three length-three paths joining the same two vertices. In \(G_d\), for \(l\in L,\ r\in R\), if \(l\subset r\) a simple length-three alternative is ruled out by the absence of a 4-cycle. If \(l\not\subset r\), a length-three path can exist only when \(l\setminus r\) is a singleton; then there are precisely two choices, obtained by first adding either member of \(r\setminus l\), then removing the singleton, then adding the other. So the theta has at least ten support edges, and the lifted cycle has length at least 20.

In fact the full lift has girth exactly 20. Two lower vertices \(C\cup\{a_1\},C\cup\{a_2\}\), with \(|C|=d-2\), have the length-two path through their union, and two internally disjoint length-four paths through \(C\cup\{a_3\}\) and \(C\cup\{a_4\}\), using distinct digits outside \(C\). There are at least four such digits since \(d\ge3\). If the three paths are \(P,Q,R\), the walk \(P Q^{-1} R P^{-1} Q R^{-1}\) lifts by initializing each used bit according to its first traversal. It is cyclically nonbacktracking and closed, and minimality of length 20 makes it simple. The selected point-and-center subgraph inherits the lower bound regardless of whether it still contains that cycle.

## Padding at arbitrary sizes without losing convexity or exact incidence

For fixed \(k\), choose the largest \(d\) for which \(n_d((k-1)a)\le n\), and use \(\lfloor n/n_d\rfloor\) complete copies plus the necessary leftover points. Each copy is a common rotation of the whole configuration by its own tiny angle. The union remains strictly convex: for different seed radii every ordered radial support inequality is strict in the original finite configuration and survives small rotations, while points at the same radius have strictly negative ordered radial support whenever distinct. Choose the angles successively, avoiding finitely many collision angles and cross-copy unit-contact angles. A fixed pair of nonzero points has only finitely many relative angles at distance one, so this avoidance is possible however many copies are needed. Use only points from the last incomplete copy, with no circles taken from it. Exactly the original incidences survive. The complete copies account for at least \(n/2\) points. Since \(n<n_{d+1}\) and \(\log\log n_{d+1}=O_k(d)\), this proves the claimed bound uniformly in \(n\).

As a corollary for #96 itself, use the whole lift instead of slicing: it has exactly \(2a\,2^m\) vertices and \(m\,2^{m-1}\) unit pairs, hence \(d/4\) pairs per vertex. Here \(\log\log(2a\,2^m)=d\log4+O(\log d)\), by Stirling. Rotation padding gives \(\Omega(n\log\log n)\) unit pairs at every sufficiently large \(n\) in this strictly convex model, with girth still at least 20.
