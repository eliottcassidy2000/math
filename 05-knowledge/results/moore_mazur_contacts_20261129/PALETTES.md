# A disjointness-square cost for expanding smaller Moore graphs

**PROVED.** Suppose a simple 57-regular graph on 3,250 sites admits a homomorphism into the Petersen graph with all ten fibers of size 325. Then it has at least **1,096,875 squares**. Equal fibers over the pentagon force **1,229,313** squares. Equal fibers over Hoffman–Singleton force **940,875**. The 752,545-square chart is below all three bounds. These exclusions concern uniform expansions whose every edge projects to an edge of the smaller graph. [Published chart](TRADE.md)

Let the target be triangle-free, regular of degree \(k\) on \(m\) vertices, with \(b=3250/m\) sites in each fiber. For \(s\) incidences in \(t\) bins put
\[
 B(s,t)=t\binom{\lfloor s/t\rfloor}2+(s\bmod t)\lfloor s/t\rfloor .
\]
This is the smallest possible sum of pair collisions. Set \(B(0,0)=0\); positive occupancy of zero bins is impossible. Each site distributes 57 neighbors among at most \(k\) fibers. At least \(L=3250B(57,k)\) unordered wedges therefore end in one fiber. There are \(W=3250\binom{57}2\) wedges in total and \(D=m\binom b2\) same-fiber endpoint pairs. A wedge cannot end in two fibers adjacent in the target. The remaining capacity for wedge endpoint pairs is
\[
 N=\binom{3250}2-D-\frac{mk}2b^2.
\]
If \(S\ge L\) wedges end in one fiber, each pair of distinct wedges with the same endpoints gives a square, and each square has two diagonals. Thus \(2Q\ge B(S,D)+B(W-S,N)\). Minimizing over this integer interval gives the three bounds. The two-vertex target recovers the bipartite bound 1,274,000.

## Arbitrary color-class sizes

**PROVED.** If the same 57-regular graph has a proper coloring with \(k\) colors, it obeys the following lower bounds. The assumption imposes no balance condition on class sizes and does not require that \(G\) be triangle-free.

| Number of available colors | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Squares forced | 1,274,000 | 394,529 | 174,319 | 86,695 | 42,877 | 17,811 | 1,838 |

In an independent class of size \(a\), all \(57a\) incident edges leave the class. Their other ends lie in \(3250-a\) sites, creating at least \(B(57a,3250-a)\) wedges ending in this class. The endpoints occupy \(\binom a2\) bins, so the number of collisions contributed by the class is at least
\[
 F(a)=B\!\left(B(57a,3250-a),\binom a2\right).
\]
Every independent class has \(a\le3250/2\), since the outside vertices supply at most \(57(3250-a)\) edges into it. For a color vector \((a_1,\ldots,a_k)\), the sum of the \(F(a_i)\) bounds disjoint sets of square diagonals from below and is therefore at most \(2Q\). Minimize over integer class-size vectors of sum 3250, allowing empty classes. The computation uses \(D_{j+1}(s)=\min_{0\le a\le\min(1625,s)}(D_j(s-a)+F(a))\), with \(D_0(0)=0\). The minima give lower bounds without an attainment claim for any size vector. Petersen is 3-colorable: in its two-subset model color first the pairs containing symbol 1, next the remaining pairs containing 2, and lastly the pairs among the last three symbols. These are intersecting families. Thus every graph mapping to Petersen, even with unequal fiber sizes, has at least 394,529 squares.

For all the uniform and nonuniform bounds run

~~~sh
c++ -std=c++17 -O3 palette_floor.cpp -o /tmp/moore-palette
/tmp/moore-palette
~~~
