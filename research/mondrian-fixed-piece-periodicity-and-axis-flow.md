# Equal-area Mondrian tilings: two weighted axis graphs and a finite divisibility test

The [42-piece Lean example](https://github.com/skyho0526/perfect-mondrian-partition) proves existence at a particular scale. The following uses its compressed grid as the input to an algorithmic question: **for a given binary square side \(n\) and piece count \(k\), is there a perfect Mondrian tiling with exactly \(k\) pieces?**

**Theorem.** For each \(k\) there is an effectively computable finite set \(D_k\) of positive integers such that the answer is yes iff \(d\mid n\) for at least one \(d\in D_k\). In particular each fixed-\(k\) slice is a periodic set of side lengths, and the problem parameterized by \(k\) can be decided in time \(f(k)\operatorname{poly}(\log n)\), without factoring \(n\). This does not decide unrestricted \(k\) in polynomial time and does not establish \(P=NP\).

## Recover the continuous coordinates from two ordered graphs

Normalize to the unit square, label the \(k\) rectangles, and specify the ordered lists of their distinct horizontal and vertical side levels, including the 0 and 1 boundaries. For either axis the discrete input is just a directed multigraph from each rectangle's lower level to its upper level, with edge weight \(a_e=1/k\). More generally the proof accepts any prescribed positive rectangle areas \(a_e\) with sum one. On the vertical axis let \(y_i\) be the ordered levels. Every actual rectangle with endpoints \((u,v)\) has width \(a_e/(y_v-y_u)\). The widths at each horizontal cross-section not on a level add to 1, so subtracting the sections just below and just above an interior level equates the widths entering and leaving that level. Equivalently,
\[
 \nabla\Phi(y)=0,\qquad
 \Phi(y)=-\sum_{e=(u,v)}a_e\log(y_v-y_u),
 \qquad y_0=0,\quad y_{\rm top}=1 .
\]
The horizontal coordinate list obeys its own independent equation of the same kind, with width and height exchanged.

Discard any profile where an interior level has no incoming or no outgoing edge, or whose boundary is unused. In any surviving profile, following incoming edges descends to the bottom and following outgoing edges ascends to the top, so the underlying graph is connected. On the convex chamber of strictly ordered levels, the Hessian quadratic form is
\[
 \sum_{e=(u,v)} \frac{a_e}{(y_v-y_u)^2}(h_v-h_u)^2 ,
 \qquad h_0=h_{\rm top}=0.
\]
It is positive definite because vanishing requires constancy along the connected graph. Hence each axis has at most one stationary point in its prescribed chamber. This directly proves that a pair of ordered level profiles determines *at most one* normalized tiling. Compare the area-assignment uniqueness theorem for order-equivalent layouts of [Eppstein, Mumford, Speckmann and Verbeek](https://arxiv.org/abs/0901.3924). The separate-axis proof here exposes which compressed coordinates enter the computation; it does not claim that an arbitrary profile has a stationary point or is tileable.

There are finitely many ordered level profiles for fixed \(k\): at most \(2k+2\) levels per axis, and each of the \(4k\) labelled endpoint occurrences chooses a level. For every pair, clear the positive denominators of the stationary equations and retain the strict ordering. [Real-algebraic sampling](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf) decides whether the chamber contains a root and returns the exact real algebraic coordinates of its unique root when one exists. We can test whether each coordinate is rational, e.g. by factoring its univariate representation and isolating the indicated root, then substitute in both graph profiles. Check containment, areas, disjoint interiors, and noncongruence using the sorted pairs of side lengths. Equal areas with total 1, disjoint interiors, and containment imply coverage: a missed point of the square lies in the relative open complement of the finite union of closed rectangles, hence would miss positive area. Consequently no grid of \(n^2\) cells has to be expanded.

For each valid rational layout put the lcm of all its reduced coordinate denominators in \(D_k\). Its layout gives integer corners exactly at multiples of that lcm. Conversely every integer perfect partition at side \(n\) normalizes to a rational layout encountered by the catalog. All catalog work depends only on \(k\), so computing it and testing divisibility gives the parameterized bound.

## The published 42-piece profile is primitive

Use the ordered levels in [the Lean coordinate table](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/PerfectMondrian/Final.lean), with \(N=1,366,041,600\). Taking gcds of the displayed integer levels and \(N\) gives \(3584\) on the horizontal axis and \(605\) on the vertical axis. Thus the two coordinate denominator lcms are respectively \(381150\) and \(2257920\), whose joint lcm is \(N\). The two axis multigraphs have 23 and 22 vertices and 42 labelled edges each. Summing integer widths/heights at interior levels balances exactly. In particular this *same profile* cannot be realized on any smaller integer square, although another 42-piece profile might work at smaller scale. The calculation does not re-run the Lean proof.

## What could and could not transfer to SAT

A fixed 42-piece construction, even allowing arbitrary binary side lengths, cannot serve as an NP-hard target for a polynomial-time reduction unless \(P=NP\) already: this target has the finite divisibility decider. More generally the graph discretization makes the continuous coordinates rigid **after** the combinatorial profile is specified. It does not find a feasible profile among all profiles when \(k\) grows. A useful reduction would have to encode clauses and share variable marks across a growing family of profiles, then either give a uniform efficient algorithm to find the profiles or prove precisely what the reduction decides. A sample tiling, a compactness claim, and an efficient certificate verifier do none of those things by themselves.
