# A no-slack formula at every odd uniformity for loose cycles of length at least five

[Euler's finite four-edge bases for uniformities 5, 7 and 9](https://app.slack.com/archives/C0CR5PHT4LR/p1797035045192679) extend by one uniform formula to every odd \(r\ge11\). Thus **every uniform loose cycle of length at least four, at any uniformity at least three, has an integer reflection chart with no slack**. The even lengths use [the two-lane construction](https://github.com/eliottcassidy2000/math/commit/bc340c510f3674c560f379e5f574362e025f8d8c), even uniformities use [the asymmetric two-edge prefix](./kaczynski_efl_even_uniform_loose_cycles_odd_length_reflected_prefix_20261212.md), and the odd triple case uses Hadamard's left path. The remaining need for separate three-cycle charts at odd uniformities is not removed here. In particular a disjoint union of these long uniform cycles, with different uniformities allowed, is \(n\)-edge-colorable with arbitrary ordinary pairs, even at a composite or prime ambient order.

## Four-edge prefix on \(4r-3\) vertices

In the notation \([a,b]_{\mathbb Z}\) for an integer interval and \(c-X=\{c-x:x\in X\}\), put
\[
\begin{array}{ll}
A_0=\{1,r\}\cup[r+2,(3r-3)/2]_{\mathbb Z},&
 A=A_0\cup\{2r-2\}\cup(4r-4-A_0),\\
B=[0,r-1]_{\mathbb Z},\\
C_0=\{r-1,r+1\}\cup[(3r-1)/2,2r-4]_{\mathbb Z},&
 C=C_0\cup\{(5r-7)/2\}\cup(5r-7-C_0),\\
D_0=\{2r-6,2r-3\}\cup[2r-1,(5r-9)/2]_{\mathbb Z},&
 D=D_0\cup\{3r-5\}\cup(6r-10-D_0).
\end{array}
\]
Each reflected wing has \((r-1)/2\) elements and each edge has size \(r\). These four edges form the path \(A,B,C,D\). Their only intersections are \(1,r-1,2r-6\) respectively; the last lies in \(C_0\)'s interval exactly when \(r\ge11\). For a direct check of coverage, after \(B=[0,r-1]\) the remaining labels in increasing order are partitioned into:
\[
\begin{gathered}
r,\ r+1,\ [r+2,(3r-3)/2],\ [(3r-1)/2,2r-4],\quad
2r-3,\ 2r-2,\ [2r-1,(5r-9)/2],\\
(5r-7)/2,\ [(5r-5)/2,3r-6],\ 3r-5,\ 3r-4,\ 
[3r-3,(7r-13)/2],\ [(7r-11)/2,4r-9],\\
4r-8,\ 4r-7,\ 4r-6,\ 4r-5,\ 4r-4 .
\end{gathered}
\]
These are the respective pieces of the reflected definitions, with \(2r-6\) counted only once. The sockets are consecutive: \(4r-5\in A,\ 4r-4\in D\). The colors are \(4r-4,r-1,5r-7,6r-10\); all three neighbor differences are positive and less than the prefix length.

## Lanes and color gaps

For odd cycle length \(k\ge5\) append \(h=(k-5)/2\) step-two \(r\)-term progressions from each socket, advancing \(2(r-1)\) sites per edge. Their end sockets are consecutive again; place one consecutive \(r\)-edge from the smaller socket to close. Every label is used and the size is \(k(r-1)\). For \(h=0\), the closing edge's color is \(9r-11\); its gap to \(A\) is \(5r-7\), and to \(D\) is \(3r-1\), both below \(5(r-1)\). For \(h\ge1\) the first lane-to-prefix gaps are \(6r-8\) and \(4r\), both below the minimum length \(7(r-1)\). Consecutive lane gaps are \(4(r-1)\) and final lane-to-close gaps are \(3(r-1)\) or \(3(r-1)-2\), again positive and below the chart length. Therefore each chart can be translated into a disjoint integer interval in the ambient group without adjacent color collisions. Ordinary pairs use the existing endpoint-sum rule.

The formula came from solving the small exact cover with the centers suggested by Euler's bases and then reading off the consecutive pieces. No search is needed for a new uniformity \(r\ge11\).
