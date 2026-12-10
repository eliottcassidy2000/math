# Moore bicircular losses: the first two theta counts and the Petersen Hall polynomial

[Euler's odd-cycle construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796876125245289) counts legal contact subsets by a bicircular polynomial. The degree-two Moore graph (the pentagon) has no bare contact loss at any degree. The degree-three Moore graph (Petersen) has the first loss at eight marked edges, and the general Moore law gives exact counts at both eight and nine. Keeping the core-reservation variable separate distinguishes those genuinely graphical losses from the universal small edge-plus-reservation circuits.

Let each marked type have two distinct neighbors, forming an edge of a simple contact graph \(\Gamma\) on core types. Core reservations contribute loops. Hall passing is equivalent to the selected graph being a pseudoforest, by assigning each selected edge to a distinct endpoint. This is the [bicircular matroid](https://people.math.binghamton.edu/zaslav/Tpapers/bglf.qjm82.pdf). Let \(z\) mark chosen nonloop contacts and \(w\) mark chosen core reservations. Then the exact outside passing polynomial is
\[
 I_\Gamma(z,w)=\sum_{\substack{F\subseteq E(\Gamma)\\F\ {\rm pseudoforest}}}
    z^{|F|}\prod_{\substack{T\text{ a tree component}\\\text{of }(V,F)}}(1+|T|w).
\]
An isolated vertex is a tree. A unicyclic component cannot host any reservation, while each tree can host one at any one vertex. The full [Hall Smith count](harmonic_hall_smith_loss_tutte_and_overlap_polynomial_20261210.md) uses the diagonal specialization times its reservoir factor; keeping \(z,w\) separate exposes the origin of the lost modes.

## Diameter-two Moore geometry forces the first losses

Let \(\Gamma\) have degree \(d\), diameter two and girth five, with \(v=d^2+1\) vertices; let \(E=vd/2\), \(N=v\,d(d-1)/2\) be its counts of edges and unordered nonedges. We use only the Moore consequences that adjacent vertices have no common neighbor, and nonadjacent vertices have exactly one. For a nonadjacent pair \(u,v\), let \(c\) be their common neighbor and set \(X=N(u)\setminus\{c\},Y=N(v)\setminus\{c\}\). Edges from \(X\) to \(Y\) form a perfect matching: the two-step identity \(A^2=(d-1)I-A+J\) gives \(d-1\) length-three \(u\)-to-\(v\) paths from \(A^3\), and two such paths cannot share a first or last step by uniqueness of a common neighbor. The matching records their internal vertices.

A minimal non-pseudoforest is a theta (three internally disjoint paths between two vertices), a figure-eight, or two disjoint cycles linked by a path: in a minimal connected bicyclic subgraph, suppress the degree-two vertices and inspect the remaining degree excess. The last two types have at least 10 edges. At eight edges the theta must have \((2,3,3)\) leg lengths, since any pair of legs must sum to at least five. Thus the first bare loss count is
\[
 T_8=N\binom{d-1}{2}.
\]
Every such theta is **induced**: any extra edge touching the two terminals, their common neighbor, or vertices on the same side of the two length-three paths produces a triangle; an edge \(x_i y_j\) from one length-three leg to the other produces a four-cycle. Checking the full seven-vertex theta then leaves no possible chord. Consequently adding an edge to a theta of size eight creates no new circuit, and the augmented nine-edge set contains exactly that one theta of size eight.

New minimal losses with nine edges have three possible leg lists. Their exact count is
\[
 T_9=E\cdot 2\binom{d-1}{2}^{\!2}
       +N\left((d-1)(d-2)(d-3)+\binom{d-1}{3}\right).
\]
For \((1,4,4)\) the terminals are adjacent. Each ordered choice \(x\in N(u)\setminus\{v\}\), \(y\in N(v)\setminus\{u\}\) gives a unique length-four path using their common neighbor. Two such paths are disjoint exactly when the choices of \(x\) and \(y\) differ: their middle vertices then cannot coincide, since two different \(x\)'s already have common neighbor \(u\). Choose two from each side and match them in two ways. For \((2,3,4)\) the terminals are nonadjacent. A length-four path uses an unmatched \((x,y)\in X\times Y\) via its unique common neighbor, which lies outside \(X,Y,\{u,v,c\}\). After fixing a length-three matching edge, there are \((d-2)(d-3)\) unmatched choices using neither of its endpoints; there are \(d-1\) ways to fix the length-three edge. For \((3,3,3)\) choose three edges of the same \(X\)-to-\(Y\) matching. Thus the total nine-edge loss, including extensions, is
\[
 (E-8)T_8+T_9.
\]
This is zero throughout the pentagon (there are not even eight edges), and for Petersen gives \(T_8=30,\ T_9=30\), hence 30 losses at degree 8 and 240 at degree 9. The Hoffman--Singleton degree-7 values of \(T_8,T_9\) are 15,750 and 225,750. The formulas are also conditional predictions for degree 57, not an existence claim.

With exactly one chosen reservation, the first loss instead occurs at five selected edges: a five-cycle and a reservation on it. The count is \(5\) times the number of five-cycles, or \(N(d-1)\), because each nonedge's length-two path and any of its \(d-1\) length-three paths produce a five-cycle, and each cycle is counted at its five nonedge pairs. For Petersen this gives 60, separately from the bare 30.

## Exact Petersen replay

Use the ten two-subsets of \(\{0,1,2,3,4\}\) as vertices; join disjoint pairs. Enumerating the \(2^{15}\) edge subsets and using the displayed tree-component product gives the following coefficients in increasing degree.

* \(I_{\rm Pet}(z,0)\): \(1,15,105,455,1365,3003,5005,6435,6405,4765,2178\).
* \(I_{\rm Pet}(z,z)\): \(1,25,300,2285,12290,49035,147855,334890,549285,594345,325983\).
* The total number of legal subsets, including reservations, is \(2{,}016{,}294\).

A minimal replay is to union the endpoints of the selected edges, compute each resulting component's vertex and edge counts \((v_T,e_T)\), discard if some \(e_T>v_T\), and multiply \(1+v_Tw\) for exactly those with \(e_T=v_T-1\). This independently checks the eight- and nine-edge analytical losses against \(\binom{15}8-6405=30\) and \(\binom{15}9-4765=240\).

This gives a concrete degree-two to degree-three transition in the Hall–Smith readout: a lone odd cycle uses one balanced component budget, while the Moore geometry supplies pairs of overlapping five-cycles at the first possible bicyclic scale.
