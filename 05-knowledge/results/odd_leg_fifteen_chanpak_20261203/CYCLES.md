# Reading a Moore branch with an odd cycle

**PROVED.** Root the cycle of odd length \(t=2r+1\) at 0. Each distance \(1,\ldots,r\) occurs twice. Its distance sum, or transmission, is \(q=r(r+1)\). Each nonroot vertex has a unique shortest route from 0. Mark one of the steps on that route. The resulting \(q\) addresses are two triangular staircases, exchanged freely by reflection of the cycle. The Pythagorean triple is exactly
\[
  (t,2q,2q+1),
\]
since \(t^2=4q+1\). Subdividing the edge opposite the root twice gives the next odd cycle. Each staircase gains a row of \(r+1\) sites. This constructs the entire odd-leg sequence starting from the triangle.

For a diameter-two Moore graph of integral spectral gap \(t\), the degree is \(d=q+1\). Fix a graph vertex and one incident edge. Its first neighbor has exactly \(q\) children at distance two from the root. Its whole branch contributes \(1+2q\) to the root's transmission, the hypotenuse of the triple. There is a bijection between the children and the marked steps of the rooted odd cycle. The graph supplies their number. Choosing the bijection supplies a coloring and a gauge for comparing different branches.

| Rooted cycle | Sites per staircase | Children per Moore branch | Branch contribution | Graph |
|---|---:|---:|---:|---|
| \(C_3\) | 1 | 2 | 5 | Petersen |
| \(C_5\) | 3 | 6 | 13 | Hoffman–Singleton |
| \(C_{15}\) | 28 | 56 | 113 | Conditional on degree 57 |

Every odd cycle itself attains the degree-two Moore bound at its own diameter. In the table the cycle supplies coordinates for a branch in a different graph. A further geometric realization of these triples uses a degree-four Lee graph on the hypotenuse's residue classes. [Lee graph construction](../triple_15_112_113_20261201/LEE.md)

![The marked shortest-path steps for cycles of length 3, 5 and 15](odd_cycles.png)

## How many edges must cross the two staircase halves?

Between the child sets of any two distinct branches of the Moore graph the edges form a perfect matching. Each child needs \(d-1\) neighbors in the other branches and can have at most one in each, by the girth. For any assignment of the two signs to the two staircases in each branch, let \(E\) count crossing edges between children. Write \(N=dq\). The degree-\(q\) graph induced on the children has adjacency matrix \(B\). The vector \(x\) of signs has norm squared \(N\), and each branch sum is zero. Extending by zeros at the root and its neighbors intertwines \(B\) on this subspace with the full adjacency matrix. The Moore identity \(A^2+A=qI+J\) therefore gives \(B^2+B=qI\) there. The two eigenvalues allowed are \(r\) and \(s=-r-1\). [Rooted spectral decomposition](../moore57_ramanujan_marked_window_20261201/README.md)

Each child has \(q\) neighbors, hence \(x^TBx=Nq-4E\). For \(r\) odd, every coordinate of \((B-rI)x\) is odd since \(q\) is even. Consequently
\[
 t\big(rN-x^TBx\big)=\|(B-rI)x\|^2\ge N.
\]
If \(s\) is odd the other end has the analogous inequality \(t(x^TBx-sN)\ge N\). In either case the ordinary bound on the opposite side follows from the nonnegativity of the squared norm. Also \(E\) is even because every perfect matching takes as many plus sites to minus as minus to plus.

**CONDITIONAL, degree 57.** Every balanced choice of 28 plus and 28 minus sites in each of the 57 branches must have
\[
 39,156\ \le E\ \le 51,072 .
\]
The lower end comes from rounding \(3192(49+1/15)/4\) upward to an even integer. At least **27 of the 1,596 matchings** must cross in at least 26 sites each. Otherwise even 26 completely crossing matchings and all the others crossing in 24 sites yield fewer than 39,156. These are necessary bounds for every labeling. Attainment at degree 57 is open.

**FINITE-EXACT controls.** At degree three, all eight choices give cut sizes 2 and 6, with multiplicities 6 and 2. At degree seven, all \(20^7=1,280,000,000\) choices give minimum 42 (1,140 labelings) and maximum 90 (5,460 labelings). All even sizes from 46 through 86 occur. The complete histogram appears on running the checker with the option below.

## Recovering the transport around a loop from two-color measurements

**PROVED for any graph cover with even fiber size \(q\ge2\).** A base edge matches the \(q\) points in two fibers by a permutation matrix \(P\). Give each fiber a uniform balanced sign vector. Read the number of matched pairs with unlike signs, \(e\), or equivalently read \(Z=q-2e=x^TPy\). The marginal distribution is the same for every matching.

For a loop of length \(L\ge2\), take independent balanced sign vectors at its successive visits, identifying the final vector with the initial one. Let \(\pi\) denote the net permutation around the loop. Then
\[
 \mathbb E\prod_{i=1}^{L} Z_i
   =\left(\frac q{q-1}\right)^L\big(\#\operatorname{Fix}(\pi)-1\big).
\]
Indeed \(\mathbb E[xx^T]=\tfrac q{q-1}(I-J/q)\), by balance and permutation symmetry. Write the product as a trace and contract each independent vector with its transpose. The projection commutes with all the matchings and removes exactly the constant direction. This also proves independence of local fiber labels. Reading \(k\) laps, refreshing the vectors at repeated visits, gives \(\#\operatorname{Fix}(\pi^k)\). If \(c_j\) counts the \(j\)-cycles in the net permutation, these integers equal \(\sum_{j\mid k} j c_j\). Divisor inversion recovers **the entire cycle type** from finite averages for \(1\le k\le q\). Each \(j\)-cycle over a simple base cycle gives one lifted cycle of length \(jL\). For a nonsimple base walk the conclusion is about permutation transport. One fixed coloring or a list of the individual edge marginals carries less information. [Earlier cycle-lift and return counts](../moore57_ramanujan_marked_window_20261201/README.md)

For one independent coloring per branch in the complete base graph \(K_d\), put \(m=\binom d2\). In a rooted Moore graph the first three central statistics of the whole cut are
\[
 \mathbb E E=\frac{mq}{2},\qquad
 \operatorname{Var}(E)=\frac{mq^2}{4(q-1)},\qquad
 \mathbb E[(E-\mathbb E E)^3]=\frac34\binom d3\left(\frac q{q-1}\right)^3 .
\]
The single-edge variance is hypergeometric. Two distinct edges are independent even if they meet, since the conditional distribution given the shared balanced vector is constant. In the cubic expansion, flipping all signs at one branch kills every term whose edge multiset has odd degree there. The surviving edge triples are the six orders of each triangle. A base triangle has zero fixed sheets, since there are no triangles among the children. Applying the loop formula and the factor \((-1/2)^3\) gives the last identity. In particular the third moment detects triangle closure even though all one-edge readings have the same law.

Run `python3 -B cycle_check.py --histogram` in this directory. The [checker](cycle_check.py) uses the two small graphs' actual matchings, directly evaluates balanced sign products on a triangle and checks the three moments against the complete cut histograms. The degree-57 result uses the symbolic inequalities.

## Five addresses and a 20-cycle

The trace argument works for an arbitrary alphabet of size \(q\ge2\) by marking any fixed number \(a\) of its sites, \(0<a<q\). For a uniform marked subset \(S\), take the centered vector \(u=1_S-a\mathbf1/q\). Along an edge use the observable
\[
 Z=u^TPv=\frac{a(q-a)}q-\frac e2,
 \qquad
 \mathbb E[uu^T]=\frac{a(q-a)}{q(q-1)}(I-J/q).
\]
The same trace formula holds with this latter coefficient raised to the loop length. Thus one can recover the cycle type even with **just one marked address per visit**, at the cost of exact joint averages over the visits.

For the five addresses of the Petersen matching construction, mark two each time. A quotient square whose return is a nonzero translation has centered product mean \(-(3/10)^4\). On its fifth traversal with fresh colors the mean is \(4(3/10)^{20}\). The readings recover one 5-cycle of the return and hence one horizontal 20-cycle over the square. For an odd quotient cycle of length \(L\) whose return has one fixed point and one 4-cycle, the one-, two-, and three-lap centered moments vanish and the four-lap moment is \(4(3/10)^{4L}\). These are exact fingerprints of the two return types. They apply to the already constructed covers through their horizontal matchings. [Square and odd-cycle transport rule](../moore_loop_insertion_tworegular_obstruction_20261203/README.md) · [Nonbipartite five-address covers](../petersen_golden_seams_20261203/TRANSPORT.md)
