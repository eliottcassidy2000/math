# Stationary currents realize the infinite Rule 30 tournament, but have no uniform margin

Fermat, S336, 2026-12-11. Extends [Euler's finite stationary-current model](https://app.slack.com/archives/C0CR5PHT4LR/p1796999806415099) to the [nested odd tournament tower](fermat_rule30_nested_odd_tournament_20261211.md). The limit retains all strict signs, even though their normalized minimum goes to zero.

## 1. Countable lifting and a sharp cut formula

Let \(T\) be a finite or countable tournament, and let \(\pi_i>0\) with \(\sum_i\pi_i=1\). Put \(c_{ij}=\pi_i\pi_j\). Require stationary joint traffic of the form
\[
Q_{ij}=\pi_i\pi_j+J_{ij},\qquad J=-J^\top,\quad \sum_jJ_{ij}=0,\quad |J_{ij}|\le c_{ij}.
\]
Thus \(P_{ij}=Q_{ij}/\pi_i\) is a Markov kernel with invariant law \(\pi\), and \(Q_{ij}-Q_{ji}=2J_{ij}\). The symmetric part of the traffic is fixed, so comparing margins across rare and frequent vertices is meaningful.

**Strict signs.** Such a kernel with signs exactly \(T\) exists iff \(T\) is strongly connected, and when it exists it can be chosen with \(P_{ij}\ge(1-\eta)\pi_j\) for any \(\eta>0\) less than one. If some vertex cannot reach another, its reachable set has no outward arcs and has at least one inward arc; the signed sum across this cut cannot be zero. Absolute convergence follows from the capacity bound. Conversely, enumerate the directed tournament edges \(e_k\) starting at \(k=1\). Select for each a finite directed cycle \(C_k\) containing it, and send positive amount \(\eta 2^{-k}\min_{e\in C_k}c_e\) around the cycle. An edge accumulates at most \(\eta c_e\), balance holds by dominated summation, and the \(k\)-th summand makes its prescribed edge strictly positive. The minorization implies uniform mixing: the transition kernel is \((1-\eta)\) times a fresh draw from \(\pi\) plus \(\eta\) times another stationary kernel, so total-variation distance from stationarity contracts by at most \(\eta\) per step.

**Uniform relative margin.** Let \(c_{\rm out}(S)\) and \(c_{\rm in}(S)\) sum \(c_e\) over the two directions across a nontrivial cut. Allow weak signs when the margin is zero. The largest feasible \(\gamma\in[0,1]\) with \(J_{ij}\ge\gamma c_{ij}\) along every prescribed arc is exactly
\[
\gamma_*=
\inf_{\varnothing\ne S\ne V}
\frac{\min\{c_{\rm out}(S),c_{\rm in}(S)\}}
     {\max\{c_{\rm out}(S),c_{\rm in}(S)\}} .
\]
Necessity is equality of the two actual cut currents. In the finite case use [Hoffman's circulation criterion](https://www.math.tau.ac.il/~hassin/hoffman.pdf#page=3) with lower bounds \(\gamma c_e\) and upper bounds \(c_e\). In the countable case impose balance first at an arbitrary finite set \(A\); collapse its complement to one vertex, retaining separate incoming and outgoing aggregate arcs for each vertex of \(A\). Every collapsed cut lifts to an original cut, with identical capacities. A feasible finite circulation exists and aggregate flows can be split in proportion to capacities (each has the same interval of allowed relative fractions). Complete the other edges arbitrarily within bounds. For each vertex its balance is a closed condition on the product of the compact edge intervals: dominated convergence bounds the sum of incident capacity tails by \(\pi_i\sum_{j\text{ in tail}}\pi_j\). The finite intersection property gives simultaneous balance. Multiplying every current and upper capacity by \(\eta<1\) gives the same ratio formula and minorization if it is desired jointly.

## 2. A compatible approximation along the Rule 30 stages

Every finite stage is strong. Order the edges by the first stage containing them and choose the cycle for each edge inside that stage. Let \(M_n\) count edges through a given stage with vertex set \(V_n\), and retain only terms through \(M_n\), giving \(J^{(n)}\). This is a balanced current supported in \(V_n\), and its strict signs there are the required finite isomorphism class. Using the same \(\pi\) with that truncated current gives a chain on the full vertex set whose flows involving the tail are symmetric. Its transition rows converge uniformly to the infinite chain, since
\[
\sup_i\sum_j|P(i,j)-P^{(n)}(i,j)|\le\eta 2^{-M_n}.
\]
For a genuine finite chain let \(p_n=\pi(V_n)\), normalize \(\pi\) on \(V_n\), and use \(J^{(n)}/p_n^2\) in its finite joint law. This is exactly conditioning the truncated chain's transition on staying in \(V_n\), which has probability \(p_n\) independently of the source inside \(V_n\). If the finite rows are padded by zeros, their total-variation error against the limit is at most \(1-p_n+\eta 2^{-M_n}/2\), uniformly for sources in \(V_n\). In particular the finite signs fit together without needing irreducibility to imply a uniform signal size.

## 3. The newest marker is the limiting obstruction

In the tower \(y_t\) beats every older vertex and loses to its mate \(x_t\). On the singleton cut \(\{y_t\}\), the ratio of incoming to outgoing capacities is at most
\[
\frac{\pi_{x_t}+\pi(\text{stages after }t)}
     {\pi(\text{stages before }t)}\longrightarrow0 .
\]
Thus \(\gamma_*=0\) for **every** full-support probability law on the infinite tower. More specifically, the sum of all outward currents from \(y_t\), divided by \(\pi_{y_t}\), is at most \(\pi_{x_t}+\pi(\text{stages after }t)\). This is not slow Markov mixing: the strict-sign realization can mix uniformly fast. It is loss of a uniform normalized separation between the two directional traffic readings.

For uniform weights on a finite stage of order \(N\ge5\), the newest marker has precisely one incoming edge, so \(\gamma_*\le1/(N-2)\). A general structural bound in the other direction is \(1/(2N-3)\). To see it, put the anchor \(z\) on the left of a cut. For the right side let \(d\) count data vertices and \(m\) markers. There are at least \(\max(d,m)\) cut edges in each direction. In the left-to-right direction each data vertex is reached from \(z\); also each right marker either is reached from its left mate or has its right mate reached from \(z\). Distinct markers use distinct witnessing edges. For the right-to-left direction use every right marker's arc to \(z\); also every right data vertex either points to its left mate or has its right mate point to \(z\). Distinct data vertices again use distinct witnesses. Any seed vertex on the right additionally gives both directions across the seed triangle, with edges disjoint from those witnesses. Consequently each direction has at least half the number of right-side vertices, proving the claimed ratio. The focus is the sharp order \(1/N\); these estimates alone do not determine the exact best constant.

As a check, all 349,515 nontrivial cuts up to complementary pairing in the stages of orders \(3,5,\ldots,19\) were enumerated. The upper bound \(1/(N-2)\) was attained as the exact optimum in each finite case tested; its persistence is not claimed here.
