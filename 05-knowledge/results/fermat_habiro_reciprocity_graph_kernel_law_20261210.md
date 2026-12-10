# A reciprocity graph gives the exact binary localization law

In the [fully glued binary Habiro coefficient model](https://github.com/eliottcassidy2000/math/commit/5acc0b2a45153b8e636acce154060c3a6c517adc) consider the case of one independent conductor per inertia axis:
\[
 E=\mathbf F_2^n,\qquad
 K=\mathbf Q(\sqrt{q_1},\ldots,\sqrt{q_n}),\qquad q_i\equiv1\pmod8
\]
with distinct rational primes \(q_i\). Form a simple graph \(G\) on the axes by putting an edge \(ij\) when the mutual Legendre symbol of \(q_i,q_j\) is \(-1\). These edges are well-defined by reciprocity. Let \(c(G)\) be the number of connected components, including isolated vertices.

**Unpadded law.** The arithmetic degree-one localization kernel has dimension
\[
                        \binom n2-n+c(G).
\]
In the iterated relative natural density over primes \(q_i\equiv1\bmod8\) (the last cutoff goes to infinity first), \(G\) has the independent fair-edge random graph law. Thus the kernel dimension is exactly a shifted component-count random variable. These are finite coefficient obstructions, not a computation of the geometric repair square.

**Padded law.** For a transitive padding orbit \(E/H\), let
\[
  U_H=\{i:\deg_G(i)>0,\ \langle e_i,\sum_{j\sim i}e_j\rangle\subseteq H\},
\]
and let \(c_H\) count the nontrivial components of \(G\) contained wholly in \(U_H\). The padded kernel has dimension
\[
                        \binom{\dim H}{2}-|U_H|+c_H.
\]
Each additional padding orbit contributes its own summand, as in the general padding theorem. No coordinate condition on \(H\) is needed for this formula.

## 1. From local bivectors to graph incidence

At a ramified prime \(q_i\), inertia is \(e_i\) and a representative for unramified Frobenius is \(\sum_{j\sim i}e_j\). All other finite decomposition images are cyclic. At 2 the extension splits because every \(q_i\equiv1\bmod8\), and over the reals it splits by positivity. The bivector from \(q_i\) is
\[
               b_i=\sum_{j\sim i} e_i\wedge e_j.
\]
In the edge-coordinate subspace of \(\bigwedge^2 E\), the coefficient on edge \(ij\) of \(\sum_i z_i b_i\) is \(z_i+z_j\). Its vanishing means \(z\) is constant on each connected component. Thus the span has rank \(n-c(G)\), proving the unpadded formula by the exterior test. This is the incidence rank, not the rank of the adjacency matrix.

For padding by \(E/H\), a nonzero local bivector contributes only when its whole two-plane lies inside \(H\). Otherwise the intersection has dimension at most one and its exterior square is zero. The surviving row set is exactly \(U_H\). Relations between those rows are the component-constant assignments with support contained in \(U_H\), so they have dimension \(c_H\). Since \(\bigwedge^2 H\to\bigwedge^2 E\) is injective, the rank calculation proves the padded formula as well.

## 2. Distribution and one closed padded generating function

After fixing earlier primes, each possible vector of Legendre signs for the new prime has relative density \(2^{-k}\) when there are \(k\) old primes, by CRT and Dirichlet. Iterating the limits gives the fair-edge law; this does not assert a uniform approximation in simultaneous growing cutoffs. At \(n=4\) the probabilities of unpadded kernel dimensions \(3,4,5,6\) are respectively \(38/64,19/64,6/64,1/64\). The four component counts come, respectively, from 38 connected graphs, 16 graphs with an isolated vertex and a connected triple plus 3 double edges, 6 one-edge graphs, and the empty graph.

For a coordinate stabilizer \(H=\langle e_i:i\in S\rangle\), condition on the induced graph \(G[S]\). A vertex non-isolated in \(G[S]\) belongs to \(U_H\) exactly when it has no cross-edge to the complement. This is an independent Bernoulli choice per such vertex with probability \(\theta=2^{-(n-|S|)}\). An isolated vertex of \(G[S]\) never contributes: cross-edges would put its local two-plane outside \(H\), and with no cross-edges its bivector is zero. An entire component of \(G\) can lie in \(U_H\) exactly when a nontrivial component of \(G[S]\) is fully selected. If such a component of \(G[S]\) has \(s\) vertices, its rank contribution is the selected count except that a full selection contributes \(s-1\). Consequently the conditional probability-generating function for the **rank removed** from \(\bigwedge^2 H\) is
\[
          \prod_{\substack{C\text{ component of }G[S]\\s=|C|\ge2}}
          \big[(1-\theta+\theta z)^s+\theta^s(z^{s-1}-z^s)\big].
\]
This determines the full padded kernel law by reflection about \(\binom{|S|}2\) and averaging over \(G[S]\).

For example let \(H=\langle e_1,e_2\rangle\) and \(n\ge2\). The sole alternating coefficient is detected exactly when the edge \(12\) is present and at least one of its endpoints has no neighbor outside \(S\). Its kernel dimension is therefore zero with relative density \(\tfrac12(2\theta-\theta^2)\), where \(\theta=2^{-(n-2)}\); it is one at all remaining tuples. This uses both endpoint rows but counts the common edge only once.

Compare the original [Erdős–Rényi random graph paper](https://snap.stanford.edu/class/cs224w-readings/erdos59random.pdf) for graph-component laws. Here the graph is imposed by arithmetic reciprocity, not chosen as a model approximation.
