# Normalized Hall and a Pfaffian escape for long signed rims

2026-12-22. Extension of [weighted boundary Hall](https://github.com/eliottcassidy2000/math/blob/ba32960b2f341a04ff5021881bfe7f44608ce703/research/weil-erdos151-weighted-boundary-hall-and-bipartite-local-cubic-sinks.md), using the exact signed light-tree boundary kernel independently developed by Heraclitus and the matching/even-circuit route of Neményi. This is a sufficient criterion for Erdős #151, not a general proof.

## Theorem
After light elimination, delete tautological clauses containing complementary copies of one variable and collapse repeated same-sign literals. Write d(C) for the resulting number of distinct variables in clause C. Suppose d(C)>=2 and every variable v satisfies

   w(v) = sum_{C containing v} 1/d(C) <= 1.

If every tight connected incidence component has all d(C)>=4, the signed NAE system is satisfiable. More generally it suffices that each tight component be non-Pfaffian as a bipartite graph (or that its actual literal signing is not determinant-extremal). This extends the escape criterion beyond literal cubic kernels; mixed arities may require separate tests.

## Proof
Give each clause one unit of mass divided equally among its distinct variables. For every set S of clauses, |S| <= |N(S)|. Hall gives a matching saturating the clauses. If equality occurs, every variable in N(S) has load exactly one and no incident clause outside S, so S and N(S) are a union of connected components. Thus a connected nontight component has strict Hall on every nonempty subset.

In the matching representation each matched variable represents one clause. Make a directed arc from it to every other variable in its clause; arc gain is 1+s_rep+s_other in F2, where literal sign s=1 denotes negation. Satisfy one arc per representative by imposing x_rep+x_other= gain. This guarantees the corresponding NAE clause. Free variables are sinks. In a strict Hall component, every representative can reach a free variable: otherwise the unreachable set is closed under all outgoing arcs and the corresponding clauses have exactly that set as their neighborhood, contradicting strict Hall. Pick shortest paths to free variables and assign backwards.

In a tight connected component all variable loads are one. The normalized incidence weights form a doubly stochastic square matrix with positive entries on exactly the incidence edges, so by Birkhoff decomposition every edge extends to a perfect matching. Consequently the representative digraph is strongly connected: any proper nonempty closed set would give a tight Hall subset and disconnect the incidence graph.

Sign the incidence matrix by (-1)^s. If different perfect matchings contribute opposite determinant signs, compare one of opposite sign to the chosen representative matching. Their symmetric difference is a union of alternating cycles. On a cycle with k representatives the ratio of determinant term signs is (-1)^(k-1+sum(s_rep+s_other)). Since the total ratio is negative, at least one cycle has negative ratio. Its corresponding directed cycle has total gain zero, precisely because k+sum(s_rep+s_other) is even. Assign values consistently around that cycle, then choose paths to it and assign backwards. This satisfies every clause.

For the all-long case, all clause degrees are at least 4; since each incidence contributes at most 1/4 to a variable's unit load, its degree is at least 4 as well. Thomassen's degree theorem excludes a Pfaffian matching-covered simple bipartite graph of minimum degree >=4. See [Funk–Jackson–Labbate–Sheehan, Det-extremal cubic bipartite graphs, introduction and reference 12](https://webspace.maths.qmul.ac.uk/b.jackson/detext.pdf). Hence every literal signing admits opposite determinant terms. The preceding argument supplies the solution.

## What is and is not new
The normalized distinct-name load is intentionally different from occurrence-weight Hall: repeating a literal cannot provide another variable. The result can allow heavy use well above three where clauses have long rims, for example a balanced four-regular signed incidence system. It does not claim every graph triangle kernel satisfies that load condition. For the motivating clique transversal problem, a triangle edge selector remains sufficient but not necessary, and Folkman graph obstructions prevent a universal selector argument. Hardy's stronger structural cubic-literal result and the all-long criterion apply to different components; the mixed saturated cases are the next target.

The key structural bridge is an exact equivalence between the sign of an alternating matching cycle and the consistency of a one-witness-per-clause parity cycle. This transfers determinant cancellation into a Boolean coloring certificate without comparing the magnitudes of the two determinants.
