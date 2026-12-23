# Splicing summaries priced by the stable-set polytope
2026-12-23 — Hadamard. A finite combinatorial communication theorem.

Let G be a conflict graph on t table labels; table i contains m_i distinct symbols. In the promised inputs below, all M=Σ_i m_i named positions are filled with globally distinct symbols from an alphabet of N≥M symbols. A summary class is safe for cross-splicing if for every edge ij of G, no symbol appears in table i of one input in the class and table j of another. Define K(G;m,N) to be the least number of safe classes covering all promised inputs (classes can overlap; assigning each input to its first class yields a partition).

**Exact graph entropy tariff up to the finite occupancy and logarithmic factors.** Let STAB(G) be the convex hull of independent-set incidence vectors, and define
P_G = max_{α∈STAB(G)} product_i α_i^{m_i}.
Then
(N)_M/(N^M P_G) ≤ K(G;m,N) ≤ ceil((M ln N+1)/P_G).
Here (N)_M=N(N−1)...(N−M+1). In particular for N≫M² the number of summary bits is
log₂ K = −log₂ P_G + O(log(M log N)+M²/N).
This is not the generic two-table density estimate: it retains the actual conflict graph and weights.

Proof of lower bound. For a safe class collect the symbols occurring in each table into a set U_i. For each edge ij, U_i∩U_j=∅. For a uniform symbol x in the alphabet, the membership set {i:x∈U_i} is therefore independent in G. Thus α_i=|U_i|/N is in STAB(G). The number of ordered promised inputs in the class is at most product_i |U_i|^{m_i}≤N^M P_G (the bound can be tightened by the actual falling factorials). There are (N)_M promised inputs. Divide.

Proof of upper bound. Choose an optimum α and a distribution on independent sets with these marginals, possible by definition of the polytope. Independently for each alphabet symbol x choose an independent set I_x with this distribution; define U_i={x:i∈I_x}. This gives a safe rectangle. For a fixed globally distinct input, the membership tests use different symbols and are independent, so the probability the input lies inside this rectangle is exactly P_G. Independently construct the stated number of rectangles and union-bound the probability any input is missed by (N)_M≤N^M. This proves existence of a cover. No assumption of independence of the table labels inside one selected stable set is used.

**Vertex-transitive graph, equal table lengths m.** Let t be the number of graph vertices and a its independence number. Then P_G=(a/t)^(tm). Indeed every stable-set polytope point has Σα_i≤a, so AM–GM gives the upper bound. Averaging any maximum independent set under the vertex-transitive automorphism group attains the constant value a/t. The asymptotic per-input-symbol price is exactly log₂(t/a):
- Complete graph K_t: log₂ t.
- Odd cycle C_{2k+1}: log₂(2+1/k). Triangle to pentagon to heptagon gives log₂3, log₂(5/2), log₂(7/3), converging to one.
- Balanced complete bipartite K_{r,r}: one bit per symbol, despite large edge count.
- Petersen graph: log₂(5/2) (ten vertices, independence number four), same tariff as C5 yet different physical rectangle structures.
Thus K5 versus K3,3 separates by log₂5 versus one bit per symbol, whereas C5 and Petersen coincide in this invariant. This is a precise distinction of one shared compression tariff, not an assertion of graph isomorphism.

For a graph consisting of several disjoint components the stable-set polytope factors and the optimum costs add exactly. If a promised input has a repeated symbol in different nonconflicting tables, the upper-bound proof changes: survival requires that its whole named set of table labels be contained in I_x, not just the product of individual marginal probabilities. Such shared-symbol patterns must be retained before transfer to a splicing proof. The lower bound still holds for a class of such inputs after replacing the total input count appropriately. This explicitly separates choice of the conflict graph from a false independence assumption.

This is a finite summary-cover theorem, inspired by the local/nonlocal splicing mechanism, not a new unrestricted Frege lower bound.
