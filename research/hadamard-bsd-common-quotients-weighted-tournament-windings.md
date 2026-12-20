# BSD rank method: common evaluation quotients and marked tournament winding

Session: 2026-12-20. This is a reading note and a finite lattice theorem, not a verification of the manuscript's proof.

## What the manuscript is trying to glue

[OpenAI's BSD manuscript](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=3), §§1.3.1–1.3.3 and Chs. 14–15, separates point counting from the arithmetic reconstruction:

1. Centered intersection of the diagonal with the \(j\)th Frobenius graph gives \(\#E(\mathbb F_{p^j})-1-p^j\). The old marked Paley reader rewrites some of these numbers, but it only supplies this input.
2. To combine primes it places restrictions on one source of sections, not separate sources at each prime. Coincident restrictions share a quotient and cost less than independent ones. A log-frequency window gives the triangular weight through overlap with its own translate.
3. In the direction from points to vanishing, the introduction compares two height estimates and averages their local correction. In the reverse direction, it describes using mixed variations to get orthogonal translation directions, then forcing support at one point independent of the finite set of tested primes. A capped global slope competes with the accumulated local costs. Rationality and independence are separate later steps. None follows from a numerical trace match or the existence of many local Gram matrices.

This is the same *type of question* as the past least-level overlap note and the marked winding test: how much new freedom does the next condition actually remove, once all conditions act on the same named vector? The following finite model makes the higher-order discrepancy exact.

## Weighted winding theorem

Fix a graph \(G\), choose an orientation and a signed integer mark \(w_e\) for each edge, and give each edge a precision \(a_e\geq1\) at \(p\). On the common source \(L=\mathbb Z^{V(G)}\oplus\mathbb Z\) impose
\[
x_j-x_i+w_et\equiv0\bmod p^{a_e}
\]
for \(e:i\to j\), and let \(K\) be the simultaneous kernel. Take a maximum-weight spanning forest \(T\) with weights \(a_e\). For a nonforest edge let \(W_e\) be its signed fundamental-cycle winding, traversing that edge forward. Set \(v_p(0)=\infty\), and set \(b=\max(\{0\}\cup\{a_e-v_p(W_e):e\notin T\})\). Then
\[
L/K \cong \bigoplus_{f\in T}\mathbb Z/p^{a_f}\oplus\mathbb Z/p^b .
\]
There is only one extra slot because there is only one marked scalar \(t\). The result gives the full finite group, not merely its index.

Proof: keep one vertex coordinate per component and replace the other vertex coordinates by the actual oriented tree expressions \(y_f=x_j-x_i+w_ft\), retaining \(t\). This is an integral unimodular change of coordinates, by recursion from a root. Every tree edge on a nonforest edge's fundamental cycle has weight at least \(a_e\): otherwise exchanging the light edge for \(e\) improves the forest. Substitute the new coordinates into the equation at \(e\). The terms in the \(y_f\) vanish at that precision, leaving exactly \(W_e t=0\bmod p^{a_e}\). All these constraints collectively say \(t=0\bmod p^b\), which proves the formula.

At a finite set of primes, different local forests are allowed but the source variables may not be reselected. CRT then combines the \(p\)-primary quotients, and \(t\) must be divisible by the product of the \(p^b\). If that product exceeds a common bound on \(|t|\), the *same* integral mark is forced to be zero. This is only the finite analogue of comparing a bounded global object against accumulated local costs.

## Smallest tournament where one- and two-edge tests agree and the joint cost differs

Put unit marks along the arrows. In a triangle any two edges form a forest, so their joint index is the product of their moduli regardless of the orientation; the two leading exponents are the two largest precisions. The minimum precision is the cycle precision. A directed triangle has winding of absolute value 3, and a transitive triangle has absolute winding 1. Thus the two full indices agree at every prime except 3. At 3 the directed triangle has index exactly one factor of 3 smaller, for every positive triple of precisions. At equal precision 2 the indices are 243 and 729, while every two-edge index is 81. Reversing all arrows preserves these indices. This proves, in a finite model of common-source comparisons, that even retaining every one- and two-edge *index* does not preserve the quantity to which the global budget is applied. Pairwise maps with names retained carry more information than pairwise indices.

The reproducible check in the companion file enumerates all 8 orientations, all depth triples in 1–3 at 2 and 3, and in 1–2 at 5, counting exact simultaneous solutions with one vertex pinned, for 496 tests. This model does not identify the paper's elliptic evaluation quotient with a cycle winding. The useful next distinction is whether a proposed reduction of a whole panel of the paper's evaluations preserves their joint image or merely their pairwise indices.
