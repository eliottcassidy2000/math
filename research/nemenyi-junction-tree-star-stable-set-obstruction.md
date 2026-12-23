# Branching junction trees realize arbitrary stable-set obstructions

The [junction-PATH rounding theorem](https://github.com/eliottcassidy2000/math/commit/b30c444d361a2241a52b1352cc47af814bffec41) proved integrality for the allowed divisor staircases of two-prime clocks. Can running intersection on an arbitrary junction TREE replace the path? No. Even a star with one central clique has a face isomorphic to the clique-inequality relaxation of any graph's stable-set polytope.

## Construction

Fix a finite simple graph H with vertex set 1,...,m. For each nonedge {i,j} create a central binary variable c_ij. For each vertex i create a private binary variable x_i. Central clique consists of all c variables; leaf clique i consists of x_i and the separator S_i={c_ij: {i,j} a nonedge}. For every central variable its cliques form a connected star, so this is a genuine join tree.

Define a distinguished pattern a_i on S_i by assigning opposite bits to the two ends of each nonedge, e.g. smaller vertex demands zero and larger vertex demands one. Its cylinder is E_i={x_i=1 and c|S_i=a_i}. A collection of cylinders has a common assignment exactly when its vertex set is a clique in H: nonadjacent vertices disagree on their shared central bit; adjacent vertices impose no contradictory constraints, and consistency of all partial assignments follows from pairwise consistency. Private bits are independent.

Consider the [0,1]-valued functions on the full binary assignment space which are sums of arbitrary clique functions. Impose the zero-face constraints: f=0 when all private x's vanish, and f=0 when exactly private x_i=1 but c|S_i≠a_i. This is a face of the box-constrained clique-sum polytope (each is a lower-bound equality).

**Exact dictionary.** Every function on that face has form f=Σ_i w_i 1_(E_i) with 0≤w_i≤1. Proof: subtract the all-private-zero value, which is zero for every central assignment. In a clique decomposition the central term cancels and the ith leaf contribution becomes its difference between x_i=1 and x_i=0, a function only of S_i. The named single-leaf tests force this function to vanish off a_i and equal a constant w_i on a_i. Conversely any such weighted cylinder sum lies in the clique space and satisfies the zero-face equalities. The requirement f≤1 is then exactly Σ_{i∈C}w_i≤1 for every clique C in H, because the activated cylinders form a clique and every clique can be activated by an assignment. No other inequalities are needed.

Binary functions in this face correspond exactly to w∈{0,1}^m choosing an independent set of H, since single-leaf assignments expose each weight, and no clique may have two selected vertices. Hence the convex hull of binary functions is the stable-set polytope; the real gray face is its clique relaxation.

For H=C5 take w_i=1/2 at all five leaves. Every active clique has ≤2 vertices, so f≤1. It cannot be in the binary convex hull, since every binary solution chooses at most two vertices while Σw=5/2. This is a literal pentagon/odd-cycle obstruction despite a join tree. General odd cycles yield the analogous half-vector gap. If the primal graph of cylinder compatibility is perfect the clique constraints suffice for this particular face; that does not prove integrality of the entire star clique-sum polytope.

This construction is pure combinatorics and makes no cryptographic or prime-gap claim. The general junction-path theorem remains valid; the branching extension is false because compatibility choices between different separator branches can create odd-cycle frustration. To translate this back to a *divisor* clock one must additionally realize the star clique family as maximal allowed divisor digit sets; arbitrary stars need not arise from the numerical period-downset. That is a separate structural question.

Roots: Mac Lane pentagon versus linear reassociation path, degree-two Moore odd cycles versus branching structures, and the prior Erdős #151 named selector/cut-polytope work. A binary tournament-like compatibility relation becomes an exact computational-complexity obstruction in the arithmetic tensor relaxation.
