# Exact count and all one-arc responses in almost-linear work per subset

Proof and finite replay. Companion to the
[strong-tournament permanent reduction](../tournament_count_permanent_eth_20261130/README.md).
Fast bounds are field-operation counts, not measured Python performance.

## 1. One batched operation per subset layer

For adjacency A let F[S,u] count Hamilton words on S ending at u,
zero off S. Set F[{u},u]=1. On layer k place the rows F[S,*],
|S|=k, in a matrix R. For v outside S,

    F[S union {v},v] = (R A)[S,v].

The unique predecessor of a state (S',v) is S'\{v}, so this is
assignment, not a further sum over predecessor subsets. The final
row sum is H. Applying the same recipe to A transpose gives G[S,v],
the number starting at v. The batching is the ordinary-arithmetic analogue of [Stoian's min-plus TSP batching](https://arxiv.org/abs/2405.03018). The recurrence works over Q, and with
weights or modulo a chosen characteristic in the corresponding ring.

Square blocks of n rows give O_epsilon(2^n n^(5/4+epsilon)) field
operations using the 9/4 algorithm, with polynomial lower-order terms.
The [reported and formalized rectangular exponents](https://github.com/openai/math/blob/main/lean/docs/379.md)
give a stronger consequence. For a fixed integer b>=1 their exponent
for n^b-by-n times n-by-n, and for the cyclically permuted
n-by-n^b times n-by-n^b transposed, is

    omega(b,1,1) = b+1+1/(4b).

Block by n^b instead. The total number of full or padded blocks is
O(2^n/n^b+n); summing the matrix costs gives the exponential term
O_epsilon(2^n n^(1+1/(4b)+epsilon)), plus a polynomial in n
for fixed b. Reading and writing the table costs O(n 2^n).
For each fixed delta>0 take b sufficiently large and then fix the
exponent slack. Thus the whole table and exact H cost
**O_delta(2^n n^(1+delta))** arithmetic operations over Q, for every
delta>0. This approaches the cost of writing the chosen table,
not a lower bound for any method computing just the answer.
Exact bit costs and practical cutoffs are distinct questions.

## 2. Compute every reversal without rerunning the DP

A final product contracts the first and second tables:

    C[u,v] = sum_(S subset V) F[S,u] G[V minus S,v].

This is F^T times the complement-row permutation of G. Blocking its
large middle dimension gives exactly the same rectangular exponent.
C[u,v] counts disjoint prefix/suffix pairs with join u->v whether
or not that arc currently exists. A pair uses no other occurrence
of the unordered pair {u,v}: the endpoints are on opposite sides.
If u->v is currently present, all words unaffected by the flip
cancel, and the change in H is literally

    Delta_(u->v) = C[v,u] - C[u,v].

This is also the signed derivative for the orientation variable
with complementary reverse weight. One scan returns every exact +2
exit, or any prescribed neighbouring H. It does not solve the inverse
problem of finding a base tournament or of composing simultaneous edits.
Each row and column has an independent conservation test:

    sum_v A[u,v] C[u,v] = H-F[V,u],
    sum_v A[v,u] C[v,u] = H-G[V,u].

Each path contributes one outgoing arc at u exactly when u is
not its last vertex, and analogously at its start. The total over
present arcs is therefore (n-1)H. Replay independently checked all
10,240 order-five labeled flips (1,800 are +2); the included Python
uses elementary matrix multiplication as a reference backend, not
a practical implementation of the rectangular exponent.

## 3. The marked problem does have a linear-variable #SAT compiler

In the [marked gluing construction](../tournament_marked_gluing_language_20261129/README.md),
use one selection bit per marked row. Conflicting rows forbid
both selections by a 2-CNF clause. At most one per table is already
imposed by its conflicts; at least one is imposed using prefix OR
variables defined by equivalences (each equivalence becomes clauses
of width at most 3) and a final unit clause. Each selected bit-vector
has a unique extension to these auxiliary bits. The number of
variables is O(number of marked rows); scope does not depend on
the number of forbidden pairs. For a weighted marked pack at
fugacity 2, add one free color bit per selected row and force it
to zero on an unselected row, using a single implication each.
Use the table constraint only if exactly one row per table is wanted.

Thus the [fixed-width #SAT theorem](https://github.com/openai/math/blob/main/lean/docs/378.md)
gives time subexponential in the number of marks, with polynomial
input overhead, on these explicit marked instances. In the private
gate construction this is also subexponential in host order, since
every mark has two private vertices. This is not ordinary H.

Conversely the exact-one-per-table count is parsimoniously #P-hard.
Take fixed-width #3SAT, split a variable into one copy per occurrence
and impose directed cyclic implications forcing all copies equal,
with unique extension from each original value. Variables absent
from a declared input may be removed with their trivial powers of
two accounted for; for a strictly parsimonious reduction work with
formulas whose variables all occur. Each copy occurs in at most
three clauses. For each clause form a table of its satisfying local
assignments. There are O(1) rows per clause and each row conflicts
with O(1) others, since occurrence is bounded and table width is
constant. Select one global-compatible row per clause; the selections
are bijective with assignments. Compiling each conflict as one
shared tournament site and including the private gates uses only
O(formula length) vertices and the same bijection. This yields the
marked decision NP-hardness as well. It does not transfer either
claim to ordinary existence of a Hamilton word, which is easy.

The ordinary direct parsimonious route has the size obstruction in
the companion note: some ordinary H need Omega(n log n) Boolean
variables; the marked compiler works in part because its output
count has O(number of marks) bits.

## 4. Sharper binary inverse size

The companion log bound can be taken to be 3 log_3 h for attainable
h>1. Delete singleton strong components. A size-three strong
component has height 3, and for s>=4,
[Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)
gives H_i>=5^((s-1)/3)>=3^(s/3): 5^3>=3^4 at s=4 and the ratio
grows thereafter. Multiplying component heights gives the size
bound. Binary spectrum membership is therefore in NP with a
C_=P oracle; test H(T)-h=0 as a GapP zero test after guessing the
log-size board. This does not assert ordinary NP membership, or
difficulty of the unbounded spectrum if Chan–Pak is true.

## Replay

Run python3 replay.py. Its matrix-product table is independently
checked against a mask-indexed scalar recurrence on all the specified
tournaments and all their one-arc neighbours.
