# A common balancing lemma for Erdős #600 and #1033

Start with independent vertex parts of sizes n_i. For each pair of parts the
bipartite block is empty, complete, or carries a specified positive edge count
m_ij. Assume the partially filled blocks form a matching on the part indices.
The butterfly in Wouter CvB's [#1033 construction](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf)
has this property: ac and de are the two partial blocks. The two problem
statements are [#600](https://www.erdosproblems.com/600) and
[#1033](https://www.erdosproblems.com/1033).

**Exact finite book and coverage optimization (#600).** On a partial edge ij
the book size (common-neighbor count) is constant: sum the sizes of the
common complete neighboring parts. On a complete edge xy between i and j,
the book size is that same constant plus a function of x plus a function of
y. Each function is either zero or the degree towards the unique partial
neighbor of its part, and is included only if the other part connects
completely to that neighbor. No third part can be partial to both i and j.
Since all pairs xy occur, maxima and minima of the two terms are attained
independently. For a partial block of size m with sides a,b, its maximum
degree on the a-side is at least ceil(m/a) and its minimum at most floor(m/a).
These are attainable simultaneously on both sides: give consecutive rows
lengths floor(m/a) or ceil(m/a), and assign each row a consecutive cyclic
interval of columns starting where the previous row ended. Each row uses
at most b columns and the total m consecutive positions balance columns.

Thus, for *every* populated block simultaneously, balancing minimizes its
largest book and maximizes its smallest. In particular the same construction
optimizes max book subject to every edge in a triangle, or proves infeasibility
for the specified sizes and block counts. The proof applies with no
asymptotics. Exhausted the 1,024 binary fills of the butterfly with part
sizes (2,2,3,2,2), grouped by the 35 choices of the two edge counts; every
group attained both extremal formulas simultaneously.

**Triangle degree sum (#1033).** Write d_i for the mean degree on part i.
For a support triangle with all blocks complete, a uniform independent
choice of vertices gives mean sum d_i+d_j+d_k. For a triangle with a
partial block ij, sample one uniform edge of that block and one uniform
vertex of the third part. If X is the degree in the partial block of a
uniform vertex of i, the endpoint obtained by sampling a uniform edge sees
mean E[X²]/E[X]. All other neighbors of that endpoint contribute a constant,
by the matching assumption. Hence the triangle mean is exactly

    d_i+d_j+d_k + Var(X)/E[X] + Var(Y)/E[Y],

where Y is the analogous variable on j. Therefore every fill has maximum
at least the maximum of d_i+d_j+d_k over support triangles. The balanced
fill has maximum at most that expression plus 3, since degrees round up
by less than one. If partial blocks are biregular, equality holds.
Balancing therefore gives both the exact book/coverage optimum and the
asymptotic triangle-degree optimum for this entire template class. There
is an explicit penalty for imposing uneven degrees on a partial block
that appears in triangles.

Scope: for #600 this does not compare successive global extremal
thresholds. In particular it does not imply bounded-book constructions
at density > 1/4. For #1033 it neither establishes the globally extremal
template nor certifies a numerical optimization of the butterfly parameters.
Allowing two partial blocks to share a part introduces covariance in the
triangle-degree calculation and shared-neighbor terms in the book formulas.
That is the first case this reduction does not optimize.
