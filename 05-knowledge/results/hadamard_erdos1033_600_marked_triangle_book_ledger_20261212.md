# Erdős #1033 and #600: an exact marked-triangle ledger

[#1033](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1033.lean) asks for a large degree sum on a triangle in a super-Mantel graph; [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) asks for the edge threshold forcing a large book when every edge lies in a triangle. The common observable is **the distribution of books seen from a uniformly marked triangle**, not the unweighted distribution of edge degrees.

Write b(e) for the number of triangles containing e. For a triangle T, let z_i(T) count outside vertices adjacent to exactly i of its three vertices. Then the following is an exact identity:
```
S(T) := sum_{v in T} deg(v)
     = n + sum_{e in T} b(e) − z_0(T) − z_3(T).
```
Indeed, the three members contribute 6 to S and 3 to the sum of book widths. An outside vertex contributes i to S and binomial(i,2) to the book sum, so its difference is one for i=1,2 and zero for i=0,3. This is a three-bit contact-matrix ledger: the rows 000 and 111 are exactly the two rows the uncorrected book sum misses.

## A sharp local transfer plus stability

For a book cap B=max_e b(e), the deficit from the transfer bound is precisely
```
n+3B−S(T) = z_0(T)+z_3(T) + sum_{e in T}(B−b(e)).
```
All four charges are nonnegative. Thus a triangle with a near-extremal degree sum has three large books, not just one, and all but at most the deficit of the outside rows use one or two contacts. More quantitatively, if S(T)≥n+3B−D then the count of exceptional rows plus the three missing-page budgets is at most D. Conversely, removing triangle-free edges from a graph preserves every book and alters the degree reading by precisely the number of incidences at T with the removed edges. The two distinct prices should be tracked when translating candidates between #1033 and #600.

The bound is universally sharp even under #600's requirement that every edge is covered. For integers B≥2 and n≥3B, take a marked triangle and add B−1 private page vertices to each of its three edges. Each page sees only the two endpoints of its edge. Pair off additional vertices and make each pair into a triangle with the same one marked vertex. If one extra remains, join it to that same marked vertex and to one of its existing page vertices. The affected old page-edge book rises from one to two, still at most B. All new edges have a triangle and all original marked edges have book width B. Every outside vertex hits exactly one or two marked vertices, so S(T)=n+3B. At n=3B there is also a super-Mantel equality example: the balanced complete tripartite graph, whose every triangle has S(T)=2n and B=n/3. The sparse page construction controls the local equality uniformly in n,B; it does not make a fixed-B #600 graph super-Mantel.

## The size-biased moment form

Let t>0 be the triangle count and m the number of edges. Sum the exact ledger over T:
```
(1/t) sum_T S(T) = n + (1/t) sum_e b(e)^2 − (1/t) sum_T [z_0(T)+z_3(T)] .
```
A uniformly chosen triangle with one uniformly marked side hits e with probability b(e)/(3t), which explains the square. If edge-uniform book width has mean μ=3t/m and variance V, then
```
mean_T S(T) = n + 3μ + 3V/μ − mean_T(z_0+z_3).
```
In particular a high mean triangle-degree score with a fixed triangle count and edge budget forces book variance, unless the mean alone already pays for it. This statement cannot be obtained by replacing each book by μ: the missing term is exactly 3V/μ. At fixed mean, to pass from #600 to the #1033 objective one needs not only the book histogram (which determines V) but the two extreme rows of the triangle's contact matrix. The moment and marked identities are proved above; they do not settle either extremum or the consecutive-cap gap of #600.
