# The anchored tournament metric fixes all simple-cycle counts through length six

This explains the cutoff in the [interleaved order-27 census](https://github.com/eliottcassidy2000/math/blob/d6fd9244f1cef6dcc0c915c898a57154e9a4a78d/research/circulant-27-interleaved-metric-fibers-simple-cycle-separation.md): it cannot split before length seven, not merely because no examples of that kind appeared in the search. In fact the following works for **all regular tournaments** with the same labelled anchored simplex Gram matrix; circulant is not needed.

Write S for the signed skew tournament matrix, A=(J−I+S)/2 for adjacency, and C_l for the number of unrooted directed simple l-cycles (count each oriented cyclic ordering once). Let t_v be the number of directed triangles through v and t_e the number through arc e. Then in every tournament
```
6 C_6 = tr(A^6) − 3 Σ_v t_v² + 6 C_3 + 6 Σ_e binom(t_e,2).
```
For lengths 3 through 5, every closed walk is simple: any repeated vertex would split it into two closed pieces of length at least three.

**Closed length-six walks.** Each nonsimple walk splits at a repeated vertex into two directed triangles. The ordered centered pairs counted by Σ_v t_v² fall into three types. A repeated copy of one triangle contributes 3 rooted walks and 3 ordered centered pairs. Two distinct triangles sharing exactly one vertex produce one cyclic word of period six, hence 6 rooted walks but only 2 ordered centered pairs (two orders at the common vertex). Two distinct triangles sharing two vertices necessarily share their common oriented edge. They again produce one cyclic word of period six: rotate into the shared edge, then take the two 2-edge returns in turn. They contribute 6 rooted walks but 4 ordered centered pairs, now at either endpoint. Distinct triangles cannot share all three vertices. The identities of the two triangles do not depend on which repeated vertex is used: in the two-vertex case the split just moves between the endpoints of their shared edge. Thus multiply Σ t_v² by 3 and subtract 6 for each repeated-triangle class and for each unordered pair sharing an edge. This gives exactly the contamination of tr(A^6) in the formula.

**What the metric reads.** The anchored simplex Gram matrix is (I+S)(I+S)ᵀ=I−S², so fixes S². In a regular tournament S1=0; on the constant line A has eigenvalue d=(n−1)/2 and on its complement A=(−I+S)/2. Odd powers of S have zero trace, so the traces of all powers of A are functions of S² and n. Every t_v equals d(d+1)/2: count arcs from its d out-neighbors to its d in-neighbors, subtracting the internal arcs of the out-neighbor set from their total outdegrees. In particular C₃ is fixed. For an oriented arc v→w,
```
t_e = (A²)_(w,v) = [n + (S²)_(v,w)]/4.
```
Here A²=((n−2)J+I−2S+S²)/4, and S_(w,v)=−1. The expression on the right depends only on the unordered pair and the metric. All terms in the six-cycle formula are therefore metric invariants. In particular the available seven-cycle split on a pair of interleaved 27-vertex charts is at the earliest possible length, even in the larger class of regular tournament simplex metrics.

The same complement of the unit baseline is a nontrivial cycle observable; this proof does not say that the entire simple-cycle profile, Hamiltonian-path count, or arbitrary frieze seam is fixed.
