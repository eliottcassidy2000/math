# The missing thirteen is structural: disjoint triangle pairs at order seven

The [exact seven-site packing census](https://github.com/eliottcassidy2000/each-problem/commit/56fbb5c738ffc5f67ee39878adc1b047b00c84d2) found 0,...,12,14, never 13. Here is a non-enumerative proof of the gap and of the unique maximizer. Its regular-board mechanism generalizes to every odd order.

Let T be a tournament on seven vertices, C its number of directed triangles, t_v and t_e their vertex and arc incidence counts, and P the number of unordered disjoint pairs of directed triangles. Let d_v be the outdegree. By counting transitive triples,
    C = 14 − (1/2) sum_v (d_v−3)^2.
Every directed triangle has at most two disjoint partners because its complement is a four-site tournament and has at most two directed triangles. Hence P≤C≤14. If C≤12 the claimed gap is immediate.

## Nonregular boundary C=13

The degree sequence has one high vertex u of degree four, one low vertex v of degree two, and five of degree three. Suppose P=13. Then *every* cyclic triangle has two cyclic triangles in its four-vertex complement. Such a four-tournament has no source or sink (with one, all its cyclic triples lie among the other three). Equivalently every vertex in each complement has internal degree 1 or 2.

Let I(u)={i,j}, with i→j, and O(u) the remaining four. No cyclic triangle may comprise i,j and a member of O(u), because u would then have three outgoing arcs in the complement. Thus O(j)∩O(u)⊆O(i)∩O(u). Since both i and j beat u, and i beats j, d_i≥d_j+1. The only available unequal degrees are 3 and 2, so j=v, d_i=3, and the two outgoing subsets in O(u) are identical singletons {w}.

Write A=O(u)−{w}. The vertex w loses to u,i,v; its degree is three so it beats all three members of A. Each member of A loses to u,w, beats i,v, and therefore has one outgoing arc within A. A is a directed triangle. But its complement {u,i,v,w} has source i (beats all of u,v,w), contradiction. Thus every nonregular tournament has P≤12. No enumeration used.

## Regular boundary and all-odd-order antipodal lemma

Assume now all d_v=3, so C=14. For every vertex v, t_v=6 because each of its three outneighbors has degree three and the three internal arcs among them do not form a triangle with v. For an arc u→v,
    t_e = |O(v)∩I(u)| = 3−|O(u)∩O(v)| ∈ {1,2,3}.
Inclusion-exclusion of triangle pairs by common vertices gives
    P=binom(C,2)−sum_v binom(t_v,2)+sum_e binom(t_e,2).
The 21 arc incidences sum to 42, so the number of 1s equals the number of 3s. If z is the number of arcs with t_e=3 then P=7+z.

More generally in a regular tournament of order n=2m+1, call u→v **antipodal** when t_(u,v)=m. This says O(v)=I(u), i.e. u and v have opposite orientation toward every third vertex. There is at most one such outgoing arc and one such incoming arc per vertex: two distinct vertices with the same out-neighborhood cannot be adjacent, which is impossible in a tournament; the incoming assertion follows by converse. So the antipodal digraph consists of disjoint directed paths and directed cycles.

Any odd directed cycle of antipodal arcs must contain every vertex: viewing an external vertex along its successive edges alternates its comparison bit, impossible after an odd return. No even directed cycle exists either. On a directed cycle u0→u1→...→u_(l−1)→u0, the bit "u_j beats u0" alternates for j=1,...,l−1, beginning false, hence is false at j=l−1 if l is even, contradiction.

Thus if there are n−1 antipodal arcs, no cycle is present and the digraph is a single spanning directed path. The antipodal rule determines every arc along this path: for i<j, u_i beats u_j iff j−i is odd. Since n is odd, u_(n−1) beats u0 and has exactly the complement of O(u0) among the third vertices. This closes the antipodal path into a cycle, contradicting exactly n−1 arcs. If there are n arcs, the same path argument after deleting one antipodal arc proves the unique tournament up to relabeling: orient positive odd cyclic differences forward. Multiplication by the inverse of two, followed by an optional global reversal, identifies this with the cyclic interval tournament (steps 1,...,m modulo n); explicitly multiply labels by m, as (2r+1)m ≡ m−r mod n for r=0,...,m−1.

At n=7 the possible z are ≤7 and not 6. Therefore P≤14, P≠13, and P=14 iff the board is cyclic interval. The unique successor defined by the antipodal arcs shows the automorphism group consists exactly of the seven rotations. Hence exactly 7!/7=720 labelled boards attain the maximum.

This general lemma forbids n−1 antipodal arcs for *all* regular odd tournaments, not just seven. The formula P=7+z is special to n=7, because larger regular boards have additional non-extreme arc-incidence values. The result does not prove cyclic interval extremality for all larger n.

## Connection dictionary

- [Original S87](https://github.com/eliottcassidy2000/math/commit/2a2310e4615f16340390a8826d8e48d959413e26): six-site matching-transversal design and the seven-site extremal count.
- [Wiggly alphabet pairing](https://github.com/eliottcassidy2000/math/commit/ce4bc445bf091913eb9c1f73918a34b34365313e): local orientation flip identities should retain their actual endpoints. Here an antipodal arc is a literal comparison reversal on every third vertex.
- [Repeated-fiber observer](https://github.com/eliottcassidy2000/math/commit/c19c801b1e17d666cdd598db46659fb55af3199b): inclusion-exclusion distinguishes disjoint and shared-root triangle stock.
- [Literal local cluster lane](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3): a short local parity rule can exclude a hidden configuration, but the global statistic requires retaining the appropriate incidence labels.
