# Cycle 103/223 — 000036: Equality-cut codegree fence for Erdős #151

Pinned 000036 title inspires sparse local constraints; independent graph mathematics. The preceding [all-cut theorem](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) showed kappa(G)>=Delta where Delta=R(3,b+1)−R(3,b), b=beta(G) for an inclusion-minimum #151 counterexample. We now limit the genuinely nonsingleton equality cuts via a Moore-style count of length-two paths, not an analogy based on the numerical value of a degree.

Suppose separator S has size k=Delta. From that theorem it either isolates a singleton or has exactly two connected sides with smaller safe mass r>=4, upper-extremal increment N(r)−N(r−1)=r+1, and total Ramsey slack exactly1. Let C be the smaller-mass side, n_C=N(r)−s, s∈{0,1}. Its internal safe mass with S excluded is f_C(empty)=r, and hence beta(C)<=r.

## Sparse regularity forced by the extremal gap
For any graph the whole open neighborhood of a vertex is safe: any clique contained in it extends by the vertex. Hence every degree in C is <=r. On the other hand v together with a safe set outside its closed neighborhood is safe in C. Because C is a smaller induced graph, beta(C)>=1+H(n_C−d_C(v)−1). Thus d_C(v)>=n_C−N(r−1)−1=r−s. Consequently the side is r-regular if s=0, and has degrees r−1,r if s=1.

Write D=max internal degree (either r or r−1). Minimum degree of the ambient graph is at least k, so each side vertex misses at most d_C(v) separator vertices. A globally maximal clique contained entirely in C must have the union of its missing-neighbor sets cover S; otherwise it extends by a separator vertex. In particular every such clique contains at least
```
ell=ceil(k/D)
```
vertices. Conversely we do NOT assume every clique of that size is maximal. Every subset of C with size>r contains some global maximal clique entirely in C, by definition of f_C(empty).

## Two exact local codegree inequalities
Case D=r. Choose any internal vertex x of degree r. Its neighborhood N_C(x) is safe of size r even for the original global maximal-clique constraints. Every nonneighbor y distinct from x must make N_C(x)∪{y} unsafe. A global maximal clique therein must contain y, and its other vertices are common neighbors of x,y. Thus their codegree is at least ell−1. Counting length-two paths from x to its n_C−r−1 nonneighbors gives
```
(n_C−r−1)(ell−1) <= r(r−1)−2e_C(N_C(x)).
```
This is a physical radius-two Moore-style bound with a compulsory common-neighbor multiplicity, minus actual triangles in the local neighborhood. In particular k<=r[1+floor(r(r−1)/(n_C−r−1))].

Case D=r−1. Necessarily s=1, and C is (r−1)-regular. For x let E be the nonneighbors y distinct from x for which N_C(x)∪{y} remains safe for original constraints. If two distinct members y,z of E are nonadjacent, adding both gives a safe r+1 set: a forbidden clique would have to contain both, since adding either alone is safe, but they are nonadjacent. Therefore E is a clique. C is connected and n_C>r, so max degree r−1 excludes a clique of order r (it would be a separate component). Hence |E|<=r−1. At least n_C−2r+1 nonneighbors of x must have codegree>=ell−1, and
```
(n_C−2r+1)(ell−1) <= (r−1)(r−2)−2e_C(N_C(x)).
```
In particular k<=(r−1)[1+floor((r−1)(r−2)/(n_C−2r+1))] when the denominator is positive (it is here).

## Concrete closure at small upper-extremal r
r=4 is the next possible smaller mass after the excluded r=2 and3, N(4)=13. Then n_C=12 or13. For D=4 the first inequality gives ell<=2, k<=8; for D=3 necessarily n_C=12, the second gives ell<=2, k<=6. Thus at a Ramsey increment Delta>=9, equality cuts cannot have a smaller mass four, irrespective of the still unknown 12/13-site graph structure. The crude missing-neighbor argument alone only gave k<=20, so the codegree count is genuinely stronger.

For large r the known lower estimate N(r)=Omega(r²/log r) for triangle-free Ramsey numbers makes the two codegree fences k=O(r log r), rather than O(r²) or a bound involving N(r) itself. This restricts upper-extremal smaller Ramsey masses in nontrivial equality separators. It is not a proof of the Erdős–Sós conjecture or of #151. Source for the Ramsey estimate: [Zhu, Xu, Radziszowski overview and inequality (2)](https://doi.org/10.1016/j.dam.2016.06.003), as used in the previous session.

## Fresh archive roots
- [Session23 path-face codegree capacity](https://github.com/eliottcassidy2000/math/commit/8c32fe98341b64229704aeec8ba71a2f84887fa1): local pairs consume physical two-step routes, giving the first fence.
- [Two-lower/three-upper roots with common neighbors](https://github.com/eliottcassidy2000/math/commit/ff5c81ffd980dd7f0d36df84e87852f4905c0ae5): forbidden configurations constrain common-neighbor load, here via safe-set overflow.
- [July hypergraph Moore bound bridge](https://github.com/eliottcassidy2000/math/commit/f9870965f45cc8d1ba386331a331f6fc47e60446): the radius-two bound extends to a multiplicity requirement, not only a count of vertices.
- Peer [binary Moore pair-cell carrier](https://github.com/eliottcassidy2000/math/commit/9c2e9da2db8203882994e9a49751e4f4313d76c2) and our [double-shore grid variance](https://github.com/eliottcassidy2000/math/commit/db58e5432e21019cbe82852cfdecb0d569fc1107): named neighbors rather than scalar degree alone. Here the Moore-style inequality is applied to an Erdős #151 separator side, independent of assuming any Moore graph exists.
