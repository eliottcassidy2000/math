# A commutation filter for the last seven-probe case

A hypothetical seven-probe solution at bank rank six has a [constant-corank-one complementary pencil](./lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md). The following cheap filter is independent of both field borders and the [null-partner degree test](./cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md). It applies to every complementary pencil expressed in a single fixed input/output identification. Changing that identification can change the commutation graph; the filter holds again in the new coordinates.

Write B(v) for the complementary six-by-six matrices. The right kernels of B(v), v≠0, are pairwise distinct, by the linear border equality: if B(v) and B(w) killed the same nonzero p, then so would B(v+w), but the border has value 1 on p at v and w and value 0 at their sum. Thus every nonzero matrix has a one-dimensional kernel k(v).

**Every vertex in the commutation graph has degree zero or two; its only components are singletons and triangles.** Fix v≠0 and let L_v be the linear space of w such that B(w) commutes with B(v). For w∈L_v, B(w) preserves ker B(v) and acts on it by a scalar λ(w) in F₂. The scalar is linear in w. The only w in L_v with λ(w)=0 are 0 and v, since every other nonzero w has a different kernel. Thus dim L_v is one or two. If a distinct w commutes with v then v,w,v+w are mutually commuting, and each has exhausted its permitted neighbors. Equivalently every nonzero v gives a commutator test of rank 4 or 5:
```
w ↦ B(v)B(w) + B(w)B(v).
```
This immediately excludes any candidate with a three-dimensional commuting subpencil, even if all its matrices pass the corank test. The same proof works in arbitrary bank dimension m, with commutator ranks m−2 or m−1 whenever nonnegative.

**Each triangle has three forced eigenlines.** For a commuting pair A=B(v), D=B(w), let the three kernel lines belong respectively to A,D,A+D. Their joint binary eigencharacters are (0,1),(1,0),(1,1). They belong to distinct simultaneous primary summands (decompose first by the primary factors of A and then by those of D). What is forced without a semisimplicity assumption is that the three eigenlines are independent and span a stable three-space K.

The quotient by K carries an invertible triangle precisely if the zero primary block of each of A, D, A+D has length one. Indeed for a given matrix the two other lines in K have eigenvalue one, and quotienting the zero eigenline shortens its unique nilpotent block by one. Thus in a search one can track the three zero block lengths directly rather than assume the three-line span splits. In particular if A is nilpotent then it has no nonzero fixed vector and v is isolated. Neither the filter nor the primary-block refinement decides whether seven probes work at rank six.
