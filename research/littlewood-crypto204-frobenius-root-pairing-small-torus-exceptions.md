# 204: Exact Frobenius exceptions in invariant root pairings

Source [central.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/tex/central.tex) and robust appendix consulted. The source's torus lemma selects opposite roots in a characteristic-two central extension. We isolate and classify the finite-torus invariant bilinear space precisely, including the small fields and determinant-one restriction. No claim about a new testing algorithm or full central extension computation.

Let K=F_q, q=p^m, T=(K*)^d, and X=K^a,Y=K^b with T acting by scalar characters chi,psi. An F_p-bilinear invariant B:X times Y -> F_p has a unique expression
B(x,y)=Tr_{K/F_p} sum_{u,v} sum_{i=0}^{m-1} c_{uv,i} x_u y_v^(p^i).
Existence and uniqueness follow from nondegenerate trace pairing and unique representation of F_p-linear maps K->K by linearized polynomials of degree <=p^(m-1)<q: their m-dimensional coefficient space over K has the same F_p dimension m² as End_{F_p}K, and a nonzero polynomial of degree <q cannot vanish everywhere. Invariance is equivalent to c_{uv,i}=0 unless
chi psi^(p^i)=1.
In particular the F_p dimension of the invariant bilinear space is exactly m*a*b times the number of compatible Frobenius indices i. An arbitrary abelian target of exponent p can be handled one linear functional at a time. The same formula holds on any subgroup T' by restricting the characters.

## Full diagonal torus, root characters

For chi=t_j/t_k, psi=t_l/t_h and q>2, compatibility implies the same unordered pair of ports because a coordinate appearing only once has exponent +/-1 or +/-p^i, both units mod(q-1).
* Opposite roots: p^i=1 mod(q-1), hence i=0; exact trace of ordinary balanced product.
* Same roots: p^i=-1 mod(q-1). For 0<=i<m this exists only q=3 (i=0, same character equals opposite) or q=4 (i=1). Indeed p^i+1<=q/p+1<q-1 except these small cases; direct check gives the exceptions.
* q=2: the torus is trivial; every pairing is allowed (m=1).

In characteristic two q=4 is precisely the twisted seam: Tr(c x y²) is invariant for the SAME root, whereas the ordinary balanced-product argument would exclude it. Thus the source's assumption of a sufficiently large field is substantive. It is not valid to make the root pairing assertion independently of the field size.

## Determinant-one torus adds two exceptional bridges

Let T'=ker(prod t_j), d>=3. A character vector is trivial on T' iff its exponent vector is constant modulo q-1 (test a ratio in any pair of coordinates). The compatibility criterion becomes
e_j-e_k + p^i(e_l-e_h) = c*(1,...,1) mod(q-1).
For d>=5 the left side has a zero coordinate, so c=0 and the full-torus classification applies. For d=4 a new case requires all four indices distinct. Then +1 and -1 must agree, which occurs only q=3 (apart from the trivial q=2), and i=0; the opposite disjoint root pair is compatible. For d=3 a new case requires two different unordered root pairs sharing one vertex. The two unshared coefficients must agree, requiring p^i=+/-1 mod(q-1). The shared coefficient is then minus twice that common unit, so they are all equal iff 3=0 mod(q-1), i.e. q=4 for q>2. At q=4 the three cyclic roots have the same restricted character, and their reversals the inverse. For each ordered pair of distinct roots there is precisely one compatible i (0 for inverse character, 1 for same character); this holds for all six roots including same-root cases. This creates a genuine small triangular torus ambiguity while the full diagonal torus retains the named pair.

These dimension counts isolate precisely what a torus-equivariant local central test can see. It does not prove survival of any particular central extension: Jacobi, squares and the remaining source relations still have to be imposed.

Three archive roots: [Petersen seven-point torsion repair](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [Frobenius subfield tournament conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md), [abelian Frobenius character gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md). Peer Cauchy's torsion gluing SL3(F3) and the earlier characteristic-zero 3-to-5 dimension jump are related but distinct: here the transition is exact root-character coincidence under a restriction of the frame, not the size of a free cover or an automorphism tower.
