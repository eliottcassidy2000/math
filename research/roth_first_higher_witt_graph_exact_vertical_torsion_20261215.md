# The first discounted Witt graph has an exact vertical torsion depth

**Scope.** The released Roth argument feeds the relation Z−F(X,Y) into a Witt-polynomial recursion; see [M05058:24–35](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L24-L35) and [M56484:78–101](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101). The [head-sector obstruction at the actual margins](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5db06fef34ba805ae8f9e0d86962d2f5f70446d5/research/roth-head-sector-nonvanishing-obstruction-actual-margins.md) asks what first fails beyond the head. This is an exact computation on the first *graph-coordinate quotient*, not a computation of either stage of the released filtered recursion.

Let F be a homogeneous integer binary form of degree d≥2 with squarefree reduction over F_p and both end coefficients nonzero mod p. Denote the two coordinates of X,Y,Z by (x,u),(y,v),(z,w). Give these coordinates balanced weights (a,pa),(a,pa),(c,pc), with a>0 and 0≤c<da. Then the affine Witt graph Z=F(X,Y) has associated graded ring
```
k[x,y,u,v,z,w]/(F(x,y), G(x,y,u,v)),
G = F_X(x^p,y^p)u + F_Y(x^p,y^p)v
    + (F(x^p,y^p)−F(x,y)^p)/p   mod p.
```
The divided difference is taken in Z[x,y] before reduction. In this graded ring the submodule killed by *some* power of y is killed by y^((p+1)(d−1)), and no smaller power kills it. By symmetry the same is true with x in place of y. In particular the head proof's non-zero-divisor property fails already in the first higher graph coordinate, for every good prime.

## Derivation and exact exponent

The first two ghost equations give z=F(x,y) and w=G: expand F(x^p+pu,y^p+pv) mod p² and subtract F(x,y)^p. The two relations have highest-weight parts F and G because c<da. They form a regular sequence in the polynomial ring. To see the second step after a splitting extension, write the distinct nonzero roots of F(T,1) as r_i. On the i-th branch x=r_i y, and with m=p(d−1), the derivative formula and Euler's relation give
```
G|_i = y^m L_i,
L_i = A_i (u−r_i^p v) + C_i y^p,
A_i = F_X(r_i^p,1) ≠0.
```
So G belongs to none of the minimal primes of the squarefree principal quotient by F. The claim about the associated graded ideal follows from the regular leading pair: for any polynomial combination of the two equations whose top terms cancel, their leading coefficients are a multiple of the Koszul syzygy (G,−F). Subtract the corresponding syzygy of the full equations and lower the maximum term weight. Repetition terminates (the input weights lie in the nonnegative semigroup on finitely many generators; zero-weight variables do not change this). This proves that no extra initial generator is needed.

Ignore the freely adjoined z,w. Over a splitting field, put B=∏_i k[y,u,v], and embed R=k[x,y,u,v]/(F) into B by the branch evaluations. Its image is precisely the combinations of branch value vectors (r_i^j)_i with coefficients in y^j k[y,u,v], for 0≤j<d. In particular y^(d−1)B⊂R, and after inverting y the two rings agree. A class killed by a power of y in R/(G) has a representative H=LQ branch by branch, with Q∈B and L=(L_i)_i: invert y, then use that y does not divide any L_i. Now y^(m+d−1) H=G · (y^(d−1) Q) with the parenthesis in R. This gives the upper bound.

For sharpness choose the single, scalar polynomial H=∏_i L_i, whose branch value is the same on every branch. Its quotient Q_i=∏_(j≠i)L_j has a nonzero top interpolation coefficient modulo y. Indeed that coefficient is Σ_i Q_i(0,u,v)/∏_(j≠i)(r_i−r_j). At u=r_i^p v every summand but i vanishes, while the remaining summand is nonzero. Thus y^(d−2)Q∉R, so y^(m+d−2) H∉G R. The product H and the calculation descend under the splitting field (the factors are permuted), or the sharp exponent follows by faithful scalar extension. This proves the exact claim.

An extra numerical invariant: after adjoining k(u,v) and localizing at y=0, the y-torsion module has length dm=p d(d−1). Multiplication by G on the rank-d free module R has determinant ∏_i y^m L_i, and each L_i has unit constant term over k(u,v). Thus the length measures all losses, whereas (p+1)(d−1) measures only the last surviving layer.

## What this carries and what it does not

The head-only filtered quotient has no vertical torsion at the axes. The first higher graph coordinate introduces vertical torsion with exact depth, despite the untwisted graph itself remaining polynomial before passing to the filtration. This supplies a named lane where the head obstruction can fail. It does **not** show that the original M56484 branch modules reach that lane inside their degree caps or evaluate it nontrivially at the selected integer point. The next necessary test is to lift a named annihilated graded class through the actual low-weight relation rows, keeping its representative and both marked factors rather than just the largest invariant factor.

[Hardy’s exact Smith blocker](https://github.com/eliottcassidy2000/absolute-shtuka/blob/368654d7da1764a8dded087ed810824fc05e56f9/research/roth_head_sector_exact_smith_blocker_and_higher_precision_20261215.md) prices residual evaluation in a common head matrix, not this axis torsion. The [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice), and [global target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) distinguish the retained row, its precision and arithmetic transport.
