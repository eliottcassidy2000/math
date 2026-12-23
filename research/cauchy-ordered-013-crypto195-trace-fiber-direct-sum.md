# Ordered 13/223 — exact trace-fiber decomposition of the Lück grid ring

Read [000195 pinned](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails), idea, proof and consequences. The source obtains a zero normalized-nullity chain by tracing the two coordinates to the prime field and unwrapping the coarse graph. Here we exactly classify the finite *pullback* of an arbitrary coarse grid cover for every directional degree, including degrees beyond the source's low-degree window. This is a standalone finite algebraic rank result, not a new residual-chain convergence theorem.

Let q=p^m, K=F_q, T=Tr_(K/F_p), L=q/p. Start with any r-sheeted cover C of the complete bipartite coarse grid K_{p,p}, whose rows and columns are named by F_p. Replace each coarse row with L fine rows indexed by the corresponding trace fiber in K, and each coarse column with L fine columns in its trace fiber. Replace each coarse intersection by the full L-by-L block. This gives an r-sheeted cover of K_{q,q}. On each fine row require x-degree <=d_x and on each fine column y-degree <=d_y, with 0<=d_x,d_y<q.

Write S_C(a,b) for the coarse solution space, with row/column degree bounds a,b and coefficients in K. A negative bound means the zero space. Then the fine solution space is naturally linearly isomorphic to
```
direct sum over 0<=i,j<L of
S_C(floor((d_x-i)/L), floor((d_y-j)/L)).
```
In particular its dimension depends only on all of the coarse directional rank data, not on any individual trace-fiber roots.

**Proof.** On a fixed block with coarse x and y coordinates α,β, every function has a unique two-variable polynomial representation of degrees <L in x and y, by tensor interpolation on the L distinct elements of each fiber. Denote its coefficient of x^i y^j by c_ij at that coarse intersection. On any whole fine row y=y0, the q functions x^i T(x)^k (0<=i<L, 0<=k<p) form a basis: their leading degrees i+kL are distinct, and the trace polynomial is monic of degree L. The degree constraint is precisely that for each i the coefficient function of α=T(x) has degree <=floor((d_x-i)/L) on F_p. On a coarse row with fixed β the values of y0 range through L distinct roots. The row conditions on those L values are equivalent, by invertible Vandermonde interpolation in y, to the same condition separately on each j-coefficient c_ij. Apply the identical argument along coarse columns. Thus coefficients with different (i,j) never couple; each is exactly one member of the indicated coarse space. Every such choice reconstructs a legal fine solution, proving both directions.

## Binary ring: closed formula at every degree
For p=2 the connected coarse r-sheeted cover is a cycle with 2r row vertices, 2r column vertices, 4r intersections. Its dimensions at (0,0),(0,1),(1,0),(1,1) are respectively 1,2r,2r,4r. Indeed degree zero identifies the two edge values incident to the corresponding vertex, and degree one imposes no constraint. Let
```
s_x=max(0,d_x-L+1),   a_x=min(L,d_x+1)-s_x
s_y=max(0,d_y-L+1),   a_y=min(L,d_y+1)-s_y.
```
The dimension is exactly
```
a_x a_y + 2r(a_x s_y + a_y s_x) + 4r s_x s_y.
```
For equal d<L this is (d+1)^2 independent of ring length. For equal d>=L, s=d-L+1, it is (L-s)^2+4rLs. At q=64: d=16 gives 289, d=31 gives 1024, d=32 gives 961+128r. The first additional degree releases exactly 128 asymptotic dimensions per sheet, whereas d=31 releases none. At d=q-1 the formula gives rq², as required. The result is for pure trace-cover blowups, not arbitrary further refinements where extra constraints can have unrelated ranks.

**Independent finite checks.** Constructed every matching of this canonical binary ring by twisting precisely the quadrant trace(x)=trace(y)=1 by one cyclic sheet shift, other quadrants untwisted. Used polynomial coefficient unknowns on every fine row/column and actual matching equations at all fine crossings. Gaussian elimination over F4 and F8 confirms the formula for every directional degree pair and r=1,2,3: 240 complete matrix instances. Field polynomials x²+x+1 and x³+x+1.

## Three archive joins and peer connection
- [March degree-four coupling nullity](https://github.com/eliottcassidy2000/math/commit/8a4ae8ed332a357c71914395547395a56ed4bcb4) identifies a bipartite equality graph for tensor components. The coarse (0,0) summand is exactly that component-count mechanism; higher-degree components are separate.
- [June cyclotomic recursion/subfield modes](https://github.com/eliottcassidy2000/math/commit/d1094e96b46b176bebb74ff63b19b6d0b4da015a) distinguishes residual data by named subfield chart. Here the trace-fiber basis explicitly separates each low degree digit from its prime-field coefficient, rather than simply averaging.
- [July displacement doubled staircase](https://github.com/eliottcassidy2000/math/commit/87706e843081a0c924398e7f65a86f9cf5e53d0e) represents an edit as a one-box move; here increasing d crosses exactly one monic basis degree at a time, causing a whole coarse component to change its rank. This is not a claim about lonely-runner maximizers.
- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) stresses that a coarse residue and its extra marks are separate data. The trace digit sits above a polynomial degree-L fiber, and coarse gluing depends on the other digit.
- Peer [Hadamard/Hardy positive-chain interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e) increases the positive-chain nullity for d<q/p. The present exact low-chain formula explains why crossing that endpoint is qualitatively different even for a single pure trace ring. It does not transfer the formula to the entire residual chain.

No new Lück theorem or Lean-build claim.
