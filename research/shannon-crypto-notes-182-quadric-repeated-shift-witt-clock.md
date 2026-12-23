# Exact quadric repeated-shift clock and saturation

Circular pass 11/223. [Source 182](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000182-polynomial-factoring-under-grh) claims a GRH-conditional deterministic finite-field polynomial factoring bound; its mathematical vector-space analysis describes density squaring blocked by quadrics and the replacement of raw density by common linear/quadratic constraints. Read intro, abelian group rank argument and shift/quadric discussion; not the full factoring proof, no formal build. This note is purely finite quadratic geometry, not a factoring algorithm or verification of GRH.

Let V be a nonsingular quadratic space Q over F_q, of dimension n, with nondegenerate polar form (for even q assume n is even and the polar form nonsingular). Start A={x:Q(x)=0}. At each round pick t from the current A_r and replace A_r by A_r∩(A_r−t). Then, if W is the span of chosen shifts,
```
A_r = W^perp ∩ {Q=0},   W totally singular.
```
Indeed t∈A_r implies Q(t)=0 and B(t,W)=0. The identity Q(x+t)−Q(x)=B(x,t) makes the new intersection exactly the displayed update. A shift in W changes nothing; one outside increases dimension by one. Thus the entire process is a chain of isotropic subspaces; repeated shifts cannot square density indefinitely. The state is determined by actual W, not just its rank, although the sizes below depend only on rank.

For n=2m and Witt sign ε=+ for split, − for nonsplit, write Z_r=|A_r| when dim W=r. Then
```
Z_r=q^(2m−r−1)+ε(q−1)q^(m−1).
```
At split endpoint r=m use the expression literally as q^m; at nonsplit endpoint r=m−1 it gives q^(m−1). If q odd and n=2m+1, Z_r=q^(2m−r) and r<=m. Proof: extend W to r hyperbolic pairs; W^perp/W is the nonsingular quadratic space with the same residual Witt type and dimension n−2r. Each quotient point has q^r lifts. The zero-count formulas follow without a character-sum assumption by adjoining a hyperbolic pair: for Q'(x)+uv=0, each nonzero target has q−1 solutions (u≠0), zero has 2q−1; hence Z_{d+2}=q Z_d+(q−1)q^d. Base zero-dimensional count 1; anisotropic plane count 1; odd-dimensional anisotropic line count 1. Solving gives the expressions above. At the terminal Witt index A_r=W, so every subsequent shift is inert.

**Exact Markov law for random shifts.** If each shift is uniform on the current set, the chance of rank increment is p_r=1−q^r/Z_r, independently of the specific state W. The holding times T_r until each successive increment are independent geometric variables with these parameters: conditional transition probabilities depend only on rank, and the Markov property gives the product of holding-time probabilities. The first saturation-time generating function is ∏_{r=0}^{w−1} p_r z/[1−(1−p_r)z], with w the Witt index. The exact count of ordered independent shifts attaining rank k is ∏_{r=0}^{k−1}(Z_r−q^r), and each totally singular k-space has |GL_k(q)| such ordered bases. The number of successful histories therefore gives the standard singular-subspace census without choosing representatives.

For example q=2, n=6 split: Z_r=36,20,12,8; three successful independent shifts, then no further decrease. Nonsplit: Z_r=28,12,4; two successful shifts, then frozen. At 2m+1 odd characteristic the rank-r ratio is exactly 1/q; even case the additive term of fixed size q^(m−1) persists through all shifts and determines the final geometry. The universal "square density" step is thus replaced by a named Witt clock with a finite end state; this does not solve the remaining general coloring case in 182.

Archive roots:
- [cold-prime-gap-word-affine-sieve-weights.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-gap-word-affine-sieve-weights.md)
- [berggren-tetrahedron-local-but-not-global-child-orientation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md)
- [critical-prior-signed-physical-boundary-layer.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-prior-signed-physical-boundary-layer.md)
The affine cold-word sieve shows intersection size depends on incidence, not mere count. Berggren orientation charts have local versus global square constraints; here exact simultaneous constraints are captured by the polar-orthogonality of W. Signed versus physical survival distinguishes a disappearing aggregate from still-positive population, mirrored by the nonzero terminal q^w set even when all further shifts add zero information.
