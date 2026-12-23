# Rank-two tournament moves: exact spectrum and parity-fiber acceleration

2026-12-23. Circular pass 3/223. Read [source 000184](https://github.com/anthropics/crypto-notes/tree/main/notes/000184-pcp-by-determinants) README, full directions.tex and minors.tex. The source gets degree-one minors along rank-one directions and quantitative mixing by character bias on an algebraic-geometry code's directions. Here the separate object is the full alternating tensor space; these are pure finite graph and linear algebra results, not a new PCP theorem or source Lean audit.

## The rank-two walk

On V=F_q^n take X=Λ²V. A step is a uniformly random nonzero decomposable tensor u∧v (independent u,v). Equivalently choose an ordered independent pair uniformly: each step has |SL₂(q)|=q(q²−1) pair presentations. A named linear functional on X is an alternating bilinear form B on V. The additive character indexed by B has value ψ(B(u,v)) where ψ is any fixed nontrivial additive character of F_q. If rank B=2r then the exact walk eigenvalue is

λ_r = (q^(2n−2r)−(q+1)q^n+q)/((q^n−1)(q^n−q)).

For u nonzero in rad B there are q^n−q allowable v, all of character 1. Outside the radical the sum over all v is zero and the q multiples of u all have character 1; the allowable sum is −q. There are q^(n−2r)−1 choices of the first kind and q^n−q^(n−2r) of the second. Add and normalize. This also holds at r=0, where λ=1. The character basis diagonalizes the whole transition matrix; exact multiplicity for rank 2r is the Gaussian binomial [n choose 2r]_q times |GL_(2r)(q)|/|Sp_(2r)(q)| (select the radical of codimension 2r, then a nondegenerate alternating form on the quotient).

Because the step is invariant under nonzero scalar multiplication, the linear observation B(u,v) has probability (1+(q−1)λ_r)/q at 0 and (1−λ_r)/q at every nonzero value. Both are exact evasion probabilities, not asymptotic bounds. For fixed q and growing n the largest positive nontrivial eigenvalue tends to q^−2, while the most negative tends to zero. For q=2,n=4, spectrum 1,3/35,−1/7; retaining the negative sector matters.

## Pfaffian and the four-class graph interpretation

For any alternating matrix A and rank-two direction D, Pf(A+tD) is affine in t (when A is even-sized). Congruence moves D to a single skew 2×2 block, scales the Pfaffian by a nonzero factor, and the Pfaffian is linear in the sole varying upper-triangular entry. Restriction to a principal submatrix preserves rank<=2, so every principal Pfaffian has the same property. This is valid also in characteristic 2, by the integral polynomial Pfaffian identity. Unlike the determinant along such a direction, the degree bound stays one, even as n grows.

Over F₂ the alternating difference of two labeled tournaments is just the arc-toggle board. A decomposable difference u∧v attaches one of four colors (u_i,v_i) to every vertex. It flips exactly the edges between distinct nonzero colors: a complete tripartite graph with a fourth spectator class. Thus the source's affine low-degree lines have a direct 3+1 tournament-tetrahedron realization, with no need to choose labels for orientations themselves.

The distance in this move graph equals half the rank of the alternating difference: each move has rank 2, and a symplectic normal form expresses any rank 2r tensor as r decomposable summands. For a fixed target of rank 2r the number of unordered minimal decompositions is
|Sp_(2r)(q)|/(r! |SL₂(q)|^r).
Indeed the support of the r summands must have dimension 2r, so their ordered basis pairs form a symplectic basis of this support equipped with the inverse bivector form. The symplectic group acts simply transitively on these bases; reorder r blocks and change the SL₂ basis within each without changing the unordered sum. In binary rank four this gives 10 minimal decompositions; rank six gives 1120.

## Exact parity-fiber comparison with triangle moves

For binary tournament arc boards, enforce fixed outdegree parities. A difference D must satisfy D1=0. Decomposable D=u∧v satisfies this exactly when u and v both lie in W={w:sum w_i=0}; independence means neither coefficient in D1=u(v·1)+v(u·1) can be nonzero. The whole difference space equals Λ²W, as seen by extending a basis of W; hence the parity-fiber rank-two walk has exactly the above spectrum with n replaced by n−1. It mixes at constant spectral gap as n grows.

Compare with the uniform triangle-toggle walk on that same space: all three edges of a triangle are flipped, so degree parities are preserved. A character is an assignment of signs to edge toggles, modulo cut vectors; its eigenvalue is 1−2s/binom(n,3) where s is the number of odd-sign triangles. If not trivial, there is an odd triangle T. For any fourth vertex, the four triangles of the tetrahedron have even total syndrome; at least one other is odd. For distinct exterior vertices these triangles are distinct, so s>=n−2. Equality attained by marking a single edge. The all-edge character is −1 on every triangle, so the nonlazy walk is periodic. For n>=4 the lazy triangle walk (hold probability 1/2) has spectral gap exactly (n−2)/binom(n,3)=6/[n(n−1)], whereas the lazy rank-two walk has gap (1−λ_1(n−1))/2 tending to 3/8. This gives a rigorous global-vs-local repair comparison inside precisely the same parity fiber, rather than different state spaces.

## Replay and related research

All 3516 distinct rank-two directions for binary dimensions 2..7 enumerated; the character sums of all canonical nonzero ranks agreed, 10342 direction/character evaluations. The general field formula follows directly from character orthogonality independently of the tests.

- [March determinant-square identity for tournament adjacency](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d): Pfaffian polynomial rather than square preserves degree one along a rank-two chart.
- [June tilings = switching classes](https://github.com/eliottcassidy2000/math/commit/b2e2e2126eac0fc6efdca32bd661b71a5f4f662f): cut vectors explain the character quotient of triangle-toggle parity fibers; a genuinely tripartite toggle differs from a switching cut.
- [Deck Kirchhoff rigidity and Smith absorption](https://github.com/eliottcassidy2000/math/commit/15208844b5c5d1d5aa149959232a154443bb6f1e): minimal decompositions count by a classical group rather than a determinant alone.
- Recent rank-parity windows and Fermat's alternating Pfaffian query bank are related but distinct: the current theorem quantifies the *entire* direction distribution, and the repair-space gap, rather than one target's number of named queries.
