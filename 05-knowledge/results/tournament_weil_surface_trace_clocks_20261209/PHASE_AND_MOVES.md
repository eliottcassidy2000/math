# Phase-marked elliptic match, fourth-power certificate, and a boundary move compiler

## 1. A target-register translation produces genuine elliptic Frobenius data

The untwisted orientation matrix is skew; its primitive odd traces vanish. To get a nonzero odd trace, use two separately marked frames. Let \(P_t f(b)=f(b+t)\) on the target coordinate and put \(F_t=KP_t\) on the base field. It is still an integral nonnegative relation transported between frames, but after the translation it need not be \(J+S\) in one common labelling. The gain is an actual phase. Translations commute with \(K\), so
\[
 F_t^m=K^mP_{mt},\qquad F_t F_t^T=qI+(q-1)J.
\]
The upstairs correction of the main theorem is unchanged: use \(K^{[m]}P_t\) on the extension, using the same base-field element \(t\) as an upstairs translation. The trace of this element is \(mt\). Hence the exact quotient is \(F_t^m\), also when \(mt=0\) in the field. The two readings have to keep the source and target frames separate.

For \(q=3,t=1\), the base matrix has zero diagonal because its diagonal entry is \(1+\chi(-1)\). Constants contribute eigenvalue 3. The two primitive eigenvalues are complex conjugates, have product 3 and sum \(-3\); thus their polynomial is \(X^2+3X+3\). The primitive determinant is \(1+3u+3u^2\).

This is precisely the Frobenius numerator of the elliptic curve
\[
 E:\quad y^2=x^3-x+1 \quad\text{over }\mathbb F_3 .
\]
The curve is nonsingular (the affine derivative in x is nonzero; the standard projective point at infinity is smooth). All three finite x's give two y's at the base field. Add infinity to get seven points and trace \(3+1-7=-3\). The usual elliptic Frobenius recurrence then gives an all-orders identity, not just one trace match:
\[
 \#E(\mathbb F_{3^m})=1+2\cdot3^m-\mathrm{tr}(F_1^m).
\]
This does not construct a point-by-point bijection. It replaces the two Frobenius eigenvalues by a primitive integral comparison operator with exactly the same characteristic polynomial, and realizes each power by an actual finite-field quotient. As a check, the point counts at degrees 1 through 5 are 7, 7, 28, 91, 217.

More generally, write \(G_q=\sum_x\chi(x)\psi(x)\). The phase participates in the centered trace:
\[
 \mathrm{tr}(F_t^m)-q^m=G_q^m\sum_{a\ne0}\chi(a)^m\psi(mat).
\]
For \(mt=0\) it gives the untwisted even/odd split. For \(mt\ne0\), the sum is \(-1\) when m is even and \(\chi(mt)G_q\) when m is odd. The translation enriches the reading but does not yield arbitrary elliptic traces, much less a unified object over all primes. It is an explicit instance of the earlier metagraph lesson: collapsing the two frames loses a phase even when the norm is unchanged.

## 2. A fourth count tests the square-root circle exactly

For any regular tournament on odd \(Q\), write \(S\) for its skew orientation matrix and \(D=SS^T-(QI-J)\). Since \(\mathrm{tr}(D)=0\) and \(D1=0\), squaring \(SS^T=QP+D\) gives
\[
 \mathrm{tr}((J+S)^4)
 =Q^4+(Q-1)Q^2+\|D\|_F^2 .
\]
All terms except the last are fixed. The fourth weighted closed-walk count therefore tests whether every primitive eigenvalue has modulus \(\sqrt Q\), and measures how much the test fails. A single pair of vertices with the wrong number of common out-neighbors is a local certificate of strict excess. This gives a precise use for the earlier fourth-power theme: degree one and the total second moment alone do not see the variance between primitive directions.

## 3. The same boundary can have wrong upstairs geometry

Odd m gives \(K^m=sJ+\lambda S\) at the base, where \(s=q^{m-1}\) and \(\lambda=(-q)^{(m-1)/2}\). To build a different physical lift, use q fibers of size s. For each pair of fibers \(a,b\), give every vertex in fiber a exactly \((s+\lambda S_{ab})/2\) wins against b. This is possible with a cyclic interval in the difference of the site indices mod s, giving uniform row and column degrees. Put a cyclic regular tournament inside each fiber. The resulting board is regular, and has the exact same quotient \(K^m\) as the field board. Its compressed powers also agree, since the fiber-constant subspace is invariant.

At \(q=3,m=3\), take the ordinary cyclic internal interval \(\{1,2,3,4\}\) and intervals of lengths 3 and 6 for the two other fibers. Two adjacent sites within one fiber then have \(3+2+5=10\) common out-neighbors. A square-root board on 27 sites requires \((27-3)/4=6\). Thus the boundary and all its powers miss a genuine defect. Just the within-fiber ordered pairs give \(\|D\|_F^2\ge25{,}920\): at circular distances 1,2,3,4 the common-out counts are respectively 10,7,4,3, each repeated for 54 ordered pairs. This is why solving the boundary gluing problem is not the same as obtaining the interior rigidity.

## 4. A physical rule takes one compatible completion to another

Suppose two lifts with the same labels give every vertex the same prescribed outdegree into **each** fiber, including its own. In a single fiber take the comparisons that disagree, directed as in the current board. At a vertex, disagreement outdegree equals disagreement indegree because its total outdegree in that fiber agrees with the target. For a pair of distinct fibers the identical argument holds in the directed bipartite disagreement graph. Each of these graphs, when nonempty, has a directed cycle.

Reverse the cycle. This is a legal tournament move preserving every prescribed fiber degree, and it corrects every comparison on that cycle without touching the others. Repeat. Every disagreement is consumed exactly once. This is a polynomial-time constructive compiler, not a compactness argument. There is a short-move version: split an interior cycle along a chord into a shorter directed cycle, reverse that one first, and the other part is then directed with the chord opposite. Reverse it to restore the chord. The recursion uses \(\ell-2\) triangle reversals for an interior cycle of length \(\ell\). Across two fibers split with a chord between the opposite parts (available at length at least six); recursion gives \(\ell/2-1\) quadrangle reversals. Every intermediate move preserves the boundary. The resulting short move count is at most the initial number of wrong comparisons.

For the 27-site pair above the field construction chooses the target comparison table and this compiler supplies moves all the way from the interval lift. The fourth power verifies the spectral property of the result. It need not decrease monotonically on individual moves: the decreasing potential is the count of disagreements at the ends of the long-cycle moves. We have both a bound and a rule because the target, the invariants, and the decrease all live in the same named registers. Without a concrete transition invariant, a compact state space alone supplies none of that computational content.
