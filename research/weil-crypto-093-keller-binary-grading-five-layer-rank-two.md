# Binary degree grading closes all rank-two five-layer planar Keller maps

Ordered session 093. [Pinned source heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000093-no-early-degree-falls/README.md) only; independent algebra.

**Theorem.** A normalized complex planar Keller map with five nonzero nonlinear homogeneous layers is invertible if its degree-collision rank is at most two. With rank three, a further 106 of 560 necessary connected degree chambers are settled. Rank four is already settled in session 059. Remaining five-layer rank-three chambers: 454 (necessary charts, not candidate maps).

## Binary grading lemma (arbitrary layer count)

Let F=id+Σ H_i, shift a_i=deg H_i−1>0. The degree expressions in det DF−1 are a_i (divergence) and a_i+a_j (self and polarized determinants). Suppose there is a nonzero binary weight w_i∈{0,1}, not all ones, that annihilates every relation between equal degree expressions: give a trace weight w_i and a quadratic expression weight w_i+w_j. Then

F_t=id+Σ t^{w_i}H_i=F_0+t V

is Keller for every t, because each coefficient's entire degree-collision class acquires the same power of t.

If F_0 is polynomially invertible, G_t=F_t∘F_0⁻¹=id+t H, H=V∘F_0⁻¹, is Keller for every t. It follows from det(I+t DH)=1 that div H=det DH=0 separately. In characteristic zero H=(P_y,−P_x) for a polynomial P (integrate the divergence-free condition); det Hess P=0.

For completeness this forces H to be a directional shear, up to a constant translation. If Hess P has rank zero generically this is immediate. Otherwise the gradient map has one-dimensional image closure, an irreducible algebraic curve. At a generic preimage of a smooth image point, its derivative has image the tangent line of that curve. Symmetry of Hess P makes its kernel the fixed perpendicular direction to that tangent, depending only on the image point. Each one-dimensional irreducible fiber component thus has that constant tangent direction at its generic smooth points. A linear functional perpendicular to this direction has differential zero on the curve and hence is constant (characteristic zero); the component is an affine line. Lines from different image points are disjoint, hence parallel. A generic fiber direction is therefore constant across the whole plane. The Hessian annihilates that direction identically by polynomial continuation. Hence P is a polynomial in one linear form plus an affine-linear term, and H is a shear along its kernel direction plus a constant translation. The associated map id+tH has linear-form coordinate translated by a constant and the transverse coordinate shifted by a polynomial; it is invertible.

Consequently F_t, including t=1, is invertible. In the normalized setting H(0)=0 so even the translation vanishes.

For five layers any such w with some zero makes F_0 a Keller map with at most four layers, invertible by [session 059](https://github.com/eliottcassidy2000/math/commit/1a100091335118ef05c92891fea37eeb41a86400) together with the four-layer closure (see [full proof](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-059-keller-four-layer-jacobian-closed-five-layer-rank-four.md)).

## Exact chamber census

The ordered shifts are 0<a₁<…<a₅. Form expressions e_i and e_i+e_j for i≤j. Every pair difference is normalized by integer gcd and first nonzero sign. There are 35 distinct relations feasible in the strict cone: a relation is feasible iff its suffix-sum row has at least one positive and one negative coefficient (use positive increments).

For h=1,2,3 enumerate h-row subsets of these 35 relations, row-reduce exactly over Q, deduplicate canonical row spaces. Test intersection with strict positive increment cone using its extreme rays: add 5−h−1 coordinate unit rows to the h suffix-sum rows in every possible way and take alternating maximal minors. Normalize sign and keep nonzero nonnegative rays. The cone has a strictly positive point iff the sum of retained rays is strictly positive. These tests are exact because a linear subspace intersected with the nonnegative orthant is a pointed polyhedral cone. Any supporting row space not arising generically can only overcount; for a feasible cone with strict interior relative to the nullspace, generic points avoid every additional independent collision.

Close each row space under every candidate relation lying in it. Require a trace collision and connected collision hypergraph, per [session 053](https://github.com/eliottcassidy2000/math/commit/1eff7453cc8cbaf8993331ae5abdb93693ee7fbf). For each surviving chart test all 30 nonzero, non-all-one binary vectors against the basis.

| rank | feasible spaces | connected + trace | binary grading |
|---:|---:|---:|---:|
|1|35|0|0|
|2|306|70|70|
|3|697|560|106|

For rank2, minimal positive-weight layer counts among successful charts are 2:53, 3:8, 4:9. For rank3: 2:48, 3:25, 4:33. Thus all possible nonshear rank-two charts have a binary grading. Rank≤1 is impossible for nonshears by the component/rank obstruction. This proves the theorem.

### Exact reproducibility specification

Pseudocode (all arithmetic integer or rational):
```
R = unique primitive differences of trace and unordered pair expressions
R = [r for r in R if min(suffix(r)) < 0 < max(suffix(r))]
for h in [1,2,3]:
  spaces = unique canonical RREF(B) for B in combinations(R,h) if rank(B)==h
  for B in spaces:
    rays=[]
    for I in combinations(range(5),4-h):
      A=append_rows(suffix(B), [unit(i) for i in I])
      v=primitive([(-1)^j*det(delete_column(A,j)) for j in range(5)])
      if v!=0 and all(v_j>=0): rays.append(v)
    if not all(sum(v[j] for v in rays)>0 for j in range(5)): continue
    closure=[r for r in R if rank(append_rows(B,r))==h]
    expressions=all original expression pairs with primitive difference in closure
    if no trace in expressions or layer_hypergraph(expressions) disconnected: continue
    weights=[w for w in {0,1}^5 excluding 0 and 1 if B*w==0]
    tally(h, weights)
```
Integer Gaussian elimination with gcd-normalization after each row operation and exact 4×4 minors was executed in JavaScript. This census does not sample degrees or test a bounded degree range.

## Connections and frontier

The collision graph now has a genuine binary grading, like the named tournament XOR registers, Rule 90 stencil, and Ferrers chamber binary partition: a \`0\` shore is an existing automorphism and the \`1\` shore is a rank-one perturbation after composition. The peer symplectic rank comparison is useful precisely where an aggregate relation count misses an actual binary support. The remaining 454 rank-three charts have no such binary grading; new 0/1/2 grading or direct coefficient constraints are needed. Unrestricted planar Jacobian remains open.
