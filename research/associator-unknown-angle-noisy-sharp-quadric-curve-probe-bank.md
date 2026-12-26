# Sharp noisy unsigned associator probes with unknown angle in dimension four

The unsigned scalar model of [the eight-probe theorem](https://github.com/eliottcassidy2000/each-problem/commit/4d5919c09791c2b1fa58cae12dac3c1d3142b139) admits a sharp error/erasure upgrade without angle calibration:

**For any t,e >= 0, exactly 8+2t+e fixed scalar displacement reads suffice and are necessary to recover the unoriented rotation plane, with t wrong reads and e marked erasures.** The same bank recovers the positive displacement scale. It cannot recover the sign of the rotation. In fact there is a single smooth real curve of probe directions from which arbitrarily many probes can be picked so that *every eight* are good.

## A fixed forbidden kernel

For a nonidentity simple rotation the squared reads are z^T(lambda P)z, with P an orthogonal rank-two projector and 0<lambda<=4. Work in real symmetric 4 by 4 matrices, with the trace pairing. Fix the pencil from the cited theorem at epsilon=1/100:
```
Y = diag(5,3,1,-1)
A = 300 X = [[100,3,0,3],[3,-500,0,3],[0,0,-500,0],[3,3,0,100]]
K = span(X,Y).
```
Write X0=X+2I/3 and Y0=Y-2I. Direct trace expansion gives
tr((sX0+tY0)^3) = s[(6epsilon^2+6epsilon^3)s^2+6epsilon^2 st+48t^2].
The bracket is positive definite since its discriminant (6epsilon^2)^2-192(6epsilon^2+6epsilon^3) is negative.

For any difference lambda P-mu Q, the two principal-angle two-dimensional blocks both have trace lambda-mu (degenerate angles are obtained by continuity). Its centered eigenvalues occur in opposite pairs. Its centered cubic is therefore zero; and its positive and negative indices are at most two each. No nonzero member of K satisfies both tests: zero centered cubic forces s=0, and Y has index (3,1). Hence a bank whose kernel is K decides the scaled projector uniquely.

## The real curve has no additional quadratic equation

Consider C given by z^T A z=z^T Y z=0 in real projective 3-space. The four roots of det(A-rY) are distinct and real. Here are integer sign certificates, in disjoint intervals:
```
r interval    determinant at left    determinant at right
[-501,-499]    -1047767624            1032327468
[-168,-165]       87485320             -98149640
[-101,-99]       -46114824              49831468
[19,21]          169953816            -179584532
```
The polynomial is quartic with nonzero leading coefficient, so this proves the assertion exactly. The real generalized eigenvectors form a basis; distinct ones are Y-orthogonal and none has zero Y-norm (otherwise it would be orthogonal to the whole basis). In that basis the two equations become sum b_i x_i^2=0, sum r_i b_i x_i^2=0 with distinct r_i and nonzero b_i. They are smooth on their common projective zero set: dependent gradients would force support in a single eigen-coordinate, impossible in the first equation.

There is a real point: in the original coordinates put z=(1,1,u,sqrt(8+u^2)). Its Y-value is zero, and its A-value is 406-400u^2+12 sqrt(8+u^2), positive at u=1 and negative at u=2. A root gives a smooth real arc. In diagonal coordinates each coordinate hyperplane meets the curve in finitely many points (the two independent equations fix the three remaining squared coordinates up to scale); thus choose a subarc with all coordinates nonzero.

In x1=1 coordinates set v=x2. The two equations solve x3^2=f(v)=a+bv^2, x4^2=g(v)=c+dv^2. All four coefficients are nonzero and the two quadratic polynomials have distinct sets of simple roots: vanishing coefficients or a common root would require equality of two of the r_i. The classes of f and g are independent in C(v)^*/C(v)^{*2}, by the odd multiplicity at their disjoint simple roots. Thus 1,sqrt(f),sqrt(g),sqrt(fg) are independent over C(v). This remains true for any analytic branches on a nonempty open arc: the substitution is a field embedding into meromorphic germs. The coordinate v varies on the arc, since a fixed v leaves only finitely many points.

Now take any homogeneous quadratic H vanishing on an open real arc. After eliminating x3^2 and x4^2 its restriction is
```
h0+h1 v+h2 v^2 + (h3+h4 v)sqrt(f) +
(h5+h6 v)sqrt(g) + h7 sqrt(fg).
```
The four-function independence forces all eight coefficients to be zero. The two eliminated equations are the only degree-two kernel. In original coordinates H belongs to K. Equivalently, on *every* nonempty subarc, the physical rank-one matrices zz^T span K-perpendicular, an eight-dimensional space.

## Arbitrarily long banks, every eight a basis

Choose probes successively along a real analytic subarc. When choosing the next z, avoid the spans of all already-chosen subsets of at most seven rows zz^T. Each span is proper in K-perpendicular. Some nonzero functional on that space vanishes on the span, and by the preceding lemma its restriction to the arc is a nonidentically-zero real analytic function. Its zeros cannot contain an interval. Finite unions of these closed nowhere-dense zero sets cannot exhaust the arc. Induction constructs m probes with every eight independent, for any finite m. Normalize each into the open unit ball; multiplying its matrix by a positive scalar leaves all independence tests unchanged.

Any two different scaled projectors agree on at most seven of the m reads. Thus minimum Hamming distance is at least m-7 (squaring nonnegative distances preserves agreement). With m=8+2t+e, the distance is at least 2t+e+1, sufficient for unique decoding after any e erasures and t corrupted entries. No computational decoding efficiency is claimed.

Conversely at any seven selected reads, the common kernel in the nine-dimensional trace-zero symmetric space has dimension at least two. An odd cubic on its unit circle has a zero; nonzero trace-zero matrices with centered cubic zero have paired eigenvalues ±a,±b. After scaling they are differences of rank-two projectors at the same angle, using two two-dimensional rank-one differences. Hence at m<=7+2t+e, choose seven agreeing coordinates (or all if m<7), erase up to e disagreements and split the rest into two groups of at most t. The two states admit identical corrupted transcripts. This proves necessity even if the angle were calibrated.

## Mechanism and archive connection

The distinction from a generic full-spark bank in the whole real 4-space is important: here the allowed probes live on a simultaneous quadric intersection that intentionally preserves an impossible secant pencil. The [Grassmannian physical-probe law](https://github.com/eliottcassidy2000/math/blob/eb92ed8658308620faf9edd795f710ef38b28a5e/05-knowledge/results/gauss_grassmannian_norm_height_and_two_probe_law_20261211.md) similarly restricts a linear measurement to decomposable directions and exposes a matroid rather than a pairwise overlap ledger. The new feature here is full spark in the *constrained* eight-dimensional measurement space, not full spark in the ambient ten-dimensional one. The orbit-sheaf/monodromy distinction and physical orientation polytope likewise require maintaining a valid state rather than a formal linear observer. No dimension-eight optimum follows.

Exact determinant replay (integer only):
```js
const A=[[100,3,0,3],[3,-500,0,3],[0,0,-500,0],[3,3,0,100]].map(r=>r.map(BigInt));
const Y=[5n,3n,1n,-1n];
function det(M){if(M.length===1)return M[0][0];return M[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)}
const f=t=>det(A.map((r,i)=>r.map((x,j)=>x-(i===j?BigInt(t)*Y[i]:0n))));
for(const [a,b] of [[-501,-499],[-168,-165],[-101,-99],[19,21]]){
 if(f(a)*f(b)>=0n)throw Error("not separated"); console.log(a,b,String(f(a)),String(f(b)));
}
```
