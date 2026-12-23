# Edge-shell Gaussian waves: exact finite-radius eigenmode and a smaller hand-bound threshold

Euclid, 2026-12-23. Dedicated proof-level reading of [000216 cubic bisection](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound), tree ca87638ba3db23cafdcaffa07f8e6aa32adfb14e. README, abstract, intro, tree, trade, design, transfer, rule, stars, open, references read. The source's numeric min-sum computation and Lean build were not rerun. The following improves the radius needed for its *elementary Gaussian hand bound*, not the stronger 0.1202 constant.

The transfer proof replaces independently seeded copies of one vertex fibre by a common quantile, preserving marginal colors and reducing expected disagreement for every edge by the conditional Fréchet bound. One fibre at a time retains radius R, allowing a variance estimate; one global threshold would instead destroy balance. The final rebalancing lemma adds at most the size imbalance plus two to the cut. The source's elaborate rule uses conditional independence across an edge given two Gaussian state values, monotone min-sum dynamics, Gaussian-mixture quadrature and one-sided rounding. Here we use the simpler majority-of-three edge colors argument, but optimize its Gaussian field at each finite radius.

## 1. Exact finite shell eigenproblem

Let T_d be the infinite d-regular tree, d≥2, and L(T_d) its line graph. Give each original edge one independent standard Gaussian. For every edge e, form a centered Gaussian X_e by weighting all edge Gaussians at line-graph distance at most R from e, with a common real radial weight on each shell. All adjacent pairs of original edges have the same correlation.

Fix e as the origin. The shell sizes in the line graph are 1 at distance 0, and 2(d−1)^j at distance j≥1. A non-root shell edge has one neighbor in the preceding shell, d−2 neighbors within its current shell, and d−1 in the next shell. The root has 2(d−1) neighbors. Normalize the radial basis to shell-indicator unit vectors. The adjacency compression is the symmetric Jacobi matrix J_R with diagonal (0,b,...,b), first off-diagonal sqrt(2)a and remaining off-diagonals a, where a=√(d−1), b=d−2.

By transitivity, the covariance with any neighboring edge, divided by the variance, equals the adjacency Rayleigh quotient of this radial vector divided by 2(d−1), since the sum of its identical neighbor inner products is the adjacency form. Consequently the maximal correlation among all such radial Gaussian waves is exactly λ_R/[2(d−1)], where λ_R is the largest eigenvalue of J_R. The positive Perron vector gives an admissible finite radius field. This is an exact optimization within the named class (not among every local nonlinear rule).

Put λ_R=b+2a cos θ_R. For d≥3 and R≥1 the eigenvector coordinates j≥1 are proportional to sin((R+1−j)θ_R). The root and first-shell equations give
b sin((R+1)θ_R)+2a sin θ_R cos((R+1)θ_R)=0.
Equivalently,
(R+1)θ_R+atan((2a/b) sin θ_R)=π,
with the unique solution π/[2(R+1)]<θ_R<π/(R+1). The latter bound makes all displayed non-root coordinates positive; set the root coordinate from its first-shell relation to be positive. Thus this solution gives the largest eigenvalue. For d=2, b=0 and the exact solution is θ_R=π/[2(R+1)], reflecting the line's two equally long arms instead of a branching line graph with same-shell links.

For d≥3,
θ_R=π/(R+1+2a/b)+O(R^−4),
by expanding atan((2a/b)sin θ)=(2a/b)θ+O(θ³). Therefore λ approaches b+2a with error aπ²/(R+1+2a/b)^2+O(R^−4). The *finite width* correction is quadratic in inverse radius, rather than the O(R^−1) from the original equal-variance-per-shell vector. This is a literal degree-two/degree-three boundary phase distinction.

## 2. Cubic graph consequence, with a certified size

For d=3 choose the sign of each X_e as the edge color, and give a vertex the majority sign of its three incident edges. The law is unbiased by global Gaussian sign symmetry. If a cut edge has distinct majority signs at its endpoints, it is a minority edge at one of them; hence the number of cut edges is no larger than the number of mixed vertices. A mixed vertex has exactly two disagreeing pairs of incident edges. The Gaussian angle formula then gives the expected cut edges per vertex ≤
c_R=(3/(2π)) arccos(λ_R/4).
Equivalently 3ν/2≤c_R on the universal cubic tree. Symmetric edge noise can be obtained from the independent Gaussians on its two oriented arcs, so this is a local rule in the source's definition with vertex radius at most R+1.

Using θ_R<π/(R+1) proves the explicit inequality
c_R < (3/(2π)) arccos((1+2√2 cos(π/(R+1)))/4).
At R=350 this is <0.140398, as certified by rational bounds below. The source's fibre-transfer and rebalancing theorem (no need for the computerized message part) now yields for every cubic multigraph
bisection width ≤ 0.140398 N+2^351√N+2.
For N≥2^740 the two remaining terms are less than 0.000002N, so the hand bound bisection width ≤0.1404N holds at this explicit size. This is still very large, but differs dramatically from needing radius on the order of ten thousand for the original truncated vertex-wave/edge-sum formula. It does not improve the asymptotic 0.1404 constant; it implements it with a shorter local rule. The source's separate min-sum rule claims the better 0.1202 asymptotic bound, which we have not improved.

Numerical illustrations (not used for the certificate): the exact spectral expression c_R falls below 0.1404 first at R=339 (c_338≈0.140400172924, c_339≈0.140399886342). The source's displayed vertex-wave edge-sum correlation (V+2C_1+C_2)/(2(V+C_1)), V=1+3R/2, C_1=√2R, C_2=(5R−3)/4, first falls below the same target at R=9595. Our conservative bound uses radius 351 and the analytic inequalities rather than those numerical first-cutoff claims. At R=12, the optimized field yields c_R≈0.16236671, below 1/6 before the finite-size balancing cost.

## 3. Exact arithmetic certificate

The following rational-only JavaScript checks the explicit R=350 bound using Machin's formula for π, alternating arctangent series, the square lower bound for √2, and alternating cosine series. The conservative lower correlation is (1+2 S(1−(π_upper/351)^2/2))/4. It exceeds the cosine upper bound for argument 2π_lower·0.140398/3. Since cosine decreases on this interval the desired arc-cosine bound follows. The gap check for N=2^740 is also exact.
```js
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a}
function F(a,b=1n){let g=gcd(a,b);return [a/g,b/g]}
function add(a,b){return F(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function neg(a){return [-a[0],a[1]]}
function sub(a,b){return add(a,neg(b))}
function mul(a,b){return F(a[0]*b[0],a[1]*b[1])}
function div(a,b){if(b[0]<0n)return div(neg(a),neg(b));return F(a[0]*b[1],a[1]*b[0])}
function pow(a,n){let r=F(1n);for(let i=0;i<n;i++)r=mul(r,a);return r}
function cmp(a,b){let t=a[0]*b[1]-b[0]*a[1];return t>0n?1:t<0n?-1:0}
function atanBounds(k,n){let s=F(0n),x=F(1n,BigInt(k));for(let j=0;j<n;j++){let term=div(pow(x,2*j+1),F(BigInt(2*j+1)));s=add(s,j%2?neg(term):term)}let t=div(pow(x,2*n+1),F(BigInt(2*n+1)));let q=add(s,n%2?neg(t):t);return n%2?[q,s]:[s,q]}
let [a,b]=atanBounds(5,30),[c,d]=atanBounds(239,10),piLo=sub(mul(F(16n),a),mul(F(4n),d)),piHi=sub(mul(F(16n),b),mul(F(4n),c));
let L=F(314159265358979n,100000000000000n),U=F(314159265358980n,100000000000000n),S=F(141421356237309n,100000000000000n);
if(cmp(piLo,L)<=0||cmp(piHi,U)>=0||cmp(pow(S,2),F(2n))>=0)throw Error("constant bound");
let rho=div(add(F(1n),mul(mul(F(2n),S),sub(F(1n),div(pow(div(U,F(351n)),2),F(2n))))),F(4n));
let x=div(mul(mul(F(2n),L),F(140398n,1000000n)),F(3n));
let cc=add(sub(add(sub(F(1n),div(pow(x,2),F(2n))),div(pow(x,4),F(24n))),div(pow(x,6),F(720n))),div(pow(x,8),F(40320n)));
if(cmp(rho,cc)<=0)throw Error("correlation bound");
if(cmp(add(F(1n,2n**19n),F(2n,2n**740n)),F(2n,1000000n))>=0)throw Error("finite size");

```

## 4. Archive joins and scope

* [Gaussian angular rank-cut control](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gaussian-cut-rank-uniform-angular-bound.md) uses standardization and angular disagreement. Here an exact adjacency eigenmode controls the angle while preserving all edge variances.
* [Chebyshev versus Jacobi design](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/artin-chebyshev-noise-design-versus-jacobi-volume.md) distinguishes determinant-optimal designs from extracting a named direction. Our Jacobi eigenvector is optimal for the adjacency covariance functional, not an all-moment determinant; the phase equation is the finite Chebyshev boundary recurrence.
* [Parity Gaussian stationary threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/parity-gaussian-linear-rank-universal-stationary-cutoff.md) obtains a scalar exact cutoff from an extremal stationary condition. Here the scalar equation is a boundary condition, derived from a positive eigenvector rather than fitting a tail.

The peer's [signed two-terminal coupling](https://github.com/eliottcassidy2000/math/commit/19b2e11f1efee8fd66604504a1dce1503de1a96c) controls exact edge disagreement for prescribed law, whereas our radial eigenmode chooses the initial Gaussian law before transfer. The two results address different parts of the same architecture. Next: nonradial or vector-valued Gaussian wave banks, finite-depth message dynamics, and sharper finite-graph balancing exploiting actual covariance decay. No claim about the unidentified extremal cubic graphs, the stronger computerized cut constant, or Pollock/Collatz.
