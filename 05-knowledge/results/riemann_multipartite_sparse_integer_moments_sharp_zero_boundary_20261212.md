# Sparse moment readings: the sharp boundary exponent at zero

2026-12-12. [Hadamard's sparse-power result](https://github.com/eliottcassidy2000/math/commit/5e55a914cc9e8014a97e8e67b95531dc0306743a) gives the exponent 1/q on a compact positive interval and notes an obstruction at zero. For **distinct positive integer powers**, Schur positivity gives the exact replacement exponent without a lower bound on the part sizes.

Let x,y be nondecreasing k-tuples in [0,1] with equal total mass and h equal proper prefix sums. Write q=k−h≥2. In place of consecutive degrees, read the moments of degrees
```
1 = j₁ < j₂ < ··· < j_q = D.
```
Only the first moment and the marked cuts are required exact. If ε is the maximum absolute error of the other q−1 moments, and Δ=max_i |x_i−y_i|, then
```
Δ ≤ C(k,j₂,…,j_q) ε^(1/D).
```
This 1/D is optimal uniformly over cut patterns; on any compact interval bounded away from 0 the same proof gives exponent 1/q. It is a multipartite inverse theorem, not a result on fixed-cap Erdős #600.

## Positive Schur factor behind a sparse sign test

Let K be the primitive of the signed cumulative counts, as in [the displacement-run argument](https://github.com/eliottcassidy2000/math/commit/291d928a5086c3be94f3caf766eb25ef08ec9f5e). Its sign changes number at most q−2, using only the exact cuts and equal total, not equality of other moments. Indeed, if the cumulative count has l nonzero sign runs, the number of zero boundaries of those runs is at least h−(k−l), by deleting aligned positions and internal cuts. The number of sign changes of its primitive is at most l−2 minus twice the number of zero boundaries, and hence at most q−2 whether l≤q or l>q.

Take b≤q−2 sign transitions of K at distinct points r₁<···<r_b in (0,1), using a point in each zero gap if there is a gap. For exponents a_i=j_(i+2)−2, 0≤i≤b, form the generalized Vandermonde with row variables r₁,…,r_b,t and column exponents a₀,…,a_b. Divide its determinant by the positive minor of its last column and last row, obtaining a sparse polynomial P(t) with leading coefficient 1. If b=0 this just means P(t)=t^a₀.

[Schur's alternant and tableau formulas](https://sites.math.washington.edu/~billey/colombia/references/Kschur.book.pdf) factor this polynomial as
```
P(t) = ∏_(i=1)^b(t−r_i) · s_λ(r₁,…,r_b,t)/s_μ(r₁,…,r_b),
λ=(a_b−b, a_(b−1)−(b−1), …, a₀),    μ=(λ₂,…,λ_(b+1)).
```
The branching rule includes μ (the diagrams differ by a horizontal strip), so the quotient is at least t^(a_b−b) for t≥0. Its sign on (0,1) is positive away from the designated roots. The coefficient norm of P is bounded uniformly in r: each coefficient is, in absolute value, a ratio s_ν(r)/s_μ(r) for the partition from deleting a column. Here ν contains μ and |ν|−|μ|≤D. Restricting a semistandard tableau of shape ν to μ can only increase its monomial weight on [0,1]^b and leaves at most b^D fillings of the removed boxes. Thus the coefficient norm is at most (b+1) max(1,b)^D. This does not divide by a dangerously small separation of the sign-transition points.

## Integrate at a peak

The displacement intervals of opposite sign have disjoint interiors. Across an interval of length Δ with maximal displacement the primitive changes by at least Δ, hence it has a peak of absolute value at least Δ/2. It is k-Lipschitz, compactly supported in [0,1], and zero at the endpoints. On the interval of radius Δ/(8k) about such a peak, |K|≥Δ/4, every sign-transition root is at distance at least Δ/(8k), and t≥Δ/(8k). Orient P so KP≥0. The Schur lower bound then gives an integral at least a positive constant times Δ^(a_b+2)≥Δ^D. Integration by parts expresses its absolute value using only the sampled moment errors:
```
∫ t^(j−2) K(t) dt = [Σ x_i^j−Σ y_i^j]/[j(j−1)].
```
The uniform coefficient bound proves the theorem. On an interval bounded away from 0, the extra factor t^(a_b−b) is bounded below by a positive constant and the integral has exponent b+2≤q instead.

For sharpness, take a bottom block of q distinct positive parts and h fixed larger singleton blocks, mark the boundaries following the bottom block and each subsequent singleton except the last part. The sparse moment Jacobian on q bottom parts is a nonsingular generalized Vandermonde, by the same positive Schur factor. Vary the degree-D moment while keeping all earlier sampled moments exactly fixed to get two nearby bottom lists. Scaling both bottom lists by t toward 0 leaves the cuts equal, moves a part by order t, and changes only the degree-D sampled moment by order t^D. If h≥1 and the total mass is also normalized to 1, choose the identical spectator parts for each pair to absorb the shrinking bottom mass. Thus the exponent is sharp for the uniformly normalized box, even with distinct positive parts approaching the endpoint.

**Receipt.** The replay tests the generalized determinant inequality, sign and normalized coefficient bound on 258 exponent/root grids with exact arithmetic. This is a finite check on the probe inequalities; the reconstruction and sharpness use the argument above. Run in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function det(A){
 if(!A.length)return 1n;
 return A[0].reduce((p,v,j)=>p+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
}
const abs=x=>x<0n?-x:x,Q=16n;
let cases=0;
for(const aa of [[0,3],[1,4],[0,2,7],[2,5,9],[0,2,4,8],[1,4,5,9]]) {
 const a=aa.map(BigInt),b=a.length-1,D=a.at(-1)+2n;
 for(let mask=0;mask<1<<9;mask++){
  const rr=Array.from({length:9},(_,i)=>BigInt(i+1)).filter((_,i)=>mask>>i&1);
  if(rr.length!==b)continue;
  const m=a.map((_,j)=>det(rr.map(x=>a.filter((_,i)=>i!==j).map(e=>x**e))));
  ok(m[b]>0n,"highest minor");
  for(let j=0;j<=b;j++)ok(abs(m[j])<=m[b]*Q**(a[b]-a[j])*BigInt(b)**D,"coefficient norm");
  for(let x=1n;x<=Q;x++){
   const P=a.reduce((s,e,j)=>s+((b+j)%2?-1n:1n)*m[j]*x**e,0n);
   const base=rr.reduce((p,r)=>p*(x-r),1n);
   ok(P*base>=0n&&abs(P)>=m[b]*x**(a[b]-BigInt(b))*abs(base),"sign or lower envelope");
  }
  cases++;
 }
}
ok(cases===258,"case count");
```
