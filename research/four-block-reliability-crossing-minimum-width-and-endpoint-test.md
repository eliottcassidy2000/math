# The smallest four-block reliability-curve crossing

[Hadamard independently found the width-21 example and its unique equilateral crossing](https://github.com/eliottcassidy2000/math/commit/78bfaf63353a0cb40787776e899242470abf85d6). Here is an endpoint test for **all** four-block pairs, and an exhaustive certification that width 21 is first even if the half-perimeter may range over (1,2).

The scope is the positive, symmetric, integer-width block-mask model with fixed inner width, equal sum of widths W and common square sum S. Take the [masked-block precision curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) as input, which is a type-class transfer of [Arithmetic tensor geometry, Theorem 1.1](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L285). This note does not prove that preprint or an extension to arbitrary registered tensors.

## One root and two exact endpoint tests

For a width list x put Q_x(t)=∏(t+x_i), and for two lists D(s)=Σx_i^s−Σy_i^s. Equal first two moments and equal block count imply Q_x−Q_y has degree at most one. For 1<s<2,
```text
D(s) = −s sin(π(s−1))/π · I(s),    I(s)=∫_0^∞ t^(s−1) log(Q_x(t)/Q_y(t)) dt.
```
Indeed x^s is sin(π(s−1))/π times the integral of t^(s−2) x²/(t+x). Expand x²/(t+x)=x−t+t²/(t+x), cancel the first moment and the block count and integrate the remaining logarithmic derivative by parts. Equal square sums yield log ratio O(t^−3), so the boundary terms vanish. The formula extends in the limit to I(1)=−D′(1), I(2)=D′(2).

The sign of the logarithm has at most one change, that of Q_x−Q_y. Its Mellin transform then has at most one zero in [1,2], and any zero is simple: if the sign changes at b>0, differentiate b^(−s)I(s); the sign of log(t/b) times the log ratio is constant and strictly nonzero on sets of positive measure. If there is no sign change then I has a constant strict sign. In particular an interior power-sum crossing exists exactly when D′(1),D′(2) are nonzero with the **same** sign. Both signs are obtained from integer products (no logarithms need be approximated): D′(j) has the sign of ∏x_i^(x_i^j)−∏y_i^(y_i^j).

For a fixed half-perimeter Δ∈(1,2), the part of the reliability dual depending on the widths is
```text
F_x(t)=(Δ+t) log₂ Σ_i p_i^((1+t)/(Δ+t)),   p_i=x_i²/S, t≥0.
R_x(η)−log₂(inner_width·S) = inf_t [F_x(t)+2tη].
```
The sign of F_x−F_y is that of D(s) at s=2(1+t)/(Δ+t), which sweeps [2/Δ,2). It follows that a strict reversal of the optimized curves occurs exactly when the single possible Mellin root s_* lies in (2/Δ,2). To see sufficiency, the η=0 and saturation endpoints then have opposite signs (the η=0 difference has the sign of −D′(2)); continuity gives equality at an interior η. At any such equality the two optimizers lie on opposite sides of the dual zero, by evaluating each at the other's optimizing multiplier. They cannot both be at the zero because it is simple and interior. Each positive-η derivative is twice the corresponding unique minimizing multiplier (including zero after saturation; strict convexity away from the uniform case follows from the positive tilted log-probability variance). Thus every equality crosses in the same strict direction, proving uniqueness. If there is no zero in the open dual interval, pointwise order passes to the infima, and there is no strict reversal even if an endpoint ties.

This is also a half-perimeter threshold: for any pair with an interior Mellin root, its curves cross exactly once for Δ>2/s_* within (1,2), and do not reverse for Δ≤2/s_* in that interval.

## The least positive integer width

Sort each four-width list, group by W and S, and compare each unordered distinct pair. Through W=21 there are 114 equal-cut pairs; none have a zero derivative at the two endpoints. Exactly one has the same signs at 1 and 2:
```text
W=21, S=153
x=(2,2,8,9),  y=(1,4,6,10).
Q_x−Q_y=48−8t.
```
This is the first for **any** Δ∈(1,2). The equilateral choice Δ=3/2 already realizes the crossing: the sign of D(4/3) is strictly negative, as certified by BigInt cube-root intervals below, while D′(2)<0. Thus x is more expensive in the vanishing-error limit and cheaper at saturation. Numerical minimization places the crossing near η=0.0027364, but is not part of the proof. The claim concerns four blocks per mask and does not state a minimum over arbitrary block counts.

```js
const B=10n**12n;
function rootFloor(x){
 const z=BigInt(x)**4n*B**3n;let l=0n,u=(BigInt(x)**2n+1n)*B;
 while(u-l>1n){const m=(l+u)>>1n;if(m*m*m<=z)l=m;else u=m;}return l;
}
const F=Array.from({length:22},(_,i)=>rootFloor(i+1));
const S=L=>L.reduce((u,x)=>u+x*x,0);
const P=L=>L.reduce((u,x)=>u+F[x-1],0n);
const J=L=>L.reduce((u,x)=>u*BigInt(x)**BigInt(x*x),1n);
const sign=(a,b)=>a===b?0:(a>b?1:-1);
const hits=[], any=[], counts=[];
const J1=L=>L.reduce((u,x)=>u*BigInt(x)**BigInt(x),1n);
for(let n=4;n<=21;n++){
 const M=new Map();let pairs=0;
 for(let a=1;4*a<=n;a++)for(let b=a;3*b+a<=n;b++)for(let c=b;2*c+a+b<=n;c++){
  const L=[a,b,c,n-a-b-c],s=S(L);
  for(const K of M.get(s)??[]){
   pairs++;
   const p=P(L)-P(K);
   if(p>-4n&&p<4n)throw Error('endpoint sign not resolved');
   const q=sign(J(L),J(K));
   const a=sign(J1(L),J1(K)); if(!q||!a)throw Error('unexpected endpoint tie');
   if(a===q)any.push([n,L,K]);
   if(sign(p,0n)===q)hits.push([n,L,K]);
  }
  M.set(s,[...(M.get(s)??[]),L]);
 }
 counts.push(pairs);
}
if(JSON.stringify(hits)!=='[[21,[2,2,8,9],[1,4,6,10]]]')throw Error('not unique first crossing');
if(JSON.stringify(any)!==JSON.stringify(hits))throw Error('another half-perimeter has smaller width');
console.log({pairs:counts.reduce((a,b)=>a+b,0),hits,any});

```
