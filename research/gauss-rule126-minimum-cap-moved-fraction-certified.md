# Rule 126 at its smallest possible move cap: 33.13209% to 33.16278% must move

The [deadline-cover dual](https://github.com/eliottcassidy2000/math/blob/08f647b5e4265c7e92354986a0688013827e3fec/research/gauss-rule126-transport-feasible-edge-modulus.md) gives a rationally certified bracket for the frontier height at the least feasible cap b. In the limit, at least 0.3313209 and at most 0.3316278 of the triples must move. This is about **fraction of triples moved**, not the fraction of panel width traversed (b≈0.13954). The value is also the limit along the actual minimum feasible cap at each finite width. The result is independent of any eventual feasibility of flooring b onto the finite mesh.

## Two synthetic deadline boards, including below feasibility

For the first three rows, use the known exact bracket 9144/65536≤b≤9146/65536 from the [unconstrained carry calculation](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md). Work in units of one cell at grid size n, and let L,U be those endpoints rounded outward to grid units. The continuum deadline at x has endpoint y=min(n,x+bn) and cost B(y)−A(x); the other orientation is already dominated. Use actual common mass C per cell, as in [Hadamard's exact continuum replay](https://github.com/eliottcassidy2000/math/blob/e06319050b9996d96025c09be01485498a2253bc/04-computation/hadamard_rule126_transport_continuum.js), not min of the two aggregated cell totals.

- **Lower bound on retained mass:** for each continuum start x<n, let i=floor(x). The grid interval (i,min(n,i+U+1)] contains the continuum interval (x,y]. Give it cost max(0,B(min(n,i+L))−A(i+1)). This cost is no larger than the true deadline cost, because y≥min(n,i+L), x≤i+1, and true feasibility makes the cost nonnegative. Replacing all intervals in a true certificate by these bigger, cheaper intervals only reduces its cost, including the common mass paid on uncovered points. Coalescing duplicate enlarged intervals is harmless. Thus the optimum on this synthetic board is at most the true retained mass.
- **Upper bound on retained mass:** for each grid start i use the shorter interval (i,min(n,i+L)] but charge B(min(n,i+U))−A(i). Its true interval at start i covers more at no higher cost. Replacing every selected shorter interval gives a continuum certificate no dearer. Thus the optimum on the second board is at least the true retained mass.

Both boards have nonnegative forward costs and monotone ends; the [linear deque](https://github.com/eliottcassidy2000/math/blob/ba7dbff2c6ca051aa63ae0818c4acbf7a93f33ba/research/rule126-transport-frontier-linear-prefix-deque.md) applies. The clipped board is an interval-packing certificate, not a claim of transport at the infeasible cap. Notice that no uniform rate constant is needed; this complements [Euler's convergence rate](https://github.com/eliottcassidy2000/math/blob/5ddd989b5fbacb3ae4db1bd688e357be3c0666d7/research/euler-rule126-exponential-feasible-edge-rate.md).

| Cells | Lower bound on moved fraction | Upper bound |
|---:|---:|---:|
| 4,096 | 0.331045 | 0.337036 |
| 16,384 | 0.331187 | 0.332995 |
| 65,536 | 0.331280 | 0.332149 |
| 262,144 | 0.3313209 | 0.3316278 |

## Replay

Copy the continuum replay through the line defining zero and sub, stopping before function profile. Append the following and invoke exact(12), exact(14), exact(16). All masses and ordering decisions are over Q(sqrt(17)); the floating decimal proposals are checked exactly before reporting.

```js
function cap(A,B,C,h,skip,wcap){
 const n=A.length,P=[zero],Q=[zero],F=[zero],dq=[];let j0=0;
 for(let i=0;i<n;i++){P.push(add(P[i],A[i]));Q.push(add(Q[i],B[i]));}
 for(let j=1;j<=n;j++){
  while(j0<dq.length&&dq[j0][0]<j)j0++;
  const i=j-1,E=Math.min(n,i+h),W=Math.min(n,i+wcap);
  let q=sub(Q[W],P[Math.min(n,i+skip)]);if(sign(q)<0)q=zero;
  const v=add(F[i],q);
  while(j0<dq.length&&sign(sub(dq.at(-1)[1],v))>=0)dq.pop();
  dq.push([E,v]);
  const cs=add(F[i],C[i]);F.push(sign(sub(cs,dq[j0][1]))<0?cs:dq[j0][1]);
 }
 return [sub(P[n],F[n]),P[n]];
}
function exact(k){
 let U=[cross],V=[panel],W=[delta];
 for(let j=0;j<k;j++){const f=a=>a.flatMap(v=>[T(v,0),T(v,1)]);U=f(U);V=f(V);W=f(W);}
 const unit=v=>sum(v).map(x=>x*kg),A=U.map(unit),B=V.map(unit),C=A.map((v,i)=>sub(v,residual(W[i],k,i)[0]));
 const n=1<<k,L=Math.floor(9144*n/65536),U0=Math.ceil(9146*n/65536);
 const [a,am]=cap(A,B,C,L,0,U0),[b,bm]=cap(A,B,C,U0+1,1,L);
 const eps=1000000n,num=([x,y])=>Number(x)+Math.sqrt(17)*Number(y);
 let lo=BigInt(Math.floor(Number(eps)*num(a)/num(am))),hi=BigInt(Math.ceil(Number(eps)*num(b)/num(bm)));
 if(sign(sub(a.map(x=>x*eps),am.map(x=>x*lo)))<0||sign(sub(b.map(x=>x*eps),bm.map(x=>x*hi)))>0)throw Error("round");
 return {k,L,U0,lo:Number(lo)/1e6,hi:Number(hi)/1e6};
}
for(const k of [12,14,16])console.log(exact(k));
```

Archive lenses: [marked reads and common witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) distinguish measured common mass from aggregate agreement; [the primorial-scale mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) uses a blocked interval plus marked exceptions instead of an unbounded scan; [the 24-cell invariant-line obstruction](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md) warns that abstract symmetries alone do not preserve the actual coordinate carrier. Neither Rule 30 nor Gilbreath is proved here.

## Deeper streaming replay

At depth 18, the projected uncanceled bottleneck is exactly 36,580 cells, so the same quantile rounding proves 36579/262144≤b≤36581/262144. The depth-first carry pass builds only the three mass histograms, not all intermediate carry vectors. Use this alternative block after the same prelude:

```js
function cap(A,B,C,h,skip,wcap){
 const n=A.length,P=[zero],Q=[zero],F=[zero],dq=[];let j0=0;
 for(let i=0;i<n;i++){P.push(add(P[i],A[i]));Q.push(add(Q[i],B[i]));}
 for(let j=1;j<=n;j++){
  while(j0<dq.length&&dq[j0][0]<j)j0++;
  const i=j-1,E=Math.min(n,i+h),W=Math.min(n,i+wcap);
  let q=sub(Q[W],P[Math.min(n,i+skip)]);if(sign(q)<0)q=zero;
  const v=add(F[i],q);
  while(j0<dq.length&&sign(sub(dq.at(-1)[1],v))>=0)dq.pop();
  dq.push([E,v]);
  const cs=add(F[i],C[i]);F.push(sign(sub(cs,dq[j0][1]))<0?cs:dq[j0][1]);
 }
 return [sub(P[n],F[n]),P[n]];
}
function exact(k){
 const A=[],B=[],C=[],n=2**k,unit=v=>sum(v).map(x=>x*kg);
 function rec(a,b,len,i){
  if(len===k){
   const x=unit(a),y=unit(b),[p,m]=residual(a.map((v,j)=>v-b[j]),k,i);
   if(sign(sub(sub(x,y),sub(p,m))))throw "balance";
   A.push(x);B.push(y);C.push(sub(x,p));return;
  }
  for(let d=0;d<2;d++)rec(T(a,d),T(b,d),len+1,2*i+d);
 }
 rec(cross,panel,0,0);
 let i=0,j=0,a=A[0],b=B[0],d=0;
 while(i<n&&j<n){d=Math.max(d,Math.abs(i-j));let s=sign(sub(a,b)); if(s<0)b=sub(b,a);if(s>0)a=sub(a,b);if(s<=0)a=A[++i];if(s>=0)b=B[++j];}
 if(i!==n||j!==n)throw "different totals";
 const L=d-1,U0=d+1;
 const [aa,am]=cap(A,B,C,L,0,U0),[bb,bm]=cap(A,B,C,U0+1,1,L);
 const eps=10000000n,num=([x,y])=>Number(x)+Math.sqrt(17)*Number(y);
 let lo=BigInt(Math.floor(Number(eps)*num(aa)/num(am))),hi=BigInt(Math.ceil(Number(eps)*num(bb)/num(bm)));
 if(sign(sub(aa.map(x=>x*eps),am.map(x=>x*lo)))<0||sign(sub(bb.map(x=>x*eps),bm.map(x=>x*hi)))>0)throw Error("round");
 return {k,L,U0,lo:Number(lo)/1e7,hi:Number(hi)/1e7};
}
console.log(exact(18));
```
