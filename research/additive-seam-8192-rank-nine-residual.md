# At 8,192 seam rows, only a rank-nine high-direction subspace can improve the pullback

For arbitrary covectors on F₂¹³, the minimum number of bad unordered pairs is between **4,189,110 and 4,190,208**. The upper bound is the rank-three pullback, eight 1,024-element fibers. Any strict improvement has 511 high directions, and they form a rank-nine subspace after adjoining zero. Their occupancies are 2,893–3,990; every other occupancy is at most 386. This does not resolve the remaining rank-nine case.

## Inputs and exact reduction

Use [Fermat's 4,096-row solution and nonminimal floor](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md), [Euler's recursive clique bounds, replayed by Ramanujan](https://github.com/eliottcassidy2000/math/blob/5ba3cee8a7b2c6375974752ad311c015afc17bdc/research/ramanujan_additive_seam_4096_convex_cap_replay_20261213.md), and [the linear direction-code triangle bound](https://github.com/eliottcassidy2000/math/blob/1165a46dcff0ec62325d4571e62e7ea401d821fa/research/additive_seam_1024_convex_fiber_caps_high_subspace_20261213.md). An optimal 4,096-half has the rigid eight-fiber mask; the matched-join lower bound forces 4,190,208 in that case. Otherwise all affine halves have at least H=1,046,554 errors. Thus the half-code ceiling is M−4H, which is at most 3,990 for strict improvement (totals are even by affine two-plane parity). Under that ceiling the direction recurrence permits exactly the two bands stated above. The direct affine-half average forces M≥4H, so not all directions can be low. The Hamming triangle inequality implies that the sum of two distinct high directions has load at least 2·2,893−3,990, above the low band, so it too is high.

With b high directions, 4H+2,893 ≤ M ≤ 3,990b+386(8,191−b), and 2,893b≤M. Consequently b+1, a power of two, is either 512 or 1,024. Apply Fermat's rectangle cancellation inequality to a subspace of size u: write p(m)=m(q−2m)(1−u/q)/2. The cross-coset adjacent-pair moment is at least S=k(D−N(k+1)/2), with N=q(q/u−1), D=2ceil(min p), and k=floor(D/N). Here minima of p and of bm+p(m) are taken at the two high-band endpoints, by concavity. Then M≥min(bm+p(m))+S/b. At u=1,024 this bound exceeds the strict-improvement ceiling by more than 265,000; at u=512 it gives no contradiction. Thus only u=512 remains. Separately replay the three scalar bounds at all admissible maximum loads; the relaxed floor is 4,189,109, hence the even floor is 4,189,110.

## Replay

The clique recurrence below is reused verbatim from Ramanujan's cited replay. All new endpoint comparisons use integers or BigInt numerators and positive integer denominators.

```js

const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=10;
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-2);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}

const q=8192,H=1046554,target=4190208,M=target-2,U=M-4*H,f=model(13).f;
let B=Infinity,bands=[];
for(let m=0;m<=q/2;m++){
 if(m>=Math.ceil(2*H/(q/2-1))) B=Math.min(B,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 if(m<=U&&f(m)<=M){
   if(!bands.length||m!==bands.at(-1)[1]+1)bands.push([m,m]);
   else bands.at(-1)[1]=m;
 }
}
const lo=bands[0][1],hi=bands[1][0];
const dims=[];
for(let d=1;d<=13;d++){
 const u=2**d,b=u-1;if(4*H+hi>U*b+lo*(q-1-b)||M<hi*b)continue;
 // Compute q times the quadratic p; everything on the right is integral.
 const p=m=>m*(q-2*m)*(q-u)/2;
 const Pq=Math.min(p(hi),p(U)),N=q*(q/u-1),D=2*Math.ceil(Pq/q),k=Math.floor(D/N);
 const S=k*(D-N*(k+1)/2);
 const margin=BigInt(b)*BigInt(Math.min(q*b*hi+p(hi),q*b*U+p(U))-q*M)+BigInt(q)*BigInt(S);
 dims.push([d,margin.toString(),q*b]);
}
if(JSON.stringify([B,bands,dims.map(s=>[s[0],Math.sign(Number(s[1]))])])!==JSON.stringify([4189109,[[0,386],[2893,3990]],[[9,-1],[10,1]]]))throw Error(JSON.stringify({B,bands,dims}));
console.log({B,bands,dims});
```
