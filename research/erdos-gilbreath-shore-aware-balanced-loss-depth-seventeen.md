# Shore-aware two-sided loss certificates through depth 18

Let a real absolute-difference cone have depth n, base values in [0,M], apex A and deficit δ=M−A. Write d_L,d_R for the distances of the base endpoints from {0,M}. At depth 16,
`min(d_L,d_R) ≤ (66276/359)δ`.
At depth 17, min(d_L,d_R) ≤ (1239/5)δ = 247.8δ. The fixed-threshold depth-16 factor is about 184.61, versus about 210.19 in the [single-selector depth-16 certificate](https://github.com/eliottcassidy2000/math/blob/fe25794ce9a025e560b63d37f6617928963576ca/research/hardy-gilbreath-two-sided-loss-depth-fifteen.md). A [word-adaptive depth-16 certificate](https://github.com/eliottcassidy2000/math/blob/5923817e0dffa06f41fd598568a8625405ecd778/research/lagrange-gilbreath-depth-sixteen-mixed-certification.md) is stronger there, at about 180.96. These are synthetic real-cone bounds, not an assertion of sharpness or a result about consecutive primes.

The [two-sided loss ledger](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) uses normalized sibling losses and the last marked deficit as a common simplex. Take the [finite selector bank](https://github.com/eliottcassidy2000/abstract-structures/blob/2ecdbf2a85289de7a62a0dbd55fb142249c0f5cc/abstract-concepts/gilbreath-balanced-finite-ledger-bank-depth15.md), but make its cap fallback depend on the *selected shore*. At row depth k and marked position m, an unmarked site i has coefficient at most the central binomial on i−1 labels when i>m and on k−i−1 labels when i<m. At i=m use 1. These are the named-shore versions of the [position-specific Sperner bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md).

Use T=300 at depth 16 and T=470 at depth 17. If δ≥M/T then the factor T/2 suffices. Under δ<M/T, a bit-zero child with opposite-side parents would have the three deviations sum to M. Any joint bound at most Tδ rules this out. Independently choose a constant shore bound or a ledger bound at each of the three sites, sum first, and then maximize over the common simplex. Every candidate sum is valid; a coordinatewise minimum of two coefficient vectors need not be. Use different valid lower selectors for the left and the right endpoints if useful, without changing the shared loss vector. Each pair's maximum possible smaller read is bounded by the convex hull of its paired coefficients; its candidates are a column or a crossing with the diagonal between two columns. Only two reflected-half turn words need full bank refinement at this threshold. A maximizing word for the certificate is 0000011111111110; its top coefficient pair crosses at loss indices 4 and 10. At depth 17 the bank refines six words; the maximizing certificate word is 00000111111111110 and its crossing also uses loss indices 4 and 10. Neither word is a witness cone.

For fixed M>0 it suffices to check base inputs with no cone entry equal to M/2: the exceptional sets lie in a finite union of hyperplanes, since the cone entries are homogeneous piecewise linear in the independent base entries. The uniform inequality extends to the ties and to δ=0 by continuity. This also justifies assigning one unambiguous half-bit throughout the replay.

## A further exact optimization for this certificate

For fixed T, path and finite bank of valid endpoint upper vectors B (with both shores represented), one need not pick just one left and one right. The envelope bound is exactly the linear program maximizing z subject to z≤b·λ for every b∈B, λ≥0 and Σλ=1. Its dual is the minimum, over probability weights on the vectors in B, of the largest coordinate of their average. The same λ is used for all reads. This gives a certified route to combining several selectors without treating per-coordinate winners as a new valid bound. The numeric claims above do not require solving that larger program.

## Replay (JavaScript)

```js

function run(n,T){
 const Z=Array(n+1).fill(0), cap=(n,i)=>{let N=Math.max(i,n-i)-1,a=1;if(N<0)return a;for(let j=1;j<=(N>>1);j++)a=a*(N+1-j)/j;return a};
 function same(x,y,z,cx,cy,cz){const a=[x,y,z],c=[cx,cy,cz];for(let mask=1;mask<7;mask++){let m=-Infinity;for(let i=0;i<=n;i++){let v=0;for(let j=0;j<3;j++)v+=(mask>>j&1)?c[j]:a[j][i];if(v>m)m=v;}if(m<=T)return true;}return false;}
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]), mx=a=>Math.max(...a);
 const eq=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k===r))),tail=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k<r)));
 const shore=(k,i,p)=>i===p?1:cap(i>p?i:k-i,0); function pairs(w,pick){
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let k=0;k<n;k++){
 let step=(w>>k)&1,m=p+step,s=p+1-step,u=[],l=[],bt=Array(k+2).fill(-1);
 u[m]=l[m]=tail[k];u[s]=l[s]=eq[k];bt[m]=1;bt[s]=0;
 function one(i,j,h){
 if(bits[h]===1){u[i]=sub(U[h],l[j]);l[i]=pick(Z,sub(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
 else {u[i]=add(u[j],U[h]);l[i]=pick(Z,sub(l[j],U[h]),sub(L[h],u[j]));if(bits[h]===0&&bt[j]>=0&&(mx(add(add(u[i],u[j]),U[h]))<=T||Math.min(mx(u[i]),shore(k+1,i,m))+Math.min(mx(u[j]),shore(k+1,j,m))+Math.min(mx(U[h]),shore(k,h,p))<=T || same(u[i],u[j],U[h],shore(k+1,i,m),shore(k+1,j,m),shore(k,h,p))))bt[i]=bt[j];}
 }
 for(let i=p-1;i>=0;i--)one(i,i+1,i);
 for(let i=p+2;i<k+2;i++)one(i,i-1,i-1);
 U=u;L=l;bits=bt;p=m;
 }return [U[0],U[n]];
 }
 const pickS=score=>(...ls)=>{let b=ls[0],v=score(b);for(let j=1;j<ls.length;j++){let s=score(ls[j]);if(s>v){b=ls[j];v=s;}}return b};
 const base=pickS(a=>a.reduce((v,x)=>v+x*Math.abs(x),0));
 const opts=[pickS(a=>a.reduce((s,x)=>s+x,0)),pickS(a=>mx(a)),pickS(a=>-mx(a.map(x=>-x))), ...Array.from({length:n+1},(_,i)=>pickS(a=>a[i]))];
 function hub(a,b){
 let P=0,Q=1, pair=[0,0];
 for(let i=0;i<=n;i++){let p=Math.min(a[i],b[i]);if(p*Q>P){P=p;Q=1;pair=[i,i]}}
 for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let ci=a[i]-b[i],cj=a[j]-b[j];if(ci*cj>=0)continue;let p=a[i]*(-cj)+a[j]*ci,q=ci-cj;if(q<0){p=-p;q=-q}if(p*Q>P*q){P=p;Q=q;pair=[i,j]}}
 return {P,Q,pair,v:P/Q};
 }
 let W=[];for(let w=0;w<1<<n;w+=2){let [a,b]=pairs(w,base),H=hub(a,b);W.push({w,a,b,H})}
 W.sort((a,b)=>b.H.P*a.H.Q-a.H.P*b.H.Q); const first=W[0].H;let ans={v:T/2,P:T,Q:2},witness,processed=0;
 for(let {w,a,b,H} of W){if(H.P*ans.Q<=ans.P*H.Q)break;processed++;let L=[a],R=[b];
 for(let f of opts){let [l,r]=pairs(w,f);L.push(l);R.push(r);}
 let h=H;for(let a of L)for(let b of R){let g=hub(a,b);if(g.P*h.Q<h.P*g.Q)h=g;}
 if(h.P*ans.Q>ans.P*h.Q){ans=h;witness=w.toString(2).padStart(n,"0").split("").reverse().join("");}
 }
 return {n,T,first,ans,witness,processed};
}
for (const [n,T,P,Q] of [[16,300,66276,359],[17,470,1239,5]]) {
  const {ans} = run(n,T);
  if (ans.P*Q !== P*ans.Q) throw Error(JSON.stringify(ans));
}
```

## Sharing the cap bits across the selector bank

At depth 17 this reduces the certificate further to **244.232δ**. The change is to share *certified half labels*, not the upper or lower coefficient vectors. Inductively, all runs refer to the same real cone and the same deficit ratio. When a cap-zero child's comparison is certified in any one selector, its outward parent's half is now known to every selector. The independently carried upper and lower forms can all use that shared fact in later outward steps. On a high child, each selector still subtracts its own valid inward lower bound. There is no coordinatewise splice. This transfers the [marked cut vs. unoriented read distinction](https://github.com/eliottcassidy2000/math/blob/12aa833cda046efd540f9a2f0bf2d05a0aa318df/05-knowledge/results/metagraph_port_rigidity_20261023/PROOF.md) to actual bit bookkeeping.

The bank is then extended using the [adversarial-loss selector](https://github.com/eliottcassidy2000/math/blob/cd5602574d3d841a702adc3b8e12dc5d86f6d717/research/gilbreath-adversarial-loss-selector-cuts-depth-fourteen.md). An approximate game solution only proposes valid runs and nonnegative integer blending weights. For every coordinate the weighted sum is checked with exact bounded integer arithmetic. At T=435 the maximum of the checked certificates is 244231662/1000000. As before, the finite set of 65,536 reflected-half words is covered by the exact base hull or by a weighted certificate; six need the latter test. The result is not an integer unit-deficit maximum.

### Shared-bit replay (run separately)

```js
function dual(forms){
 let n=forms.length,m=forms[0].length,S=1-Math.min(0,...forms.flat()); let bas=Array.from({length:m},(_,i)=>n+i);
 let a=forms[0].map((_,i)=>[...forms.map(r=>r[i]+S),...forms[0].map((_,j)=>+(i===j)),1]);a.push([...forms.map(()=>-1),...forms[0].map(()=>0),0]);
 while(true){let j=a[m].findIndex((x,i)=>i<n+m&&x< -1e-10);if(j<0)break;let k=-1,best=Infinity;for(let i=0;i<m;i++)if(a[i][j]>1e-10){let x=a[i].at(-1)/a[i][j];if(x<best-1e-10){best=x;k=i}}if(k<0)throw Error("unbounded");bas[k]=j;let d=a[k][j];a[k]=a[k].map(x=>x/d);for(let i=0;i<=m;i++)if(i!==k){let x=a[i][j];if(x!==0)a[i]=a[i].map((v,z)=>v-x*a[k][z]);}}
 let u=Array(n).fill(0);for(let j=0;j<m;j++)if(bas[j]<n)u[bas[j]]=a[j].at(-1);let q=u.reduce((x,y)=>x+y,0);let p=u.map(x=>Math.max(0,Math.round(1000000*x/q))),den=p.reduce((x,y)=>x+y,0);let num=Math.max(...forms[0].map((_,j)=>forms.reduce((tot,f,i)=>tot+p[i]*f[j],0)));const X=a[m].slice(n,n+m), Q=X.reduce((a,b)=>a+b,0);return [num/den,num,den,p,X.map(x=>x/Q)];
}

function run(n,T){
 const Z=Array(n+1).fill(0), cap=(n,i)=>{let N=Math.max(i,n-i)-1,a=1;if(N<0)return a;for(let j=1;j<=(N>>1);j++)a=a*(N+1-j)/j;return a};
 function same(x,y,z,cx,cy,cz){const a=[x,y,z],c=[cx,cy,cz];for(let mask=1;mask<7;mask++){let m=-Infinity;for(let i=0;i<=n;i++){let v=0;for(let j=0;j<3;j++)v+=(mask>>j&1)?c[j]:a[j][i];if(v>m)m=v;}if(m<=T)return true;}return false;}
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]), mx=a=>Math.max(...a);
 const eq=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k===r))),tail=Array.from({length:n},(_,k)=>Z.map((_,r)=>+(k<r)));
 const shore=(k,i,p)=>i===p?1:cap(i>p?i:k-i,0); function pairs(w,pick){
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let k=0;k<n;k++){
 let step=(w>>k)&1,m=p+step,s=p+1-step,u=[],l=[],bt=Array(k+2).fill(-1);
 u[m]=l[m]=tail[k];u[s]=l[s]=eq[k];bt[m]=1;bt[s]=0;
 function one(i,j,h){
 if(bits[h]===1){u[i]=sub(U[h],l[j]);l[i]=pick(Z,sub(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
 else {u[i]=add(u[j],U[h]);l[i]=pick(Z,sub(l[j],U[h]),sub(L[h],u[j]));if(bits[h]===0&&bt[j]>=0&&(mx(add(add(u[i],u[j]),U[h]))<=T||Math.min(mx(u[i]),shore(k+1,i,m))+Math.min(mx(u[j]),shore(k+1,j,m))+Math.min(mx(U[h]),shore(k,h,p))<=T || same(u[i],u[j],U[h],shore(k+1,i,m),shore(k+1,j,m),shore(k,h,p))))bt[i]=bt[j];}
 }
 for(let i=p-1;i>=0;i--)one(i,i+1,i);
 for(let i=p+2;i<k+2;i++)one(i,i-1,i-1);
 U=u;L=l;bits=bt;p=m;
 }return [U[0],U[n]];
 }
 const pickS=score=>(...ls)=>{let b=ls[0],v=score(b);for(let j=1;j<ls.length;j++){let s=score(ls[j]);if(s>v){b=ls[j];v=s;}}return b};
 const base=pickS(a=>a.reduce((v,x)=>v+x*Math.abs(x),0));
 const opts=[pickS(a=>a.reduce((s,x)=>s+x,0)),pickS(a=>mx(a)),pickS(a=>-mx(a.map(x=>-x))), ...Array.from({length:n+1},(_,i)=>pickS(a=>a[i]))];

 function pairsBank(w,selectors){
  let U=selectors.map(()=>[Z]),L=selectors.map(()=>[Z]),bits=[1],p=0;
  for(let k=0;k<n;k++){
   const step=(w>>k)&1,m=p+step,s=p+1-step,bt=Array(k+2).fill(-1);
   const u=selectors.map(()=>[]),l=selectors.map(()=>[]);bt[m]=1;bt[s]=0;
   for(let t=0;t<selectors.length;t++){
    u[t][m]=l[t][m]=tail[k];u[t][s]=l[t][s]=eq[k];
   }
   function one(i,j,h){
    let proved=false;
    for(let t=0;t<selectors.length;t++){
     const pick=selectors[t], a=u[t],b=l[t],A=U[t],B=L[t];
     if(bits[h]===1){a[i]=sub(A[h],b[j]);b[i]=pick(Z,sub(B[h],a[j]));}
     else {
      a[i]=add(a[j],A[h]);b[i]=pick(Z,sub(b[j],A[h]),sub(B[h],a[j]));
      if(!proved&&bits[h]===0&&bt[j]>=0){
       const x=shore(k+1,i,m),y=shore(k+1,j,m),z=shore(k,h,p);
       proved=mx(add(a[i],a[i]))<=T || Math.min(mx(a[i]),x)+Math.min(mx(a[j]),y)+Math.min(mx(A[h]),z)<=T || same(a[i],a[j],A[h],x,y,z);
      }
     }
    }
    if(bt[j]>=0){if(bits[h]===1)bt[i]=1-bt[j];else if(proved)bt[i]=bt[j];}
   }
   for(let i=p-1;i>=0;i--)one(i,i+1,i);
   for(let i=p+2;i<k+2;i++)one(i,i-1,i-1);
   U=u;L=l;bits=bt;p=m;
  }
  return U.flatMap(a=>[a[0],a[n]]);
 }

 function hub(a,b){
 let P=0,Q=1, pair=[0,0];
 for(let i=0;i<=n;i++){let p=Math.min(a[i],b[i]);if(p*Q>P){P=p;Q=1;pair=[i,i]}}
 for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let ci=a[i]-b[i],cj=a[j]-b[j];if(ci*cj>=0)continue;let p=a[i]*(-cj)+a[j]*ci,q=ci-cj;if(q<0){p=-p;q=-q}if(p*Q>P*q){P=p;Q=q;pair=[i,j]}}
 return {P,Q,pair,v:P/Q};
 }
 let W=[];for(let w=0;w<1<<n;w+=2){let [a,b]=pairs(w,base),H=hub(a,b);W.push({w,a,b,H})}
 W.sort((a,b)=>b.H.P*a.H.Q-a.H.P*b.H.Q); const first=W[0].H;let ans={v:T/2,P:T,Q:2},witness,processed=0;
 for(let {w,a,b,H} of W){if(H.P*ans.Q<=ans.P*H.Q)break;processed++;let h=H; const ss=[base,...opts],forms=[a,b];
 for(let k=0;k<=12;k++){
   const newForms=pairsBank(w,ss).filter(v=>!forms.some(f=>f.join()==v.join()));if(!newForms.length&&k)break;
   forms.push(...newForms);
   const [v,P,Q,p,X]=dual(forms);
   if(!Number.isSafeInteger(P)||!Number.isSafeInteger(Q)||Q<=0||p.some(x=>!Number.isSafeInteger(x)||x<0))throw Error('unsafe');
   if(!Number.isSafeInteger(P*h.Q)||!Number.isSafeInteger(h.P*Q))throw Error('unsafe pair');
   if(P*h.Q<h.P*Q)h={v,P,Q};
   if(h.P*ans.Q<=ans.P*h.Q)break;
   ss.push(pickS(a=>a.reduce((s,v,i)=>s+v*X[i],0)));
 }
 if(h.P*ans.Q>ans.P*h.Q){ans=h;witness=w.toString(2).padStart(n,"0").split("").reverse().join("");}
 }
 return {n,T,first,ans,witness,processed};
}
const {ans, processed} = run(17,435);
if (processed!==6 || ans.P*1000 > 244232*ans.Q) throw Error(JSON.stringify(ans));
```

## Depth 18: independent threshold per path

Allow the whole-form selector bank to use any one threshold per marked word, using the [word-adaptive construction](https://github.com/eliottcassidy2000/math/blob/5923817e0dffa06f41fd598568a8625405ecd778/research/lagrange-gilbreath-depth-sixteen-mixed-certification.md), and retain the shore-aware fallback. This independently certifies **363363/920** (about 394.96) at depth 18. The sorted base bounds at T=680 give a uniform pruning rule: once a path's base bound is no greater than the greatest certified bound already retained, all later paths can be skipped. Every retained threshold includes its own T/2 fallback, so the minimization cannot mix two incompatible deficit regimes. This run does not require the shared-bit extension above.

```js
function mixed(n,Ts,ss){const C=(n,k)=>{let v=1;for(let j=1;j<=k;j++)v=v*(n-j+1)/j;return v};
const cap=(n,i)=>{if(!n)return 1;let N=Math.max(i,n-i)-1;return C(N,N>>1)};
const ca=Array.from({length:n+1},(_,k)=>Array.from({length:k+1},(_,i)=>cap(k,i)));
const Z=Array(n+1).fill(0),tail=Array.from({length:n},(_,k)=>Z.map((_,i)=>+(i>k))),unit=Array.from({length:n},(_,k)=>Z.map((_,i)=>+(i===k)));
const a=(x,y)=>x.map((v,i)=>v+y[i]),d=(x,y)=>x.map((v,i)=>v-y[i]),M=x=>Math.max(...x);

function certify(P,Q,R,cp,cq,cr,T){
  if(M(a(a(P,Q),R))<=T || Math.min(M(P),cp)+Math.min(M(Q),cq)+Math.min(M(R),cr)<=T)return true;
  if(Math.max(...P.map((x,i)=>Math.min(x,cp)+Math.min(Q[i],cq)+Math.min(R[i],cr)))>T)return false;
  for(let mask=1;mask<7;mask++){
   let mm=-Infinity;
   for(let i=0;i<P.length;i++)mm=Math.max(mm,(mask&1?cp:P[i])+(mask&2?cq:Q[i])+(mask&4?cr:R[i]));
   if(mm<=T)return true;
  }
  return false;
}
const shore=(k,i,p)=>i===p?1:cap(i>p?i:k-i,0); function pairs(w,T,s){ const score=(x)=>{let tot=0;for(let i=0;i<=n;i++){let v=x[i];tot+=s===0?v*Math.abs(v):s===1?v:s===2?v*Math.abs(v)**2:s===3?v/(i+1):s===4?v*(i+1):s===5?v/(n+1-i):s===6?v*(v>0?1:2):s===7?v*(v>0?2:1):s===8?v*(n+1-i):0;}return s===9?Math.max(...x):s===10?Math.min(...x):tot;};
 const pick=(...L)=>{let out=L[0],b=score(out);for(let i=1;i<L.length;i++){let t=score(L[i]);if(t>b){out=L[i];b=t}}return out};
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let m=0;m<n;m++){
  const b=((w<<1)>>m)&1,ix=p+b,sy=2*p+1-ix,u=[],l=[],bt=Array(m+2).fill(-1);
  u[ix]=l[ix]=tail[m];u[sy]=l[sy]=unit[m];bt[ix]=1;bt[sy]=0;
  const step=(i,j,h)=>{
  if(bits[h]===1){u[i]=d(U[h],l[j]);l[i]=pick(Z,d(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
  else{u[i]=a(u[j],U[h]);l[i]=pick(Z,d(l[j],U[h]),d(L[h],u[j]));
  if(bits[h]===0&&bt[j]>=0&&certify(u[i],u[j],U[h],shore(m+1,i,ix),shore(m+1,j,ix),shore(m,h,p),T))bt[i]=bt[j];}};
  for(let i=p-1;i>=0;i--)step(i,i+1,i);for(let i=p+2;i<m+2;i++)step(i,i-1,i-1);
  U=u;L=l;bits=bt;p=ix;
 }
return [U[0],U[n]];}
function h(X,Y,T){ let v=[T,2];
 for(let i=0;i<=n;i++){
  const x=X[i],y=Y[i],m=Math.min(x,y);if(m*v[1]>v[0])v=[m,1];
  for(let j=0;j<i;j++){
    const z=X[j],t=Y[j];if((x-y)*(z-t)>=0)continue;
    let den=x-y-z+t,num=x*(t-z)+z*(x-y);if(den<0){den=-den;num=-num;}
    if(num*v[1]>v[0]*den)v=[num,den];
  }
 }
return v;}
let ans=[0,1],worst=-1,nslow=0;
const order=Array.from({length:1<<(n-1)},(_,w)=>({w,v:h(...pairs(w,Ts[0],0),Ts[0])})).sort((a,b)=>b.v[0]*a.v[1]-a.v[0]*b.v[1]);
for(const {w,v} of order){
 if(v[0]*ans[1]<=ans[0]*v[1])break;
 let best=v;
 for(const T of Ts){
  const first=pairs(w,T,0), b=h(...first,T);
  if(b[0]*best[1]<best[0]*b[1])best=b;
  if(best[0]*ans[1]<=ans[0]*best[1])break;
  nslow++;
  const vv=[first,...ss.map(s=>pairs(w,T,s))];
  for(const [X] of vv)for(const [,Y] of vv){const v=h(X,Y,T); if(v[0]*best[1]<best[0]*v[1])best=v;}
  if(best[0]*ans[1]<=ans[0]*best[1])break;
 }
 if(best[0]*ans[1]>ans[0]*best[1]){ans=best;worst=w;}
}
return {n,ans,worst,nslow};
}
const {ans} = mixed(18,[680,384,480,544,608,640,704,768,820],[1,2,4,7,8,9,10]);
if(ans[0]*920 !== 363363*ans[1]) throw Error(JSON.stringify(ans));
```
