# Balanced real-cone endpoint bound at depth 16

The smaller of the two endpoint distances to {0,M} in a depth-16 real absolute-difference cone is at most **(60984/337) δ**, where M is the maximum entry of the base row and δ=M−apex. The coefficient is approximately 180.96. This improves the [single-selector bound 47712/227](https://github.com/eliottcassidy2000/math/blob/fe25794ce9a025e560b63d37f6617928963576ca/research/hardy-gilbreath-two-sided-loss-depth-fifteen.md), about 210.19. This is an upper bound, not a sharpness assertion. The case δ=0 is covered by the cap theorem, and no actual-prime claim follows.

## Why the adaptive profile is rigorous

Use the [two-sided loss recurrence](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) and the [mixed endpoint and cap-bit method](https://github.com/eliottcassidy2000/abstract-structures/blob/2ecdbf2a85289de7a62a0dbd55fb142249c0f5cc/abstract-concepts/gilbreath-balanced-finite-ledger-bank-depth15.md). For each fixed marked turn word, a run with threshold T gives a bound when δ<M/T; if δ≥M/T the trivial bound M/2 contributes the normalized fallback T/2. Different turn words need not use the same T. For a common T, left and right forms can come from different runs, keeping their *whole* coefficient vectors. Their common loss simplex maps to the convex hull of paired coefficients. Its balanced maximum is found at a vertex or on a segment crossing the diagonal. Thus each pair gives a valid full-regime bound. Minimize over pairs and then thresholds for a fixed path, then maximize over paths. The early stop only discards paths already bounded by the current global maximum. Reflection fixes the first turn to zero.

## A further exact improvement to the local certificate

There is a genuine distinction between mixing **entire valid forms** and mixing their coordinates. For the three cap-bit sites, let A_i denote a ledger form and c_i the constant universal bound. Each of θ_i A_i+(1−θ_i)c_i, for 0≤θ_i≤1, remains a valid upper bound on that site on the common normalized loss simplex. Minimize the maximum coefficient of their sum over θ. This small linear program equals
`max_λ Σ_i min(A_i·λ,c_i)`,
where λ ranges over the loss simplex: minimization over θ for fixed λ selects the lesser term independently for each i, and finite-dimensional LP duality exchanges the two extrema. This is the optimal uniform certification using the two offered bounds at each site, not an optimal real-cone bound.

There is a strict synthetic separation from the eight whole-form choices. On the two-column simplex with coordinate x, use the first two site bounds min(8x,2) and 4(1−x), with a zero third site. The best integral choice has maximum 6. A half mix of 8x and 2 gives, after adding 4(1−x), the constant 5. Equality for the original lower envelope is attained at x=1/4. This witness concerns the forms, not a claimed Gilbreath cone attaining it. The depth-16 replay below uses only the integral choices; the fractional certificate is a separate strengthening available for future replays.

## Exact replay (JavaScript)

This code scans 32,768 turn words after reflection. It uses integer cross-products for every comparison of rational bounds. The elementary score values used by the selected runs are also integers. The witness word index is 16368, a bottleneck of the certificate, not an extremal cone.

```javascript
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
function pairs(w,T,s){ const score=(x)=>{let tot=0;for(let i=0;i<=n;i++){let v=x[i];tot+=s===0?v*Math.abs(v):s===1?v:s===2?v*Math.abs(v)**2:s===3?v/(i+1):s===4?v*(i+1):s===5?v/(n+1-i):s===6?v*(v>0?1:2):s===7?v*(v>0?2:1):s===8?v*(n+1-i):0;}return s===9?Math.max(...x):s===10?Math.min(...x):tot;};
 const pick=(...L)=>{let out=L[0],b=score(out);for(let i=1;i<L.length;i++){let t=score(L[i]);if(t>b){out=L[i];b=t}}return out};
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let m=0;m<n;m++){
  const b=((w<<1)>>m)&1,ix=p+b,sy=2*p+1-ix,u=[],l=[],bt=Array(m+2).fill(-1);
  u[ix]=l[ix]=tail[m];u[sy]=l[sy]=unit[m];bt[ix]=1;bt[sy]=0;
  const step=(i,j,h)=>{
  if(bits[h]===1){u[i]=d(U[h],l[j]);l[i]=pick(Z,d(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
  else{u[i]=a(u[j],U[h]);l[i]=pick(Z,d(l[j],U[h]),d(L[h],u[j]));
  if(bits[h]===0&&bt[j]>=0&&certify(u[i],u[j],U[h],ca[m+1][i],ca[m+1][j],ca[m][h],T))bt[i]=bt[j];}};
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
for(let w=0;w<(1<<(n-1));w++){
 let best=[1e6,1];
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
const r = mixed(16,[32,48,72,96,112,144,176,208,256,320,384],
                   [1,2,4,7,8,9,10]);
if(r.ans[0]*337!==60984*r.ans[1]) throw Error(JSON.stringify(r));
```
