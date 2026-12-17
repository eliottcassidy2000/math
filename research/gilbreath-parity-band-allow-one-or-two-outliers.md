# Exact edits to an aligned Gilbreath band with one or two outliers

The [interior-band decoder](https://github.com/eliottcassidy2000/math/blob/879aada0d4823d658d9e6b68fcbd08a9af28d5ca/research/gilbreath-interior-parity-band-linear-weighted-decode.md) targets a prescribed parity word. Here the target is unknown: allow either common color and **one or two exceptional output coordinates anywhere** in the aligned band [AP,BP). The one-exception minimum needs one ordinary superset sum per possible high digit. For two, a ternary subcube calculation beats scanning every pair of low digits. These are exact distances, not an infinite obstruction for primes.

## Named lane formula

Write P=2^k. Invert Pascal on the low digit only. A spike at high address g with low address u adds one target bit in high position g of each lane v containing u as a binary submask. For each raw lane v let C_v(S) be its minimum edit cost when the marked high outputs in [A,B) have ones exactly in S. Compute this by the weighted one-lane decoder, shifting costs by the inverse Pascal image of S. For an unknown common color, drop the cost at the original raw address 0; toggling that address toggles all physical outputs, so the invisible choice is exactly the global change of color, not a separate color per lane.

Let C₀=Σ_v C_v(empty), and define the integer (not XOR) superset transform F_g(u) of C_v({g})−C_v(empty). A single spike costs C₀+F_g(u). For two distinct physical spikes (g,u),(h,w), the exact result is
```
C₀ + F_g(u) + F_h(w) + I_gh(u OR w),
I_gh(t)=Σ_(v containing t) [ C_v({g} XOR {h}) - C_v({g}) - C_v({h}) + C_v(empty) ].
```
The last term appears only where both lane sets overlap. In particular with g=h the target bit cancels in those lanes. It would be incorrect to add two independent best-case refunds.

To minimize over u,w, enumerate u⊆t, t=u OR w. Then w ranges over the subcube [t excluding u,t]. Store the two best values of F_h on each subcube using the ordinary split on one free digit. There are 3^k subcubes (zero/one/free coordinates) and 3^k pairs (t,u). Two best values permit exclusion of w=u when g=h. Thus the pair stage uses O(3^k) arithmetic operations per pair of high positions after local costs and ordinary superset transforms. Include the zero- and one-spike cases for an “at most two” read. The high lane costs are separable, but the original spike locations stay named across all lanes.

## Actual consecutive-prime census, at most one exception

For all eligible endpoints through 1,000,000, with P=256 and eight high blocks:

| Depth band | Exact monochromatic minimum | Minimum with one exception | First prime attaining relaxed minimum |
|---|---:|---:|---:|
| [256,1280) | 358 | 344 | 52,861 |
| [512,1536) | 347 | 331 | 191,473 |
| [768,1792) | 356 | 337 | 47,521 |
| [1024,2048) | 455 | 434 | 993,893 |

For the last row at its relaxed minimizer, the exact-colour cost would be 464. Retaining just one output exception, at depth 6·256+16=1552, saves 30 raw reads there; subtracting the minima from different endpoints would hide this. The script checks 3,376 small bands/tapes against exhaustive physical edit search for zero, one, and two allowed outliers. The large census is for one outlier only.

## Replay

```js
function interval(C,A,B){
 const n=C.length;if(A===B)return C.reduce((s,a)=>s+Math.min(...a),0);
 if(n===1)return C[0][0];
 const h=n>>1,W=[];
 if(B<=h){for(let i=0;i<h;i++){let a=C[i],z=Math.min(...C[i+h]);W.push([a[0]+z,a[1]+z]);}return interval(W,A,B)}
 if(A>=h){for(let i=0;i<h;i++){let a=C[i],b=C[i+h];W.push([Math.min(a[0]+b[0],a[1]+b[1]),Math.min(a[0]+b[1],a[1]+b[0])]);}return interval(W,A-h,B-h)}
 for(let i=0;i<h;i++){let a=C[i],b=C[i+h];W.push(i<B-h?[a[0]+b[0],a[1]+b[1]]:[a[0]+Math.min(...b),a[1]+Math.min(...b)])}
 return interval(W,A,h);
}
function plus(A){for(let s=1;s<A.length;s*=2)for(let j=0;j<A.length;j+=2*s)for(let k=0;k<s;k++)A[j+k]+=A[j+k+s];return A}
function census(X,P,Q,bands){
 const sieve=new Uint8Array(X+1),g=[],p0=[];
 for(let i=2;i*i<=X;i++)if(!sieve[i])for(let j=i*i;j<=X;j+=i)sieve[j]=1;
 for(let i=3,last=0;i<=X;i+=2)if(!sieve[i]){if(last){g.push(((i-last)/2)&1);p0.push(i)}last=i}
 const table=bands.map(([A,B])=>Array.from({length:2},(_,v)=>Array.from({length:B-A+1},(_,k)=>{
  let e=0;if(k){const h=A+k-1;for(let i=h;i<Q;i++)if((i&h)===h)e|=1<<i;}
  return Uint8Array.from({length:1<<Q},(_,w)=>interval(Array.from({length:Q},(_,j)=>!(v||j)?[0,0]:((w^e)>>j&1)?[1,0]:[0,1]),A,B));
 })));
 const base=bands.map(()=>[Infinity]),best=bands.map(()=>[Infinity]),W=new Uint16Array(P);
 for(let n=P*Q-1;n<g.length;n++){
  for(let u=0;u<P;u++){let w=0;for(let j=0;j<Q;j++)w|=g[n-j*P-u]<<j;W[u]=w}
  for(let k=0;k<bands.length;k++){
   const T=table[k],Z=new Int16Array(P);
   let sum=T[0][0][W[0]];for(let u=1;u<P;u++)sum+=T[1][0][W[u]];
   if(sum<base[k][0])base[k]=[sum,p0[n]];
   let d=0,wh=-1,wl=-1;
   for(let j=1;j<T[0].length;j++){
    Z[0]=T[0][j][W[0]]-T[0][0][W[0]];for(let u=1;u<P;u++)Z[u]=T[1][j][W[u]]-T[1][0][W[u]];
    plus(Z);for(let u=0;u<P;u++)if(Z[u]<d){d=Z[u];wh=bands[k][0]+j-1;wl=u}
   }
   if(sum+d<best[k][0])best[k]=[sum+d,p0[n],sum,wh,wl];
  }
 }
 return {X,P,Q,bands,base,best};
}
function minUnion(F,G,H,distinct){
 const P=F.length,k=Math.log2(P),S=3**k,pow=Array.from({length:k},(_,i)=>3**i);
 const A=new Float64Array(S),B=new Float64Array(S),I=new Int32Array(S),J=new Int32Array(S);
 const free=new Uint32Array(S),ones=new Uint32Array(S);
 B.fill(Infinity);I.fill(-1);J.fill(-1);
 for(let c=0;c<S;c++){
  const h=(c/3)|0,d=c%3;
  free[c]=d===2?1:3*free[h];ones[c]=2*ones[h]+Number(d===1);
  const p=free[c];
  if(!p){A[c]=G[ones[c]];I[c]=ones[c];continue}
  let lo=c-2*p,hi=c-p;if(A[lo]>A[hi])[lo,hi]=[hi,lo];
  A[c]=A[lo];I[c]=I[lo];
  if(B[lo]<=A[hi]){B[c]=B[lo];J[c]=J[lo]}else{B[c]=A[hi];J[c]=I[hi]}
 }
 let best=Infinity,where;
 function scan(d,code,u,t){
  if(d===k){
   const other=distinct&&I[code]===u,v=other?J[code]:I[code];
   const val=F[u]+(other?B[code]:A[code])+H[t];
   if(val<best){best=val;where=[u,v]}return;
  }
  const p=pow[d],b=1<<d;
  scan(d+1,code,u,t);scan(d+1,code+p,u,t|b);scan(d+1,code+2*p,u|b,t|b);
 }
 scan(0,0,0,0);return {best,where};
}

function pulseAudit(){
 const pc=t=>t.toString(2).replace(/0/g,"").length;
 const pas=(w,n)=>{for(let s=1;s<n;s*=2)for(let u=0;u<n;u++)if(u&s)w^=(w>>>(u^s)&1)<<u;return w};
 let checks=0;
 for(let Q of [2,4])for(let P of [2,4])if(Q*P<=8)
 for(let A=0;A<Q;A++)for(let B=A+1;B<=Q;B++)
 for(let w=0;w<(1<<(P*Q));w++){
  let C=[],base=0;for(let v=0;v<P;v++){
   const costs=Array.from({length:Q},(_,j)=>((w>>(j*P+v)&1)?[1,0]:[0,1]));
   C[v]=Array.from({length:1<<Q},(_,t)=>{let y=pas(t,Q);return interval(costs.map((a,j)=>(y>>j&1)?[a[1],a[0]]:a),A,B)});
   base+=C[v][0];
  }
  let atMost=[base,base,base],F=[];
  for(let g=A;g<B;g++){let D=C.map(a=>a[1<<g]-a[0]);plus(D);F[g]=D;atMost[1]=Math.min(atMost[1],base+Math.min(...D));}
  atMost[2]=atMost[1];
  for(let g=A;g<B;g++)for(let h=g;h<B;h++){
   let I=C.map(a=>a[(1<<g)^(1<<h)]-a[1<<g]-a[1<<h]+a[0]);plus(I);
   atMost[2]=Math.min(atMost[2],base+minUnion(F[g],F[h],I,g===h).best);
  }
  const want=[Infinity,Infinity,Infinity],mask=((1<<((B-A)*P))-1)<<(A*P);
  for(let v=0;v<1<<(P*Q);v++){
   const k=pc(pas(v,P*Q)&mask);if(k>2)continue;
   for(let j=k;j<=2;j++)want[j]=Math.min(want[j],pc(v^w));
  }
  if(want.join()!==atMost.join())throw Error([P,Q,A,B,w,want,atMost]);checks++;
 }
 return checks;
}
if(pulseAudit()!==3376)throw Error("weighted outlier audit");
const got=census(1000000,256,8,[[1,5],[2,6],[3,7],[4,8]]);
const expected={"X":1000000,"P":256,"Q":8,"bands":[[1,5],[2,6],[3,7],[4,8]],"base":[[358,37483],[347,40189],[356,52627],[455,406559]],"best":[[344,52861,362,2,140],[331,191473,351,2,164],[337,47521,363,5,9],[434,993893,464,6,16]]};
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(got);
```
