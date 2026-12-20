# Sharp zero-lookahead whole-prime-erasure certificate at eight million

On the fixed 8,388,608 half-gap bands, using every odd prime through **6,943,751** certifies the **exact available row 172 at every stopping prefix**, after any one named prime test is omitted. There is no supplied endpoint, future band, or exact gap. The [final-stop witnesses](./euler-row174-exact-cutoff-one-whole-prime-erasure.md) give the lower bounds already: a smaller prime ceiling fails row 174 after omission of 3, and row 171 fails at this ceiling. Row 172 is not necessarily binary; row 174 is. This optimizes the largest tested prime, not the number of tests.

## Why the online check is distinct

An aligned path at a stop can be followed by the true tail. Its already available cells at row 172 are covered by the final-stop theorem. A displaced path instead has a final open excursion, and may die when the next band arrives. These paths cannot be discarded. A previous closed cluster can interact with that excursion only while its right dependency frontier is strictly beyond the opening. All earlier clusters have disjoint frontiers, so the code joins each open excursion with every compatible choice in the latest relevant closed cluster. It also checks each open excursion alone if it has a non-prime-power composite. The [one-sided frontier proof](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) permits exactly this pruning. The full previously verified final row supplies the baseline for closed clusters. For the open correction, the old and edited cones are checked throughout the depth, so that first agreement at or before 172 certifies the new rightmost cell there. All earlier cells arrived at earlier stops.

If the lost prime is at least 29, after intact tests all surviving composites within the all-upper position bound are prime powers, since 29·6,943,751>164,310,829 and the square of the ceiling exceeds that bound. The [all-powers online replay](https://github.com/eliottcassidy2000/math/commit/c3903d4a4b3ddc3b10e85312bc4af44bcfb9aeb2) certifies their earlier agreement at row 129. It also handles the initial leading wall, where the allowed mixed composites cannot fit. The ordinary early wall and the binary row 174 then transfer to the original prime-2 left wall as in the final-stop result.

## Exact standalone replay

The small-erasure cases reproduce the closed certificate plus **1,617,372** relevant open-cone combinations; doomed endpoints are retained. The longest open excursion has nine raw positions. This run checks the descendants of the open changes, not just the terminal guess.

```js
function run(){

const N=8388608,E=148948157,D=174,C=6943751,U=164310829,B=32768,Q=[3,5,7,11,13,17,19,23];
const S=new Uint8Array((U>>4)+1),P=new Int32Array(N+1),raw=new Uint8Array(N),sd=new Int8Array(N);S[0]=1;
for(let p=3;p*p<=U;p+=2)if(!(S[p>>4]&(1<<((p>>1)&7))))for(let q=p*p;q<=U;q+=2*p)S[q>>4]|=1<<((q>>1)&7);
const prime=x=>x>=3&&x<=U&&!(S[x>>4]&(1<<((x>>1)&7)));
let k=0;for(let p=3;p<=E;p+=2)if(prime(p))P[k++]=p;
if(k!==N+1||P[N]!==E||!prime(C))throw Error("fixture");
let ub=E;for(let i=0;i<N;i++){const g=raw[i]=(P[i+1]-P[i])/2;if(g>=3)sd[i]=((g-3)&2)?-2:2;if(sd[i]>0)ub+=4;}
if(ub!==U||61*C<=U)throw Error("bound");
function generate(q){
 const powers=new Set();for(let x=q*q;x<=U;x*=q)powers.add(x);
 function ok(x){if(prime(x)||powers.has(x))return true;if(x%q)return false;do{x/=q;}while(x%q===0);return x>C&&prime(x);}
 let active=[],pieces=[],peak=0;
 for(let i=0;i<N;i++){
  const s=sd[i]/2,v=P[i+1],next=[];
  for(const [h,ed] of active){
   if(ok(v+4*h))next.push([h,ed]);
   if(s){const z=h+s;if(!z)pieces.push([...ed,i]);else if(ok(v+4*z))next.push([z,[...ed,i]]);}
  }
  if(s&&ok(v+4*s))next.push([s,[i]]);
  active=next;peak=Math.max(peak,active.length);
 }
 pieces.push(...active.map(x=>x[1]));
 pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
 return {q,pieces,peak,active,k:0,opts:0,groups:0,life:0,w:null,max:0,catalog:[]};
}
const families=Q.map(generate);
let base=-1,R=[];
function get(i){const b=i&~(B-1);if(b===base)return;base=b;R=[raw.subarray(b,Math.min(N,b+B+3*D+1))];}
function upto(t){
 while(R.length<=t){const A=R.at(-1),Z=new Uint8Array(A.length-1);for(let j=0;j<Z.length;j++)Z[j]=Math.abs(A[j]-A[j+1]);R.push(Z);}
}
const x=new Uint8Array(2*B),y=x.slice();
function replay(ed,F){
 let a=ed[0],b=ed.at(-1),right=b+2;
 get(Math.max(0,a-D));if(b>=base+R[0].length&&base+R[0].length<N)throw Error("wide edit "+b);
 x.set(raw.subarray(a,b+1));for(const j of ed)x[j-a]+=sd[j];
 for(let t=1;t<=D;t++){
  upto(t);const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],K=R[t];
  let l=U+1,r=L-1;
  for(let j=L;j<=U;j++){
   const z=Math.abs((j>=a?x[j-a]:A[j-base])-(j<b?x[j+1-a]:A[j+1-base]));y[j-L]=z;
   if(z!==K[j-base]){if(l>U)l=j;r=j;if(j===0&&z>1)throw Error(JSON.stringify({ed,t,z}));}
  }
  if(r<l){if(t>F.life){F.life=t;F.w=ed;}return right;}
  right=Math.max(right,r+t+2);x.set(y.subarray(l-L,r-L+1));a=l;b=r;
 }
 throw Error(JSON.stringify({q:F.q,ed,a,b,v:[...x.subarray(0,b-a+1)]}));
}
for(;;){
 let F=null,j0=Infinity;for(const q of families)if(q.k<q.pieces.length&&q.pieces[q.k][0]<j0){F=q;j0=q.pieces[q.k][0];}
 if(F===null)break;
 const P=F.pieces;let bar=j0+1,opts=[[]],right=[0],j=F.k;
 for(;j<P.length&&P[j][0]<bar;j++){
  const w=P[j],n=opts.length;for(let i=0;i<n;i++){
   const a=opts[i];if(a.length&&a.at(-1)>=w[0])continue;const b=a.concat(w);
   const r=replay(b,F);bar=Math.max(bar,r);opts.push(b);right.push(r);
  }
 }
 if(opts.length>1)F.catalog.push({j0,bar,opts:opts.slice(1),right:right.slice(1)});
 F.k=j;F.opts+=opts.length-1;F.groups++;F.max=Math.max(F.max,opts.length);
}
for(const F of families){F.pieces=null;F.active=[];F.count=0;F.maxLife=0;F.late=null;F.open=0;F.span=0;F.pow=new Set();for(let i=F.q*F.q;i<=U;i*=F.q)F.pow.add(i);}
function tag(v,F){
 if(prime(v)||F.pow.has(v))return 1;
 const q=F.q;if(v%q)return 0;
 do{v/=q;}while(v%q===0);
 return v>C&&prime(v)?2:0;
}
function tip(ed,i,F){
 const f=i-D;
 get(f); let a=Math.max(f,ed[0]),b=i;
 x.set(raw.subarray(a,b+1));for(const j of ed)if(j>=f)x[j-a]+=sd[j];
 F.count++;
 for(let t=1;t<=D;t++){
  upto(t);const L=Math.max(f,a-1),U=Math.min(b,i-t),A=R[t-1],K=R[t];
  let l=U+1,r=L-1;
  for(let j=L;j<=U;j++){
   const z=Math.abs((j>=a?x[j-a]:A[j-base])-(j<b?x[j+1-a]:A[j+1-base]));y[j-L]=z;
   if(z!==K[j-base]){if(l>U)l=j;r=j;}
  }
  if(r<l){if(t>F.maxLife){F.maxLife=t;F.late=[i,ed];}return null;}
  x.set(y.subarray(l-L,r-L+1));a=l;b=r;
 }
 return {q:F.q,i,ed,ref:R[D][f-base],val:x[0]};
}
function query(F,i,ed,mark){
 const a=ed[0],A=F.catalog;
 if(mark){const r=tip(ed,i,F);if(r)return r;}
 let lo=0,hi=A.length;while(lo<hi){const m=(lo+hi)>>1;if(A[m].j0<a)lo=m+1;else hi=m;}
 if(!lo)return null;
 const G=A[lo-1];if(G.bar<=a)return null;
 for(let j=0;j<G.opts.length;j++){
  const o=G.opts[j];
  if(G.right[j]<=a||o.at(-1)>=a)continue;
  const r=tip(o.concat(ed),i,F);if(r)return r;
 }
 return null;
}
for(let i=0;i<N;i++){
 const g=sd[i]/2,v=P[i+1];
 for(const F of families){
  const next=[];
  function add(h,ed,mark){
    const t=tag(v+4*h,F);if(t)next.push([h,ed,mark||t===2]);
  }
  for(const [h,ed,mark] of F.active){add(h,ed,mark);if(g&&h+g)add(h+g,[...ed,i],mark);}
  if(g)add(g,[i],false);F.active=next;
  for(const [h,ed,mark] of next){
    F.span=Math.max(F.span,i-ed[0]+1);F.open++;if(i<D)continue;
    const fail=query(F,i,ed,mark);if(fail)return {fail};
  }
 }
}
return families.map(({catalog,active,pow,pieces,...r})=>r);


}

const a=run();
if(!Array.isArray(a)||a.map(x=>x.count).join()!=="1174919,228542,106594,53930,34605,12525,6257,0"||
 a.map(x=>x.maxLife).join()!=="172,156,148,168,122,130,106,0"||
 Math.max(...a.map(x=>x.span))!==9)throw Error(JSON.stringify(a));
console.log(a);
```
