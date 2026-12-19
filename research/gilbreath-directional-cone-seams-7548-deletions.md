# Directional cone seams certify 7,548 simultaneous Gilbreath omissions

The [local-deadline certificate](./gilbreath-local-last-hot-deadline-3615-deletion-packing.md) asks both single-edit cones to be completely cold before they meet. The induction actually needs only two **named boundary rays** to be cold. Keeping the rays instead of their maximum depth raises the exact longest chain under this sufficient condition to **7,548 omissions** through 999,983. Direct recomputation of the edited tape with 70,949 surviving odd primes finds the first entirely binary row at depth 103, and the left wall is binary through that row.

Index the original odd primes from zero and their half-gaps by left endpoint. Deleting the prime at index e merges the two adjacent gaps into site e−1 on its single-deletion tape. For every hot cell at position x and depth d in that edit cone, store x in its left-ray set L_e and x+d in its right-ray set R_e. These are the two endpoints of the row-zero dependency interval.

Consecutive chosen prime indices e<f must have gap at least two, and must satisfy
```
f−3 ∉ R_e,     e+1 ∉ L_f.
```
To see the shifts, first delete just e and f. Their merged gaps are at e−1 and f−2, respectively. If a child sees both edits while its left parent sees just e, the right endpoint of that parent's interval is f−3, unchanged when compared to the single-e tape. If its right parent sees just f, its left endpoint is e on the double-deletion tape, hence e+1 on the single-f tape. Other edits before these intervals only translate the whole comparison; they disappear upon aligning to the single-edit chart. A parent seeing two or more edits is cold by induction. A parent of a multi-edit cell cannot see zero edits, since it omits only one endpoint. In the single-edit parent case the two relevant edits are consecutive, as a dependency interval contains every intervening merged site. Thus both parents are binary, and their absolute difference is binary. Zero-edit and one-edit cells agree with the original and single-edit certificate respectively, up to alignment. The left wall stays binary: on a wall interval any prior omitted site lies inside it, so a zero- or one-edit wall cell aligns to a genuine certified wall cell.

A longest-chain DP applies because only adjacent chosen deletions matter. All separations greater than 129 pass the test automatically: each stored hot cell has depth ≤114 and its interval contains its own merged site. The replay checks all nearer predecessors and uses prefix maxima for earlier ones. It then independently recomputes the edited wall. The first three omissions are 13,29,41; the last three are 999721,999917,999961. This certifies one finite packing and maximality under the stated two-ray sufficient condition only. It is not a proof for arbitrary omissions or for the infinite prime wall.

```js
function census(X,limit=256){
const sieve=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=X;j+=2*p)sieve[j>>1]=1;for(let p=3;p<=X;p+=2)if(!sieve[p>>1])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[g];let D=-1,maxs=[];
for(let d=0;d<=limit;d++){let a=R[d],M=0;for(let x of a)M=Math.max(M,x);maxs.push(M);if(a[0]>1)throw Error('original left half-gap wall');if(M<=1&&D<0)D=d;if(d===limit)break;const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
if(D<0)throw Error("ordinary rail not cooled");let hist={},bad=[],hot=[],zeroOnly=[],unsafe=[],maxDelay=0,ex=null,records=[];
let A=new Uint16Array(limit+2),B=new Uint16Array(limit+2);
for(let k=0;k<g.length-1;k++){
 // merge gaps g[k],g[k+1] -> remove prime P[k+1]
 let j0=k,j1=k,A0=A,B0=B;A0[0]=g[k]+g[k+1];let cooled=-1,first=-1,lastHot=-1; const L=new Set(),R0=new Set();
 for(let d=0;d<=limit;d++){
  let M=0,N=g.length-1-d;
  for(let j=0;j<=j1-j0;j++)if(A0[j]>1){L.add(j+j0);R0.add(j+j0+d);if(A0[j]>M)M=A0[j];}
  if(j0===0&&A0[0]>1&&first<0)first=d;
  if(M>1)lastHot=d;if(d>=D&&M<=1){cooled=d;break}
  if(d===limit||N<=1)break;
  let a=Math.max(0,j0-1),b=Math.min(j1,N-2);
  for(let j=a;j<=b;j++){let x=j<j0?R[d][j]:A0[j-j0],y=j+1>j1?R[d][j+2]:A0[j+1-j0];B0[j-a]=Math.abs(x-y)}
  [A0,B0]=[B0,A0];j0=a;j1=b;
 }
 records.push([P[k+1],k+1,lastHot+1,first,L,R0]); if(first>=0)hot.push([P[k+1],first,cooled]);
 if(cooled<0)bad.push([P[k+1],first]);
 else {hist[cooled]=(hist[cooled]||0)+1;if(cooled>maxDelay){maxDelay=cooled;ex=[P[k+1],k]}}
 if(first<0&&cooled<0)unsafe.push(P[k+1]);
}
return{X,primes:P.length,D,maxs:maxs.slice(0,D+3),hist,bad,hot,unsafe,maxDelay,ex,records}
}


function pack(records){
 const b=records.filter(r=>r[3]<0),N=b.length, dp=new Int32Array(N),pred=new Int32Array(N),base=new Int32Array(N);let max=0;
 for(let i=0;i<N;i++){
  const [,j,d,,L]=b[i];let p=-1, k=i-1;
  for(;k>=0&&b[k][1]>=j-129;k--){
   const [,l,e,,R]=b[k];if(j-l<2||R.has(j-3)||L.has(l+1))continue;
   if(p<0||dp[p]<dp[k])p=k;
  }
  if(k>=0&&(p<0||dp[p]<dp[base[k]]))p=base[k];
  dp[i]=p<0?1:dp[p]+1;pred[i]=p; base[i]=i===0||dp[i]>dp[base[i-1]]?i:base[i-1];if(dp[i]>dp[max])max=i;
 }
 let chosen=[];for(let i=max;i>=0;i=pred[i])chosen.push(b[i].slice(0,4));return chosen.reverse();
}
function replay(X,chosen){
 const a=new Uint8Array(X+1),pts=[];let skip=new Set(chosen.map(x=>x[0]));
 for(let p=2;p<=X;p++)if(!a[p]){if(p>2&&!skip.has(p))pts.push(p);for(let i=p*p;i<=X;i+=p)a[i]=1;}
 let rr=Uint16Array.from(pts.slice(1),(p,j)=>(p-pts[j])/2),d=0;
 while(rr.length){if(rr[0]>1)throw [d,rr[0]];if(rr.every(x=>x<=1))return[d,pts.length];
 const b=new Uint16Array(rr.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(rr[i+1]-rr[i]);rr=b;d++;}
}

const data=census(1000000,114);
const C=pack(data.records);
if(data.bad.length||C.length!==7548||JSON.stringify(replay(1000000,C))!=="[103,70949]")throw Error("certificate");
if(C.slice(0,3).map(x=>x[0]).join()!=="13,29,41"||C.slice(-3).map(x=>x[0]).join()!=="999721,999917,999961")throw Error("witness");
```
