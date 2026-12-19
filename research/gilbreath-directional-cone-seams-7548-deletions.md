# 7,548 simultaneous Gilbreath omissions: finite replay witness

**Correction:** The original claim of maximality under the directional cone test was wrong. The predecessor destructuring `[,l,e,,R]` reads slot 4 (the left-ray set) when the right-ray set is slot 5. Weil identified the error; see the [correct two-ray maximum of 5,848](./gilbreath-directional-hot-rays-5848-deletion-packing.md). The generation heuristic below is retained only to reproduce the **directly verified** tape with 7,548 omissions. It gives no general sufficient condition, packing maximum, or proof for the infinite wall.

The witness leaves 70,949 odd primes through 999,983. Direct recomputation finds a binary left wall through depth 103 and a wholly binary row at that depth. Since the absolute difference operation preserves binary rows, the remaining finite wall is binary. The first three omissions are 13, 29, 41; the last three are 999721, 999917, 999961.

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


// The intentional use of slot 4 for both rays reproduces the historical witness.
// It is NOT the directional sufficient test. The direct tape replay below is the certificate.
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
