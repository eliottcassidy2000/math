# Directional hot rays certify 5,848 deletions through 999,983

The [3,615-deletion packing](https://github.com/eliottcassidy2000/math/blob/5f2ce03fcca2fb70970fa4a6df6a800127e0cdd9/research/gilbreath-local-last-hot-deadline-3615-deletion-packing.md) requires both single-edit cones to be entirely cold before interaction. Instead reject only hot cells on the two rays that physically feed merged cells.

In the single-edit tape whose merged gap has position k, mark L(r) if some hot dependency interval starts at k−r, and R(r) if some hot dependency interval ends at k+r. Keep the usual individual leading-wall check. For two successive deleted original indices e<f (non-adjacent), the modified gap positions are g=f−e−1 apart. Require R_e(g−1)=0 and L_f(g−1)=0.

Why sufficient: if a multi-edit cell has a single-edit left parent, it sees exactly two edits, and the right endpoint dropped from that parent is the second edit f. Its remaining right endpoint is precisely one slot before f, so it is covered by the marked ray R_e(g−1). The same reasoning gives L_f(g−1) for a singleton right parent. Every other parent is multi-edit and handled inductively. No parent can be unedited. Zero-edit and one-edit wall cells are tested as before. This considers *all depths* on each of the two relevant directed rays, not only the first encounter. It is a sufficient rule, not a necessary test for arbitrary safe omissions.

The longest chain for this rule contains **5,848 deletions** on the same million-scale tape. It starts by deleting 13, 29, 43, 61, 83 and ends by deleting 999,091, 999,239, 999,431, 999,553, 999,773. Direct literal recomputation on the 72,649 surviving odd primes gives first wholly binary row at depth **74** with no preceding hot wall cell. The only single-edit hot wall exceptions remain 5, 7, 11, 23. This is finite, not a general Gilbreath proof.

## Replay

Record the left and right reaches of each hot cell until the single-edit tape is globally cold. The longest-path computation only has to check nearby predecessors; all gaps larger than 116 automatically meet the ray condition because every individual tape is cold by depth 114.

```js
function census(X,limit=256){
const sieve=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=X;j+=2*p)sieve[j>>1]=1;for(let p=3;p<=X;p+=2)if(!sieve[p>>1])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[g];let D=-1,maxs=[];
for(let d=0;d<=limit;d++){let a=R[d],M=0;for(let x of a)M=Math.max(M,x);maxs.push(M);if(a[0]>1)throw Error('original left half-gap wall');if(M<=1&&D<0)D=d;if(d===limit)break;const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
if(D<0)throw Error("ordinary rail not cooled");let hist={},bad=[],hot=[],zeroOnly=[],unsafe=[],maxDelay=0,ex=null,records=[];
let A=new Uint16Array(limit+2),B=new Uint16Array(limit+2);
for(let k=0;k<g.length-1;k++){
 // merge gaps g[k],g[k+1] -> remove prime P[k+1]
 let j0=k,j1=k,A0=A,B0=B;A0[0]=g[k]+g[k+1];let cooled=-1,first=-1,lastHot=-1,L=new Uint8Array(limit+1),Rreach=L.slice();
 for(let d=0;d<=limit;d++){
  let M=0,N=g.length-1-d;
  for(let j=0;j<=j1-j0;j++)if(A0[j]>1){if(A0[j]>M)M=A0[j];const l=k-(j0+j);L[l]=1;Rreach[d-l]=1;}
  if(j0===0&&A0[0]>1&&first<0)first=d;
  if(M>1)lastHot=d;if(d>=D&&M<=1){cooled=d;break}
  if(d===limit||N<=1)break;
  let a=Math.max(0,j0-1),b=Math.min(j1,N-2);
  for(let j=a;j<=b;j++){let x=j<j0?R[d][j]:A0[j-j0],y=j+1>j1?R[d][j+2]:A0[j+1-j0];B0[j-a]=Math.abs(x-y)}
  [A0,B0]=[B0,A0];j0=a;j1=b;
 }
 records.push([P[k+1],k+1,lastHot+1,first,L,Rreach]); if(first>=0)hot.push([P[k+1],first,cooled]);
 if(cooled<0)bad.push([P[k+1],first]);
 else {hist[cooled]=(hist[cooled]||0)+1;if(cooled>maxDelay){maxDelay=cooled;ex=[P[k+1],k]}}
 if(first<0&&cooled<0)unsafe.push(P[k+1]);
}
return{X,primes:P.length,D,maxs:maxs.slice(0,D+3),hist,bad,hot,unsafe,maxDelay,ex,records}
}

function edgePacking(records){
 const b=records.filter(r=>r[3]<0),prev=new Int32Array(b.length),len=prev.slice();let far=-1,u=0,top=0;
 for(let i=0;i<b.length;i++){
  let best=-1;
  while(u<i && b[i][1]-b[u][1]>116){if(far<0||len[u]>len[far])far=u;u++}
  best=far;
  for(let j=i-1;j>=u;j--){if(best>=0&&len[j]<=len[best])continue;const d=b[i][1]-b[j][1]-2;if(d<0||b[j][5][d]||b[i][4][d])continue;best=j;}
  prev[i]=best;len[i]=best<0?1:len[best]+1;if(len[i]>len[top])top=i;
 }
 const w=[];for(let i=top;i>=0;i=prev[i])w.push(b[i]);w.reverse();const pos=w.map(r=>r[1]);return {count:w.length,first:w.slice(0,5).map(r=>r.slice(0,4)),last:w.slice(-5).map(r=>r.slice(0,4)),pos};
}

const A=census(1000000,114);
if(A.bad.length)throw Error("uncertified");
const w=edgePacking(A.records);
if(w.count!==5848)throw Error("packing");
const N=1000000,S=new Uint8Array(N+1),P=[],C=new Set(w.pos);
for(let i=2;i<=N;i++)if(!S[i]){if(i>2)P.push(i);for(let j=i*i;j<=N;j+=i)S[j]=1;}
const Q=P.filter((_,i)=>!C.has(i));let aa=Uint16Array.from(Q.slice(1),(p,i)=>(p-Q[i])/2);
let depth=0;
for(;;depth++){if(aa[0]>1)throw Error("hot wall");if(aa.every(x=>x<=1))break;
 const bb=new Uint16Array(aa.length-1);for(let i=0;i<bb.length;i++)bb[i]=Math.abs(aa[i+1]-aa[i]);aa=bb;}
if(depth!==74||Q.length!==72649)throw Error("literal check");
console.log(w.count,depth,Q.length);
```
