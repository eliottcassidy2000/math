# Parity-assisted seams certify 6,881 simultaneous anchored omissions

The [two-ray certificate](https://github.com/eliottcassidy2000/math/blob/e6ae43205bd799f615cb4c35ea1c99959175beb5/research/gilbreath-directional-hot-rays-5848-deletion-packing.md) forces both incoming singly edited rays to be entirely binary. A more permissive exact **sufficient** seam test admits a parent of height 2 when the other parent is certified odd, and on the first meeting uses the signed comparison of the two actual integer parents. The longest chain under the implemented rule contains **6,881 omissions** through 999,983, versus 5,848 for the uniformly cold rays. The independent literal replay keeps all leading ones and reaches a fully binary row at depth 80 on 71,616 surviving odd primes.

This is not a record for arbitrary literal packings. The separate [7,548-packing note](https://github.com/eliottcassidy2000/math/blob/d655eb557a635dd280dfea8a7299d3203a933cfe/research/gilbreath-directional-cone-seams-7548-deletions.md) has a successful literal replay. Its displayed longest-path code, however, destructures the earlier record's slot 4 (the **left** ray set) as `R`, whereas its stated sufficient condition uses slot 5 (the right ray). The literal witness is unaffected by the labeling mismatch; the claimed exact optimum for the two-ray condition does not follow from that particular longest-path code.

## What can make a hot parent harmless?

Consider two consecutive omissions at original prime indices e<f and their double-edit gap separation g=f−e−1. Every cell seeing at least two edits has parents seeing at least one edit each, because a parent removes only one interval endpoint. If both parents see at least two, induction makes them binary.

* At the very first meeting of these two omissions, the parents see one edit each. Their values are the exact depth g−1 corner values in the two singly edited cones. Accept if their absolute difference is at most one. When a cone stopped being recorded because its entire row became binary, use the conservative rule: a missing binary corner can stand for either 0 or 1.
* If the left parent sees e only and the right parent sees e,f, the latter is binary by induction. A left-parent value of at most 1 is always fine; a value of 2 is fine exactly when the binary parent has parity 1. Higher values are not admitted. To get that parity, start with the right neighbor in the single-e row. The rightmost base gap in its interval has been extended by the next original half-gap at omission f. All other base gaps agree. Absolute differences reduce to XOR mod 2, and the extreme Pascal coefficient is 1, so the changed parity is the old neighbor parity XOR the extending half-gap parity.
* The mirror situation uses the left neighbor in the single-f row and extends its leftmost gap by the preceding original half-gap at omission e.

The two affected omissions in each comparison are necessarily consecutive. Thus each directed ray can store a two-bit mask of allowed extension parities; intersect it over the depths strictly after first meeting. The first meeting has its own corner test. This uses no assumption that a multi-edit parent actually agrees in magnitude with a corresponding single-edit value; only its parity transports. Cells with zero or one edit agree with their aligned certified row as in the original ray proof. The literal replay independently checks the claimed witness.

The code below uses a conservative default of zero for a corner past the recorded extent. If the other corner is hot this only rejects more possibilities, and if both are cold their difference is at most one regardless. The maximality claim is for the implemented sufficient tests, including that conservative choice, not for all multi-edit-safe tapes.

```js
function census(X,limit=256){
const sieve=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=X;j+=2*p)sieve[j>>1]=1;for(let p=3;p<=X;p+=2)if(!sieve[p>>1])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[g];let D=-1,maxs=[];
for(let d=0;d<=limit;d++){let a=R[d],M=0;for(let x of a)M=Math.max(M,x);maxs.push(M);if(a[0]>1)throw Error('original left half-gap wall');if(M<=1&&D<0)D=d;if(d===limit)break;const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
if(D<0)throw Error("ordinary rail not cooled");let hist={},bad=[],hot=[],zeroOnly=[],unsafe=[],maxDelay=0,ex=null,records=[];
let A=new Uint16Array(limit+2),B=new Uint16Array(limit+2);
for(let k=0;k<g.length-1;k++){
 // merge gaps g[k],g[k+1] -> remove prime P[k+1]
 let j0=k,j1=k,A0=A,B0=B;A0[0]=g[k]+g[k+1];let cooled=-1,first=-1,lastHot=-1,L=new Uint8Array(limit+1),Rreach=L.slice(),lc=L.slice(),rc=L.slice();L.fill(3);Rreach.fill(3);
 for(let d=0;d<=limit;d++){
  let M=0,N=g.length-1-d;
  for(let j=0;j<=j1-j0;j++){const v=A0[j],l=k-(j0+j),r=d-l;
   if(l===d)lc[d]=v;if(r===d)rc[d]=v;
   if(v>1){if(v>M)M=v;
    if(l<d && j>0)L[l]&=v===2?1<<(1^(A0[j-1]&1)):0;
    if(r<d && j<j1-j0)Rreach[r]&=v===2?1<<(1^(A0[j+1]&1)):0;
   }
  }
  if(j0===0&&A0[0]>1&&first<0)first=d;
  if(M>1)lastHot=d;if(d>=D&&M<=1){cooled=d;break}
  if(d===limit||N<=1)break;
  let a=Math.max(0,j0-1),b=Math.min(j1,N-2);
  for(let j=a;j<=b;j++){let x=j<j0?R[d][j]:A0[j-j0],y=j+1>j1?R[d][j+2]:A0[j+1-j0];B0[j-a]=Math.abs(x-y)}
  [A0,B0]=[B0,A0];j0=a;j1=b;
 }
 records.push([P[k+1],k+1,lastHot+1,first,L,Rreach,lc,rc,g[k]&1,g[k+1]&1]); if(first>=0)hot.push([P[k+1],first,cooled]);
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
  for(let j=i-1;j>=u;j--){if(best>=0&&len[j]<=len[best])continue;const d=b[i][1]-b[j][1]-2;if(d<0||(d<b[j][5].length&&(!(b[j][5][d]&(1<<b[i][9]))||!(b[i][4][d]&(1<<b[j][8]))||Math.abs(b[j][7][d]-b[i][6][d])>1)))continue;best=j;}
  prev[i]=best;len[i]=best<0?1:len[best]+1;if(len[i]>len[top])top=i;
 }
 const w=[];for(let i=top;i>=0;i=prev[i])w.push(b[i]);w.reverse();const pos=w.map(r=>r[1]);return {count:w.length,first:w.slice(0,5).map(r=>r.slice(0,4)),last:w.slice(-5).map(r=>r.slice(0,4)),pos};
}

const A=census(1000000,114);
if(A.bad.length)throw Error("uncertified");
const w=edgePacking(A.records);
if(w.count!==6881)throw Error("packing");
const N=1000000,S=new Uint8Array(N+1),P=[],C=new Set(w.pos);
for(let i=2;i<=N;i++)if(!S[i]){if(i>2)P.push(i);for(let j=i*i;j<=N;j+=i)S[j]=1;}
const Q=P.filter((_,i)=>!C.has(i));let aa=Uint16Array.from(Q.slice(1),(p,i)=>(p-Q[i])/2);
let depth=0;
for(;;depth++){if(aa[0]>1)throw Error("hot wall");if(aa.every(x=>x<=1))break;
 const bb=new Uint16Array(aa.length-1);for(let i=0;i<bb.length;i++)bb[i]=Math.abs(aa[i+1]-aa[i]);aa=bb;}

if(depth!==80||Q.length!==71616)throw Error("literal replay");
console.log(w.count,depth,Q.length);
```
