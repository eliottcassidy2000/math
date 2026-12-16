# Six prime reads correct one wrong report on the 64 wheel motifs

The [exact mixed-packet conflict census](https://github.com/eliottcassidy2000/math/blob/ae7e6daf56be340f25dd69793f5b4f980806413f/research/fermat-gilbreath-exact-conflict-series-terminates-at-five.md) gives 64 normalized motifs in the stable sieve. Give the observer the mark count |S| without error and allow distinct prime queries p>5 reporting |S mod p|. These are numerical CRT reports, not raw bits. An error is one arbitrary wrong numerical report. The target is the hidden motif, not only its density. No correspondence with the 64 tournament tilings is assumed.

| Minimum distance within each mark count | Optimal universal distinct reads | Least largest prime at that read count | One optimal bank |
| --- | ---: | ---: | --- |
| 1 | 3 | 23 | 11,17,23 |
| 2 | 5 | 31 | 11,17,19,23,31 |
| 3 | 6 | 71 | 17,19,23,31,41,71 |
| 4 | 8 | 89 | 13,17,19,23,31,41,71,89 |
| 5 | 11 | 89 | 11,13,17,19,23,31,37,41,59,71,89 |

Three primes identify every motif, and six correct one bad report. Beyond 206 every report is the trusted cardinality. There are just 31 useful primes. The full prime bank has minimum distance five: the type-3 triples at starts (0,15,60) and (0,45,60) have nineteen marks and differ only at primes 13,23,31,37,71.

There are 143 equal-cardinality motif pairs. One prime covers each pair it distinguishes, and a distance-d bank covers each pair at least d times, without reuse. At each branch an outstanding pair must receive an unused useful prime. Prune when it has too few candidates, or the best remaining maximum gains cannot meet the total demand. The used-prime set determines the exact state. The replay checks the minimum read count and the minimum largest prime at that count. These costs do not describe adaptive, unlabeled, or raw prime-gap measurements.

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=220;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=w),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);
const V=[];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][0]===A[j][0])V.push([i,j]);
const B=J.map((p,k)=>[p,V.reduce((s,[i,j],h)=>s|(A[i][k+1]!==A[j][k+1]?1n<<BigInt(h):0n),0n)]).filter(q=>q[1]);
let Q=B;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;},F=(1n<<BigInt(V.length))-1n;
const bits=V.map((_,j)=>Q.reduce((m,[p,z],i)=>m|(z>>BigInt(j)&1n?1n<<BigInt(i):0n),0n));
function solve(d,num){
 let memo=new Set();
 function f(B,used,L){
  if(B[d-1]===F)return L;if(L.length===num||memo.has(used))return null;memo.add(used);
  let branch=null,nb=1e9;
  let outstanding=B.map(x=>F&~x),rest=num-L.length;
  for(let i=0;i<V.length;i++){
   let k=BigInt(i),rem=outstanding.reduce((sum,m)=>sum+Number(m>>k&1n),0);if(!rem)continue;
   let e=bits[i]&~used,n=pc(e);if(n<rem||rest<rem)return null;
   let b=n/rem;if(b<nb){nb=b;branch=e;}
  }
  const need=outstanding.reduce((s,b)=>s+pc(b),0);
  let gains=Q.map(([,b],i)=>[i,pc(b&outstanding[d-1])]).filter(([i])=>!(used>>BigInt(i)&1n));gains.sort((x,y)=>y[1]-x[1]);
  if(gains.slice(0,rest).reduce((s,x)=>s+x[1],0)<need)return null;
  for(const [i] of gains)if(branch>>BigInt(i)&1n){let b=Q[i][1];let v=f(B.map((m,j)=>m|(j?B[j-1]&b:b)),used|1n<<BigInt(i),[...L,Q[i][0]]);if(v)return v;}
  return null;
 }
 let z=f(Array(d).fill(0n),0n,[]);return [z,memo.size];
}
const sizes=[3,5,6,8,11],caps=[23,31,71,89,89];
if(X.length!==64||w!==206||V.length!==143||B.length!==31||
 Math.min(...V.map(([i,j])=>J.filter((p,k)=>A[i][k+1]!==A[j][k+1]).length))!==5)throw Error([X.length,w,V.length,B.length]);
for(let d=1;d<=5;d++){
 const n=sizes[d-1],p=caps[d-1];
 Q=B;if(solve(d,n-1)[0]!==null)throw Error("read lower bound");
 Q=B.filter(x=>x[0]<p);if(solve(d,n)[0]!==null)throw Error("cap lower bound");
 Q=B.filter(x=>x[0]<=p);
 const ans=solve(d,n)[0];
 if(!ans||new Set(ans).size!==n||V.some(([i,j])=>ans.filter(p=>A[i][J.indexOf(p)+1]!==A[j][J.indexOf(p)+1]).length<d))throw Error("bank");
}
```

## Choosing a bank after the trusted count is announced

The table above is for **one universal fixed list of primes**. If the observer may use the mark count to choose a fixed bank, the worst-case costs drop to two reads without errors and five with one wrong report. Full feedback does not improve that worst case, although it can help some counts (e.g. count 18 needs five on a fixed count-specific list but four with feedback). Counts 13 and 19 force five even for adaptive strategies.

The exact decision-state has disjoint sets of words with zero and exactly one previous disagreement. At prime p, any true-label class H, or the empty class for an out-of-alphabet reported value, induces (U,V)→(U∩H,(V∩H)∪(U\H)). A node with at most one surviving word succeeds. Each admissible query must succeed for all returned classes in one fewer remaining read, and the used-prime mask prevents rereads. Queries constant on the whole known class can safely be skipped: the adversary may answer truthfully and leave the state unchanged.

Append this code to the preceding replay:
```js
function feedback(A,J,indices,e,dep){
 const n=indices.length,F=(1<<n)-1;
 const Q=J.map((p,k)=>{const b=new Map();indices.forEach((i,j)=>{const r=A[i][k+1];b.set(r,(b.get(r)??0)|(1<<j));});return [p,[...b.values()]];}).filter(x=>x[1].length>1);
 const seen=new Set();
 function f(u,v,M,d){
 if((((u|v)&((u|v)-1))===0))return [];
 if(!d)return null;
 const key=[u,v,M,d].join();
 if(seen.has(key))return null;
 const opts=[];for(let i=0;i<Q.length;i++)if(!(M>>BigInt(i)&1n)){
  const [p,h]=Q[i];
  const next=h.concat(e?[0]:[]).map(b=>e?[u&b,(v&b)|(u&~b)]:[u&b,0]);
  if(next.some(([x,y])=>x===u&&y===v))continue;
  opts.push([i,next,next.reduce((m,[x,y])=>Math.max(m,pop(x|y)),0)]);
 }
 opts.sort((a,b)=>a[2]-b[2]);
 for(const [i,next] of opts){
  const r=[];let ok=true;
  for(const [x,y] of next){const z=f(x,y,M|1n<<BigInt(i),d-1);if(!z){ok=false;break;}r.push(z);}
  if(ok)return [Q[i][0],r];
 }
 seen.add(key);return null;
 }
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 return [f(F,0,0n,dep),seen.size];
}
const classes=new Map();
for(let i=0;i<A.length;i++){const k=A[i][0];if(!classes.has(k))classes.set(k,[]);classes.get(k).push(i);}
let mx0=0,mx1=0;
for(const [k,I] of classes){
 const z=[0,1].map(e=>[0,1,2,3,4,5].find(t=>feedback(A,J,I,e,t)[0]!==null));
 if(z.includes(undefined))throw Error("feedback upper");
 mx0=Math.max(mx0,z[0]);mx1=Math.max(mx1,z[1]);
 if(k===13&&z[1]!==5||k===18&&z[1]!==4||k===19&&z[1]!==5)throw Error("conditional adaptive cost");
}
if(mx0!==2||mx1!==5)throw Error("worst case");
const fixedBanks=[[7,[11],[11,13,19]],[12,[],[]],[13,[41,7],[41,11,17,19,7]],[14,[13,7],[13,19,11,23]],[17,[],[]],[18,[17,13],[17,23,13,41,59]],[19,[23,17],[23,37,31,41,17]],[20,[17,23],[17,23,41,31]],[21,[13],[13,17,19]],[22,[],[]],[23,[19],[19,13,37,11]],[24,[53],[53,59,67]],[25,[31],[31,89,23,13]],[26,[31,13],[31,23,37,29]],[27,[],[]],[30,[17],[17,41,43]],[32,[],[]]];
function sep(I,jumps,d){
 for(let i=0;i<I.length;i++)for(let j=0;j<i;j++)
  if(jumps.filter(p=>A[I[i]][J.indexOf(p)+1]!==A[I[j]][J.indexOf(p)+1]).length<d)return false;
 return true;
}
for(const [k,b,c] of fixedBanks)if(b.length>2||c.length>5||!sep(classes.get(k),b,1)||!sep(classes.get(k),c,3))throw Error("conditional fixed upper");
const I18=classes.get(18);
for(let a=0;a<J.length;a++)for(let b=a+1;b<J.length;b++)for(let c=b+1;c<J.length;c++)for(let d=c+1;d<J.length;d++)
 if(sep(I18,[J[a],J[b],J[c],J[d]],3))throw Error("18 fixed lower");
```
