# The first touching Gilbreath join forgets its hidden heights after twenty actual appends

At the actual anchor **353,917**, keep the complete ordered parity edge and every last crossing of an unsigned height. Do not keep the individual old unsigned heights. Lagrange's [exact definition and one-step audit](https://github.com/eliottcassidy2000/math/blob/566ff58dd3e6d1b019bb2748f0c2ed75edc82a3c/research/gilbreath-first-touching-receipt-exit-height-budget.md) leave 180,000 independent integer lifts, only nine coordinates uncertain. Feed each lift the **same actual future half-gaps**, not just their parity.

**The whole outgoing edge first becomes independent of the hidden lift after 20 appends**, at prime **354,149**. Every lift yields the same full finite edge at that point, and therefore the same evolution for any common continuation thereafter. The maximum and its last address already agree **from the fourth append onward** in this run; those marks agree for 16 steps before the entire state does. This proves finite synchronization of a conditioned model. The common continuation consists of known actual gaps; the alternative old lifts are not claimed to be prime edges. This neither makes the two-mark summary autonomous nor supplies a gap estimate.

| Actual appends | Surviving full edges | Minimum named old-height reads certifying the actual full edge |
|---|---:|---:|
| 0 | 180,000 | 9 |
| 1–3 | 16,020 / 2,368 / 1,784 | 9 |
| 4–7 | 673 / 241 / 126 / 78 | 9 |
| 8 | 51 | 8 |
| 9–10 | 6 | 6 |
| 11–17 | 4 | 3 |
| 18–19 | 2 | 2 |
| 20 | 1 | 0 |

The unique optimal depth banks at 8, 9–10 and 11–17 are respectively (0,1,2,3,4,5,8,9), (0,1,2,3,4,5), and (0,1,5). At 18–19 precisely (2,5), (3,5), and (4,5) are optimal. If the goal is only to certify the true pair (maximum,last address) for *every* intermediate append, not the whole edge, six reads at depths 0–5 already suffice and are necessary. This extends the one-step cap calculation. It assumes the **full old skyline**; the [nine-read first-step result under a weaker initial observation](https://github.com/eliottcassidy2000/math/blob/f33c55cbb3a9c37280c83d563fc6eff1ce5c5cd3/research/hardy-gilbreath-two-register-regeneration-exact-named-read-budget.md) is a different question.

## Exact replay model

For an incoming edge `a` and gap `g`, use `b[0]=g; b[j+1]=abs(b[j]-a[j])`. Every lift shares parity at every later step since this recurrence is XOR modulo two. Store only the finite prefix through the last cell above 1: thereafter parity gives the entire edge. When the old tail is binary and the new carry has reached 0 or 1, the rest of the new edge is binary too. This certifies that cutting off the loop is not throwing away a possible later maximum. A read bank succeeds iff it hits the support of every lift whose output differs from the actual output. The replay tests every allowed lift and all subsets of nine read coordinates. The fast default uses the verified old binary suffix from the linked independent audit; the optional full seed rebuild checks the entire old suffix directly.

Three useful comparisons: the [exit-apex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4e6d37d0352e6f3b5271907b8ba8c0cad80bdf1d/abstract-concepts/gilbreath-exit-apex-predictive-state-lower-bound.md) quantifies the price of *all possible* future inputs, unlike this synchronizing word; the [actual-prime two-collar alias](https://github.com/eliottcassidy2000/abstract-structures/blob/422d42aef51055ae295514b56192f0d1ac4d4d6f/abstract-concepts/gilbreath-two-collar-actual-prime-exit-alias.md) gives the finite right-edge transport and a failed projection; the [moment atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/factorial-moment-lift-with-descending-seed-precision.md) suggests reading nested levels at different precision. Here the sharp banks differ by time, rather than by a choice of modulus.

```js
function run(fullOld = false){
const T=20,target=353917,N=354149,c=new Uint8Array(N+1),p=[];
for(let n=2;n<=N;n++)if(!c[n]){if(n>2)p.push(n);for(let j=n*n;j<=N;j+=n)c[j]=1;}
const k=p.indexOf(target);if(k<0||k+T>=p.length)throw Error('range');
const M=fullOld?k+T+1:256;let a=new Int16Array(M),b=new Int16Array(M);
for(let i=1;i<=k;i++){b[0]=(p[i]-p[i-1])/2;for(let j=1;j<Math.min(i,M);j++)b[j]=Math.abs(b[j-1]-a[j-1]);[a,b]=[b,a];}
const old=Array.from(a),gaps=p.slice(k+1,k+T+1).map((q,j)=>(q-p[k+j])/2);
const L=[];old.forEach((v,i)=>{for(let h=2;h<=v;h++)L[h]=i;});
if(L.slice(2).join()!=="13,11,10,7,6,6,6")throw Error('sky');
const D=old.slice(0,L[2]+1).map((v,i)=>Array.from({length:1+Math.max(1,...L.map((j,h)=>j>=i?h:0).filter(x=>x!==undefined))},(_,j)=>j).filter(w=>w%2===v%2&&L.every((j,h)=>((j!==i||w>=h)&&(j>=i||w<h)))));
const names=D.flatMap((v,i)=>v.length>1?[i]:[]);
const ds=new Map(names.map((j,k)=>[j,1<<k]));
const frames=Array.from({length:T},()=>new Set());const frameBad=Array.from({length:T},()=>new Set()), frameCnt=new Uint32Array(T); const truth=[],capBad=Array.from({length:T},()=>new Set()),pairBad=Array.from({length:T},()=>new Set());
const capCnt=new Uint32Array(T),pairCnt=new Uint32Array(T), work=old.slice();
let tot=0;
const parity=[old.map(x=>x&1)];for(const g of gaps){const A=parity.at(-1),B=[g&1];for(let j=1;j<M;j++)B[j]=B[j-1]^A[j-1];parity.push(B);}
const vec=gaps.map(()=>[0,0]),P=[new Int16Array(M),new Int16Array(M)];
function results(m){
 let hot=L[2]+1;
 let A=P[0],B=P[1];for(let j=0;j<hot;j++)A[j]=work[j];
 for(let t=0;t<T;t++){
  let v=gaps[t],max=Math.max(1,v),addr=v>1?0:-1,nextHot=v>1?1:0;
  B[0]=v;
  for(let j=1;j<M&&(j<=hot||v>1);j++){
    v=Math.abs(v-(j-1<hot?A[j-1]:parity[t][j-1]));
    B[j]=v;
    if(v>1){nextHot=j+1;if(v>=max){max=v;addr=j;}}
  }
  if(nextHot>=M-1)throw Error('not cold');
  vec[t]=[max,addr,Array.from(B.slice(0,nextHot)).join(',')];if(m>=0)frames[t].add(vec[t][2]);
  [A,B]=[B,A];hot=nextHot;
 }
 for(let t=0;t<T;t++){
  if(m===-1){truth.push(vec[t]);continue;}
  if(truth[t][0]!==vec[t][0]){capBad[t].add(m);capCnt[t]++;}
  if(truth[t].slice(0,2).join()!==vec[t].slice(0,2).join()){pairBad[t].add(m);pairCnt[t]++;} if(truth[t][2]!==vec[t][2]){frameBad[t].add(m);frameCnt[t]++;}
 }
}
results(-1);
function rec(j,m){if(j===D.length){tot++;results(m);return;}for(const w of D[j]){work[j]=w;rec(j+1,m|(w===old[j]?0:ds.get(j)));}}
rec(0,0);
const decode=m=>names.filter((_,i)=>m>>i&1),pop=m=>decode(m).length;
function bank(S){const A=[];let best=names.length+1;for(let m=0;m<(1<<names.length);m++)if(pop(m)<=best&&[...S].every(x=>x&m)){if(pop(m)<best){best=pop(m);A.length=0;}A.push(decode(m));}return A;}
const short=S=>bank(S).map(x=>x.join(',')).join(';');
const agg=new Set();const ans=[];
for(let t=0;t<T;t++){for(const b of pairBad[t])agg.add(b);ans.push([t+1,p[k+t+1],gaps[t],truth[t],capCnt[t],pairCnt[t],short(capBad[t]),short(pairBad[t]),short(agg),frameCnt[t],short(frameBad[t])]);}
return [tot,ans.map((u,i)=>[u[6],u[7],u[9],u[10],frames[i].size]),truth.at(-1)[2]];
}
const expected=[180000,[["0,1,2,3,4,5","0,1,2,3,4,5",179936,"0,1,2,3,4,5,8,9,12",16020],["0,1,2,3,4,5","0,1,2,3,4,5",179664,"0,1,2,3,4,5,8,9,12",2368],["0,1,2,3,4,5","0,1,2,3,4,5",179544,"0,1,2,3,4,5,8,9,12",1784],["","",179448,"0,1,2,3,4,5,8,9,12",673],["","",178324,"0,1,2,3,4,5,8,9,12",241],["","",177566,"0,1,2,3,4,5,8,9,12",126],["","",176428,"0,1,2,3,4,5,8,9,12",78],["","",172856,"0,1,2,3,4,5,8,9",51],["","",56286,"0,1,2,3,4,5",6],["","",56286,"0,1,2,3,4,5",6],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",42912,"0,1,5",4],["","",2952,"2,5;3,5;4,5",2],["","",2952,"2,5;3,5;4,5",2],["","",0,"",1]],"3,1,6,2,0,1,0,1,0,2,2,0,2,2"];
if(JSON.stringify(run())!==JSON.stringify(expected))throw Error("handoff replay");
// Use run(true) instead to rebuild the complete old edge directly.
```
