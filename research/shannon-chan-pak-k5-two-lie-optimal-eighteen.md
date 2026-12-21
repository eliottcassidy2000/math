# Strong K5 observer: exactly eighteen adaptive reads under two silent lies

The same full 23,576 normalized strong-border bank achieves the exact two-lie sphere bound: 18 reads, no physical mask reread. For q=17, 1+17+136=154 possible discrepancy transcripts per core exceeds 2^17/1024=128. For q=18, the sphere size is 172 and the available budget 256. This lower bound holds for adaptive trees by first different answer, and early leaves can be padded.

Upper bound: three disjoint candidate registers A,B,C (0,1,2 discrepancies). Weight W= (1+t+binom(t,2))|A|+(1+t)|B|+|C|. The report-1 child gets t|A|+|B|+binom(t-1,2)|A1|+(t-1)|B1|+|C1|. Child update is (A_i,B_i union A_(1-i),C_i union B_(1-i)). The deterministic replay below uses the compile(5) bank from [the ten-read dossier](shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md). It constructs a 137844-node tree (137845 leaves, depths 14--18, no failed subproblems). For every 1024 cores check every set of zero, one or two erroneous read indices from 18, including errors after early termination. All 176128 cases return the correct core; 2977119 actual reads in total. The bank entries are physical masks normalized by invert. This is an exact finite computer-assisted certificate, not a theorem about arbitrary n.

```js
const {B:bank}=compile(5), q=bank.map(x=>BigInt(x.y)), N=q.length;
const bit=Array.from({length:1024},(_,i)=>1n<<BigInt(i));
const table=q.map(y=>Uint8Array.from(bit,b=>Number(!!(b&y))));
const full=Array.from({length:1024},(_,i)=>i);
let rng=164565,nodes=0,failed=0,lim=0;
function rand(){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%N}
function visit(A,B,C,t,used){
 if(A.length+B.length+C.length<=1)return [-1,A[0]??B[0]??C[0]??-1];
 const W=(1+t+t*(t-1)/2)*A.length+(1+t)*B.length+C.length;
 if(!t||W>2**t)return null;
 if(++nodes>1000000){lim++;return null;}
 const budget=2**(t-1);let candidates=[],best=Infinity;
 const seen=new Set(),scan=A.length+B.length+C.length>24?800:60,target=W/2;
 const base=t*A.length+B.length,aa=(t-1)*(t-2)/2,bb=t-1;
 function test(i){
  if(used.has(i)||seen.has(i))return;seen.add(i);const row=table[i];let a=0,b=0,c=0;
  for(const x of A)a+=row[x];for(const x of B)b+=row[x];for(const x of C)c+=row[x];
  const w=aa*a+bb*b+c+base,d=Math.abs(w-target);
  if(w>budget||W-w>budget)return;
  if(d<best){best=d;candidates=[];}if(d===best&&candidates.length<8)candidates.push(i);
 }
 for(let j=0;j<scan&&!(best===W%2/2&&candidates.length>=3);j++)test(rand());
 if(!candidates.length)for(let i=0;i<N;i++){test(i);if(best===W%2/2&&candidates.length>=3)break;}
 if(!candidates.length){failed++;return null;}
 for(const i of candidates){
  const row=table[i],A0=[],A1=[],B0=[],B1=[],C0=[],C1=[];
  for(const x of A)(row[x]?A1:A0).push(x);for(const x of B)(row[x]?B1:B0).push(x);for(const x of C)(row[x]?C1:C0).push(x);
  used.add(i);const l=visit(A0,B0.concat(A1),C0.concat(B1),t-1,used);
  if(l){const rr=visit(A1,B1.concat(A0),C1.concat(B0),t-1,used);if(rr){used.delete(i);return [i,l,rr]}}
  used.delete(i);if(lim)return null;
 }return null
}
const tree=visit(full,[],[],18,new Set());
if(!tree||nodes!==137844||failed!==0)throw Error("construction");
const lies=[[-1,-1]];
for(let i=0;i<18;i++){lies.push([i,-1]);for(let j=i+1;j<18;j++)lies.push([i,j])}
let cases=0,reads=0;
for(let c=0;c<1024;c++)for(const [i,j] of lies){
 let t=tree,used=new Set(),d=0;
 while(t[0]!==-1){const k=t[0],mask=bank[k].mask;
  if(used.has(mask))throw Error("repeat");used.add(mask);
  let v=Number(q[k]>>BigInt(c)&1n);if(d===i||d===j)v^=1;
  t=t[v+1];d++;reads++;
 }
 if(t[1]!==c)throw Error("wrong core");cases++;
}
if(cases!==176128||reads!==2977119)throw Error("replay");
```

The distinction between raw pigeonhole and resource-aware counting is the binomial-weighted discrepancy state. This combines the old Gilbreath boundary defect, finite Rule30 reads, and the no-reread wedge with the proposed Tate communication viewpoint. It does not prove Tate or Chan–Pak.
