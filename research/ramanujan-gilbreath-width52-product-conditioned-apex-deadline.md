# Width 52: conditioning on the products removes 33 appends of waiting

Use the [width-52 future-apex setup](https://github.com/eliottcassidy2000/abstract-structures/blob/7c8a738f00a072913f6d911b6e74c43e65317e52/abstract-concepts/gilbreath-future-apex-parity-read-time-frontier.md): both exact **full-guard** products are supplied initially, with the first and last three raw parity bits and old apex parity. Future appended parity is common. The published **universal** fixed menu needs five reads by append 18, or four by append 51. But if the reader chooses a fixed menu after seeing the initially supplied data, four reads already suffice by **append 18**. Three are impossible at any deadline, even if subsequent reads may depend on earlier replies. Eighteen is still the earliest deadline with any number of reads.

Exactly **three** predesigned four-read schedules are needed for this conditional guarantee at deadline 18:
```
{1,4,6,18}, {1,4,5,6}, {1,3,4,6}.
```
Read at 1,4,6 in every case; the initial products and parity marks decide whether the remaining read is at 3, 5, or 18. No dependence on the future replies is needed. The schedules are chosen before append 1 if a choice involves append 3. This does not assert that the initial data are cheap to invert or that any individual append can be selected experimentally on real primes.

## Product fibers from compatible signed trades

Find all exact ternary differences from the prime-valuation kernel and keep only the relation orientations that vanish on the collars and agree on the old apex parity. The replay gives 93 up to sign. An oriented relation (A,B) is compatible with a starting mask if it has ones on A and zeros on B, so flipping the indicated bits gives an equal-product neighbor with all initial marks preserved. Two relations can occur together exactly when their requested base bits have no conflict. Therefore the cliques of the compatibility graph enumerate all possible sets of neighbors. A maximal clique is realizable by assigning its requested bits; it is the entire fiber's neighbor set because any other neighbor would extend it. Every nontrivial fiber is obtained by this construction with some choice of the base mask. This uses the [integer fiber approach to adaptive sidecars](https://github.com/eliottcassidy2000/math/blob/eab60699ec9446017aaad1c22884cff94403214d/research/gilbreath-repaired-product-adaptive-height-saves-one-read.md) but not that work's repaired guards or one-ended queries.

There are 924 maximal oriented cliques and 462 different relative XOR sets (including the base as zero in each set). Known common appended bits and changing the base only complement answer labels, so relative sets suffice to test whether a menu distinguishes the fiber. For the difference support D, the parity labeling at append h is the Lucas sum of i∈D with i a submask of 51+h. This is the same linear Pascal mechanism as the [fixed-collar width-35 clock](https://github.com/eliottcassidy2000/math/blob/e70a713ed7d51adc3162e45c1e30971e5cc49d7d/research/hardy-gilbreath-width35-guarded-product-parity-clock-code.md).

The largest fiber has 11 masks, giving the three-read impossibility even with feedback and no timing bound. One base support is {3,5,9,12,13,14,17,25,31,32,34,45}, with products 5383796730896263680000 and 8746401951400329216000. The verified slow pair has no parity disagreement before append 18, giving the universal waiting bound irrespective of fiber knowledge. For each of the binomial(18,4) fixed schedules, compute exactly which of the 462 types it distinguishes. There are 136 different nonempty coverage sets, of which 29 are inclusion-maximal. Their two-fold unions never cover all the types; the three schedules above do. This proves the minimum number of predesigned schedules rather than merely observing that the union of their physical times distinguishes all masks.

## A separate noisy deadline (not the read count)

If every arriving parity can be queried, the earliest worst-case deadlines for t=0,1,2,3,4 wrong reports are respectively **18,26,28,42,51**. At fixed deadline T use the complete list of times 1,...,T. Unique decoding against t arbitrary wrong reports holds if and only if every pair of compatible masks disagrees at at least 2t+1 of those times. The lower bound also holds for feedback: alternate between the two truths on the separating times so that both candidates remain within the error budget, and give the common answer elsewhere. The pair from each signed trade is realizable with common products and initial marks. The replay counts this distance on all 93 trades. This deadline argument does **not** assert an optimal number of parity reads between appends 1 and T, nor does it recover any of the integer heights.

## Exact replay

```js
function core(M,a,b,exc={}){
 const ps=[];for(let v=2;v<=4*M;v++)if(!ps.some(p=>v%p===0))ps.push(v);
 const rows=[a,b].flatMap(r=>ps.map(p=>Array.from({length:M},(_,i)=>{let y=exc[r]?.includes(i)?1:4*i+r,v=0;while(y%p===0){v++;y/=p;}return v;})));
 const active=new Set(Array.from({length:M},(_,i)=>i));let change=true;
 while(change){change=false;
  for(const R of rows){let sum=0;for(const j of active)sum+=R[j];
   for(const j of active)if(2*R[j]>sum){active.delete(j);change=true;break;}
  }
 }
 const I=[...active];return {I,rows:rows.map(r=>I.map(i=>r[i])).filter(r=>r.some(Boolean))};
}
function exact(M,a,b,exc={}){
 const {I,rows}=core(M,a,b,exc);if(!I.length)return null;
 const p=1009,n=I.length,P=[];
 const mod=v=>(v%p+p)%p, inv=Array(p).fill(1);
 for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
 for(let c=0;c<n;c++){
  const r=rows.findIndex((R,i)=>i>=P.length&&R[c]);if(r<0)continue;
  const k=P.length;[rows[k],rows[r]]=[rows[r],rows[k]];
  const T=rows[k],z=inv[T[c]];for(let j=c;j<n;j++)T[j]=mod(T[j]*z);
  for(let i=0;i<rows.length;i++)if(i!==k&&rows[i][c]){
   const U=rows[i],s=U[c];for(let j=c;j<n;j++)U[j]=mod(U[j]-s*T[j]);
  }
  P.push(c);
 }
 const answers=[];
 const F=I.map((_,i)=>i).filter(i=>!P.includes(i)), y=P.map(()=>0),z=I.map(()=>0);
 function go(i,non){
  if(i===F.length){
   if(!non)return false;
   for(let j=0;j<P.length;j++){
    const u=mod(-y[j]);if(u!==0&&u!==1&&u!==p-1)return false;z[P[j]]=u===p-1?-1:u;
   }
   answers.push([I.filter((_,i)=>z[i]===-1),I.filter((_,i)=>z[i]===1)]);return false;
  }
  const c=F[i];for(let s of [0,1,-1]){
   z[c]=s;for(let j=0;j<P.length;j++)y[j]+=s*rows[j][c];
   if(go(i+1,non||s))return true;
   for(let j=0;j<P.length;j++)y[j]-=s*rows[j][c];
  }return false;
 }
 go(0,false);return answers;
}


function prep(R,w){
 const mask=A=>A.reduce((m,j)=>m|1n<<BigInt(j),0n);
 const V=R.flatMap(([A,B])=>[[mask(A),mask(B)],[mask(B),mask(A)]]),bits=V.map((_,i)=>1n<<BigInt(i)), ix=new Map(bits.map((b,i)=>[b,i]));
 const A=V.map(([a,b],i)=>V.reduce((m,[c,d],j)=>i!==j&&!(a&d)&&!(b&c)?m|bits[j]:m,0n)), Z=new Map();
 const pop=n=>{let k=0;for(;n;n&=n-1n)k++;return k;};
 const F=Array.from({length:64},(_,t)=>Array.from({length:w},(_,j)=>j).reduce((x,j)=>(j&(w+t))===j?x|1n<<BigInt(j):x,0n));
 let cliques=0,max=0;
 function add(C){
  cliques++;max=Math.max(max,C.length+1);let U=[];
  const d=[0n,...C.map(j=>V[j][0]^V[j][1])].sort((a,b)=>a<b?-1:1);
  let key=d.join(",");if(Z.has(key))return;
  const H=F.map(f=>d.reduce((v,x,j)=>v|((pop(x&f)&1)<<j),0));
  Z.set(key,{H,n:d.length,D:d.map(String),base:String(C.reduce((x,j)=>x|V[j][0],0n))});
 }
 function bk(P,X,C){
  if(!(P|X)){add(C);return;}
  let j=0,max=-1;
  for(let q=P|X;q;q&=q-1n){const i=ix.get(q&-q),s=pop(A[i]&P);if(s>max){max=s;j=i;}}
  for(let q=P&~A[j];q;q&=q-1n){const b=q&-q,i=ix.get(b);C.push(i);bk(P&A[i],X&A[i],C);C.pop();P^=b;X|=b;}
 }
 bk((1n<<BigInt(V.length))-1n,0n,[]);
 return {Z:[...Z.values()],cliques,max};
}

function menus(F,T=18,k=4){
 const U=(1n<<BigInt(F.length))-1n, C=new Map();
 function add(js){
  let Q=0n;for(let i=0;i<F.length;i++){const o=F[i];let S=0;
   for(let j=0;j<o.n;j++){const h=js.reduce((a,t,l)=>a|((o.H[t]>>j&1)<<l),0);S|=1<<h;}
   let p=S,c=0;while(p){p&=p-1;c++;} if(c===o.n)Q|=1n<<BigInt(i);
  }
  if(Q&&!C.has(Q))C.set(Q,js.map(j=>j+1));}
 function rec(i,R){if(R.length===k){add(R);return;}for(let j=i;j+k-R.length<=T;j++)rec(j+1,R.concat(j));}rec(0,[]);
 const all=[...C.keys()],L=all.filter(Q=>!all.some(V=>V!==Q&&(Q&V)===Q));
 const ix=F.map((_,i)=>L.filter(q=>q>>BigInt(i)&1n));
 const pc=x=>{let a=0;for(;x;x&=x-1n)a++;return a;};
 let best, reps={};function solve(u,d,P){
  if(!u){best=P.map(q=>C.get(q));return true;} if(!d)return false;
  const k=String(u)+":"+d;if(reps[k])return false;
  let score=Infinity, opts=[];for(let i=0;i<F.length;i++)if(u>>BigInt(i)&1n&&ix[i].length<score){score=ix[i].length;opts=ix[i];}
  opts=opts.map(a=>[a,pc(a&u)]).sort((a,b)=>b[1]-a[1]);const max=Math.max(...L.map(q=>pc(q&u)));if(max*d<pc(u))return false;
  for(const [q] of opts)if(solve(u&~q,d-1,P.concat(q)))return true;
  reps[k]=1;return false;
 }
 let m=0;for(;m<=20;m++)if(solve(U,m,[]))break;return {unique:all.length,maximal:L.length,m,best};
}
const pp=(D,n)=>D.reduce((a,i)=>a^+((i&n)===i),0);
const R=exact(52,2,4).filter(([s,t])=>s.join()<t.join()).filter(T=>T.flat().every(i=>i>=3&&i<49)&&!pp(T.flat(),51));
const d=prep(R,52);
if(R.length!==93||d.cliques!==924||d.Z.length!==462||d.max!==11)throw Error('fiber census');
const v=menus(d.Z);
if(v.unique!==136||v.maximal!==29||v.m!==3)throw Error('schedule cover');
const S=[[1,4,6,18],[1,4,5,6],[1,3,4,6]];
if(d.Z.some(o=>!S.some(H=>new Set(Array.from({length:o.n},(_,i)=>H.reduce((x,j,l)=>x|((o.H[j-1]>>i&1)<<l),0))).size===o.n)))throw Error('named schedules');
const sufficient=(T,t)=>R.every(D=>Array.from({length:T},(_,j)=>pp(D.flat(),52+j)).reduce((a,b)=>a+b,0)>=2*t+1);
for(const [t,T] of [18,26,28,42,51].entries())if(sufficient(T-1,t)||!sufficient(T,t))throw Error('noisy deadline');
```

AI-assisted proof and exact replay.
