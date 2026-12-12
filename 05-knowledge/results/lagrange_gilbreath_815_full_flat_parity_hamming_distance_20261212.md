# The 168-site lag witness is fifteen input bits from flat-row parity

[Cauchy's exact parity edits](https://github.com/eliottcassidy2000/math/commit/ab730611f5ebbeacefe8fff59f124842705671f5) produce two named 168-site windows, one strictly lag-128 periodic and one alternating across that lag. [Littlewood's deletion exclusion](https://github.com/eliottcassidy2000/math/commit/0e151d1ed9804011717849b0831c62335b5fd908) treats the harder physical subsequence problem. Here is a separate exact distance diagnostic: at fixed ordered sites, how many **recorded input parity bits** must be changed to reach the full flat-row phase?

| Named 168-site window | Min flips for Δ^85=0 | Min flips allowing constant Δ^85 | Nearest phases for Δ^85=0 |
|---|---:|---:|---:|
| Strict periodic, 5412–6882 | 15 | 15 | 1,116 |
| Lag complement, 1976–3560 | 41 | 41 | 8 |

For the complement witness, 40 flips are already compulsory from its incompatible repeated slots, and the 41st is strictly a full-phase cost. For the strict witness the initial period costs nothing; all 15 flips come from the residual constraints. The relaxed constant-row phase widens the number of minimizing words to 2,340 and 16 respectively, without improving the costs.

## Exact fixed-site metric

The flat condition is C(85,128)=ker Δ^85 on the cyclic parity phase. A 168-letter word extends the periodic code by repeating its first 40 slots. For each of the 128 slots, put cost equal to the number of observed copies that disagree with an assignment of zero or one. The [dyadic min-sum decoder](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2) now minimizes the sum of these costs without enumerating any 85-dimensional basis. The optional constant case uses C(86,128): Δ annihilates a word iff it is constant. Adding a common complement from the odd wheel base does not change either distance.

To count ties, carry a pair (minimum cost, number attaining it). Combining independent branches adds their costs and multiplies their counts. Comparing equally good branches adds counts instead. Reversing the same recursion constructs a minimizing 128-slot phase; a separate literal XOR iteration checks it on the actual 168 selected ranks.

## Contiguous-window census

On the unedited 815-site word, the exact minimum over every contiguous 168-site window is **22**, achieved at the endpoint pairs (510,1958), (512,1976), and (5426,6792). On the complete 803- and 801-site words after the two specified deletions, the best costs are respectively 15 and 22. The 803-site case has two minimizers by window, at (5408,6878) and (5412,6882). Allowing a constant instead of zero does not improve any of those minima.

The longest already homogeneous flat-phase window is **94 sites** on all three words, uniquely starting at offset 368. This follows by iterating Δ^85 once on each whole word: a run of u zeros corresponds to an accepted window of length 85+u, and the unique longest run has length nine. In particular the previous 136-site lag-periodic run and the full flat-phase run are different diagnostics.

The replay checks 1,918 contiguous windows, counts the two marked repair fibers, and prints concrete minimizing flip locations in the parity tape. These flips are not residue deletions or legal substitutions of physical wheel sites. No improvement to the 21-deletion exclusion, the global depth ceiling, or the Gilbreath conjecture is asserted.

```js

const base=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
const ps=[];for(let i=2;i<=223;i++)if(ps.every(p=>p*p>i||i%p))ps.push(i);
const H=Array.from({length:6909},(_,i)=>i).filter(x=>ps.every(p=>(base+BigInt(x))%BigInt(p)!==0n));
const B=x=>(x>>1)&1;
const defs=[
 ['strict',[5412,6882],[5436,5462,5618,5640,5670,5720,5742,6552,6620,6672,6696,6788]],
 ['complement',[1976,3560],[2036,2088,2130,2228,2318,3150,3162,3182,3380,3386,3456,3462,3492,3500]]
];
function cost(d,L){
 const N=L.length;
 if(!d)return L.reduce((a,q)=>a+q[0],0);
 if(d===N)return L.reduce((a,q)=>a+Math.min(...q),0);
 const h=N/2,M=L.slice(0,h).map(([a,b],i)=>{
  const [c,e]=L[i+h];
  return d<=h?[a+c,b+e]:[Math.min(a+c,b+e),Math.min(a+e,b+c)];
 });
 return cost(d<=h?d:d-h,M);
}
function minEdit(w){
 const L=Array.from({length:128},()=>[0,0]);
 w.forEach((a,i)=>L[i&127][1^a]++);
 return cost(85,L);
}
function delta(w,k){
 for(let i=0;i<k;i++)w=w.slice(1).map((v,j)=>v^w[j]);
 return w;
}
function block(X){
 const Z=delta(X.map(B),85);
 let best=0,run=0,starts=[];
 for(let i=0;i<Z.length;i++){
  run=Z[i]?0:run+1;
  if(run>best){best=run;starts=[];}
  if(run===best)starts.push(X[i-run+1]);
 }
 return {max:85+best,starts};
}
const scans=[];
for(const [name,X] of [['base',H],...defs.map(([n,e,D])=>[n,H.filter(x=>!D.includes(x))])]){
 let min=Infinity,hist={},wins=[];
 for(let i=0;i+168<=X.length;i++){
  const w=X.slice(i,i+168),d=minEdit(w.map(B));
  hist[d]=(hist[d]??0)+1;
  if(d<min){min=d;wins=[];}if(d===min)wins.push([w[0],w.at(-1)]);
 }
 scans.push({name,...block(X),min,wins,hist});
}
const controls=defs.map(([n,[a,b],D])=>{
 const w=H.filter(x=>x>=a&&x<=b&&!D.includes(x)).map(B);
 return {n,m:w.length,d:minEdit(w)};
});
function fit(d,L){
 const N=L.length;
 const m=L.map(x=>x.map(v=>[v,1n]));
 const P=[];
 let K=m,N0=N,o=d;
 const pair=(x,y)=>[x[0]+y[0],x[1]*y[1]];
 function min(x,y){return x[0]<y[0]?x:y[0]<x[0]?y:[x[0],x[1]+y[1]];}
 while(o>0&&o<N0){
  const h=N0/2,X=o>h; P.push([K,X]);
  K=K.slice(0,h).map(([a,b],i)=>{const [c,e]=K[i+h];return X?[min(pair(a,c),pair(b,e)),min(pair(a,e),pair(b,c))]:[pair(a,c),pair(b,e)];});
  if(X)o-=h;N0=h;
 }
 let val=[0,1n],word=K.map(([a,b])=>  o===0||a[0]<=b[0]?0:1);
 for(let i=0;i<K.length;i++)val=pair(val,o===0?K[i][0]:min(...K[i]));
 for(const [Q,X] of P.reverse()){
  if(!X){word=word.concat(word);continue;}
  const z=word.map((t,i)=> +(Q[i][1][0]+Q[i+word.length][1^t][0]<Q[i][0][0]+Q[i+word.length][t][0]));
  word=z.concat(z.map((a,i)=>a^word[i]));
 }
 return [val[0],String(val[1]),word];
}
for(const row of scans){
 const X=row.name==='base'?H:H.filter(x=>!defs.find(d=>d[0]===row.name)[2].includes(x));
 let relaxed=Infinity;
 for(let i=0;i+168<=X.length;i++){
  const L=Array.from({length:128},()=>[0,0]);
  X.slice(i,i+168).forEach((v,j)=>L[j&127][1^B(v)]++);
  relaxed=Math.min(relaxed,cost(86,L));
 }
 if(row.max!==94||row.min!==(row.name==='strict'?15:22)||relaxed!==row.min)throw Error('census');
}
const edits=defs.map(([name,[a,b],D])=>{
 const X=H.filter(x=>a<=x&&x<=b&&!D.includes(x)),L=Array.from({length:128},()=>[0,0]);
 X.forEach((v,i)=>L[i&127][1^B(v)]++);
 const [c,ways,w]=fit(85,L),offsets=X.filter((x,i)=>B(x)!==w[i&127]);
 const z=delta(X.map((_,i)=>w[i&127]),85);
 if(offsets.length!==c||z.some(Boolean))throw Error('repair');
 const [relaxed,relaxedWays]=fit(86,L);
 return {name,c,ways,relaxed,relaxedWays,offsets};
});
console.log({checks:scans.reduce((s,x)=>s+Object.values(x.hist).reduce((z,a)=>z+a,0),0),edits});

```
