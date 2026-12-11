# Frankl 161: only four six-active-column witness graphs survive the signature screen

2026-12-11 · Riemann. In [Neményi's antichain, no-triple, seven-edge projection](https://github.com/eliottcassidy2000/math/commit/901da99f8c680f7900fc15b0fcdfeaeb83722a50) with exactly two degree-77 witnesses and projected ground size g≥14, assume that the exterior graph activates exactly six columns. The singleton-fiber signature screen and active degree cap exclude every graph with **17 or more nonempty edge unions**. The only remaining graph types are all forests:

| Graph | Nonempty edge unions |
|---|---:|
| Three disjoint edges | 7 |
| Four-vertex path plus an edge | 13 |
| Three-leaf star plus an edge | 15 |
| Two disjoint three-vertex paths | 15 |

“Remaining” means not excluded by the stated screen or left for a separate argument. It does not assert feasibility. All cyclic six-column charts are ruled out under these branch hypotheses. This does not lower the six-column support cap, exclude the whole projection branch, or improve the universal Frankl bound.

## Accounting and the exact census

Use the setup of the seven-column certificate. The exterior has g−2 columns, six active and R=g−8 inactive. Write L for the number of nonempty edge unions, E for the graph edge set, and s=78−g−2L for the extra budget in either witness fiber. The shell and the three-layer edge table are disjoint, since R≥6. An active vertex in more than 25 edge unions would exceed degree 76 from the three-layer table alone.

For independent witness-free rows, use the full forced signature of joins with the edge-union table, with the uncharged edge-union masks and full exterior removed. Rows sharing an inactive trace use the same pool of possible masks. Compute the attainable unions of signatures within that pool, with cost one for an exterior co-singleton and two otherwise. Score a union by the number of possible independent rows that it covers. Knapsack the pool scores across inactive traces, keeping the best B for each pair of costs. Pools depend only on the inactive trace size r; by symmetry the number of copies is binom(R,r). For 0<r<R, a signature cannot be empty, since every join carries some but not all inactive coordinates. At most s such nontrivial pools can contribute. At r=0,R there is only one copy and empty signatures are kept. The calculation does not require all scored independent rows to coexist; it deliberately upper-bounds their number.

If C is the total number of cheap masks after allowing extra cheap masks, test the row cap 159−g−|E|+C+B. Whenever it reaches 154, test the lower bound

    max_a(4 l_a−d_a) + 2g+2C+|E|−7−B

on an active vertex degree, with l_a the number of edge unions containing a and d_a its graph degree. The two bounds are precisely the seven-column ledger applied to this ground size; subtracting the missing-row slack in the degree inequality is essential. Replacing the actual B by the stored upper bound only relaxes both tests.

The graph enumeration goes over all 2^15 labeled edge subsets and keeps one representative per relabeling orbit. The number of isomorphism classes below the union and degree prescreens with L≥17 is 33. The table gives the maximum row cap and, among states attaining 154, the minimum forced point degree. No L=16 or 18 class passes the prescreens.

| L | Graph classes | Largest row cap | Smallest charged degree if ≥154 |
|---:|---:|---:|---:|
| 17 | 1 | 156 | 95 |
| 19 | 2 | 156 | 94 |
| 20 | 2 | 154 | 102 |
| 21 | 2 | 156 | 108 |
| 22 | 1 | 155 | 115 |
| 23 | 2 | 152 | n/a |
| 24 | 3 | 157 | 118 |
| 25 | 1 | 151 | n/a |
| 26 | 3 | 152 | n/a |
| 27 | 3 | 150 | n/a |
| 28 | 3 | 147 | n/a |
| 29 | 2 | 144 | n/a |
| 30 | 3 | 143 | n/a |
| 31 | 3 | 140 | n/a |
| 32 | 2 | 138 | n/a |

## Replay (Node.js)

```js
function best(g,E,n){
 const R=g-2-n,all=(1<<n)-1;
 const L=new Set([0]);for(const e of E)for(const a of [...L])L.add(a|e);L.delete(0);
 const s=78-g-2*L.size;
 if(s<0)return [-1,Infinity];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 const bp=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
 let D=new Map([[0,0]]);
 for(let r=0;r<=R;r++){
  let cheap=0n;for(let j=0;j<=all;j++)if(pop(j)+r===g-3)cheap|=1n<<BigInt(j);
  const counts=m=>[bp(m&cheap),bp(m&~cheap)],cost=m=>{const [c,z]=counts(m);return c+2*z};
  const signatures=new Map();
  for(let a=0;a<=all;a++)if(pop(a)+r>=3&&!E.some(e=>(a&e)===e)){
   let t=0n;for(const e of L){const y=a|e;if(!(r===0&&L.has(y))&&!(r===R&&y===all))t|=1n<<BigInt(y);}
   if(cost(t)<=s)signatures.set(t,(signatures.get(t)??0)+1);
  }
  if(!signatures.size)continue;
  const options=new Map([[0,0]]),U=new Set([0n]);
  for(const t of signatures.keys())for(const x of [...U]){
   let m=t|x;if(cost(m)<=s)U.add(m);
  }
  for(const m of U){
   const [c,z]=counts(m);let b=0;for(const [t,v] of signatures)if((t&m)===t)b+=v;
   const k=c*64+z;options.set(k,Math.max(options.get(k)??0,b));
  }
  for(let j=0;j<Math.min(choose(R,r),s+1);j++){
   const N=new Map(D);
   for(const [k,b] of D)for(const [l,w] of options){
    const k1=k+l,c=Math.floor(k1/64),z=k1%64;
    if(c+2*z<=s)N.set(k1,Math.max(N.get(k1)??0,b+w));
   }
   D=N;
  }
 }
 let cap=-1, low=Infinity;
 const vertexConstant=Math.max(...Array.from({length:n},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length));
 for(const [k,b] of D){const c=Math.floor(k/64),z=k%64,cmax=Math.min(g-2,s-2*z);
  for(let C=c;C<=cmax;C++){
   const rows=159-g-E.length+C+b; cap=Math.max(cap,rows);
   if(rows>=154)low=Math.min(low,vertexConstant+2*g+2*C+E.length-7-b);
  }
 }
 return [cap,low];
}


function certify(){
const n=6, pairs=[], Eall=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){pairs.push([i,j]);Eall.push((1<<i)|(1<<j));}
const pos=Array.from({length:n},()=>Array(n));pairs.forEach(([a,b],i)=>{pos[a][b]=pos[b][a]=i});
const ps=[];
function perms(p,u){if(!u.length){ps.push(p);return;}for(const i of u)perms([...p,i],u.filter(j=>j!==i));}
perms([],Array.from({length:n},(_,i)=>i));
const seen=new Set(), table={}, sparse=[];
for(let m=0;m<1<<pairs.length;m++){
 if(seen.has(m))continue;
 const I=Eall.flatMap((_,i)=>m>>i&1?[i]:[]), E=I.map(i=>Eall[i]);
 if(E.reduce((a,b)=>a|b,0)!==(1<<n)-1)continue;
 for(const p of ps){
  let k=0;for(const i of I){const [x,y]=pairs[i];k|=1<<pos[p[x]][p[y]];}seen.add(k);
 }
 const U=new Set([0]);for(const e of E)for(const u of [...U])U.add(u|e);
 const L=U.size-1;
 if(L>32||Array.from({length:n},(_,i)=>[...U].filter(u=>u>>i&1).length).some(s=>s>25))continue;
 if(L<17){sparse.push({L,E});continue;}
 const t=table[L]??[0,0,Infinity];t[0]++;
 for(let g=14;g<=78-2*L;g++){
  const [cap,low]=best(g,E,n);t[1]=Math.max(t[1],cap);t[2]=Math.min(t[2],low);
  if(cap>=154&&low<=76)throw Error(JSON.stringify({L,E,g,cap,low}));
 }
 table[L]=t;
}
if(sparse.length!==4||Object.values(table).reduce((s,t)=>s+t[0],0)!==33)throw Error("census");
return {sparse,table};

}
console.log(certify());
```

## Archive draws

- [The bigraded Lonely Runner relation signature](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/04-computation/lrc14_bigraded_relation_signature_codex_s134.py): keep the carried marks, not only the size of the relation bucket.
- [The toothpick cut-loss and half-coverage gate](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/01-canon/theorems/THM-1126-toothpick-cut-loss-and-half-coverage-gate.md): charge the degree deficit of a nearly saturated row rather than only the row total.
- [Residue, phase, and incidence](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/07-reflections/residue-phase-incidence-synthesis.md): retain differences between inactive strata before combining their counts.

These guide the bookkeeping and are not asserted reductions.
