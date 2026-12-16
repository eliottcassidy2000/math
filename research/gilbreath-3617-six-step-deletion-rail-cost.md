# Exact foreign-tile price on the six-step deletion rail

The [one-to-three deletion census](https://github.com/eliottcassidy2000/math/blob/41e3ca8907883fb9d4597d5311cad5e973e4738f/research/gilbreath-3617-exact-one-two-three-deletion-repairs.md) singles out the initial runs on coordinates 6,12,18 of the equal-ratio wheel. Both the cost and the role of the named prefix extend:

- For every subset R of {6,12,…,198}, the exact foreign-tile repair cost is **2|R| + 2c − 1_(6∈R)**, where c is the number of runs of consecutive six-spaced sites in R. This part needs no large search.
- On the full initial run R={6,12,…,6k}, the cost is **2k+1 for all 1≤k≤75**. After k=33 the run proof fails: new contacts at distance 198 become available. The exact replay below uses two lanes as a budget and excludes equality by unit propagation alone at every k.

All other reference tiles are held fixed; a deleted reference tile cannot be reinserted. This is a synthetic wheel repair result, not an estimate for prime differences.

## Run proof through coordinate 198

Use the same lane and foreign-type conventions as the census. Among separations of distinct sites in {6,…,198}, the stencil admits foreign tiles hitting both sites only at distance 6: take the residues of all within-tile shift differences modulo 452 and intersect with {6,12,…,192} to get {6}. Hence no foreign tile helps two runs. In a run of length k, select the k targets in each of lanes 5 and 6. No foreign tile hits two targets in this selection: the two lane shifts have no difference equal to zero or to a signed multiple of six of size at most 192. At the first site, lane 1 and lane 7 cannot be covered by one foreign tile, or by a tile meeting any selected lane-5 or lane-6 target. This follows from the same eight-entry shifts: the only potential separations in this window are zero and six; at zero none of those pairs share a shift, and an oriented +6 from either first-site extra does not land in lane 5 or 6. The prefix covers lane 7 exactly at site 6 and covers no other target in this window. This proves the per-run lower bound.

For the upper bound, at each x in the run use (foreign type 5, address x) and (type 1, address x+9). Together these cover lanes 0,1,2,3,4,6 locally, plus lane 5 at the preceding site and lane 7 at the next. At the last site use type 6 at address x−198 for lane 5. If the first site is not 6, use an additional foreign tile for its lane 7. All addresses are mod 452; the last extra tile and the first extra tile cannot coincide by the lower-bound check. The same construction works for the full initial run even after the new long contacts appear.

## The exact budget test on the long run

For every k≤75, no foreign tile hits two of the 2k required targets in lanes 0 and 3. Thus a hypothetical 2k-tile solution chooses exactly one of seven tiles in the slot for each of those targets, with no free tiles left. Every other uncovered target now requires an OR of the slot/type choices that hit it. In the replay, a clause with a single remaining choice forces that choice, and a clause with none is contradictory. Every k closes in the initial propagation call. The two-budget construction and this forced-choice check establish the full-run claim.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
function exact(k){
const R=Array.from({length:k},(_,i)=>6*(i+1)),rset=new Set(R), a=[],D=[];
for(let x of R)for(let j of [0,3])D.push(Array.from({length:7},(_,i)=>i*452+mod(x-S[i][j])));
for(let x of R)for(let j of [1,2,4,5,6,7])if(!F[j].includes(x))a.push([j,x]);
const dict = new Map;D.forEach((xs,g)=>xs.forEach((t,i)=>{if(dict.has(t))throw Error('double');dict.set(t,[g,1<<i]);}));
const clauses = a.map(([j,x])=>S.flatMap((q,i)=>{const v=dict.get(i*452+mod(x-q[j]));return v?[v]:[];}));
let nodes=0;
function rec(ds){
 if(++nodes>2000000)return 'cap';
 let redo=true;
 while(redo){
  redo=false;let best=null;
  for(const clause of clauses){
   if(clause.some(([g,m])=>ds[g]===m))continue;
   const opts=clause.filter(([g,m])=>ds[g]&m);
   if(!opts.length)return null;
   if(opts.length===1){const [g,m]=opts[0];ds[g]=m;redo=true;continue;}
   if(!best||opts.length<best.length)best=opts;
  }
  if(redo)continue;
  if(!best)return ds.map((m,g)=>D[g][31-Math.clz32(m&-m)]);
  for(const [g,m] of best){if(!(ds[g]&m))continue;const nd=ds.slice();nd[g]=m;const out=rec(nd);if(out)return out;ds[g]&=~m;}
  return null;
 }
}
const answer=rec(Array(D.length).fill(127));return {k,nodes,answer};
}
for(let k=1;k<=75;k++){
 const R=Array.from({length:k},(_,i)=>6*(i+1));
 const ups=[...R.flatMap(x=>[[5,x],[1,mod(x+9)]]),[6,mod(6*k-198)]];
 const cover=new Set(ups.flatMap(([i,z])=>S[i].map((d,j)=>j*452+mod(z+d))));
 if(new Set(ups.map(([i,z])=>i*452+z)).size!==2*k+1 ||
    R.some(x=>F.some((f,j)=>!f.includes(x)&&!cover.has(j*452+x))))throw Error('upper '+k);
 const r=exact(k);if(r.answer!==null||r.nodes!==1)throw Error('lower '+k);
}
```
