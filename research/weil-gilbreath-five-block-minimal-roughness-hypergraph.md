# The 82 five-block roughness complexes need triples, but never larger minimal conflicts

In the [82-placement mixed-five census](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md), strip holes already forced by a singleton safe residue at some prime. A set of remaining named holes is compatible if adjoining it to the fixed prime marks leaves the augmented tuple admissible. The complete size profile of its minimal forbidden subsets is:

| Minimal forbidden subsets | Placements |
|:---|---:|
| none | 46 |
| one pair | 20 |
| two pairs | 4 |
| four pairs | 4 |
| two pairs and two triples | 8 |

Thus there are **60 minimal pairs and 16 minimal triples** across placements, with multiplicity across oriented variants, and no larger minimal conflicts. The four-pair rows are the two reflected copies of each of two K₂,₂-shaped conflicts. The two-pair no-triple rows are the short cap-163 placements and their cap-167 switch variants. This goes beyond the [five examples](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) and explains why an actual graph is insufficient for eight rows.

## Named triple witness and its exact counting polynomial

For (A,A,A,A,C) at relative starts (0,909549630990,1203362940780,1782958217040,5261140146388), the two pairs and two triples are, in (block, local offset) coordinates:
```
 53: {(2,190),(5,200)}, {(3,162),(5,200)}
 79: {(2,58),(2,142),(5,42)}, {(2,58),(2,142),(5,200)}.
```
Either A/B choice in blocks 2 and 4 preserves this exact structure. Reflecting gives the other four variants. In particular every pair contained in either displayed triple is compatible. The triple structure is supported on six of the nineteen residual holes. If t marks a compatible retained hole, the *unweighted* subset count is
```
(1+t)^13 [ (1+t)^5 − t³(1+t)^2 + t(1+t)(1+2t) ].
```
Indeed, when (5,200) is absent there is only the other triple to avoid. When it is present the two 53 partners are absent, the pair (2,58),(2,142) cannot both be chosen, and (5,42) is optional. The 18-site maximum predicted by the pair constraints alone is therefore false; the real maximum is 17. These are named compatible sets, not uniformly weighted CRT phases, and not actual prime occurrences.

## Proof and replay

For each p, compute the safe residue set R_p of the old mark tuple. A new set fills the wheel exactly when it meets every safe residue. Therefore the local minimal conflicts are obtained by taking exactly one named hole from every bucket of R_p; if a bucket is empty there is no conflict. Union these lists across primes and delete inclusion-nonminimal masks. This is exhaustive: any globally forbidden set fails at a prime and contains one of that prime's transversals. Only primes ≤ the number of marks plus the number of residual holes need be checked for conflicts, or ≤ the number of marks plus one for identifying singleton guards.

The [marked-overlap cube atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) distinguishes maximum dimension from the actual forbidden hypergraph. The [weighted guard census](https://github.com/eliottcassidy2000/math/blob/da484a03c17ab50bac3c8f7fa25b3bb487cb0e31/research/gilbreath-first-five-hole-fence-193-and-quad-phase-census.md) explains why ordinary multiplicities cannot be dropped when counting residue phases, even though masks can be deduplicated for this feasibility problem. The [cutoff-83 repair census](https://github.com/eliottcassidy2000/math/blob/e404113ef634d18237dc8657d83cb6e8c94c00d8/research/nemenyi-gilbreath-five-block-maximal-roughness-cubes.md) illustrates why an exact residual set at one prefix is not the same as all its admissible subsets.

Use `X` and `result.good` from the pinned 82-placement census as inputs. The function returns every named minimal subset, with the witness primes, in addition to the summary.

```js

function conflicts(X,rows){
 const ps=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let a=2;a*a<=p;a++)if(p%a===0)return false;return true;});
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const out=[];
 for(const [w,h] of rows){
  const A=w.flatMap((j,i)=>X[j].map(x=>x+h[i]));
  const H=w.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(x=>!X[j].includes(x)).map(x=>[i+1,x,x+h[i]]));
  const P=ps(A.length+H.length), R=P.map(p=>{const m=new Set(A.map(x=>x%p));return Array.from({length:p},(_,r)=>r).filter(r=>!m.has(r));});
  if(R.some(r=>!r.length))throw Error("not admissible");
  const U=H.filter(([, ,x])=>P.every((p,i)=>R[i].length!==1||x%p!==R[i][0]));
  const C=new Map();const bit=j=>1n<<BigInt(j);
  for(let i=0;P[i]<=A.length+U.length;i++){
   const p=P[i], buckets=new Map(R[i].map(r=>[r,[]]));
   U.forEach((x,j)=>buckets.get(x[2]%p)?.push(j));
   if([...buckets.values()].some(b=>!b.length))continue;
   let W=[0n];for(const lane of buckets.values())W=W.flatMap(m=>lane.map(j=>m|bit(j)));
   for(const m of W){if(!C.has(m))C.set(m,[]);C.get(m).push(p);}
  }
  const E=[];for(const m of [...C.keys()].sort((a,b)=>pc(a)-pc(b)))
   if(!E.some(y=>(m&y)===y))E.push(m);
  const hist={};for(const e of E){const k=pc(e);hist[k]=(hist[k]||0)+1;}
  out.push({w,h,U:U.length,hist,E:E.map(e=>[C.get(e),U.filter((_,i)=>e&bit(i)).map(x=>x.slice(0,2))])});
 }
 return out;
}

const data=conflicts(X,result.good);
const hist={};
for(const x of data){const k=JSON.stringify(x.hist);hist[k]=(hist[k]||0)+1;}
const known={'{}':46,'{"2":1}':20,'{"2":2}':4,'{"2":4}':4,'{"2":2,"3":2}':8};
if(data.length!==82||Object.keys(hist).length!==5||Object.keys(known).some(k=>known[k]!==hist[k]))throw Error("census");
const ex=data.find(x=>x.w.join()==="0,0,0,0,2");
const W=[[[53],[[2,190],[5,200]]],[[53],[[3,162],[5,200]]],[[79],[[2,58],[2,142],[5,42]]],[[79],[[2,58],[2,142],[5,200]]]];
if(ex.U!==19||JSON.stringify(ex.E)!==JSON.stringify(W))throw Error("named witness");
```
