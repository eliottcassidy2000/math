# Some five-block roughness systems really need forbidden triples

The [four cheapest placements and the nearest placement](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) can encode their roughness obstructions in a graph once individually forbidden holes are removed. On the [full 82-placement family](https://github.com/eliottcassidy2000/math/blob/5b545d156b90929ec3eb9ab381cdf29ca9ce899e/research/gilbreath-five-fence-roughness-dimension-census.md), the exact minimal forbidden-set census after removing those singletons is:

| Largest minimal conflict | Placements |
|---|---:|
| none | 46 |
| pair | 28 |
| triple | 8 |

There are 60 minimal pairs and 16 minimal triples, with no larger minimal conflict. **Every triple fills exactly the 79-wheel.** Every pair fills a unique wheel as well: frequencies by prime 47,53,59,71,73,83 are 4,16,16,12,8,4. The eight triple placements are one pair of reflected start vectors with four switch variants each, of full-fence cap 179.

For example, for (A,A,A,A,C) at start offsets `0,909549630990,1203362940780,1782958217040,5261140146388`, the two triples are { (2,58),(2,142),(5,42) } and { (2,58),(2,142),(5,200) }, using block number and local offset. With the original marks fixed, every pair inside those triples remains admissible. The two pairs in this placement are { (2,190),(5,200) } and { (3,162),(5,200) }, both on the 53-wheel. Reflection and admissible mark switches retain the 2+2 pattern. Thus a graph of pair incompatibilities cannot represent the exact roughness complex.

## Two exact routes

For each p, take the residue classes missing from the original marks. A tuple fills p exactly when it adds at least one hole in every missing class. The minimal obstructions for that p are thus a Cartesian product of choices of one hole per missing class. Form those masks and delete duplicates and strict supersets across primes. Only primes up to the cardinality of the largest eligible tuple are relevant. Independently, the minimal forbidden masks are the minimal hitting sets of the minimal **covered** masks from the [roughness census](https://github.com/eliottcassidy2000/math/blob/5b545d156b90929ec3eb9ab381cdf29ca9ce899e/research/gilbreath-five-fence-roughness-dimension-census.md): a rough demand is impossible if it intersects every possible cover, and it suffices to test the inclusion-minimal covers. These two computations agree on all 82 placements.

Apply this suffix to the linked replay (whose X and z contain the tape coordinates and the placement states).

```js
function minimalForbidden(P,A,U){
 const box=new Map;
 for(const p of P){
  const seen=new Set(A.map(x=>x%p));
  const R=Array.from({length:p},(_,i)=>i).filter(r=>!seen.has(r));
  if(!R.length)throw Error("nonadmissible marks");
  const G=R.map(r=>U.flatMap((x,i)=>x%p===r?[1n<<BigInt(i)]:[]));
  if(G.some(v=>!v.length))continue;
  let F=[0n];
  for(const group of G)F=F.flatMap(f=>group.map(x=>f|x));
  for(const f of F){if(!box.has(f))box.set(f,[]);box.get(f).push(p);}
 }
 const amt=x=>x.toString(2).replaceAll("0","").length;
 const C=[];
 for(const f of [...box.keys()].sort((a,b)=>amt(a)-amt(b)))if(!C.some(g=>(f&g)===g))C.push(f);
 return C.map(f=>[f,box.get(f)]);
}
function conflicts(ms){
 const min=S=>{let C=[];for(const x of [...S].sort((a,b)=>pop(a)-pop(b)))if(!C.some(y=>(x&y)===y))C.push(x);return C};
 let T=[0n];
 for(const m of ms.map(BigInt)){
   if(!m)return [];
   const z=new Set();
   for(const t of T){if(t&m){z.add(t);continue;}for(let v=m;v;v&=v-1n)z.add(t|(v&-v));}
   T=min(z);
 }return T;
}
function pop(x){let n=0;while(x){n++;x&=x-1n;}return n;}
const primes=Array.from({length:299},(_,i)=>i+2).filter(p=>{
 for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;
});
const hist2={}, details={};
for(const g of z){
 const A=g.types.flatMap((k,i)=>X[k].map(x=>x+g.starts[i]));
 const a=minimalForbidden(primes,A,g.U), b=conflicts(g.antichain);
 if(String(a.map(x=>String(x[0])).sort())!==String(b.map(String).sort()))throw Error("duality");
 const w=Math.max(0,...b.map(pop));hist2[w]=(hist2[w]??0)+1;
 for(const [m,p] of a){const k=pop(m)+":"+p.join(",");details[k]=(details[k]??0)+1;}
}
if(JSON.stringify(hist2)!=='{"0":46,"2":28,"3":8}')throw Error("ranks");
for(const [k,n] of Object.entries({"2:47":4,"2:53":16,"2:59":16,"2:71":12,"2:73":8,"2:83":4,"3:79":16}))
 if(details[k]!==n)throw Error(k);
if(Object.keys(details).length!==7)throw Error("extra witness");
```

These are named CRT incompatibilities, not negative results about the occurrence of actual prime tapes. The mark-and-hole vocabulary applies only inside the five designated intervals.
