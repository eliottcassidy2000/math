# Sharp fixed puncturing near the six-name gauge and core radii

Use [Neményi's six-name code and five-clique quotient](nemenyi-ten-slab-six-name-gauge-code-distance.md). The physical bank here is the 252 *named five-subset signs*. Opposite subsets are distinct physical locations. The support is not given; candidates are precisely the six-name cubic gauges, with unknown global sign and with the same core quotient as Neményi. This is not an edge or triangle bank.

For required minimum distance D=2e+s+1, where e lies and s announced erasures are allowed, the sharp fixed budgets at the upper end are

| Object | D near its full distance | Minimum reads |
| --- | ---: | ---: |
| Full gauge | 22, 23, 24 | 245, 251, 252 |
| Clique or isolated core | 30, 31, 32 | 250, 251, 252 |

## Explanation and exact certificate

For D equal to the full distance, nothing can be omitted: the coordinate group is transitive on the physical sites, and there is a minimum-distance pair. For D one below the full distance, any one omission works. Two do not: in each model a minimum disagreement set contains representatives of **all five two-site orbits**, indexed by intersection of size zero through four. With zero-based indices in Neményi's generator, full-gauge words 4 and 4 on supports 012345 and 012346 give distance 24. The site with mask 47 pairs with 976,944,220,87,55 to witness the five orbits in order. For the core, words 0 and 12 on support 012345 give distance 32 (different gauges on the same support cannot share a nontrivial weak-name clique). The site 109 pairs with 914,466,182,118,110.

For two below the full distance, enumerate the three-site orbits. The invariant is the sorted list of pair intersections together with the common triple intersection; this gives the full eight-cell Venn diagram up to permuting the three sites. There are 28 orbits. Every one appears inside a distance-32 core disagreement, so exactly two sites can be omitted. At distance 24, six orbits are absent:
    
    sorted pair intersections   common intersection
    3,3,3                       1,2,3
    2,2,3                       0,1,2

Every triple of omitted sites must be one of these. Their maximum compatible set has seven sites; one is [31,103,121,171,181,205,211]. All larger full-gauge distances are at least 32, so losing up to seven of their disagreement sites does not endanger D=22. The seven omissions therefore attain 245. As a structural check, on a compatible omission set the pairs with intersection two form a cut (every triangle has zero or two such edges). Complementing all sites on one side of the cut turns it into a constant-intersection-three family.

Append the following to the earlier generator (or use its definitions L=252 sites, slab, pc, lab, a, b). It exhausts the orbit types and only searches omission sets containing the mask 31, by transitivity. The copy here uses the existing a and b arrays produced by that generator. Distances 220 become core distance 32 after reversing the second word.

```js
{
const hit=(u,v,w)=>{
 const x=pc(u&v),y=pc(u&w),z=pc(v&w),l=Math.min(x,y,z),h=Math.max(x,y,z);
 return (((l*6+x+y+z-l-h)*6+h)*6+pc(u&v&w));
};
const all=new Set();
for(let u=0;u<252;u++)for(let v=u+1;v<252;v++)for(let w=v+1;w<252;w++)
 all.add(hit(slab[u],slab[v],slab[w]));
const good={24:new Set(),32:new Set()}, pairs={24:new Set(),32:new Set()};
function scan(V,same){
 for(let i=0;i<a.length;i++)for(let j=same?i+1:0;j<V.length;j++){
  let d=0;for(let k=0;k<8;k++)d+=pc(a[i][k]^V[j][k]);
  if(![24,32,220].includes(d))continue;
  const S=slab.filter((z,k)=>(((a[i][k>>5]^V[j][k>>5])>>>(k&31)&1)^+(d===220)));
  const n=d===220?32:d;
  for(let u=0;u<S.length;u++)for(let v=u+1;v<S.length;v++){
   pairs[n].add(pc(S[u]&S[v]));
   for(let w=v+1;w<S.length;w++)good[n].add(hit(S[u],S[v],S[w]));
  }
 }
}
scan(a,true); scan(b,false);
if(all.size!==28||pairs[24].size!==5||pairs[32].size!==5||good[32].size!==28)throw Error("orbits");
const bad=new Set([...all].filter(k=>!good[24].has(k)));
if([...bad].sort().join()!=="522,523,524,775,776,777")throw Error("triple types");
let best=0;
function walk(X,Y){
 best=Math.max(best,X.length);
 for(let k=0;k<Y.length;k++)walk([...X,Y[k]],Y.slice(k+1).filter(v=>X.every(w=>bad.has(hit(Y[k],v,w)))));
}
const witness=[31,103,121,171,181,205,211];
for(let u=0;u<7;u++)for(let v=u+1;v<7;v++)for(let w=v+1;w<7;w++)
 if(!bad.has(hit(witness[u],witness[v],witness[w])))throw Error("witness");
walk([31],slab.filter(x=>x>31));
if(best!==7)throw Error("omission count");
}
```

For the core lower bounds the listed distance-32 supports suffice even if more such pairs are admitted; successful punctures of size one or two follow just from the proven minimum. For the full upper bound all distance-24 pairs lie in the scanned support-intersection-five orbit by the earlier census. Allowing the ordinary coordinate gauges does not affect these near-radius optima, because their distances are much larger.
