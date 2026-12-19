# Span 294 lowers the first genuinely four-way Gilbreath wheel obstruction

Combine [Riemann's old-only four-block scan](https://github.com/eliottcassidy2000/math/blob/81825bdf1e0dbd2c2470bc3e4330583d03aafad5/research/riemann-gilbreath-frontier-four-block-wheel-threshold.md) with [Weil's six mixed tape types](https://github.com/eliottcassidy2000/math/blob/368ac42cbf0ee989283d9a1e1cafa7f90cff1189/research/weil-gilbreath-mixed-span-frontier-prime-wheel-hypergraph.md). Name the oriented tapes A,B (span 292) and C (span 294), with lower-case letters for their reflections. A mixed quadruple uses at least one short type and at least one long type. Its span here means first-to-last **start** displacement.

The exact first mixed quadruple passing all four triples but failing jointly has span **390,680,055,008** (the old-only threshold is 1,901,793,142,746). Exactly two configurations attain it; both fail jointly at **53 and 59**, and nowhere else:
```
types     four starts relative to the first
C a a c   0,  50181328568, 270150898388, 390680055008
C A A c   0, 120529156622, 340498726442, 390680055008
```
The first configuration has private residue sets {34}, {9,41}, {14,47}, {6} modulo 53, and {5}, {53}, {2,32}, {31} modulo 59. These directly witness why removing any block reopens both obstructing wheels. The full triple test also checks all other primes.

The first jointly admissible mixed quadruple is slightly closer, at **387,720,840,876**, with unique types A,A,c,c and displacements 0,219969569820,270150898386,387720840876. This is a necessary wheel bound for actual mixed occurrences whose first start exceeds 181, not an existence claim. It does not contradict the finite large-guard exclusions: the union test checks only marked offsets and not the intervening composites.

## Exhaustive replay

Load the six arrays X and the pair CRT enumerator from Weil's linked note. Use primes up to 188 (replace `length:140` with `length:187`) and `cap=390680055008`. Keep the code through the end of the loops building adj, before `const events=`. It already filters overlaps for literal consistency. Append:
```js
const L=X.map((_,i)=>X.flatMap((_,j)=>adj[6*i+j].map(h=>({j,h})))
                 .sort((a,b)=>a.h-b.h));
const E=adj.map(a=>new Set(a));
const pair=(a,b)=>E[6*a.j+b.j].has(b.h-a.h);
const blocked=(i,z)=>P.filter((p,t)=>{
 let b=H[t][i][0];for(const u of z)b|=H[t][u.j][u.h%p];return b===F[t];
});
const count=[0,0];let first=[cap+1,cap+1], hits=[[],[]];
for(let i=0;i<6;i++)for(let k=0;k<L[i].length;k++){
 const d=L[i][k];
 const Z=L[i].slice(0,k).filter(a=>a.h<d.h && pair(a,d) && ok(i,a.j,a.h,d.j,d.h));
 for(let b=1;b<Z.length;b++)for(let a=0;a<b;a++){
  const u=Z[a],v=Z[b],z=[u,v,d];
  const n=+(i%3===2)+z.filter(x=>x.j%3===2).length;
  if(!n||n===4||u.h===v.h||!pair(u,v))continue;
  if(!ok(i,u.j,u.h,v.j,v.h)||!ok(u.j,v.j,v.h-u.h,d.j,d.h-u.h))continue;
  const bad=blocked(i,z),g=+(bad.length>0);count[g]++;
  if(d.h<first[g]){first[g]=d.h;hits[g]=[];}
  if(d.h===first[g])hits[g].push([i,...z.map(x=>x.j),...z.map(x=>x.h),bad]);
 }
}
if(first.join()!=="387720840876,390680055008" ||
   hits.map(a=>a.length).join()!=="1,2" ||
   hits[1].some(a=>a.at(-1).join()!=="53,59"))throw Error("quadruple census");
```

Every triple and quadruple uses at most 188 marks, so no larger prime can be filled. The CRT anchor must retain *all* residue classes for a pair involving the long tape: assigning that new type one fixed start residue would lose configurations.
