# A fixed-row residue rules out distinct Singer scale 46

The [seven-cell capacity bound](https://github.com/eliottcassidy2000/math/blob/7cc686f9f3531dde1d3fedb1df72081b3cc97520/research/septenary39-distinct-scale-forty-and-universal-upper.md) is [fractionally sharp](https://github.com/eliottcassidy2000/math/blob/a73e178b468ce67a4c3d17779ef0a8b2cbd6a518/research/septenary39-fractional-distinct-sharp-369-over-8.md). It still rules out an actual distinct scale-46 bank if the bank has *even just Singer order-seven symmetry*, without the normalizer's order-three symmetry. The proof uses an integer residue that is absent from the fractional model.

For each row in a full-Fano orbit O of score w, assign individual integer score `168w/(126|O|)`. This is integral on all 5,040 rows; the maximum over arbitrary subsets is 8,856 and a scale-d bank has score 192d. Start from all positive-score rows and no negative-score rows (zero weights don't matter). If any nonzero row differs from this choice its absolute score is the exact cost charged to the deficit. At scale 46 the budget is 24.

A Singer-invariant bank changes nonfixed rows in orbits of seven of equal score. Thus all such costs contribute multiples of seven. Its seven fixed rows have absolute costs `6,6,6,15,20,20,20`. The possible fixed-row totals at most 24 are `0,6,12,15,18,20,21`. None is 24 modulo seven. This closes the endpoint for this subgroup; the unrestricted endpoint (and scale 45 under Singer symmetry) is not decided.

## Exact replay

Run the first replay of the seven-cell capacity bound through `const pos=...`, before `const batch=...`. Append:

```js
const g=[2,4,6,3,1,7,5],gi=V.map(i=>g.indexOf(i)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const score=new Map();
for(const q of all){
 const O=new Set(orbit(q.p).map(x=>x.join("")));
 const u=(168/O.size)*q.w/126;
 if(!Number.isInteger(u))throw Error("row score");
 for(const p of O)score.set(p,u);
}
const best=[...score.values()].reduce((a,b)=>a+Math.max(0,b),0);
const demand=Y.reduce((s,[j,a])=>s+a*desired[j],0)*168/126;
if(best!==8856||demand!==192)throw Error("score normalization");
const fixed=[];
for(const u of perms){
 const x=gi.map(i=>gt[u[i-1]-1]);
 if(score.get(x.join(""))!==score.get(u.join("")))throw Error("Singer invariance");
 if(x.join("")===u.join(""))fixed.push(Math.abs(score.get(x.join(""))));
}
fixed.sort((a,b)=>a-b);
if(fixed.join(",")!=="6,6,6,15,20,20,20")throw Error("fixed costs");
const budget=best-46*demand;
const A=new Set();
for(let s=0;s<1<<fixed.length;s++){
 const q=fixed.reduce((v,w,j)=>v+((s>>j)&1)*w,0);
 if(q<=budget)A.add(q);
}
if(budget!==24||[...A].sort((a,b)=>a-b).join(",")!=="0,6,12,15,18,20,21"||[...A].some(x=>(budget-x)%7===0))throw Error("residue");
console.log("Singer scale 46 excluded");
```
