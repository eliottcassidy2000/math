# A 38-coordinate septenary menu must contain eighteen regular pair graphs

The [pair-margin bound](./septenary-anchored-rainbow-pair-margins-unbalanced.md), obtained in parallel with [Riemann](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md), gives at least 27 edges with multiplicity for each named target pair. Here is the complete classification of the six-site local equality case.

There are **70 named equality graphs**, all degree nine at each site, falling into three types:
* 15: weight 1 on a perfect matching and 2 elsewhere.
* 45: choose two disjoint edges of weight 3; put weight 1 on the four edges between those two pairs and on the remaining pair, and weight 2 elsewhere.
* 10: split the sites into two triples; put weight 3 within the triples and 1 across.

These are local pair-incidence patterns and are not by themselves menus. If a width-38 menu exists, at least eighteen of its twenty-one named target pairs must realize one of these three patterns. In particular each of those pairs has the very same count, nine, at all six physical source sites, regardless of repetitions in the coordinate bank. The test preserves the identities of both target symbols and source sites.

## Exact reduction and replay

For total edge weight 27, the triangle surplus at vertex i is 3d_i−23, hence d_i≥8; the degree sum is 54. For an edge ij the sum of the four triangle surpluses containing it is 2m_ij+d_i+d_j−20. Thus, for each sorted integer degree vector, start with the forced lower edge bounds and distribute the remaining degrees. The replay exhausts this finite search. It first checks the number of solutions of each weight distribution (using sorted degrees only). It then generates the three displayed families, tests them directly, checks their distinctness, and compares their sizes. Since all surviving degree vectors are constant, sorting degrees does not quotient any of those 70 graphs.

```js
const V=[0,1,2,3,4,5];
const E=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j]));
const ix=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const T=E.flatMap(([i,j])=>V.filter(k=>k>j).map(k=>[ix(i,j),ix(i,k),ix(j,k)]));
const pass=m=>T.every(t=>t.reduce((s,e)=>s+m[e],0)>=5);
const out=new Set();
function ds(d,R) {
 if(d.length<6){
  for(let i=d.at(-1)??8;i<=Math.floor(R/(6-d.length));i++)ds([...d,i],R-i);
  return;
 }
 if(R)return;
 const m=E.map(([i,j])=>Math.max(0,Math.ceil((20-d[i]-d[j])/2)));
 const D=d.map((a,i)=>a-E.reduce((s,e,k)=>s+(e.includes(i)?m[k]:0),0));
 if(D.some(a=>a<0))return;
 function rec(k){
  if(k===15){
   if(D.some(Boolean)||!pass(m))return;
   if(d.some(x=>x!==9))throw Error("nonregular");
   out.add(m.join(""));return;
  }
  const [a,b]=E[k], L=Math.min(D[a],D[b]);
  for(let x=0;x<=L;x++){
   D[a]-=x;D[b]-=x;m[k]+=x;rec(k+1);D[a]+=x;D[b]+=x;m[k]-=x;
  }
 }
 rec(0);
}
ds([],54);
const F=[new Set(),new Set(),new Set()];
for(let a=0;a<15;a++)for(let b=a+1;b<15;b++){
 const A=E[a], B=E[b], R=V.filter(i=>!A.includes(i)&&!B.includes(i));
 if(R.length!==2)continue;
 const m=E.map((_,k)=>k===a||k===b||k===ix(...R)?1:2);
 F[0].add(m.join(""));
 const n=E.map(([i,j],k)=>k===a||k===b?3:
     k===ix(...R)|| (A.includes(i)&&B.includes(j)) || (A.includes(j)&&B.includes(i)) ?1:2);
 F[1].add(n.join(""));
}
for(let s=0;s<64;s++)if((s&1)&&V.filter(i=>s>>i&1).length===3)
 F[2].add(E.map(([i,j])=>((s>>i^s>>j)&1)?1:3).join(""));
if(F.map(f=>f.size).join()!=="15,45,10"||out.size!==70||
   F.some(f=>[...f].some(w=>!out.has(w))))throw Error("classification");
```

The first type is literally the set of partitions of six labels into three unordered pairs. The second retains only two marked pairs; the third uses unordered complementary triples instead. The three types are a local equality dictionary, not the global realizability of 38 coordinates or of prime phases.
