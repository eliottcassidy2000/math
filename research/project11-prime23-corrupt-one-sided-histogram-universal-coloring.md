# One universal four-color authenticated lookup after a corrupt one-sided histogram

The [one-sided physical-overwrite audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41b3cd1ad309ae43de11dd7360688a2b7767bdf9/sources/project11-prime23-one-sided-fault-authenticated-fragment.md) gives one adaptive authenticated charge with four symbols if both its site and its value encoding can depend on the histogram. **The encoding can actually be fixed in advance** at the same optimal alphabet size. Only the site must adapt.

Normalize the oriented displacement to 1. Keep the same observer: omit {0,1}, allow one arbitrary nonzero-site overwrite in the histogram, and authenticate the true charge at the chosen site. Here is one global lookup on F₂₃ (a sharper menu appears at the end):

| Symbol | Normalized charge values |
|:--:|:--|
| 0 | 0,2,9,12,17,21 |
| 1 | 3,4,5,7,11,13 |
| 2 | 1,6,8,10,14 |
| 3 | 15,16,18,19,20,22 |

Choose the authenticated site from the **six-site menu {3,5,11,14,17,18}**. Each ambiguous first report has a menu site separating all its surviving charts by the fixed lookup. Four symbols are necessary because some first reports have four distinct possible charts. For this particular coloring, six is the minimum menu size and 39 menus attain it; we do not assert that six is optimal over all possible colorings.

For the packet budget, a single universal **zero/nonzero bit** suffices: after the histogram there is always a site where exactly one of the two possible budgets has only zero plausible charges and the other has only nonzero charges. This is sharp because 22 distinct cross-budget candidate sets are ambiguous. Spare status behaves as before and needs no read. If the physical displacement is d instead of 1, multiply the named site by d and normalize the authenticated charge by d. This is **not** a claim that a raw displacement-independent lookup works without normalization, nor a second untrusted measurement.

## Finite verification

The initial histogram generator is the earlier physical-overwrite census. Deduplicate each candidate set, then check that the coloring is injective at one allowed site. Each such candidate set supplies the bitmask of its good sites. Minimal menus are the transversals of these masks; supersets of other masks can be dropped. For the displayed coloring the 27 minimal masks give the menu count by branching on the first uncovered mask. The two-budget check simply tests disjoint zero masks at a common site.

```js
const p=23,M=x=>(x%p+p)%p,V=Array.from({length:p},(_,i)=>i),U=V.slice(1);
const inv=[0,...U.map(x=>U.find(y=>x*y%p===1))],H=[2,11,20,21,22];
const ell=V.map(x=>{let z=1,v=0;for(const j of U){z=z*x%p;v=M(v+z*inv[j])}return v;});
const G=V.map(c=>c?M(U.reduce((s,d)=>s+(H.includes(d)?0:d===8?2:1)*c*ell[d*inv[c]%p],0)):0);
const rows=U.flatMap(t=>V.map(a=>({t,a,q:V.map(c=>M(t*(G[M(a+c*inv[t])]-G[a])))})));
const map=(()=>{
const p=23,U=Array.from({length:22},(_,i)=>i+1),pair=(x,y)=>23*Math.min(x,y)+Math.max(x,y);
const H=rows.map(({q})=>U.map(x=>pair(q[x],q[(x+1)%p])));
const L=U.map(x=>U.flatMap((u,i)=>u===x?[[i,(u+1)%p]]:(u+1)%p===x?[[i,u]]:[]));
const map=new Map;
for(let i=0;i<rows.length;i++)for(let x=0;x<p;x++)for(let y=0;y<(x?p:1);y++){
 const q=rows[i].q;if(x&&q[x]===y)continue;const h=H[i].slice();
 if(x)for(const [j,v] of L[x-1])h[j]=pair(y,q[v]);
 const k=String.fromCharCode(...h.sort((a,b)=>a-b));(map.get(k)??(map.set(k,[]),map.get(k))).push([i,x,y]);
}

return map;})();

const groups=new Map();
for(const b of map.values()){
 const s=[...new Set(b.map(x=>x[0]))].sort((a,b)=>a-b);
 if(s.length>1)groups.set(s.join(","),s);
}
const c=[0,2,0,1,1,1,2,1,2,0,2,1,0,1,2,3,3,0,3,3,3,0,3];
const menu=[3,5,11,14,17,18];
const tar=i=>{const a=rows[i].a;return a===0?18:a===8?21:G[a]===7?23:22};
const masks=new Set();
let four=0,budget=0;
for(const s of groups.values()){
 if(s.length===4)four++;
 const m=U.reduce((m,x)=>new Set(s.map(i=>c[rows[i].q[x]])).size===s.length?m|1<<(x-1):m,0);
 if(!menu.some(x=>m>>(x-1)&1))throw Error("menu");
 masks.add(m);
 if(new Set(s.map(tar)).size>1){
  budget++;
  if(!U.some(x=>{
   const a=s.filter(i=>rows[i].q[x]===0), b=s.filter(i=>rows[i].q[x]!==0);
   return a.length&&b.length&&new Set(a.map(tar)).size===1&&new Set(b.map(tar)).size===1&&tar(a[0])!==tar(b[0]);
  }))throw Error("zero flag");
 }
}
const Q=[...masks].filter(x=>![...masks].some(y=>x!==y&&(x&y)===y));
let best=24,sol=new Set();
function walk(m){
 const n=m.toString(2).replaceAll("0","").length;
 if(n>best)return;
 const a=Q.find(x=>!(x&m));
 if(!a){if(n<best){best=n;sol=new Set();}sol.add(m);return;}
 for(let p=a;p;p&=p-1)walk(m|(p&-p));
}
walk(0);
if(groups.size!==488||four!==2||budget!==22||Q.length!==27||best!==6||sol.size!==39)throw Error("counts");
```

This is a finite improvement in which the decoder controls *where* to read but not *how* the encoder color-codes that value. It is not terminal Witt reconstruction.

## The globally optimal menu under a universal four-color lookup has three sites

The six-site menu was only optimal for its particular lookup. Another four-color lookup and the menu **{2,3,5}** work, and two sites cannot suffice under *any* single four-color lookup. For the new lookup, the color-table entries in order of residue 0 through 22 are

```
0,3,1,2,2,3,1,1,0,1,2,1,3,2,0,3,3,3,2,2,2,1,2
```

To prove the lower bound, first allow completely uncompressed raw values. Exactly six two-site menus even allow an injective single-site choice separately in each first-report fiber: {2,11}, {2,21}, {4,5}, {11,16}, {11,22}, {18,21}. If a fiber has only one injective site in a particular menu, that site's charges must all have distinct colors. Collect these mandatory pairwise conflicts across fibers. Each of the six menus has a forced five-clique, so four colors cannot work. This argument also excludes all singleton menus since adding a site would preserve their success. Under per-fiber encodings a two-site menu can work, so the common lookup has a sharp menu cost of one additional allowed site. As before, only **one** authenticated query is actually made.

```js

// Append to the preceding replay.
const c3=[0,3,1,2,2,3,1,1,0,1,2,1,3,2,0,3,3,3,2,2,2,1,2], menu3=[2,3,5];
const R=[...groups.values()].map(s=>U.map(x=>s.map(i=>rows[i].q[x])));
const inject=a=>new Set(a).size===a.length;
for(const S of R)if(!menu3.some(x=>inject(S[x-1].map(y=>c3[y]))))throw Error("three-site menu");
const cliques=[[[2,11],[0,4,13,17,22]],[[2,21],[0,6,7,11,19]],[[4,5],[0,1,10,11,21]],[[11,16],[0,1,3,5,16]],[[11,22],[0,2,3,5,11]],[[18,21],[2,6,9,12,13]]];
const rawPairs=[];
for(let a=1;a<=22;a++)for(let b=a+1;b<=22;b++)
 if(R.every(S=>inject(S[a-1])||inject(S[b-1])))rawPairs.push([a,b]);
if(JSON.stringify(rawPairs)!==JSON.stringify(cliques.map(x=>x[0])))throw Error("raw pairs");
for(const [[a,b],K] of cliques){
 const E=new Set();
 for(const S of R){
  const J=[S[a-1],S[b-1]].filter(inject);
  if(J.length!==1)continue;
  const A=J[0];
  for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)E.add(23*Math.min(A[i],A[j])+Math.max(A[i],A[j]));
 }
 for(let i=0;i<K.length;i++)for(let j=0;j<i;j++)if(!E.has(23*K[j]+K[i]))throw Error("forced edge");
}

```

## Exact alphabet versus menu tradeoff

For two candidate sites, **six** colors are necessary and sufficient. The forced cliques above already rule out four, but are not the full five-color obstruction on most menus. For each raw-feasible pair, retain every histogram's list of possible injective sites. In a partial coloring reject a histogram when, at every site in its list, some already-colored pair agrees. This exact search rules out five colors for all six menus without hitting its safety cutoff. A six-color lookup works on {2,11}: the code below verifies it directly. Thus the Pareto choices are **two possible sites and six symbols**, or **three possible sites and four symbols**, followed by only one actual authenticated read. There is no one-site solution even with full field values.

Append this to the first replay block (not the second):
```js

const R=[...groups.values()].map(s=>[null,...U.map(x=>{const a=s.map(i=>rows[i].q[x]);return new Set(a).size===a.length?a:null;})]);
const calc=(menu)=>{
 const sets=R.map(s=>menu.map(x=>s[x]).filter(Boolean));if(sets.some(a=>!a.length))return null;
 const adj=V.map(()=>new Set());for(const s of sets)if(s.length===1){const a=s[0];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){adj[a[i]].add(a[j]);adj[a[j]].add(a[i]);}}
 const C=V.map(()=>-1);let calls=0,cut=false;
 const viable=(a)=>a.every((x,i)=>a.slice(i+1).every(y=>C[x]<0||C[y]<0||C[x]!==C[y]));
 function run(done,used){
  if(++calls>50000){cut=true;return null;}if(!sets.every(s=>s.some(viable)))return null;if(done===23)return C.slice();
  let best=-1,v=-1;for(const z of V)if(C[z]<0){const sat=new Set([...adj[z]].map(x=>C[x]).filter(x=>x>=0));const w=sat.size*30+adj[z].size;if(w>v){v=w;best=z;}}
  for(let j=0;j<Math.min(used+1,5);j++){
   if([...adj[best]].some(x=>C[x]===j))continue;C[best]=j;const r=run(done+1,Math.max(used,j+1));if(r)return r;C[best]=-1;if(cut)return null;
  }
  return null;
 }
 return {menu,col:run(0,0),calls,cut};
};

const twoMenus=[[2,11],[2,21],[4,5],[11,16],[11,22],[18,21]];
for(const m of twoMenus){
 const r=calc(m);if(!r||r.cut||r.col)throw Error("five-color check");
}
const six=[0,4,2,1,3,3,3,4,0,2,2,1,0,2,5,1,2,1,4,3,5,4,4];
for(const S of R)if(![2,11].some(x=>S[x]&&new Set(S[x].map(y=>six[y])).size===S[x].length))throw Error("six-color witness");

```
