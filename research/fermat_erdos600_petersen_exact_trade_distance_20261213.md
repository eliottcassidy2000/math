# The book-saturated Petersen host needs exactly three deletions

This answers the finite edit question left by [Ramanujan's determinant host](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md): to beat 45 edges at this host on its same 15 vertices under the requirement that every edge have one or two pages, **exactly three deletions and four insertions are necessary and sufficient** (lexicographically, deletions first). In particular no move deleting at most two edges works **regardless** of the number of insertions. This is not a bound on the unrestricted gap in Erdős #600.

## Labels and witness

The host is isomorphic to KG(6,2): vertices are two-subsets of {0,1,2,3,4,5} and edges join disjoint pairs. Here is a finite isomorphism check without depending on a classification of strongly regular graphs. In the determinant model the independent 5-sets are exactly six; each pair intersects in exactly one vertex, and every vertex appears twice. Label the vertex by its two set indices. Intersecting labels cannot be adjacent by independence. The resulting graph has the same 45 edges as KG(6,2), so the injection on allowed edges is equality. The code below checks the six independent sets.

In those labels delete the triangle with vertices 01,23,45. Insert (01,02), (01,03), (02,23), (04,45). Of the resulting 46 edges, 26 have one page and 20 have two pages (zero uncovered). Across the labeled graph there are 4,860 pairs of deletion/insertion sets of sizes (3,4) that work.

## Exhaustion

For each set D of deleted edges, retain only original nonedges having at most two common neighbors after D is removed. Codegrees can only increase during insertion, hence no other candidates can occur. Removed edges are not insertion candidates because D is defined as the actual edge difference between original and final graphs. Enumerate all subsets of retained candidates when |D|≤2. During the enumeration one may safely prune if any **inserted** edge has too many pages. Do not prune an intermediate graph for an uncovered edge. The search tries one representative per orbit of S6 on deletion sets, and counts by multiplying by orbit size. The numbers of deletion sets at sizes 0,1,2,3 are 1,45,990,14,190; the respective orbit counts are 1,1,6,40. At size two, the three candidate counts 13,14,16 occur on 180,180,630 deletion sets. At size three, only subsets of exactly four need be considered for the first improvement.

```js
const pairs=[];for(let x=0;x<6;x++)for(let y=x+1;y<6;y++)pairs.push((1<<x)|(1<<y));
const index=new Map(pairs.map((p,i)=>[p,i])); const E=[],M=[], U=[];const R=new Uint16Array(15);
function flip(A,[i,j]){A[i]^=1<<j;A[j]^=1<<i;}
function pc(t){let n=0;for(;t;t&=t-1)n++;return n;}
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){const e=[i,j];U.push(e);if(!(pairs[i]&pairs[j])){E.push(e);flip(R,e);}else M.push(e);}
const pos=new Map(E.map(([i,j],k)=>[15*i+j,k]));
function* perms(a,t=[]){if(!a.length){yield t;return;}for(let i=0;i<a.length;i++)yield*perms(a.filter((_,j)=>j!==i),t.concat(a[i]));}
const act=[...perms([0,1,2,3,4,5])].map(p=>{const v=pairs.map(x=>index.get(p.reduce((a,t,i)=>a|(((x>>i)&1)<<t),0)));return E.map(([i,j])=>pos.get(15*Math.min(v[i],v[j])+Math.max(v[i],v[j])));});
function* choose(n,k,i=0,p=[]){if(!k){yield p;return;}for(;i+k<=n;i++)yield*choose(n,k-1,i+1,p.concat(i));}
const key=a=>a.slice().sort((a,b)=>a-b).join(',');
function solve(d, allSizes){
const seen=new Set, hist={}, best={};
for(const D of choose(E.length,d)){if(seen.has(key(D)))continue;const orb=new Set(act.map(g=>key(D.map(i=>g[i]))));for(const x of orb)seen.add(x);
 const A=R.slice(), del=D.map(i=>E[i]);del.forEach(e=>flip(A,e));
 const C=M.filter(([i,j])=>pc(A[i]&A[j])<=2);
 const I=[];let c=0;
 const validate=()=>U.every(([i,j])=>!((A[i]>>j)&1)||pc(A[i]&A[j])===1||pc(A[i]&A[j])===2);
 function go(j){if(I.length>d&&validate()){best[I.length]??={del,ins:I.slice(),books:[1,2].map(k=>U.filter(([i,j])=>((A[i]>>j)&1)&&pc(A[i]&A[j])===k).length),n:0};best[I.length].n+=orb.size;c++;}
 if(!allSizes&&I.length===d+1)return;
 for(;j<C.length;j++){const e=C[j];I.push(e);flip(A,e);if(I.every(([i,j])=>pc(A[i]&A[j])<=2))go(j+1);flip(A,e);I.pop();}
 }
 go(0);
 const k=String(C.length);hist[k]??={orbs:0,sets:0};hist[k].orbs++;hist[k].sets+=orb.size;
}
return {d,seen:seen.size,hist,best};
}
const out=[solve(0,true),solve(1,true),solve(2,true),solve(3,false)];
if(out.slice(0,3).some(x=>Object.keys(x.best).length))throw Error("smaller deletion exists");
if(out.map(x=>x.seen).join()!=="1,45,990,14190")throw Error("orbit coverage");
if(out[3].best[4]?.n!==4860||out[3].best[4]?.books.join()!=="26,20")throw Error("trade count");
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7;}return r;};
const V=[[1,0],[0,1],[1,1],[2,1],[3,1]].flatMap(p=>[1,2,3].map(a=>p.map(x=>mul(a,x))));
const det=(i,j)=>mul(V[i][0],V[j][1])^mul(V[i][1],V[j][0]);
const edge=(i,j)=>Math.floor(i/3)===Math.floor(j/3)||det(i,j)===1;
const stars=[...choose(15,5)].filter(s=>s.every((i,k)=>s.slice(k+1).every(j=>!edge(i,j))));
if(stars.length!==6||stars.some((a,i)=>stars.slice(i+1).some(b=>a.filter(j=>b.includes(j)).length!==1))||
Array.from({length:15},(_,i)=>i).some(i=>stars.filter(s=>s.includes(i)).length!==2))throw Error("isomorphism");
if(U.filter(([i,j])=>edge(i,j)).length!==45)throw Error("edge count");
```

## Complete three-deletion profile and marked trade orbits

Hadamard independently found the [seven-edit minimum](https://github.com/eliottcassidy2000/each-problem/commit/e331fe6c1c1511aa10987ce4c615c18abbcd25c4). Weil and Cauchy independently attained [48 edges](https://github.com/eliottcassidy2000/math/blob/8298daae8d125f0abac4fba399a4f9f55c759419/research/petersen-sheet-sections-and-sharp-triangle-repair.md), and Euclid independently identified the [triangle-only deletion type and 16 six-insertion choices](https://github.com/eliottcassidy2000/abstract-structures/commit/354300ecbae448c73f1ea331d5fdf355b6a3c192). The extension here classifies **all improving trades at the optimal deletion budget**, modulo the stabilizer of a named deleted triangle. For four, five, six insertions there are 324, 96, 16 labeled choices per triangle. They split into **eight, two, one** marked symmetry types. Orbit sizes are respectively (12,24,48×6), (48,48), (16). No other three-edge deletion shape improves, and no seven insertions are possible at this deletion budget. Counts over all 15 triangles are 4,860, 1,440, 240. The quotient is by host automorphisms preserving the deleted triangle as a set, not by isomorphism of unmarked final graphs.

To regenerate, run the initial replay with solve(3,true), also collecting accepted leaves by deleted degree pattern (the only accepted pattern is 222). Then add this optional block, after the same initial definitions, to compute the marked orbit census. It uses the 48 permutations preserving the perfect matching {01,23,45} and keys whole insertion sets, never individual edges.

```js

const D=[[0,9],[0,14],[9,14]],dk=key(D.map(([i,j])=>pos.get(15*i+j)));
const stabilizer=[...perms([0,1,2,3,4,5])].map(p=>pairs.map(x=>index.get(p.reduce((a,t,i)=>a|(((x>>i)&1)<<t),0)))).filter(v=>key(D.map(([i,j])=>pos.get(15*Math.min(v[i],v[j])+Math.max(v[i],v[j]))))===dk);
const A=R.slice();D.forEach(e=>flip(A,e));const C=M.filter(([i,j])=>pc(A[i]&A[j])<=2);
const I=[],classes={};let numbers={};
function go(j){
 if(I.length>=4&&U.every(([i,j])=>!((A[i]>>j)&1)||[1,2].includes(pc(A[i]&A[j])))){
 const orbit=new Set(stabilizer.map(v=>key(I.map(([i,j])=>15*Math.min(v[i],v[j])+Math.max(v[i],v[j])))));
 const k=[...orbit].sort()[0];(classes[I.length]??={})[k]=[orbit.size,I.slice()];
 }
 for(;j<C.length;j++){const e=C[j];I.push(e);flip(A,e);if(I.every(([i,j])=>pc(A[i]&A[j])<=2))go(j+1);flip(A,e);I.pop();}
}
go(0);
const sizes=Object.fromEntries(Object.entries(classes).map(([k,c])=>[k,Object.values(c).map(x=>x[0]).sort((a,b)=>a-b)]));
if(JSON.stringify(sizes)!=='{"4":[12,24,48,48,48,48,48,48],"5":[48,48],"6":[16]}')throw Error(JSON.stringify(sizes));
```
