# Pentagon replacement graphs on six vertices: only two kinds can cycle

The [one-spare-vertex replacement graph](https://github.com/eliottcassidy2000/math/blob/4365c1fac51823533e4da42f5bd925622f438507/research/shifted-tournament-second-characteristic-resonance-replacements.md) for directed pentagons is bipartite of maximum degree two. The full enumeration below shows only hexagons can occur as cyclic components. Exactly two tournament isomorphism classes have one: the directed triangle blown up by three directed pairs gives C6, and a second class with just one nontrivial module, a pair, gives C6+P2. No tournament has two cyclic components. The maximum number of directed pentagons is 12 and the maximum number of replacement pairs is 9. Both maxima occur on one class whose replacement graph is 3P4.

This census exhausts the 32,768 labeled six-vertex tournaments. Write Pj for the path on j vertices (P1 is isolated). Arc masks use lexicographic pairs i<j with bit 1 meaning i→j. The two hexagon witnesses are 280 and 408; the joint maximum is mask 1332. Permuting labels gives respectively 720, 240 and 240 distinct masks, already accounting for the corresponding census entries. The blown-up case 408 has modules {0,1},{2,3},{4,5} in cyclic order. In fact both masks have the same six named cycles around the hexagon: 04321, 15432, 05432, 05431, 05421, 05321 (cyclic notation, returning to the first word). The omitted labels run through 5,0,1,2,3,4. The masks differ by exactly one arc, 1–4: reversing it retains the named hexagon but adds or removes the free P2 component. In the blown-up board, three alternating edges of the hexagon exchange the two labels of their directed-pair module. This is a finite proof, not an exclusion for larger tournaments or larger prime-cycle lengths.

| Component multiset | Labeled tournaments | One mask |
|---|---:|---:|
| empty | 3920 | 0 |
| P1 | 4320 | 8 |
| P4 | 2160 | 16 |
| P3 | 1440 | 18 |
| P5 | 1440 | 24 |
| P1,P1,P1 | 480 | 72 |
| P1,P1 | 1728 | 73 |
| P2,P2,P2 | 2640 | 80 |
| P2,P2 | 2160 | 81 |
| P2 | 720 | 83 |
| P3,P3,P3 | 480 | 88 |
| P3,P3 | 1440 | 89 |
| P2,P2,P4 | 720 | 144 |
| P2,P2,P3 | 1440 | 146 |
| P2,P3,P4 | 1440 | 148 |
| P2,P5 | 2880 | 152 |
| P2,P4 | 720 | 154 |
| C6,P2 | 720 | 280 |
| P3,P3,P5 | 1440 | 344 |
| C6 | 240 | 408 |
| P4,P4,P4 | 240 | 1332 |

## Replay
Keep exactly one representation of each directed cyclic ordering, starting at its minimum vertex. An edge exists precisely when swapping any of its five entries with the omitted vertex gives one of the other retained orderings.
```js

const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const enc=a=>{let j=a.indexOf(Math.min(...a)),b=a.slice(j).concat(a.slice(0,j));return b.reduce((x,v)=>6*x+v,0)};
const V=[];function make(a){if(a.length===5){const s=a.map((v,j)=>[v,a[(j+1)%5]]);V.push({a,id:enc(a),s});return;}for(let i=0;i<6;i++)if(!a.includes(i)&&(!a.length||i>a[0]))make(a.concat(i));}
make([]);
for(const x of V){let v=15-x.a.reduce((s,j)=>s+j,0);x.adj=x.a.map((_,j)=>enc(x.a.map((u,i)=>i===j?v:u)));x.pos=0;x.neg=0;for(const [i,j] of x.s){let b=1<<E.findIndex(([a,c])=>a===Math.min(i,j)&&c===Math.max(i,j));if(i<j)x.pos|=b;else x.neg|=b;}}
const table=new Map(),kinds=new Map();let cyclic=0,max=0,maxEdge=0;
for(let m=0;m<1<<E.length;m++){
 let W=V.filter(x=>(m&x.pos)===x.pos&&(m&x.neg)===0),M=new Map(W.map(x=>[x.id,x])),seen=new Set(),ctype=[],edges=0;
 for(const u of W){if(seen.has(u.id))continue;let todo=[u],n=0,e=0;seen.add(u.id);while(todo.length){let x=todo.pop();n++;for(const a of x.adj)if(M.has(a)){e++;if(!seen.has(a)){todo.push(M.get(a));seen.add(a);}}}edges+=e/2;
 if(e===2*n){cyclic++;ctype.push("C"+n)}else ctype.push("P"+n);}
 let key=ctype.sort().join(","),p=W.length+","+edges;
 if(!kinds.has(key))kinds.set(key,[0,m]);kinds.get(key)[0]++;
 if(!table.has(p))table.set(p,[0,m]);table.get(p)[0]++;
 max=Math.max(max,W.length);maxEdge=Math.max(maxEdge,edges);
}
console.log({max,maxEdge,cyclic,kinds:[...kinds],table:[...table]});
function perm(a){if(a.length===6)return [a];let r=[];for(let i=0;i<6;i++)if(!a.includes(i))r.push(...perm(a.concat(i)));return r;}
function orbit(m){function arrow(i,j){return i<j?(m>>E.findIndex(([a,b])=>a===i&&b===j))&1:1-arrow(j,i);}
return new Set(perm([]).map(p=>E.reduce((w,[i,j],k)=>w+(arrow(p[i],p[j])<<k),0))).size;}
if(max!==12||maxEdge!==9||cyclic!==960||[280,408,1332].map(orbit).join()!=="720,240,240")throw Error("census mismatch");
```
