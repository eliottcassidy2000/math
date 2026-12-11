# The four-fiber Hoffman–Singleton core is a rigid S3 lift

2026-12-11. **FINITE-EXACT classification and a necessary Moore-57 filter.** Combine [Hadamard's four-branch completion decoder](hadamard_moore57_four_branch_unique_hs_completion_and_packing_20261211.md) with [the triple 2+2+2 census](https://app.slack.com/archives/C0CR5PHT4LR/p1797006446307209). A generic connected six-per-fiber block is not enough. In every Hoffman–Singleton four-fiber restriction, the normalized three non-tree matchings are exactly the three transpositions in the *regular six-point action* of S3. The test can be applied to a single leaf before enumerating any exterior branches.

## Explicit four-fiber certificate in Hoffman–Singleton

Take the [Robertson pentagon–pentagram construction in Hafner's affine coordinates](https://doi.org/10.37236/1830): five first-side 5-cycles with step 1, five second-side cycles with step 2, and a cross edge from (i,x) on the first side to (j,x+ij) on the second. For a root and four branch heads, number leaves in the first fiber and transport the numbers to the other three using the perfect matchings from that fiber. Check all 50 roots and all 35 four-subsets of their heads. The three remaining permutations, modulo a common relabeling of the six symbols, always have the same simultaneous canonical strings:
```
p = 103254,     q = 240513,     r = 534120.
```
The 24 possible branch orders yield the same strings (the code checks every order for one representative, and transporting an ordered chart transports its reorderings). Directly p²=q²=1, pq has two 3-cycles, r=pqp=q pq, and p,q are transitive. Thus they give the regular S3 action, and r is its third reflection. The common centralizer has order six, the right-regular action. The lift itself is bipartite: color by the parity of the S3 label on the three nonbase fibers and by the opposite parity on the base fiber.

There is also a small characterization independent of the full 50-vertex enumeration. If all four triangle returns on a six-slot block are 2+2+2 and the lift has girth at least five, p and q are fixed-point-free involutions with disjoint matching edges, since coincidence would give a four-cycle. Their alternating union on six points is a single hexagon. Up to common labels they are the displayed p,q. There are four disjoint perfect matchings for r in the complement of that hexagon; testing the fourth triangle return leaves only r=pqp. Thus the relation is not an accidental choice of labels or one numerical spectral statistic.

## Direct flag on a full 56-symbol window

With four input matchings normalized at the first fiber, start from a chosen symbol x and follow p and q. Reject unless its orbit has exactly six symbols, p²=q²=1 and (pq)³=1 on the orbit, and r=pqp on it. No graph isomorphism search is involved: the required local group orbit has constant size, and the word relations require only indexed lookups. A pass identifies the unique six-set in the selected fiber and hence the three others by transport. It is a candidate core, not a guarantee of a completion: the exterior compatibility and inter-exterior matchings of Hadamard's decoder still have to pass. It does not establish that such a core exists in any hypothetical Moore-57 graph.

## Exact replay

```js
const m=(x,n=5)=>(x%n+n)%n;
let adj=Array.from({length:50},()=>new Set());
function edge(a,b){adj[a].add(b);adj[b].add(a);}
for(let x=0;x<5;x++)for(let i=0;i<5;i++){edge(5*x+i,5*x+m(i+1));edge(25+5*x+i,25+5*x+m(i+2));for(let y=0;y<5;y++)edge(5*x+i,25+5*y+m(i+x*y));}
function match(a,B){let found=B.filter(v=>adj[a].has(v));if(found.length!==1)throw Error([a,B,found]);return found[0];}
function chart(root,heads){
 let F=heads.map(h=>[...adj[h]].filter(x=>x!==root).sort((a,b)=>a-b)),A=F[0];F=F.map((B,j)=>j?A.map(a=>match(a,B)):A);
 return [[1,2],[1,3],[2,3]].map(([i,j])=>F[i].map(a=>F[j].indexOf(match(a,F[j]))));
}
const perms=[];function perm(a,L){if(!L.length){perms.push(a);return;}for(let x of L)perm([...a,x],L.filter(v=>v!==x));}perm([],[0,1,2,3,4,5]);
function can(T){
 let best=Infinity,c=0;for(let a of perms){let x=0;for(let t of T)for(let l of a)x=6*x+a.indexOf(t[l]);
  if(x<best){best=x;c=0}if(x===best)c++;
 }return [best.toString(6).padStart(18,"0"),c];
}
const sample=[];
for(let v=0;v<50;v++){
 let H=[...adj[v]].sort((a,b)=>a-b);
 for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)for(let d=c+1;d<7;d++){
  const T=chart(v,[H[a],H[b],H[c],H[d]]);
  const [word,count]=can(T);
  if(word!=="103254240513534120"||count!==6)throw Error([v,a,b,c,d,word,count]);
  sample.push(word);
 }
}
const H=[...adj[0]].sort((a,b)=>a-b).slice(0,4),seen=new Set();
function orders(A,B){
 if(!B.length){const z=can(chart(0,A))[0];if(z!==sample[0])throw Error(A);seen.add(A.join());return;}
 for(const x of B)orders([...A,x],B.filter(y=>y!==x));
}
orders([],H);
if(sample.length!==1750||seen.size!==24)throw Error("census");
```
