# Erdős #151: seven six-link obstructions and the first triangle-free failure

## Statements

A link is a graph with every present edge precolored 0 or 1 and no monochromatic triangle. An apex is adjacent to all its vertices. We ask whether the *given* coloring extends by coloring the new spokes. This is a local reinsertion problem for [Erdős #151](https://www.erdosproblems.com/151), not a solution or an increased order bound for that conjecture.

1. Up to vertex relabeling and global color swap, a K4-free link on at most six vertices cannot extend exactly when it contains one of **seven** edge-minimal signed subgraphs. Two are on five vertices (the [corrected five-link list](https://github.com/eliottcassidy2000/each-problem/commit/8d7798284255ce187294461734bd4b65b4a497c8)); **five** first appear on six. Every one of the seven has at least two triangles.
2. For **triangle-free** links the sharp vertex threshold is **eight**. Every coloring of every triangle-free link with at most seven vertices extends. There is a subcubic triangle-free nonextending link with eight vertices and ten edges. In fact there are subcubic nonextending links of arbitrarily large girth.

## Six-point motif table

Read `ij:c` as an edge with color c (the table uses colors 1 and 2). Other edges are absent in each minimal motif; the theorem detects colored subgraphs, not just induced subgraphs. The count is the labeled multiplicity on the fixed six-element set, with both global color choices counted when distinct.

```
colors on edges                                    triangles  count
14:1 15:2 23:1 25:2 34:2 35:1 45:1                      3       720
14:1 15:2 23:1 24:2 34:2 45:1                           2       180
04:1 05:2 14:2 15:1 23:1 25:2 34:2 45:1                 2       720
04:1 05:2 13:1 14:2 23:2 25:1 35:2 45:1                 2       720
04:1 05:2 12:1 13:1 14:2 23:2 45:1                      2       180
04:1 05:2 12:1 13:1 14:2 23:2 25:1 35:1                 2       360
04:1 05:2 12:1 13:1 14:2 23:2 25:1 34:1                 2       720
```

The first two rows have one unused vertex. The sum is 3,600. With K4 allowed, there is exactly one further class, supported on four vertices (one color forms a matching, the other forms a four-cycle), with 90 labeled embeddings on six vertices. That row is the only discarded class.

For correctness of the replay, an old edge of color c forbids exactly the assignments where its two endpoint spokes have both been given c. Start with all 64 assignments possible and intersect their surviving masks when adding an edge. Skip a branch creating a monochromatic triangle. At the first empty mask, retain the colored graph precisely if deleting any one present edge restores a spoke assignment; adding edges after this point cannot give an edge-minimal obstruction. Conversely every minimally nonextending link is visited when its last present edge empties the mask. Canonicalize by all permutations and global color swap. Taking subgraphs preserves both the absence of monochromatic triangles and K4-freeness, so one can filter the catalogue after computing it.

## Triangle-free threshold

Properly 2-coloring the vertices of a bipartite link always supplies a legal spoke vector, regardless of its edge colors. A nonbipartite triangle-free link on at most seven vertices has either a 5-cycle, or is exactly a 7-cycle: any chord of a 7-cycle creates a triangle or a 5-cycle. In the first case pin the 5-cycle and pad with isolates to seven vertices. Each of the two outsiders has an independent subset of neighbors on that cycle. They may be joined only if their chosen subsets are disjoint. This gives **202** support cases (with repetitions allowed), and **65,376** binary edge colorings, all extendible; also test the 128 colorings of a 7-cycle. The small exhaustive check below is exact.

For a certificate on eight vertices, take the two 5-cycles
```
0-1-6-7-2-0
5-4-6-7-3-5
```
each colored successively 1,0,1,0,1. They share the edge 67 with consistent color 1. Join 0 to 5 in color 0. The edge list is triangle-free and has maximum degree three. An apex spoke of color 1 to the base of either pentagon forces the other four spoke colors as 0,1,0,1 around that cycle, contradicting its final color-1 edge. Both base spokes must therefore be 0, contradicting the 05 edge.

An edge of color c can be replaced by a path of any odd length with alternating colors starting and ending at c. This projects to exactly the same allowed endpoint spoke pairs as the old edge: starting at c forces the successive spoke colors alternately, ending at 1-c; by symmetry the other endpoint can instead start at c. When both endpoints are 1-c, alternate from the first endpoint except at the last edge, where its endpoint 1-c is automatically safe. Subdividing every edge this way preserves nonextendibility, keeps maximum degree at most three, and grows girth without bound. In particular no fixed finite list of forbidden signed subgraphs can characterize extendibility of all triangle-free links: every bounded-size subgraph of sufficiently high girth is a forest, hence extendible.

## Exact replay

```js
function run(n){
const E=[],idx=Array.from({length:n},()=>Array(n).fill(-1));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
const N=1<<n,B=(1n<<BigInt(N))-1n;
const bad=E.map(([i,j])=>[0,1,2].map(c=>{let m=0n;if(c)for(let z=0;z<N;z++)if((z>>i&1)===c-1&&(z>>j&1)===c-1)m|=1n<<BigInt(z);return m;}));
const x=new Uint8Array(E.length),prev=E.map(([i,j],k)=>Array.from({length:n},(_,v)=>[idx[i][v],idx[j][v]]).filter(([a,b])=>a>=0&&b>=0&&a<k&&b<k));
const perms=[];function perm(p,rem){if(!rem.length){perms.push(E.map(([i,j])=>idx[p[i]][p[j]]));return;}for(const u of rem)perm([...p,u],rem.filter(v=>v!==u));}perm([],Array.from({length:n},(_,i)=>i));
const canonical=()=>{let best=Infinity;for(const p of perms){let a=0,b=0;for(const j of p){const c=x[j]; a=3*a+c;b=3*b+(c?3-c:0);}best=Math.min(best,a,b);}return best;};
const classes=new Map();let minCount=0;let visited=0;
function dfs(k,m){
visited++;
if(!m){
if(k!==E.length)return;
const es=Array.from(x.keys()).filter(j=>x[j]);
for(const j of es){let s=B;for(const h of es)if(h!==j)s&=~bad[h][x[h]];if(!s)return;}
const key=canonical(),old=classes.get(key);
if(old)old.count++;else {let triangles=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let h=j+1;h<n;h++)if(x[idx[i][j]]&&x[idx[i][h]]&&x[idx[j][h]])triangles++;classes.set(key,{count:1,triangles,edges:es.map(j=>E[j].join('')+':'+x[j])});}
minCount++;return;
}
if(k===E.length)return;
dfs(k+1,m);
for(let c=1;c<=2;c++)if(!prev[k].some(([a,b])=>x[a]===c&&x[b]===c)){x[k]=c;const m2=m&~bad[k][c];if(m2 || k===E.length-1)dfs(k+1,m2);else dfs(E.length,m2);x[k]=0;}
}
dfs(0,B);return {n,visited,minCount,classes:[...classes.values()]};}
const z=run(6);
const summary=z.classes.map(r=>[r.triangles,r.edges.length,r.count]).sort();
if(JSON.stringify(summary)!==JSON.stringify([
 [4,6,90],[3,7,720],[2,6,180],[2,8,720],
 [2,8,720],[2,7,180],[2,8,360],[2,8,720]
].sort())) throw Error("six-point count");
for(const c of z.classes) console.log(c);

function legal(n,E,c){
 for(let a=0;a<1<<n;a++){
   if(E.every(([i,j],k)=>(a>>i&1)!==(c>>k&1)||(a>>j&1)!==(c>>k&1)))return true;
 }
 return false;
}
const C5=Array.from({length:5},(_,i)=>[i,(i+1)%5]);
const I=Array.from({length:32},(_,i)=>i)
  .filter(s=>C5.every(([i,j])=>!(s>>i&1)||!(s>>j&1)));
let graphs=0, colors=0;
for(const U of I)for(const V of I)for(let w=0;w<=1;w++){
 if(w&&(U&V))continue;
 const E=[...C5];
 for(let i=0;i<5;i++){if(U>>i&1)E.push([5,i]);if(V>>i&1)E.push([6,i]);}
 if(w)E.push([5,6]);
 graphs++;
 for(let c=0;c<1<<E.length;c++){colors++;if(!legal(7,E,c))throw Error("C5");}
}
if(graphs!==202||colors!==65376)throw Error("triangle-free cover");
const C7=Array.from({length:7},(_,i)=>[i,(i+1)%7]);
for(let c=0;c<128;c++)if(!legal(7,C7,c))throw Error("C7");
```

The test addresses one apex at a time. When several reinserted corners share exterior neighbors, triangle constraints involving two reinserted corners are additional; the single-link theorem cannot discard those couplings.