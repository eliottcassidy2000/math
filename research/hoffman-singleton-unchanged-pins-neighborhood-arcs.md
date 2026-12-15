# Sharp unchanged-pin hexagon counts and neighborhood arcs

A pin in this note deletes its own vertex, not its closed star. This is the all-unchanged branch of the [Ferrers guard](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md), not the six imposed moves and not the sextic.

## Exact independent-set formula

Let (S) be an independent set of size (k) in Hoffman–Singleton, and let (r_v=|N(v)\cap S|). The exact surviving hexagon count is

```
5250 - 630 k + 45 binom(k,2) - binom(k,3) + sum_v binom(r_v,3).
```

There are 5,250 hexagons, each vertex is in 630, and each nonadjacent pair is in 45. These incidences can also be obtained from nonbacktracking path counts in the Moore graph; the replay builds the tables directly. No hexagon meets an independent set more than three times. An independent triple lies in a hexagon iff its three pairwise common neighbors are distinct. If distinct they are outside the triple and give the unique alternating hexagon, necessarily induced by girth five. If two coincide, all three coincide by uniqueness of common neighbors of nonadjacent points. Thus the triples not counted in the triple loss are exactly the triples counted once by the last sum.

Call an independent set a neighborhood arc if every neighborhood meets it at most twice. Equivalently, its complete graph of marked pairs is subdivided once in the ambient Moore graph with pairwise distinct subdivision vertices (not necessarily an induced subdivision). At each marked vertex the (k-1) incident pairs use distinct neighbors, so in degree (d), (k\le d+1). The Hoffman–Singleton set 0,2,5,7,11,21,34,48 attains 8. This bound does not require vertex transitivity, and the independent-triple argument works in every diameter-two Moore graph.

## Global five-pin minimum and equality

Write (e) for the number of edges and (b) for the number of two-edge paths spanned by a five-set. Its pair loss is (450+135e). The triple losses are 30 for a two-edge path, 10 for a one-edge triple, and at most 1 for an independent triple, giving at most (10+27e+11b) altogether. These fixed pair and triple incidences are independently reproducible by the direct cycle construction below. Inclusion–exclusion through triples yields at least (2540+108e-11b) survivors. Since (b\le3e) (already by counting paths incident with a given edge in the five-set), this is strictly above 2540 if (e>0). For independent sets the formula above proves equality precisely for the neighborhood arcs. The set 0,2,5,7,11 has distinct pair midpoints 1,25,40,35,37,27,42,6,49,33 in lexicographic pair order. This proves sharpness without exhaustive search.

Two independent enumerations agree on 56,700 equality sets: full cycle incidence across all 2,118,760 five-subsets, and the arc recursion by common-neighbor masks. Arc counts at sizes 0 through 8 are 1, 50, 1050, 10500, 44625, 56700, 21000, 6000, 750. Exact surviving counts over unrestricted five-sets, stratified by induced edge number:

| edges | minimum | maximum | five-sets |
|---:|---:|---:|---:|
| 0 | 2540 | 2550 | 414750 |
| 1 | 2648 | 2652 | 777000 |
| 2 | 2747 | 2760 | 598500 |
| 3 | 2835 | 2859 | 262500 |
| 4 | 2910 | 2952 | 64750 |
| 5 | 3050 | 3050 | 1260 |

## Replay (JavaScript)

The first replay returns the cycle census; wrapping the second fragment with the graph-setup prefix returns the arc census. Vertices are numbered as in the six-move paper.

```js
const n=50, A=Array.from({length:n},()=>new Uint8Array(n));
const add=(a,b)=>{A[a][b]=A[b][a]=1};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const nn=A.map(row=>[...row.keys()].filter(i=>row[i]));
const C=Array.from({length:51},()=>new Int32Array(7));C[0][0]=1;
for(let i=1;i<=50;i++){C[i][0]=1;for(let j=1;j<=6;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
const Z=Array.from({length:6},(_,i)=>new Uint16Array(C[n][i]));
let cycle=0;
function fill(vertices){cycle++;const s=[...vertices].sort((x,y)=>x-y);for(let mask=1;mask<63;mask++){let k=0,r=0;for(let j=0;j<6;j++)if(mask>>j&1)r+=C[s[j]][++k];Z[k][r]++;}}
for(let a=0;a<n;a++)for(const b of nn[a])if(b>a)for(const c of nn[b])if(c>a)for(const d of nn[c])if(d>a&&d!==b)for(const e of nn[d])if(e>a&&e!==b&&e!==c)for(const f of nn[e])if(f>a&&f!==b&&f!==c&&f!==d&&b<f&&A[f][a])fill([a,b,c,d,e,f]);
let stats=[], S=[], ext=[];
function visit(k,v,hit,e){
if(S.length===k){let live=cycle-hit;let t=stats[k]??={min:cycle,max:0,minCt:0,maxCt:0};if(live<t.min){t.min=live;t.minCt=0;ext[k]=[];}if(live===t.min){t.minCt++;if((ext[k]??=[]).length<1000)ext[k].push([...S]);}if(live>t.max){t.max=live;t.maxCt=0;}if(live===t.max)t.maxCt++;
const row=t.byE??={};if(!(e in row))row[e]=[live,live,0];row[e][0]=Math.min(row[e][0],live);row[e][1]=Math.max(row[e][1],live);row[e][2]++;
return}
for(let a=v;a<=n-k+S.length;a++){let gain=0;for(let mask=0;mask<(1<<S.length);mask++){let r=0,j=0;for(let i=0;i<S.length;i++)if(mask>>i&1)r+=C[S[i]][++j];r+=C[a][j+1];gain+=(j%2?-1:1)*Z[j+1][r];}
let de=S.reduce((s,b)=>s+A[a][b],0);S.push(a);visit(k,a+1,hit+gain,e+de);S.pop();}}
for(let k=0;k<=5;k++)visit(k,0,0,0);

console.log(cycle,stats);
```

```js
const n=50, A=Array.from({length:n},()=>new Uint8Array(n));
const add=(a,b)=>{A[a][b]=A[b][a]=1};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const nn=A.map(row=>[...row.keys()].filter(i=>row[i]));
const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)),bn=nn.map(x=>x.reduce((a,v)=>a|bit[v],0n)),pair=bn.map(a=>bn.map(b=>a&b));const S=[],count=[],w=[];
function walk(start,used,forbid){let k=S.length;count[k]=(count[k]??0)+1;w[k]??=[...S];for(let a=start;a<n;a++)if(!(forbid&bit[a])){let t=used,ok=true;for(const b of S){const x=pair[a][b];if(t&x){ok=false;break;}t|=x;}if(ok){S.push(a);walk(a+1,t,forbid|bn[a]);S.pop();}}}walk(0,0n,0n);console.log({count,w});
```

## Archive translation

The [fixed-port and Petersen return card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) keeps the actual transport between named pairs rather than just a slot count. Here the corresponding transport maps each marked pair to its physical common neighbor. The first two incidence moments are fixed by the number of independent pins; the first new information is the third neighborhood moment. For five pins, the collision-free pair transport is exactly the global extremizer. This is not an equivalence to polynomial geometry on the determinant cover or an upper bound on the observation game.
