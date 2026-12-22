# Three standard four-chromatic test graphs each require four CRT axes

The [three-axis four-color bound](three-axis-two-hit-covers-four-color-directional-label.md) leaves open whether a three-axis triangle-free overlap graph can actually require four colors. Three obvious candidates do not: the Grötzsch graph, the Chvátal graph, and the circulant on 13 vertices with steps ±1 and ±5 each have CRT overlap dimension exactly four. Dimension here means number of distinct prime coordinates in a representation of the graph by overlap of congruence classes, not chromatic number and not a complete covering system.

The finite representation principle is the archive's [prime-dimension theorem](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/lagrange_erdos25_incompatibility_prime_dimension_20261211.md) applied to the complement: a single axis permits a trivially perfect compatibility supergraph of the target, and records some target nonedges as separations. The target is represented iff the union of axis separations contains every nonedge. Every finite rooted forest can be realized by balls over a prime with enough children per node (or by padding finite words); separate axes then glue by CRT.

## Exact enumeration

For an induced target subset S, enumerate inclusion-maximal separation masks. If the target splits into components, put the components in disjoint axis trees and collect their pairwise cross masks. This loses no maximal possibilities, since each restricted axis on a component can independently be replaced by a maximal one. If the target on S is connected, the axis compatibility supergraph on S is connected and trivially perfect, hence has a universal vertex V. Branch over all choices of V and recurse on S\V, then place V above the resulting forest. No separation uses V on that axis. Keep just the inclusion-maximal masks, since replacing an axis by a superset of valid separations cannot lose global separations.

The counts and largest possible unions of three masks are:
```
graph          nonedges  maximal one-axis masks  max separated by 3
Grötzsch            35                       70                  33
Chvátal             42                      140                  40
circulant(13;1,5)   52                      312                  48
```
For each graph the code also finds four masks separating every nonedge. Thus the exact threshold is four axes in all three cases. The [small triangle-free graph classification](https://combinatorialpress.com/article/ars/Volume%20035/volume-35-paper-25.pdf#page=1) recalls the uniqueness of Grötzsch at 11 vertices; consequently a genuinely four-chromatic three-axis two-hit example would need at least 12 guards. This does not rule out all graphs of order 12 or 13.

## Replay (JavaScript; no dependencies)

Order the nonedges by increasing larger and then increasing smaller endpoint. Bits in the returned four masks refer to that order. The Chvátal adjacency lists are from the [NetworkX graph generator source](https://networkx.org/documentation/stable/_modules/networkx/generators/small.html#chvatal_graph).
```js
const text = (...args) => console.log(...args);
function axis(N,E){let V=(1<<N)-1;let n=Array(N).fill(0),M=Array.from({length:N},()=>Array(N).fill(0n));for(const [i,j] of E){n[i]|=1<<j;n[j]|=1<<i;}let bit=0;for(let i=0;i<N;i++)for(let j=0;j<i;j++)if(!(n[i]>>j&1))M[i][j]=M[j][i]=1n<<BigInt(bit++);const Full=(1n<<BigInt(bit))-1n;const pop=x=>{let v=0;while(x){x&=x-1n;v++;}return v};const hold=new Map([[0,[0n]]]);function f(S){if(hold.has(S))return hold.get(S);let c=[], X=S;while(X){let U=X&-X;let old=0;while(old!==U){old=U;for(let j=0;j<N;j++)if(U>>j&1)U|=n[j]&S;}c.push(U);X&=~U;}let L;if(c.length>1){let B=0n;for(let i=0;i<c.length;i++)for(let j=0;j<i;j++)for(let x=0;x<N;x++)if(c[i]>>x&1)for(let y=0;y<N;y++)if(c[j]>>y&1)B|=M[x][y];L=[B];for(const C of c)L=L.flatMap(a=>f(C).map(b=>a|b));}else{L=[];for(let v=0;v<N;v++)if(S>>v&1)L.push(...f(S&~(1<<v)));L=[...new Set(L)].map(x=>[pop(x),x]).sort((a,b)=>b[0]-a[0]);let R=[];for(const [g,a] of L)if(!R.some(b=>(a&b)===a))R.push(a);L=R;}hold.set(S,L);return L;}
let L=f(V),max3=0,w4=null,pairs=[];for(let i=0;i<L.length;i++)for(let j=0;j<=i;j++){let a=L[i]|L[j];for(let k=0;k<=j;k++)max3=Math.max(max3,pop(a|L[k]));pairs.push({a,i,j});}pairs=[...new Map(pairs.map(o=>[o.a,o])).values()].map(o=>({...o,c:pop(o.a)})).sort((a,b)=>b.c-a.c);for(let i=0;i<pairs.length&&!w4;i++){for(let j=0;j<=i&&pairs[i].c+pairs[j].c>=bit;j++){if((pairs[i].a|pairs[j].a)===Full){w4=[pairs[i].i,pairs[i].j,pairs[j].i,pairs[j].j].map(x=>String(L[x]));break}}}return {N,bit,max3,axes:L.length,w4};}
const c5 = Array.from({length:5},(_,i)=>[i,(i+1)%5]);
const G = c5.concat(c5.flatMap(([i,j])=>[[i,j+5],[j,i+5]]),
                   Array.from({length:5},(_,i)=>[i+5,10]));
const C = [[1,4,6,9],[2,5,7],[3,6,8],[4,7,9],[5,8],
           [10,11],[10,11],[8,11],[10],[10,11]];
const Q = Array.from({length:13},(_,i)=>[1,5].map(d=>[i,(i+d)%13])).flat();
console.log(axis(11,G),axis(12,C.flatMap((row,i)=>row.map(j=>[i,j]))),axis(13,Q));
```
