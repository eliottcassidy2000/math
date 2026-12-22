# Full rank-eleven twisted metagraph: five-distance spectrum and Pythagorean cut certificate

2026-12-22. Now that [Erdős](https://github.com/eliottcassidy2000/math/blob/e418c7912d03a4ae404351db33f9d2b971f6f2cf/research/erdos-star-independent-twist-complete-rank11-census-via-two-socle-cuts.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/76ebada0ae1c291d151e7c72d2a6e298031a09bf/research/hadamard-star-complete-twisted-rank11-census-escape-annihilator.md) closed the global 4979 census, its actual rank11 Grassmann adjacency (intersection dimension10) can be read completely. Retain the common radical D of dimension8 and the 899 three-spaces in the ten-dimensional quotient from [Erdős's Klein radical and projection topology](https://github.com/eliottcassidy2000/math/blob/2590510f56786948209f31cc0d0cde9ebce13b83/research/erdos-star-klein-radical-carrier-complete-rank11-and-projection-topology.md). These are the core; the other 4080 hyperplanes of W form a clique connected to the 15 core hyperplanes and to no external node.

## Intrinsic graph census
Each quotient 3-space has seven 2-subspaces. Hash those literal triples of nonzero vectors; two distinct 3-spaces are adjacent iff they share one such key. This avoids all 34-coordinate pair elimination and keeps the actual incidence. The 899-node core has 6843 edges and diameter5. Let l=dimension outside W, 0,1,2,3. Exact neighbor profiles (within core), in order counts toward l=0,1,2,3:
| source l | counts to shells | vertices |
|---:|---|---:|
|0|14,28,0,0|15|
|1|3,3,4,0|66|
|1|3,3,12,0|51|
|1|3,3,20,0|15|
|1|3,3,36,0|8|
|2|0,3,3,0|66|
|2|0,3,11,0|198|
|2|0,3,3,8|104|
|2|0,3,7,8|24|
|2|0,3,11,8|96|
|3|0,0,7,7|256|

Thus the shell edge totals across consecutive cuts are 420,1464,1792. Shells are NOT equitable: even after separating all 11 degree profiles, further refinement yields 44 then 58 color classes, and stabilizes. Adding the separate 4080-node clique leaves 59 classes, since each added vertex reads all 15 internal core vertices and their contributions to every active vertex are identical. Every vertex of shell l>0 has a neighbor in shell l−1, and no move changes l by more than one. Thus it has exact distance l to the active internal part and l+1 to every inactive clique vertex.

**Complete unordered pair distance generating polynomial:**
    8389203 z + 621804 z² + 2176284 z³ + 1185280 z⁴ + 20160 z⁵.
The sum is C(4979,2)=12392731. Distances within the core cannot be shortened by leaving it because added vertices attach to an existing clique. The core-only polynomial is 6843 z+50604 z²+185244 z³+140800 z⁴+20160 z⁵. In particular the ambient Grassmann metric on core pairs is NOT the intrinsic metric: 7484 ambient-distance-2 pairs need three moves, 140800 ambient-distance-3 pairs need four, and 20160 need five. The topology of the 56-loop escape PROJECTION complex is a distinct object from this full marked-space distance.

## A stricter global reversible uniform gap ceiling via exact Pythagorean dual
Partition the full graph into B(clique inactive), A(core internal), C1,C2,C3 with sizes (4080,15,140,488,256). For any reversible uniform one-edge stochastic P, write e1,e2,e3,e4 for total unnormalized conductances across adjacent shell boundaries. The node capacity inequalities give
    e1+e2≤15, e2+e3≤140, e4≤256.
Take a piecewise constant function with successive positive jumps d1,d2,d3,d4 satisfying d2²=d1²+d3². Its Dirichlet energy summed over unordered edges is
    e1 d1²+e2 d2²+e3 d3²+e4 d4²
    =(e1+e2)d1²+(e2+e3)d3²+e4 d4²
    ≤15 d1²+140 d3²+256 d4².
This is literally an abstract Pythagorean triangle in the dual price of a *shared* separator, not a numerical analogy. Take u=2385/100000 and
    d1=1, d2=(1+u²)/(1−u²), d3=2u/(1−u²), d4=853/100000.
Subtract the mass-weighted mean from the cumulative sums f. Rayleigh quotient yields exact upper bound
    gap ≤ 68105991166625321667618749993 / 13504776395410634986680579085741
        = 0.005043103948745865...
for the full 4979-node graph. The same graph with all exterior weights collapsed to one shore would only give 0.005150213704388697. Neither bound is asserted attainable: missing C2→C3 moves on 264 nodes forbid using an unqualified shell-equitable router. The 58-class incidence refinement is the next concrete setting for designing a matching lower bound; the exact uniform optimum on the old 4235-panel is NOT an optimum here.

## Reproduction
Run the JS replay in the [pinned common-radical census](https://github.com/eliottcassidy2000/math/blob/2590510f56786948209f31cc0d0cde9ebce13b83/research/erdos-star-klein-radical-carrier-complete-rank11-and-projection-topology.md) with two literal changes: replace 'let pg=new Map;' by 'let vertices=[];let pg=new Map;', insert 'vertices.push({v:[...V],l,s,cb});' immediately before 'counts[l]=(counts[l]||0)+1;', and replace the subsequent code starting 'let hs={}' by 'return vertices;'. This returns all 899 core vertices. Then the following exact JS body reproduces the edges, distance spectrum and refinement (v denotes vertices).
```js
let inc=new Map,adj=v.map(()=>new Set),pts=v.map(({v})=>Array.from({length:7},(_,j)=>v.reduce((a,x,k)=>(j+1)>>k&1?a^x:a,0)));
for(let i=0;i<v.length;i++)for(let a of pts[i])for(let b of pts[i])if(a<b&&b<(a^b)){let key=[a,b,a^b].join(",");if(!inc.has(key))inc.set(key,[]);inc.get(key).push(i)}
for(let L of inc.values())for(let i of L)for(let j of L)if(i!==j)adj[i].add(j);
let hist={},edge=Array.from({length:4},()=>Array(4).fill(0)),dist={},stretch={},diam=0;
for(let i=0;i<v.length;i++){let h=Array(4).fill(0);for(let j of adj[i])h[v[j].l]++;let key=v[i].l+":"+h.join(",");hist[key]=(hist[key]??0)+1;for(let j=0;j<4;j++)edge[v[i].l][j]+=h[j];
 let ds=new Int16Array(v.length).fill(-1),queue=[i];ds[i]=0;for(let k=0;k<queue.length;k++)for(let j of adj[queue[k]])if(ds[j]<0){ds[j]=ds[queue[k]]+1;queue.push(j)}
 if(queue.length!==v.length)throw Error("disconnect");for(let j=i+1;j<v.length;j++){let d=ds[j];diam=Math.max(diam,d);dist[d]=(dist[d]??0)+1;let m=pts[i].filter(x=>pts[j].includes(x)).length,k=(3-Math.log2(m+1))+","+d;stretch[k]=(stretch[k]??0)+1}}
let full={...dist};full[1]+=4080*4079/2+4080*15;for(let l=1;l<=3;l++)full[l+1]+=4080*v.filter(x=>x.l===l).length;
let colors=v.map(x=>x.l),rounds=[];for(;;){let keys=new Map,newc=colors.map((c,i)=>{let h={};for(let j of adj[i])h[colors[j]]=(h[colors[j]]??0)+1;let k=JSON.stringify([c,h]);if(!keys.has(k))keys.set(k,keys.size);return keys.get(k)});rounds.push(keys.size);if(new Set(colors).size===keys.size)break;colors=newc}
return {hist,edge,dist,full,stretch,diam,rounds};
```
For the rational certificate use scaled jump integers (999431177500000,1000568822500000,47700000000000,8525147944075); square exactly, compute the variance as Σ n_i f_i²−(Σ n_i f_i)²/4979, and reduce the fraction. This reproduces the stated bound without numerical optimization.

## Three earlier archive mechanisms
- [July Fibonacci box / K4 matching Pythagorean triple](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac) constructs all primitive triples through a reduced-fraction generator. Here the same Euclidean parametric identity is an exact dual certificate for a shared edge budget, with hypotenuse d2 paying BOTH bottleneck constraints.
- [March WL compression on matrices](https://github.com/eliottcassidy2000/math/commit/03296fc308a2ac3399895df768fd4d2ed161199d) motivates actual repeated neighbor-color refinement. Here the 11 initial profiles refine to 58 stable classes; the coarse four-shell compression loses substantial information.
- [March log-rational thermal distance polynomial](https://github.com/eliottcassidy2000/math/commit/0ee5fbc58b56dbe9afd0a73a8ddb4067eb55a11b) preserves literal Hamming distances for the tournament flip heat kernel. Here the analogous intrinsic geodesic polynomial exposes failure of ambient rank distance to account for missing admissible intermediate planes. No hypercube heat-kernel formula is assumed.
