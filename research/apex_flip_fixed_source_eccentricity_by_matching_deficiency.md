# A fixed source has an exact Hall-deficiency penalty in the apex metric

Let S be a specified near-regular tournament on 2m vertices with high set H, and fix the target high set H'. Put s=|H∩H'|, and let ν be the maximum matching size from the unchanged highs to the unchanged lows using arcs of S in that direction. Then the greatest apex-flip distance from S to any board with high set H' is
```
binom(2m,2) − 2s + ν.
```
Equivalently the precise loss from the [two-sided stratified diameter](https://github.com/eliottcassidy2000/abstract-structures/blob/af9b4945f81883f6d9eb769d7d08f248931a8cf2/staircase-moments/apex-flip-stratified-diameters-and-perfect-matching-gate.md) is the Hall deficiency s−ν. In the documented ten-vertex Hall counterexample at fixed high set, ν=4, so the farthest distance is 39 rather than 40.

## Longest Hamming distance is easy to construct

Let W be the set of agreeing arcs between S and a candidate T. Starting from the opposite of S, keep just W in the direction it had in S. The signed divergences of W in its source orientation must be +1 at each unchanged high, −1 at each unchanged low, and 0 elsewhere. Conversely those divergences suffice. Any such directed edge set decomposes into paths pairing the prescribed supplies and demands, plus cycles. Direct one-edge paths form a matching of size at most ν, so |W|≥2s−ν.

For any unchanged high h and unchanged low l, either h→l is direct or there is a two-step path. To see the latter, comparing their outdegrees gives
```
1 = −1 + #{h→z→l} − #{l→z→h}
```
when l→h; this actually gives at least two choices of relay. Use a bijection of highs to lows minimizing the sum of path lengths (each is one or two); it has cost 2s−ν. Any choices of shortest paths for that bijection are edge-disjoint. A shared edge must be the first edge in one two-step path and the last in another. Its endpoints are then a source from the first and a sink from the second. Swapping the two destinations gives a direct pairing and another pair at distance at most two, reducing the cost from four to at most three, a contradiction. Their union supplies W of size 2s−ν and hence a target at the stated Hamming distance. This path argument is dual to [Euler's boundary-only minimum](https://github.com/eliottcassidy2000/abstract-structures/commit/d3d37e54d716f4ea7a69868b94e44a7dd74e52ae): here one budgets the agreements with the original source, rather than the flips needed to change the seam.

## A locked component cannot enlarge the fixed-source maximum

By the [exact specified-board distance law](https://github.com/eliottcassidy2000/math/blob/df66816f98bf8535a0fa6d8d726d26f416b1fdf3/research/apex_triangle_exact_distance_locked_components.md), the distance is binom(2m,2)−|W|+2(F−µ), where F counts the nontrivial monochromatic disagreement components, and µ counts the largest matching of shareable locks. A lock is entirely within one initial degree shore and has at least three vertices: it is an Eulerian component with a directed cycle. Every arc connecting it to its complement agrees.

Write n=2m. If F=1, then |W|≥3(n−3), so |W|−2F≥n≥2s for n≥6. If F≥2 and n≥8, sum the boundary sizes of the locks and divide by two, since an agreeing arc can be counted twice. Each lock has size between three and n/2 and supplies at least 3(n−3) boundary arcs. Thus
```
|W|−2F ≥ F[3(n−3)/2−2] ≥ n ≥ 2s.
```
For n=6 and F=2 the locks are the two three-vertex shores, so all nine cross arcs agree. Each high has two outgoing cross arcs (one within the directed triangle); at least one initially legal cross arc joins the locks and shares the surcharge. Thus |W|−2(F−µ)≥7≥2s. At n<6 there can be no lock. These estimates imply that targets with locks cannot exceed binom(n,2)−2s, which is at most the maximum Hamming value already constructed. Targets without locks have distance equal to Hamming. Since every distance is at least its Hamming count, this proves the claimed equality.

## Exact control

The following replay computes legal-move shortest paths for every target and compares the maximum for each target partition with the matching formula. It checks 408 source–partition pairs across all sources at orders two and four and 13 spaced sources at order six.
```js
function replay(n,stride){
 const m=n/2,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const B=new Map;
 for(let w=0;w<2**E.length;w++){const d=Array(n).fill(0);for(let k=0;k<E.length;k++){const [i,j]=E[k];d[(w>>k)&1?i:j]++;}if(d.every(x=>x===m||x===m-1))B.set(w,d.reduce((s,v,i)=>s|(v===m?1<<i:0),0));}
 const ix=Array.from({length:n},()=>[]);
 E.forEach(([i,j],k)=>{ix[i][j]=[k,1];ix[j][i]=[k,0];});
 const win=(w,i,j)=>{const [p,b]=ix[i][j];return (w>>p&1)===b;};
 const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 const mv=(w,h,l)=>{const H=Array.from({length:n},(_,i)=>i).filter(i=>h>>i&1),L=Array.from({length:n},(_,i)=>i).filter(i=>l>>i&1);const a=new Set([0]);for(const i of H)for(const q of [...a])for(let j=0;j<L.length;j++)if(!(q>>j&1)&&win(w,i,L[j]))a.add(q|1<<j);return Math.max(...[...a].map(pop));};
 let checks=0,sources=0;[...B.keys()].forEach((s,t)=>{if(t%stride)return;sources++;
 const d=new Map([[s,0]]),Q=[s],es=new Map;for(let i=0;i<Q.length;i++){const x=Q[i],H=B.get(x);es.set(H,Math.max(es.get(H)??0,d.get(x)));
 E.forEach(([a,b],p)=>{if(!(x>>p&1))[a,b]=[b,a];if((H>>a&1)&&!(H>>b&1)){const y=x^(1<<p);if(!B.has(y))throw Error("move");if(!d.has(y)){d.set(y,d.get(x)+1);Q.push(y);}}});}
 if(d.size!==B.size)throw Error("disconnected");
 for(const [t,dist] of es){const h=B.get(s)&t,l=(~(B.get(s)|t))&((1<<n)-1);const expect=E.length-2*pop(h)+mv(s,h,l);if(dist!==expect)throw Error(JSON.stringify({s,t,dist,expect}));checks++;}
 });return {n,nearRegular:B.size,sources,checks};
}
console.log([replay(2,1),replay(4,1),replay(6,211)]);
```
