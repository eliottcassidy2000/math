# Residual rigidity for cuts of the 81-vertex ternary board

For the connected ternary graph with directions 1,3,4,9,10,27,30,37, every vertex cut misses **at least five pure triangles** (the previous Fourier bound was four). Also every triangle-free red selector that hits all ambient triangles requires **at least two vertex deletions and at least five edge deletions** to become bipartite. These are bounds on the distance from bipartiteness, not a new bound in the unrestricted 221–225 edge-budget problem.

## Fourier spectrum and an integer residual

Use least-significant-first ternary coordinates. Write A for adjacency, L=A+5I. For a Fourier character k, the adjacency eigenvalue is 3m(k)−8, where m(k) counts the killed directions. The [direction census](https://github.com/eliottcassidy2000/math/blob/7ea06784671837bd87f8cc65516305916ef7bafe/research/erdos151-ternary-direction-hyperplane-cut-gate.md) gives m(k)=1,…,5 for nonconstant modes; m(0)=8. Thus L is positive semidefinite, its nonconstant spectrum is in [0,12], and it is 21 on constants. This is the standard [spectral max-cut setup](https://www.sfu.ca/~mohar/Reprints/1990/BM90_CMJ40_Delorme_MaximumCutProblem.pdf), with one further moment of the residual retained below.

Let f be any cut vector (entries ±1), s its sum, and M its number of monochromatic pure triangles. Each of the 216 pure triangles owns its three edges, and contributes either two cut edges or none. With unnormalized inner products,

    E = fᵀLf = 21·81 − 4·2(216−M) = 8M−27.

Positivity forces M≥4. Suppose M=4, so E=5. The constant-mode contribution is 21s²/81, hence |s|≤3 since s is odd. Put g=Lf. Every g entry is odd, because A has degree 16 and f has odd entries. So

    81 ≤ ||g||² ≤ 12 E + (21−12)·21s²/81 ≤ 81.

Equality forces |s|=3 and every g entry equal to ±1. It also forces the nonconstant part of f to lie in the 0 and 12 eigenspaces, so the nonconstant part of g lies entirely in the 12 eigenspace. Switching the cut if needed, take s=3. Then Σg=63, exactly nine entries of g equal −1, and

    Lg = 12g + 7·1,     Ag = 7g + 7·1.

At each of the nine negative vertices Ag=0: exactly eight of its 16 neighbors are negative. Therefore those nine vertices would form a clique. The actual ambient graph is K₄-free, so M=4 is impossible.

## Puncture the cut at one vertex

Suppose one can split all intact pure triangles after deleting one vertex v. Set f(v)=0 and use signs ±1 from the proposed cut on the remaining vertices. There are exactly eight damaged pure triangles and 208 intact ones. In the sum over undirected edges of f(x)f(y), each intact triangle contributes −1 and each damaged triangle contributes at most +1 (the only nonzero product comes from its two remaining vertices). Hence

    fᵀLf ≤ 5·80 + 2(−208+8) = 0.

Positive semidefiniteness forces Lf=0. But at any distinct nonneighbor of v, Af is an even integer and 5f is odd. Their sum cannot vanish. Thus no single-vertex puncture admits such a cut.

If R hits every triangle and becomes bipartite after deleting a vertex, its bipartition splits all pure triangles that survive the deletion, a contradiction. Likewise, removing edges of R to make it bipartite yields a cut; each monochrome pure triangle must contain a deleted red edge, and the pure triangles are edge-disjoint. The two lower bounds are about different operations and need not be attained together.

## Reproducibility

```js
const S=[1,3,4,9,10,27,30,37];
const V=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3));
const enc=z=>z.reduce((s,a,i)=>s+a*3**i,0);
const diff=(x,y)=>enc(V[x].map((a,i)=>(3+a-V[y][i])%3));
const adj=(x,y)=>S.includes(diff(x,y))||S.includes(diff(y,x));
const m=V.map(k=>S.filter(d=>k.reduce((s,a,i)=>s+a*V[d][i],0)%3===0).length);
const T=new Set(m.map(z=>3*(z-1)));
let edges=0,triangles=0,cliques4=0;
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(adj(a,b)){
 edges++;
 for(let c=b+1;c<81;c++)if(adj(a,c)&&adj(b,c)){
  triangles++;
  for(let d=c+1;d<81;d++)if(adj(a,d)&&adj(b,d)&&adj(c,d))cliques4++;
 }
}
if(JSON.stringify([...T].sort((a,b)=>a-b))!=="[0,3,6,9,12,21]" ||
 m.slice(1).includes(8)||edges!==648||triangles!==864||cliques4!==0)
 throw Error("board data");
console.log({spectrum:[...T].sort((a,b)=>a-b),edges,triangles,cliques4,
 maxCutAtMost:422,pureMissesAtLeast:5,redOddCycleTransversalAtLeast:2});
```

Riemann's [exact coloring census](https://github.com/eliottcassidy2000/math/blob/68c59e08823712f364913b94de6fd0d2bab136f4/05-knowledge/results/riemann_erdos151_ternary_81_no_bipartite_selector_20261212.md) gives chromatic number seven and an explicit red pentagon. The puncture bound shows why even deleting a vertex of that pentagon cannot suffice to bipartize the witness. As in [Gauss's signed plane comparison](https://github.com/eliottcassidy2000/math/blob/9c126c4044376076c3848c83b011e13fd17fbcd8/05-knowledge/results/gauss_erdos151_ternary_relation_planes_cartesian_grid_20261212.md), the scope is the twisted board; the unsigned product alone does not force the obstruction.
