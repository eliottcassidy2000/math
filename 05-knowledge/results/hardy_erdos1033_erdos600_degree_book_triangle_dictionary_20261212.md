# Erdős #1033 and #600: the degree sum is a book sum with two corrections

Dec. 12, 2026. [Erdős #1033](https://www.erdosproblems.com/1033) asks for a triangle of large ambient degree sum once the graph has more than n²/4 edges. [Erdős #600](https://www.erdosproblems.com/600) studies the thresholds e(n,r) for a large book (triangles sharing one edge) when every edge lies in at least one triangle. The author-side [computer-assisted #1033 proof](https://itsdavis.com/solved-conjectures/results/erdos-1033-triangle-degree-sums/) gives the coefficient y=1.463877226961…, with no independent mathematical review claimed there. The identities below do not depend on that proof.

## Exact local dictionary

For triangle T, let x_j count vertices **outside T** with j neighbors in T, and let b(e) count triangles containing edge e. Then
```
 D(T)= Σ_(v∈T) d(v)
     = 6+x₁+2x₂+3x₃
     = n + Σ_(e⊂T) b(e) − x₀ − x₃.
```
Indeed the page sum is 3+x₂+3x₃: each vertex joined to exactly two triangle vertices is a page on one edge, and each joined to all three is a page on three edges. Thus the #1033 degree sum certifies a book *on the very same triangle*:
```
     max_(e⊂T) b(e) ≥ ceil((D(T)−n+x₀+x₃)/3).
```
Equivalently if every book has at most B pages, the exact slack on T is x₀+x₃+Σ_(e⊂T)(B−b(e)), and D(T)≤n+3B. At fixed r in #600, all permitted graphs with book size below r have D(T)≤n+3(r−1). At r=2, every allowed edge is in exactly one triangle, x₃=0 and D(T)=n+3−x₀. The friendship graph of triangles sharing only a single center has every edge in exactly one triangle and every triangle attains n+3, so the local inequality cannot be strengthened just by assuming triangle coverage.

If the asserted #1033 coefficient holds, applying only this conversion at the Mantel threshold gives a book of at least about 0.154626n pages on its degree-sum triangle. This is **not** a better global book bound than [Edwards's n/6 bound](https://arxiv.org/abs/math/0405080); its information is localization on the particular triangle, plus the exact x₀ and x₃ corrections. It does not settle #600: the latter asks about differences and ratios between thresholds for successive *fixed* r, not just books of linear size beyond Mantel.

The scale mismatch can be made exact using the [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17). If every edge lies in a triangle and every book has at most B=r−1 pages, then m≤3t≤Bm, where m is the number of edges and t the number of triangles. With fixed B we have t=O(n²)=o(n³), so o(n²) deletions can hit all triangles. But each deleted edge hits at most B of the original triangles, hence at least t/B≥m/(3B) edges need deletion. Therefore m=o(n²) and e(n,r)=o(n²) for every fixed r. This is a standard removal-lemma consequence, not a resolution of either successive-threshold question. It explains why the #1033 Mantel-scale optimization does not settle the sparse #600 problem.

## What the readings forget

For n divisible by 12, complete tripartite graphs with part sizes (n/3,n/3,n/3) and (n/2,n/4,n/4) are both above Mantel and every edge lies in a triangle. Every triangle has exactly the same degree sum **2n** in both graphs, but their largest books have n/3 and n/2 pages respectively. So even complete knowledge of the triangle degree values alone does not recover the #600 statistic. The degree and page maxima optimize different things.

Wouter CvB's [five-part butterfly](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf) adds a second separation. Every existing edge belongs to a triangle in the regular blow-up, but on the d–e wing every existing edge sees the entire common part a. All other possible common-neighbor sets lie in a single part no larger than a. Thus the construction's book size is **|a|**, about 0.427278n, even though its degree sums aim at the #1033 minimum. It is not a small-book construction for #600. In the older corpus, the [square-sum induced-book height theorem](square_sum_book_height_20261019/BOOK_HEIGHT_ASYMPTOTIC.md) uses the same common-neighbor operator but optimizes vertex height under an arithmetic edge restriction. No threshold equivalence is claimed.

## Replay

Checks the identity and the consequent local inequalities for all labeled graph/triangle incidences through six vertices (83,233 incidences).
```js

const arr=[];
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let count=0;
 for(let mask=0;mask<2**E.length;mask++){
  const a=Array(n).fill(0);
  for(let t=0;t<E.length;t++)if(mask>>t&1){const [i,j]=E[t];a[i]|=1<<j;a[j]|=1<<i;}
  const pop=x=>{let u=0;for(;x;x&=x-1)u++;return u;};
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(a[i]>>j&1)for(let k=j+1;k<n;k++)if((a[i]&a[j])>>k&1){
    const I=a[i]&a[j]&a[k], N=a[i]|a[j]|a[k],
      pages=[pop(a[i]&a[j]),pop(a[i]&a[k]),pop(a[j]&a[k])],
      x0=n-pop(N),x3=pop(I), d=pop(a[i])+pop(a[j])+pop(a[k]);
    if(d!==n+pages.reduce((s,x)=>s+x,0)-x0-x3||d>n+3*Math.max(...pages)-x0-x3)throw Error("bridge");
    if(Math.max(...pages)===1&&(x3||d!==n+3-x0))throw Error("r=2");
    count++;
  }
 }
 arr.push(count);
}
globalThis.triCheck=arr;

console.log(globalThis.triCheck);
```
