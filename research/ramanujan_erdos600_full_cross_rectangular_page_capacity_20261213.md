# Rectangular page capacity at every cap, and an odd seam obstruction

Continue the [unique-page fibre product](https://github.com/eliottcassidy2000/math/blob/7ac3115b6c85b0f09737ebe43566a362321d5c81/research/ramanujan_erdos600_thin_triangle_fibre_product_20261213.md): take three independent classes A,B,C of sizes a,b,c, prescribe *all* A–B edges, and permit arbitrary remaining contacts. Every edge needs at least one and at most r triangle pages. Denote p=ab.

**Exact divisible case.** If r divides a and b, the menu is feasible exactly when c≥p/r², and its edge maximum is
```
p + min(2rc, p+rc, rp+c, 2rp).
```
For each active C vertex, its neighbor rectangle has dimensions i,j between one and r. The local cost is ij pages charged to A–B, and the value is i+j spokes. The global page total is between p and rp. The inequalities
```
i+j ≤ 2r,   r(i+j) ≤ ij+r²,   i+j ≤ ij+1,   i+j ≤ 2ij
```
give the four upper bounds. The two middle inequalities factor as (r−i)(r−j)≥0 and (i−1)(j−1)≥0. Coverage requires at least p/r² active vertices.

Tile A×B by r×r blocks. Give each block one C vertex first, then repeat blocks freely up to r layers, one vertex at a time. This spans the first interval p/r²≤c≤p/r and attains 2r spokes per C vertex. Next split an r×j rectangle with j>1 into r×1 and r×(j−1), one cut at a time: this preserves every cell's page count while gaining r spokes per new C vertex. It reaches c=p with all strips width one. Split strips into singleton cells the same way, now gaining one spoke per new vertex, until c=rp. Above that point isolate extra vertices. This also explains why page capacity lives on a marked cell (an A–B edge) and not on a C label.

**Odd seam.** Without the divisibility hypothesis there is an independent necessary bound:
```
c ≥ max(ceil(a ceil(b/r)/r), ceil(b ceil(a/r)/r)).
```
Each A vertex must appear in at least ceil(b/r) different rectangles, and each rectangle holds at most r A vertices. Switch the shores for the second bound. This genuinely excludes (a,b,c;r)=(3,4,3;2), though the area bound alone would allow the profile. The exact nondivisible frontier is not claimed. A 3×3 exception to simply rounding the square-tiling recipe is worth retaining: three 2×2 rectangles with row and column sets both equal to {1,2}, {1,3}, {2,3} give 21 edges. The diagonal cells get two sheets, the others one. This independently gives a lower witness at nine vertices, not the unrestricted upper bound.

**Unrestricted plateau for the tripartite chart.** Without prescribing A–B, the edge count is always ≤ (1+2r)ab since each other edge requires a triangle and there are ≤rab triangles. Equality forces complete A–B and every A–C and B–C edge to have just one page. Hence each active C has one neighbor on either side and there are exactly rab active C vertices. Conversely the singleton construction works for every a,b as soon as c≥rab. This criterion is independent of divisibility.

**Two-coloring follow-up.** The [balanced pair of three-colorings gain](https://github.com/eliottcassidy2000/abstract-structures/blob/311277b4f29f3dcb801893c150830f674981fb38/abstract-concepts/erdos600-balanced-two-colouring-clone-gain.md) also gives a simple paid-defect test. Start with two labeled three-color maps on a one-page G of size m. Delete all three edges of every page on which either map repeats a color; let d be the number of edges thereby retired. The remaining graph is still one-page, both maps are now proper, and the joint class sizes have not changed. Applying that theorem to the retained graph gives net gain (over the original G) at least (m−10d)/9−4ΔL, using the original maximum degree Δ and its class deviation parameter L. Thus balanced colors need not be exact: any fixed edge fraction d/m<1/10 works. This is a test on candidate colorings, not a guarantee that dense extremizers admit them.

The [archived honeycomb calculation](https://github.com/eliottcassidy2000/math/blob/c66d536674ae3fd538d6681cd59834bf32dc5112/05-knowledge/results/fermat_honeycomb_torus_homology_smith_interlace_20261211.md) distinguishes local cells from an integral winding correction. Here the nondivisible seam obstruction is already visible on a single row or column; no winding interpretation is needed. This note does not prove either limit in Erdős #600.

## Construction replay

1,800 exact profiles; checks every cell's page budget and equality in the local values.

```js
function build(a,b,r,c){
 const tiles=[],p=a*b;
 for(let i=0;i<a;i+=r)for(let j=0;j<b;j+=r)
   tiles.push([Array.from({length:r},(_,k)=>i+k),Array.from({length:r},(_,k)=>j+k)]);
 const bank=tiles.slice();
 for(let i=0;bank.length<Math.min(c,p/r);i++)bank.push(tiles[i%tiles.length]);
 while(bank.length<Math.min(c,p)){
   const i=bank.findIndex(([,B])=>B.length>1);
   if(i<0)throw [a,b,r,c,"split B"];
   const [A,B]=bank[i];bank.splice(i,1,[A,B.slice(0,1)],[A,B.slice(1)]);
 }
 while(bank.length<Math.min(c,r*p)){
   const i=bank.findIndex(([A])=>A.length>1);
   if(i<0)throw [a,b,r,c,"split A"];
   const [A,B]=bank[i];bank.splice(i,1,[A.slice(0,1),B],[A.slice(1),B]);
 }
 const pages=new Uint16Array(p);let spokes=0;
 for(const [A,B] of bank){
   if(A.length<1||B.length<1||A.length>r||B.length>r)throw [a,b,r,c];
   spokes+=A.length+B.length;
   for(const i of A)for(const j of B)pages[i*b+j]++;
 }
 if(bank.length>c||pages.some(x=>x<1||x>r)||
     spokes!==Math.min(2*r*c,p+r*c,r*p+c,2*r*p))throw [a,b,r,c,spokes];
}
let n=0;
for(let r=1;r<=4;r++)for(let x=1;x<=2;x++)for(let y=1;y<=3;y++){
 const a=r*x,b=r*y,p=a*b;
 for(let c=p/(r*r);c<=r*p+2;c++){build(a,b,r,c);n++;}
}
console.log(n);
```
