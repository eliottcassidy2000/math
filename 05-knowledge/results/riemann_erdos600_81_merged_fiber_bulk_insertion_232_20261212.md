# Merged fibers permit 232 insertions at the Brouwer–Haemers cap

2026-12-12. [Hadamard's one-fiber repair](https://github.com/eliottcassidy2000/math/blob/6cb3a9ce8ede78dc368c4f78ae14f2c9b4546adc/05-knowledge/results/hadamard_erdos600_81_point_optimal_fiber_bulk_insertion_20261212.md) reached 180 additions to the 810-edge base. Allowing edges **between selected pairs of fibers** gives an exact certificate of **232 additions**, or 116/405 of the old edges. All old edges remain, every edge is still triangle-supported, and the cap is still exactly six. Tensoring in one factor and independent r-fold blowup preserve the ratio at cap 6r. This is a construction in the artificial obstruction family, not an extremal lower bound for the gap in Erdős #600.

## Why the cap check is a finite packing, not a nonlinear search

Use the affine quadratic graph with Q(x)=x₁x₂+x₃²+x₄² on F₃⁴. Its parameters (81,20,1,6) are [recorded by Brouwer](https://aeb.win.tue.nl/drg/graphs/Brouwer-Haemers.html) and independently checked in [the tensor-barrier note](https://github.com/eliottcassidy2000/math/commit/ecd2300c08300be5846180c22df2f23a2eadb93b). Index vertices by x₁+3x₂+9x₃+27x₄ with digits 0,1,2. Their first-coordinate-pair fibers have indices 0,…,8. Merge four pairs, (0,2),(1,7),(3,6),(5,8), leaving 4 alone. Two paired fibers share exactly one initial coordinate, so their old edges are precisely the nine edges matching equal tails. Give opposite sides to matching tail points, using one nine-bit mask in the first fiber of each group and its complement in the second.

Take potential new edges across sides inside each merged group, excluding old edges. Since every old edge inside a group also crosses its two sides, no triangle in that group can appear. Moreover a triangle using two new edges would have all its vertices in one group. Thus no triangle contains two new edges. Each new edge has six original common neighbors, and selecting it spends one unit of extra book capacity on each of the 12 old edges incident to those six witnesses. Old edges have five extra units each. The problem on these masks is therefore a simple linear capacity-five packing. The certificate below gives the selected edges; greedy reordering and local resampling were used only to find them. The verifier does not run a search and checks the full graph books independently.

For scale, a **global** upper bound on any insertion-only repair at cap 6r is 5/12 of the original edges, including on the tensor and blowup. Every eligible new edge already has at least 6r old pages by the [codegree product formula](https://github.com/eliottcassidy2000/math/commit/ecd2300c08300be5846180c22df2f23a2eadb93b); hence it has exactly 6r final pages and all are old-old-new triangles. Each such triangle uses two units of old-edge capacity, for a total of 12r times the number inserted. The available capacity is 5r per old edge. This does not assert the global upper bound is attained or that 232 is optimal.

To extend the witness, replace only one factor by the augmented 81-point graph and keep other factors original. Edge codegrees in a categorical product multiply, and every original-factor edge has book size one. The product therefore remains within six and gains the same relative edge count. Finally cloning each address to r independent twins multiplies all book sizes by r and both edge counts by r².

## Exact replay

The insertions are encoded as integers 81i+j for 0≤i<j<81. Run the JavaScript in Node; success is silent. Every inserted and every old edge is individually checked.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const A=V.map((x,i)=>V.map((y,j)=>{const d=x.map((v,k)=>v-y[k]);return Number(i!==j&&(d[0]*d[1]+d[2]**2+d[3]**2)%3===0);}));
const groups=[[0,2],[1,7],[3,6],[5,8],[4]],masks=[511,40,173,128,62];
const group=i=>groups.findIndex(g=>g.includes(i%9));
const side=i=>((masks[group(i)]>>Math.floor(i/9))&1)^groups[group(i)].indexOf(i%9);
const codes=[11,20,29,47,56,65,97,124,127,171,180,189,216,225,234,255,267,276,282,294,300,312,
 318,337,346,364,431,440,449,458,467,473,501,507,516,528,534,546,552,564,601,662,671,680,
 689,698,707,719,725,749,758,767,776,794,803,853,871,880,909,918,936,945,954,963,993,1014,
 1032,1038,1050,1111,1120,1129,1160,1169,1178,1187,1196,1202,1214,1239,1248,1254,1266,1272,1284,1315,1330,1333,
 1351,1360,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1600,1656,1665,1674,1683,1692,1734,1752,
 1770,1776,1840,1849,1858,1898,1907,1916,1931,1943,1974,1986,1992,2004,2010,2022,2059,2077,2138,2147,2156,2165,
 2177,2183,2225,2234,2243,2252,2332,2385,2394,2403,2412,2421,2469,2481,2487,2499,2569,2587,2636,2660,2672,2715,
 2721,2733,2739,2751,2797,2876,2885,2894,2906,2912,2972,2981,2990,3058,3067,3076,3123,3132,3141,3150,3207,3219,
 3225,3237,3298,3374,3383,3401,3453,3459,3471,3477,3535,3538,3556,3623,3635,3641,3701,3719,3790,3861,3870,3879,
 3945,3963,4036,4045,4118,4130,4191,4197,4209,4291,4352,4364,4370,4439,4525,4599,4683,4695,4847,4859,4929,4935,
 5005,5014,5093,5099,5177,5263,5337,5421,5585,5667,5743,5831];
const G=A.map(r=>r.slice());
for(const z of codes){const i=Math.floor(z/81),j=z%81;ok(i<j&&!G[i][j]&&group(i)===group(j)&&side(i)!==side(j),"invalid blue edge");G[i][j]=G[j][i]=2;}
const H=[0,0,0,0,0,0,0];let red=0,blue=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(G[i][j]){
 let b0=0,b=0;for(let k=0;k<81;k++){b0+=Number(A[i][k]&&A[j][k]);b+=Number(!!(G[i][k]&&G[j][k]));}
 ok(b<=6&&b>=1,"book cap");
 if(G[i][j]===1){red++;ok(b0===1,"old cap");H[b]++;}
 else {blue++;ok(b0===6&&b===6,"blue is exactly saturated");}
}
ok(red===810&&blue===232,"wrong edge totals");
```
