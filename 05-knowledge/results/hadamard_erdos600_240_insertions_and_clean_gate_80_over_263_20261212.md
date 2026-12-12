# 240 insertions on the 81-point obstruction, and a gated limit of 80/263

This improves the [232-insertion witness](https://github.com/eliottcassidy2000/math/commit/5ddaad85cad4065fea831af93435903087cb49e6), at the same sharp six-page cap. Using [Fermat's clean-triangle gate](https://github.com/eliottcassidy2000/math/commit/0bda3da403cdf51f1e21fa6a6aceadfa1e0c7f31), the six-page insertion ratio now tends to **240/(810−21)=80/263 ≈30.418%** in high tensor dimension, up from 232/777. It is unchanged under independent r-fold blowup with cap 6r.

The seed was found by removing small sets of insertions and rebuilding under the exact six-page constraints. Every new edge already has six old witnesses, hence new triangles may use exactly one new edge. Each insertion charges the 12 old edges through those witnesses, with capacity five per old edge. The resulting 240 inserted edges have six pages each, and the old-book histogram from one through six pages is (69,35,54,150,223,279). The seven old triangles untouched on all three sides are
```
[[1,4,7],[10,13,16],[19,22,25],[28,31,34],[46,49,52],[55,58,61],[73,76,79]]
```
and supply 21 clean edges. Fermat's gate therefore gives the exact gain 240/789·(1−(21/810)^j) at tensor dimension j. This seed is not claimed globally optimal.

As an additional check, no subset of the 240 insertions improves this gated limit. Use the maximum-weight closure network from Fermat: cleaning a triangle pays 3·240 and requires removing all its incident inserted-edge charges, at cost 789 each. The replay gives min-cut 240·789, so the maximum closure reward is exactly 7·3·240, the value of the already-clean triangles. This is a fixed-seed result only.

## A complementary ceiling for deletion-only one-page repair

[Hardy's local ceiling](https://github.com/eliottcassidy2000/math/commit/3dcecf7d7d3805a021261ae9b50d1b78ae00d38d) for keeping one-page triangles in K_{s,s,s} is t≤s(s+1)/2. **For odd s≥5 this ceiling also loses at least one**, not just for even s. In equality, Cauchy–Schwarz forces every vertex's per-part degree to be d=(s+1)/2. Across the A,B join all neighborhood intersections in C sum to sd². Each of the sd edges contributes precisely one. The remaining s(d−1) nonedges can each contribute at most d, and their aggregate is exactly sd(d−1), so each nonedge has identical C-neighborhoods at its two ends. Conversely any A and B vertices with identical C-neighborhoods are nonadjacent (their common neighborhood size is d>1). Classify A and B by their C-neighborhood sets. Every occupied class has exactly d−1 vertices on either side, since each is the full nonneighbor list of a vertex on the other side. Thus d−1 divides s=2d−1, impossible for d≥3. This supplies the strict upper ceiling; it is not an exact value for s≥5.

## Exact cap and closure replay

Vertices are indexed x₁+3x₂+9x₃+27x₄. Each new edge is encoded by 81i+j, i<j. The replay checks all old and new pages and solves the 512-node closure network. It does not perform the heuristic search.

```js
const codes=[11,20,29,38,47,56,65,74,97,127,148,171,180,189,216,225,234,255,267,276,294,300,312,337,346,352,364,431,440,449,458,473,485,501,507,516,528,534,546,552,564,592,601,616,662,671,680,689,698,707,719,725,749,758,776,785,794,803,853,871,880,889,909,936,954,963,993,1014,1032,1038,1050,1105,1111,1120,1129,1160,1169,1178,1187,1196,1202,1239,1248,1254,1266,1272,1284,1290,1315,1333,1351,1360,1369,1409,1418,1427,1436,1448,1454,1496,1505,1514,1523,1532,1567,1588,1656,1665,1674,1683,1692,1734,1752,1770,1776,1840,1849,1858,1898,1907,1925,1931,1943,1974,1986,2004,2010,2022,2056,2077,2089,2104,2138,2147,2156,2165,2177,2183,2225,2234,2243,2261,2332,2385,2394,2403,2412,2469,2481,2487,2499,2557,2569,2645,2660,2672,2715,2733,2739,2751,2806,2815,2833,2876,2885,2894,2906,2912,2963,2972,2981,2990,3046,3058,3067,3076,3132,3141,3150,3207,3219,3225,3237,3298,3308,3374,3383,3401,3453,3459,3471,3477,3529,3538,3547,3556,3623,3635,3641,3701,3719,3855,3861,3870,3879,3955,3957,3963,4033,4042,4112,4118,4191,4197,4209,4282,4352,4364,4370,4439,4525,4534,4599,4683,4695,4847,4859,4929,4935,5005,5014,5093,5099,5177,5260,5421,5585,5667,5743,5831];
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const A=V.map((u,i)=>V.map((v,j)=>{const [a,b,c,d]=u.map((t,k)=>t-v[k]);return i!==j&&(a*b+c*c+d*d)%3===0;}));
const B=A.map(r=>r.map(Number)), index=new Map();
for(const [k,z] of codes.entries()){
 const i=Math.floor(z/81),j=z%81;
 if(i>=j||B[i][j])throw Error("invalid addition");B[i][j]=B[j][i]=2;index.set(z,k);
}
let hist=[0,0,0,0,0,0,0],blue=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(B[i][j]){
 const d=V.reduce((s,_,k)=>s+Number(!!B[i][k]&&!!B[j][k]),0);
 if(!d||d>6)throw Error("cap");if(A[i][j])hist[d]++;else{if(d!==6)throw Error("new cap");blue++;}
}
if(blue!==240||hist.slice(1).join(",")!=="69,35,54,150,223,279")throw Error("ledger");
let T=[];
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(A[i][j])for(let l=j+1;l<81;l++)if(A[i][l]&&A[j][l]){
 const set=new Set();
 for(const [u,v] of [[i,j],[i,l],[j,l]])for(let w=0;w<81;w++){
  if(A[u][w]&&B[v][w]===2)set.add(index.get(Math.min(v,w)*81+Math.max(v,w)));
  if(A[v][w]&&B[u][w]===2)set.add(index.get(Math.min(u,w)*81+Math.max(u,w)));
 }
 T.push([...set]);
}
if(T.length!==270||T.filter(t=>!t.length).length!==7)throw Error("clean");
const s=510,t=511,edges=Array.from({length:512},()=>[]);
function add(u,v,c){edges[u].push([v,c,edges[v].length]);edges[v].push([u,0,edges[u].length-1]);}
for(let i=0;i<270;i++){add(s,i,720);for(const k of T[i])add(i,270+k,1000000000);}
for(let i=0;i<240;i++)add(270+i,t,789);
let f=0;
for(;;){
 const level=Array(512).fill(-1),queue=[s];level[s]=0;
 for(const u of queue)for(const [v,c] of edges[u])if(c&&level[v]<0){level[v]=level[u]+1;queue.push(v);}
 if(level[t]<0)break;
 const cur=Array(512).fill(0);
 function push(u,lim){if(u===t)return lim;
  for(;cur[u]<edges[u].length;cur[u]++){const e=edges[u][cur[u]],[v,c,rev]=e;
   if(c&&level[v]===level[u]+1){const p=push(v,Math.min(lim,c));if(p){e[1]-=p;edges[v][rev][1]+=p;return p;}}}
  return 0;
 }
 let x;while((x=push(s,1000000000)))f+=x;
}
if(f!==240*789)throw Error("closure optimum");
```
