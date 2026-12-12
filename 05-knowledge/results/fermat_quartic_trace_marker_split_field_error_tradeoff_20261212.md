# One quartic trace with a field-size / fault-tolerance tradeoff

**Proved unconditionally.** Fix a labeled tournament on n=m+1 vertices with root 0 and m≥3 leaves. Choose k of those leaves, 1≤k≤floor(m/2). One exact fourth trace over a totally real multiquadratic field of degree at most 2·2^{ceil(log₂ k)}·2^{2 ceil(log₂ m)} encodes a comparison code of exact distance
```
delta = min(2k,m−2).
```
It reconstructs switching/reversal classes with f bad and e erased extracted cycle signs iff 2f+e<delta in the worst case. It does not promise a tolerance for rounding one algebraic trace. This interpolates between [Gauss's fixed-edge trace](https://github.com/eliottcassidy2000/math/blob/ea2c5b4f07832fb9406cb6b3dd84b963f915119c/05-knowledge/results/gauss_rooted_quartic_fixed_edge_quadratic_coefficient_field_20261212.md) and [the full rooted line-graph code](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d), whose full rooted bank can have larger distance than this one-trace scheme.

## Two blocks and a split marker

Write A for the k marked leaves and B for the others. Put distinct labels x_i in F_(2^r) on all leaves, r=ceil(log₂ m). On a leaf edge ij use its two bit blocks
```
(x_i+x_j, x_i*x_j).
```
On a root edge to a marked leaf put zero in those two blocks and write a separate marker 1 plus the binary index of that leaf among the marked leaves. On all other root edges use the zero tag. Assign independent primes to every bit; weight each edge with the positive square root of the product of primes at its one-bits. For the signed skew adjacency matrix, square-class tags in the fourth trace are XORs. They are independent coefficient directions over Q; rational squares from repeated primes only change the positive magnitude.

Look at the marker-one terms. A backtracking closed walk has only even edge multiplicities so has marker zero. A contributing term must be a simple cycle 0–a–j–b–0 with exactly one marked outer leaf a∈A and one b∈B. Its index identifies a. The two leaf blocks give s=x_a+x_b ≠0 and sx_j, so x_b=s+x_a and x_j=(sx_j)/s. These uniquely decode the complete cycle up to traversal direction. Each such coefficient has sign equal to that cycle sign (eight equal-sign traversals, with positive magnitude). There are k(m−k)(m−2) coefficients.

Normalize switching on the root star. The observed sign is, after fixed traversal signs are removed, the product of the normalized signs on leaf edges aj and jb. Thus the comparison graph has the unordered leaf edges as vertices. Edges of that graph correspond to length-two leaf paths whose two outer endpoints have different colors in A,B. A common flip of all leaf-edge signs is residual reversal and is not observed.

## Exact min-cut, including the balanced cases

The degrees for a comparison vertex with both endpoints in B, both in A, or mixed are respectively 2k, 2(m−k), and m−2 (omit empty types). Hence the minimum degree is delta=min(2k,m−2). We prove no smaller edge cut exists.

Color each edge of K_m according to its side of the comparison cut. At each pivot j, the comparisons it supplies form the complete bipartite graph between incident edges whose outer endpoints belong to A and to B. Different pivots supply disjoint comparison edges. Say a pivot is mixed if its incident leaf edges have both cut colors. Its local bipartite graph then pays at least min(|A\{j}|,|B\{j}|) for the cut, the edge connectivity of a complete bipartite graph (if one shore is empty, this bound is zero).

There must be at least two mixed pivots: if all but at most one are monochromatic, those pivots have the same color because they share edges, and all leaf edges then have that color. With exactly two mixed pivots, all leaf edges except the edge between those two pivots have the same color, so the cut is a singleton cut and costs at least delta.

If at least three pivots are mixed and k≥3, each contributes at least k−1, for a total at least 3(k−1)≥2k≥delta. For k=2 and m≤5, three contributions of at least one give the needed bound. For k=2 and m≥6, at most two of those pivots are in A and a mixed pivot outside A contributes at least two, making the total ≥4. For k=1, at least two of the mixed pivots are outside A and each pays one. This exhausts the cases, proving the exact cut value.

## Error correction and scope

Two different vertex signings modulo a common global flip disagree on exactly a cut of the comparison graph. Hence minimum distance is delta. If 2f+e≥delta, two minimum-distance words can agree with one corrupted/erased transcript, so the guarantee is sharp. For a constructive decoder, choose a comparison vertex as reference. Edge connectivity and integral max-flow give delta edge-disjoint paths to any target vertex. Multiply the read signs along each path and take a majority of the unerased products; at most f paths are wrong and at most e are lost, leaving a strict correct majority. The code concerns extracted signs, not numeric conditioning of the chosen multiquadratic basis.

For 2k≤m−2, the bank corrects k−1 errors and the field degree is O(k n²). Balanced marking still gives distance m−2. Thus constant error tolerance costs only a quadratic-size field while increasing k gives a continuous size/distance option. No minimality over all possible quartic traces is asserted.

## Replay

```js
function check(x){if(!x)throw Error("quartic code check");}
const P=[0,3,7,11,19,37,67,131];
function mul(x,y,r){let z=0,q=1<<r;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=P[r];}return z;}
function board(m,k){
 const r=Math.ceil(Math.log2(m)),q=1<<r,t=1<<Math.ceil(Math.log2(k)),E=[],id=[];
 for(let i=0;i<m;i++){id[i]=[];for(let j=i+1;j<m;j++){id[i][j]=E.length;E.push([i,j]);}}
 const pair=(a,b)=>id[Math.min(a,b)][Math.max(a,b)], bank=new Set(),edges=[];
 for(let a=0;a<k;a++)for(let c=k;c<m;c++)for(let b=0;b<m;b++)if(b!==a&&b!==c){
  const lo=(a^b)^(b^c),hi=mul(a,b,r)^mul(b,c,r);
  const tag=(((t+a)*q+hi)*q+lo);
  check(lo===(a^c)&&hi===mul(lo,b,r)&&!bank.has(tag));bank.add(tag);
  let d=0;for(let x=0;x<m;x++)d+=+(mul(lo,x,r)===hi);
  check(d===1);edges.push([pair(a,b),pair(b,c)]);
 }
 check(edges.length===k*(m-k)*(m-2));return {v:E.length,edges};
}
function mincut(v,edges){
 const a=Array.from({length:v},()=>Array(v).fill(0));for(const [i,j] of edges){a[i][j]++;a[j][i]++;}
 let res=Infinity,V=Array.from({length:v},(_,i)=>i);
 while(V.length>1){
  const w=Array(v).fill(0),seen=new Uint8Array(v);let prev=-1;
  for(let j=0;j<V.length;j++){
   let x=-1;for(const y of V)if(!seen[y]&&(x<0||w[y]>w[x]))x=y;
   seen[x]=1;if(j===V.length-1){res=Math.min(res,w[x]);for(const y of V)if(y!==x&&y!==prev){a[prev][y]+=a[x][y];a[y][prev]=a[prev][y];}V=V.filter(y=>y!==x);}
   else{for(const y of V)if(!seen[y])w[y]+=a[x][y];prev=x;}
  }
 }
 return res;
}
let cases=0,tags=0;
for(let m=3;m<=17;m++)for(let k=1;k<m;k++){
 const z=board(m,k);check(mincut(z.v,z.edges)===Math.min(2*Math.min(k,m-k),m-2));cases++;tags+=z.edges.length;
}
for(let m=20;m<=70;m+=5){const b=board(m,m>>1);tags+=b.edges.length;}
console.log({cuts:cases,tags});

```
