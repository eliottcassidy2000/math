# Four-rotation corner surgery for the Rule 30 causal cone
2026-12-11 · Euclid

Start with [Lagrange's parity choice and Fermat's rotation](lagrange_rule30_cone_genus_boundary_correction_20261211.md), with darts
`0=(-1,1), 1=(0,1), 2=(1,1), 3=(1,-1), 4=(0,-1), 5=(-1,-1)`
in coordinates (x,t). At depths T=4k+1, k≥1, the following modifications keep the exact quadrilateral census but split the remaining face into three. Thus the orientable genus is at most floor((T(T+1)−6)/4), a one-handle improvement on the unmodified rotation at every depth in this residue class.

## The corner patch and its proof

Label the affected vertices 0,1,2,3 in order:
`(T−2,T−2), (T−2,T−1), (T−1,T−1), (T−2,T)`.
Replace their cyclic orders as follows.

|Vertex|Original|New|
|---|---|---|
|0|0125|0215|
|1|02415|04215|
|2|0251|0152|
|3|345|354|

Write id for the dart at patch vertex i in direction d. In the original rotation, follow a dart until the first next outgoing patch dart. The induced permutation P is the following table, where the number in parentheses is the intervening length:

```
00→00(4)  01→11(1)  02→21(1)  05→12(18k−1)
10→10(4)  11→35(1)  12→20(2)  14→02(1)  15→33(22k−1)
20→34(1)  21→14(2)  22→25(2)  25→05(1)
33→22(1)  34→15(1)  35→01(2)
```

For all entries of length at most four, insert the coordinates in the original local successor rule; every needed offset is fixed relative to the corner, with the same parity for all k. For the two long entries the entire sequence of outgoing directions up to, but excluding, the next patch dart is
```
05: 5^(T−2) 1 (004001)^k (32)^(T−2) 3
15: 54 (0454)^(2k−1) (001004)^k 0 (32)^(T−1).
```
To check these words, in the first one the 5's follow the right diagonal to (0,0). The initial 1 goes to (0,1), and the (004001) blocks start at (−4j,4j+1), j=0,…,k−1. These move by (−4,4) and finish at (−T+1,T). In the second word, 54 first reaches (T−3,T−3); (0454) starts at (T−3−2j,T−3−2j) and finishes at (0,0). Then (001004) starts at (−4j,4j) and moves by (−4,4), and the extra 0 reaches (−T,T). The top-edge (32) blocks in both words start at the specified top vertex and move by (2,0). Substituting these start families in the six-direction successor rule gives the displayed blocks: the parities are fixed in each family, and the only tests depending on j are reaching the apex, reaching the top row, or reaching the right corner. The displayed lengths exclude the next patch dart, of directions 2 and 3 respectively. None of the interior steps meets a patch vertex.

Dart walks between patch vertices stay unchanged after surgery. At the endpoint replace the old outgoing dart by the new successor of the same incoming dart. Equivalently compose P with new-successor times old-successor inverse, separately at the four vertices. Before surgery, the induced cycles are:
```
(10) (11 35 01) (12 20 34 15 33 22 25 05) (14 02 21) (00).
```
After surgery, the cycles are:
```
(10) (11 33 21) (12 25 01) (14 05) (15 34) (20 35 02 22) (00).
```
The four touched quadrilaterals remain four, and the former 40k+6 boundary face splits into the lengths 18k,22k,6. The untouched faces are identical. Thus two faces are added, saving one handle.

## Small exact genera and a separate lower bound

At T=2, change rotations at (0,1),(1,1) to 0124 and 0251. The face lengths become four copies of 4 and one 8, giving genus zero.

At T=3, change rotations at the following coordinates:
```
(-1,1):0231  (0,1):0421  (1,1):0215
(-1,2):04312 (0,2):023541 (1,2):05421 (2,2):0215
(0,3):354    (1,3):354
```
The face lengths are eight copies of 4, two copies of 6, and one 10, giving genus one. A K₃,₃ minor certifies nonplanarity: take the three singleton branch sets at x=−1,0,1 in row 2; the opposite side is (0,1), (0,3), and the connected branch set {(−1,1),(0,0),(1,1)}.

For every T≥2, deleting the two terminal corner leaves leaves genus unchanged. Applying the bipartite Euler lower bound there gives g≥ceil(T²/4−T+1), strengthening the unpruned rounded bound by one at odd T. The main result is still an upper bound, not a minimum-genus classification beyond the two small cases.

## Exact two-vertex stability for the stronger second tile through depth 100

This is separate from surgery on the first tile. Start with the second rectangular period (successors 123450 / 501234 / 140253 / 241530 at classes x mod 2 + 2((t+T+1) mod 2)), the stronger embedding of genus floor((T−1)²/4). For any two changed vertices, let b be the number of original first-return paths from the first to the second. There are b going the other direction, by bijectivity. The new touched-face count is at most d₁+d₂−b: a cycle touching both must use at least two crossing paths, and a cycle wholly at one vertex uses at least one path. On any old face, the bound minus its one contribution is at most the total number of its repeated visits to either vertex (a face meeting both uses at least one crossing in each direction). Therefore a genus improvement requires a sum of repeated visits at least two. The replay checks that each vertex contributes at most one such repeat, and considers only pairs of repeated vertices. For each pair enumerate all cyclic orders at each vertex, compress old excursions by their endpoint dart, and count cycles before and after applying the new endpoint permutation. Through T=100 the audit examined 169,149 pairs, all with nonpositive gain. There are 18 observed signatures; completeness of that signature catalogue beyond the range was not assumed.

```js
const audit = T=>{const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]],R=['123450','501234','140253','241530'].map(w=>Array.from(w,Number)),L=(T+1)**2,V=(x,t)=>t>=0&&t<=T&&Math.abs(x)<=t,I=(x,t)=>t*t+x+t,A=new Int32Array(6*L).fill(-1),X=[],Y=[],B=[];
for(let t=0;t<=T;t++)for(let x=-t;x<=t;x++){const i=I(x,t),r=R[(x&1)+2*((t+T+1)&1)],b=[];X[i]=x;Y[i]=t;B[i]=b;for(let d=0;d<6;d++){let [a,c]=D[d];if(!V(x+a,t+c))continue;b.push(d);let h=r[d];while(!V(x+D[h][0],t+D[h][1]))h=r[h];A[6*I(x+a,t+c)+(d+3)%6]=6*i+h;}}
const Fi=new Int32Array(6*L).fill(-1),Pos=Fi.slice(),F=[];for(let i=0;i<A.length;i++)if(A[i]>=0&&Fi[i]<0){const face=[];for(let j=i;Fi[j]<0;j=A[j]){Fi[j]=F.length;Pos[j]=face.length;face.push(j);}F.push(face);}
const longest=F.reduce((a,b)=>a.length>b.length?a:b),m=new Map(),rpts=[];for(const f of F){const c=new Map();for(const d of f){let i=(d/6)|0;c.set(i,(c.get(i)??0)+1);}for(const [i,k] of c)if(k>1)m.set(i,k-1+(m.get(i)??0));}for(const [i,k] of m){if(k>1)throw Error('multiple repeats');rpts.push(i);}
const faceSizes={};for(let f of F){faceSizes[f.length]=(faceSizes[f.length]??0)+1;}
let connected=0,better=[],signature=new Set;
function gammas(i,ds){const b=B[i];let r=[];function p(s,l){if(l.length){for(let k=0;k<l.length;k++)p([...s,l[k]],[...l.slice(0,k),...l.slice(k+1)]);return;}let g={};for(let j=0;j<b.length;j++){let code=s[j],next=s[(j+1)%b.length],old=A[6*I(X[i]+D[code][0],Y[i]+D[code][1])+(code+3)%6];g[ds.indexOf(old)]=ds.indexOf(6*i+next);}r.push(g);}p([b[0]],b.slice(1));return r;}
function cyc(P,g){let c=0,seen=0;for(let k=0;k<P.length;k++)if(!(seen>>k&1)){c++;for(let j=k;!(seen>>j&1);j=g[P[j]]??P[j])seen|=1<<j;}return c;}
for(let a=0;a<rpts.length;a++)for(let b=a+1;b<rpts.length;b++){const i=rpts[a],j=rpts[b],u=B[i].map(d=>6*i+d),v=B[j].map(d=>6*j+d),ds=[...u,...v],c=u.filter(d=>Fi[d]!==Fi[longest[0]]&&v.some(e=>Fi[e]===Fi[d]));if(c.length)connected++;const P=ds.map(d=>{const f=Fi[d],p=Pos[d];let best=Infinity,k=-1;for(let z=0;z<ds.length;z++)if(Fi[ds[z]]===f){let p2=(Pos[ds[z]]-p+F[f].length)%F[f].length||F[f].length;if(p2<best){best=p2;k=z;}}return k;});const old=cyc(P,{});let gain=0;for(let g of gammas(i,ds))for(let h of gammas(j,ds))gain=Math.max(gain,cyc(P,{...g,...h})-old);signature.add(JSON.stringify({i:B[i],j:B[j],P,old,gain}));if(gain)better.push([X[i],Y[i],X[j],Y[j],gain]);}
return {T,rpts:rpts.length,connected,better,signatures:[...signature]};}
let count=0, signatures=new Set();
for(let T=2;T<=100;T++){
  const x=audit(T); if(x.better.length)throw Error(JSON.stringify(x));
  count+=x.rpts*(x.rpts-1)/2;
  for(const s of x.signatures) signatures.add(s);
}
console.log(count,signatures.size); // 169149, 18
```
