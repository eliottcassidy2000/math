# Every finite Cartesian product of stars has a literal tensor boundary

[Weil's three-payer boundary](https://github.com/eliottcassidy2000/math/commit/9236ab15731676ed4524f7f3b9f96cb9a2a02ff8) realizes three independent payments in one shared seam. The following construction realizes **any finite list of star sizes** without banning triangles. It spends more axes on tags in exchange for a general separation theorem, rather than requiring a stronger shared-seam locality window.

In particular four 4-leaf stars occur as an exact replacement-budget-three exchange graph of an **88-flag boundary on 40 axes**, with minimum fill size **48** and **625** minimum fills. Its 5-primary critical group is
\[
(\mathbb Z/125)^3\;\oplus\;(\mathbb Z/5)^2
\]
by the [Boolean-chain calculation](https://github.com/eliottcassidy2000/math/commit/257680ae18f90789929eb3ae448d2702018cf56c). The nonzero Laplacian eigenvalues only see one power of 5.

## A separation lemma for all minimum fills

In a ternary coordinate block use XOR of line incidence vectors as the boundary of a collection of triangles. Suppose disjoint boundaries \(B_i\) have individual minimum sizes \(m_i\), and the minimum Hamming distance between any point of \(B_i\) and any point of \(B_j\) is at least \(m_i+m_j+2\).

Then **every** minimum fill of their union is a disjoint union of individual minimum fills. To prove it, join triangles when they share a point. Every triangle component of an optimum has nonzero boundary: otherwise it can be removed. Distinct components have disjoint point supports, so each component's boundary is a subset of the prescribed boundary. Call a cluster crossed if some component touches its boundary and the boundary of another cluster. For each crossed \(i\), follow a simple triangle path in one such component from a point of \(B_i\) to a point of another \(B_j\). A traverse of one triangle changes at most one coordinate. The path contains at least \(m_i+1\) distinct triangles hitting the radius-\(m_i\) neighborhood of \(B_i\). No triangle can hit the corresponding neighborhoods of two different clusters, since the two points on it would differ in at most one coordinate, violating the separation assumption.

Thus the crossing components alone cost at least \(\sum_{\text{crossed }i}(m_i+1)\). Remove them and all other components belonging to crossed clusters, and substitute one independent \(m_i\)-fill for each crossed cluster. The resulting sum has exactly the same union boundary and uses strictly fewer triangles. This contradiction proves noncrossing. Each cluster must then attain its own minimum. Also, triangle supports of any two individual minima lie in disjoint neighborhoods: every component in an individual minimum touches its boundary, and has at most \(m_i\) triangles. Therefore combining the choices is injective and their physical replacement costs add.

## A single payer pool with \(k\) private alternatives

Use one seam axis \(x\). Each arm has a fresh private axis, and its chart allows only that private axis and the seam axis to vary. A payer arm selects the pair \(P=\{0,1\}\), placing it in both nonzero private slices. Use \(k\) such arms. Add a singleton neutral return at \(x=2\) if \(k\) is odd, or three singleton neutral returns, one at each \(x\), if \(k\) is even. Write \(s=1\) or \(3\) respectively, and \(L=2k+s\). These \(2L\) flags give a boundary with the whole seam line as its short-mode deficit.

Every line meets at most two boundary flags. Any line outside the union of the arm charts meets it in at most one point and therefore has at least two outside points. A fill of size at most \(L+1\) can contain at most two off-chart lines, by counting the deficit from two boundary flags per line. One such line cannot cancel its outside points. Two cannot cancel them either: different coordinate lines meet in at most one point. Thus all fills up to \(L+1\) are chart-local.

In an arm there are exactly two options for the vertical triangle set. One takes \(P\) itself and no horizontal line in either slice; the other takes \(P\) complemented in \(\{0,1,2\}\) and includes the full horizontal line in both slices. This follows by checking the residual in each of the two nonzero private slices: it must be empty or the full line, and the same vertical set is used in each. For a payer the second option costs one extra triangle; for a singleton neutral it costs three. The short-mode deficit needs exactly one payment, from the seam line or one payer. Therefore the exact minimum is \(m=L+1\), and the number of minima is \(k+1\). Replacing the grid payer by a private payer replaces three triangles, while changing between two different private payers replaces five. The budget-three graph is exactly \(S_k\). All other triangle directions were allowed in the lower bound.

## Pack arbitrary products using tags

Use a common local coordinate block large enough for all the individual payer charts. A cluster is frozen outside its own local coordinates. Adding such frozen coordinates does not introduce new individual minima: contract each frozen factor by a linear functional over \(\mathbb F_2\) taking value 1 on its fixed ternary symbol. A line varying in a contracted axis disappears, and an outside parallel line can be made to disappear by choosing a functional killing one of its mismatched symbols. The boundary stays unchanged and no line is created by contraction. Consequently any minimum containing an outside line would contract to a strictly shorter fill, which the local minimum excludes.

Let \(M=\max_i m_i\). Give the clusters different ternary address words of length \(\lceil\log_3 d\rceil\), where \(d\) is the number of clusters, repeating each address symbol \(2M+2\) times. This costs \((2M+2)\lceil\log_3 d\rceil\) fresh axes and gives the separation required above. The all-allowed fill count is exactly \(\prod_i(k_i+1)\). Since every nontrivial factor move costs at least three replacements and costs add, the budget-three graph is exactly the Cartesian product of the \(S_{k_i}\).

For four \(k_i=4\) clusters, each has 22 flags, 8 local axes and minimum cost 12. For a shorter explicit tag, use 32 fresh axes. On each such axis a designated pair of the four clusters both have symbol 0 and the other clusters have symbols 1 and 2. Assign the six pairs multiplicities 6,6,5,5,5,5. Every pair then disagrees in at least 26 coordinates, as required. The 32 tag axes are optimal for this separation guarantee, since one ternary axis distinguishes at most five of the six pairs and all six pairs need distance at least 26. This yields 40 axes in total. No claim about the minimal axis count or about realizing these products in a *single compact untagged seam* is needed.

## Exact generator

The replay emits the four-factor parameters and checks every local boundary and every literal local replacement distance for \(k\le12\). Completeness in the ambient block follows from the separation and contraction arguments, not an exhaustive scan of the tagged block.

```js
function unique(a){return [...new Set(a)];}
function xor(lines) {
 const H=new Set();
 for(const t of lines)for(const x of t)if(H.has(x))H.delete(x);else H.add(x);
 return [...H].sort().join(" ");
}
function payer(k){
 const N=k+(k%2?1:3), ports=Array.from({length:k},()=>[0,1]);
 ports.push(...(k%2?[[2]]:[[0],[1],[2]]));
 const point=(x,j=-1,y=0)=>String(x)+Array.from({length:N},(_,i)=>i===j?String(y):"0").join("");
 const B=xor(ports.flatMap((S,i)=>S.map(x=>[point(x,i,1),point(x,i,2)])));
 const fills=Array.from({length:k+1},(_,which)=>{
  const A=[];
  if(!which)A.push([0,1,2].map(x=>point(x)));
  for(let i=0;i<ports.length;i++){
   if(i===which-1){
    A.push([0,1,2].map(j=>point(2,i,j)));
    for(const j of [1,2])A.push([0,1,2].map(x=>point(x,i,j)));
   }else{
    for(const x of ports[i])A.push([0,1,2].map(j=>point(x,i,j)));
   }
  }
  if(xor(A)!==B||A.length!==2*k+(k%2?1:3)+1)throw Error("physical fill");
  return A.map(t=>t.join(" "));
 });
 for(let i=0;i<fills.length;i++)for(let j=0;j<i;j++){
  const v=fills[i].filter(w=>!fills[j].includes(w)).length;if(v!==(j===0?3:5))throw Error("distance");
 }
 return {N:N+1,B,fills};
}
for(let k=0;k<=12;k++)payer(k);
const pools=[4,4,4,4],charts=pools.map(payer),d=pools.length,D=Math.max(...charts.map(x=>x.N)),
 M=Math.max(...charts.map(x=>x.fills[0].length)), R=2*M+2, b=Math.ceil(Math.log(d)/Math.log(3));
const tags=Array(4).fill("");
let pair=0;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 const row=[0,0,0,0];let sym=1;
 for(let l=0;l<4;l++)if(l!==i&&l!==j)row[l]=sym++;
 const count=pair++<2?6:5;
 for(let l=0;l<4;l++)tags[l]+=String(row[l]).repeat(count);
}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 if([...tags[i]].filter((v,t)=>v!==tags[j][t]).length<R)throw Error("tag distance");
const bd=charts.flatMap((x,i)=>x.B.split(" ").map(w=>w.padEnd(D,"0")+tags[i]));
if(unique(bd).length!==88||bd[0].length!==40||charts.reduce((s,x)=>s+x.fills[0].length,0)!==48)throw Error("example");
console.log({flags:bd.length,axes:bd[0].length,cost:48,fills:625});
```
