# Dyadic multi-depth banks attain the even-distance degree bound

Fix one residue chain of a certified {0,2} row. Divide by two. With unknown cells 1,…,r and known zeros at sites 0 and r+1, put n=r+1; identify the two zeros as one ground vertex without identifying their physical reads. Depths s,2s,4s,… with s dyadic supply endpoint XORs at coordinate strides 1,2,4,… respectively. Retaining a bank of physical reads gives a binary cut code: its minimum distance is the edge connectivity of that multigraph. As in the [two-depth distance-three result](https://github.com/eliottcassidy2000/math/blob/6abdf6e846cc9105851d049b60cafe81f0dd876c/research/gilbreath-two-depth-physical-bank-one-lie-exact.md), no rereads are allowed. Distance d permits any L wrong answers and e flagged erasures with 2L+e<d.

## Exact distance four

With strides 1,2,4, the exact minimum read count for distance four is **2(r+1)** when r≥5. For r=4 it is **11**, and for r≤3 distance four is impossible. Thus the next depth repairs one wrong answer plus one erasure, but cannot repair two wrong answers.

Keep the stride-one cycle (sites 0,…,n with ends identified). In the representatives 0,…,n−1, each parity class has at least three sites for n≥6. In each class make a cycle by taking every other member in increasing order and the remaining members in decreasing order. Its physical edges have length two or four. These two disjoint cycles form a second 2-regular bank, with no common physical read with the first. If a cut splits either parity cycle, it crosses at least two of those edges plus two on the first cycle. If it splits neither, the two parity classes are the two shores; the alternating first cycle contributes at least n−1 edges. Thus the bank has connectivity at least four. It uses 2n edges, and degree at least four on every vertex is necessary, by singleton (or complementary) cuts.

At r=4 the full bank has eleven edges; the ground has degree six and each other vertex has degree four. Every edge is incident to a nonground vertex, so no edge can be removed. A shore away from the ground of size two or three crosses at least 4|S|−2 binom(|S|,2)≥6 since edges among nonground vertices are simple; the all-nonground shore crosses six. The singleton cuts are four. For r≤3, any stride-four read is either unavailable or a loop at the ground, so distance four fails. For every n≥5 the full three-depth bank has distance at most four by the nonground vertex at site one.

## An exact even-distance family

Let m≥1 and use the 2m+1 strides 1,2,4,…,4^m. Assume n≥3·2·4^(m−1). Then there is a distance-(2m+2) bank with exactly **(m+1)n** reads, the degree lower bound. This is also the highest distance available with the given depths: site one has only two stride-one reads and at most one read at each larger stride.

In addition to the stride-one cycle use m 2-regular banks. In bank j partition the representatives by residues modulo b_j=2·4^(j−1). Each residue class has at least three sites, and make its cycle by odd-order ascent and even-order descent as above, using strides b_j and 2b_j. The banks are disjoint in their physical stride menus. If a cut splits a class at the largest b_m, it splits a class at every smaller b_j, so every one of the m+1 banks contributes at least two edges. Otherwise let h be the first index whose classes are all monochromatic. The first h−1 residue banks contribute at least two each. The coloring on the ordinary representative line is now periodic mod b_h, with a nonconstant period. Each complete period of b_h consecutive physical stride-one edges on that line crosses at least twice. There are at least floor((n−1)/b_h)≥3·4^(m−h)−1≥m−h+2 complete periods, giving the missing 2(m−h+2) crossings. Thus every cut meets at least 2m+2 reads.

The cycles are named physical XOR ports, not extra integer comparison marks. The bound requires certified binary inputs, and the multi-depth size condition is sufficient, not claimed sharp.

## Replay

```js
function bank(n,m){
 const edges=[];
 for(let i=0;i<n;i++)edges.push([i,i+1]);
 for(let j=1;j<=m;j++){
  const b=2*4**(j-1);
  for(let u=0;u<b;u++){
   const I=[];for(let i=u;i<n;i+=b)I.push(i);
   const C=I.filter((_,i)=>i%2===0).concat(I.filter((_,i)=>i%2).reverse());
   for(let i=0;i<C.length;i++)edges.push([C[i],C[(i+1)%C.length]]);
  }
 }
 if(edges.length!==(m+1)*n)throw Error("count");
 const E=edges.map(([a,b])=>[Math.min(a,b),Math.max(a,b)]);
 if(new Set(E.map(a=>a.join())).size!==E.length||
    E.some(([a,b])=>!Number.isInteger(Math.log2(b-a))||b>n))throw Error("physical menu");
 return E.map(([a,b])=>[a,b%n]);
}
function mincut(E,n){let v=Infinity;for(let z=2;z<1<<n;z+=2){
 let k=0;for(const [a,b] of E)k+=((z>>a)^(z>>b))&1;v=Math.min(v,k);
}return v;}
let count=0;
for(let n=6;n<=16;n++){if(mincut(bank(n,1),n)!==4)throw Error("mincut");count++;}
for(let m=1;m<=5;m++)for(let n=3*2*4**(m-1);n<3*2*4**(m-1)+20;n++){bank(n,m);count++;}
const small=[];
for(const d of [1,2,4])for(let i=0;i+d<=5;i++)small.push([i,(i+d)%5]);
if(small.length!==11||mincut(small,5)!==4||
 small.some((_,i)=>mincut(small.filter((_,j)=>i!==j),5)>=4))throw Error("exception");
console.log(count);
```
