# Complete symmetry classification of the optimal sixteen-layer ternary bank

Its full layer relabeling group is **exactly one of 1, C₅ or C₁₃**, and all occur. This is a classification of possible symmetry groups, not of individual optimal banks. The cyclic cases are the explicit [fivefold](https://github.com/eliottcassidy2000/math/blob/0dcdf247b61a599945d5c1d3cbda6a48c43d8a6e/research/euclid-recaman-sixteen-layer-fivefold-optimal-circulation.md) and [thirteenfold](https://github.com/eliottcassidy2000/math/blob/c3773d5d62b1d6061a6bc1f696c234d79e57fbcb/research/riemann-recaman-sixteen-layer-thirteenfold-optimal-circulation.md) optima. The original [120-address certificate](https://github.com/eliottcassidy2000/math/blob/449f9a740861d13abc5002c0f1433c9250011c4f/research/riemann-recaman-ternary-sixteen-layer-optimal-circulation.md) is in fact fully asymmetric.

A relabeling acts faithfully on the rank-five address space: the signed edge columns span, and their projective marks are pairwise distinct. A linear action fixing them all fixes every unordered edge and hence all vertices. Since exactly one projective line is absent, the group embeds in its stabilizer in GL₅(F₃). This stabilizer has order 2·3⁴·|GL₄(F₃)|, with primes 2,3,5,13 and with 5 and 13 occurring just once.

**No involution.** Write a,b for the dimensions of its plus and minus eigenspaces; a+b=5. Let k be the number of exchanged vertex pairs and f=16−2k. There are binom(f,2) occupied plus lines (edges with both vertices fixed) and k occupied minus lines (edges whose two vertices swap). With P(d)=(3^d−1)/2 these counts are P(a),P(b) except that one is reduced by one, according to the sign of the missing line. For nontrivial k≤8, b must be 1 or 2. If b=1 only k=1 is nontrivial, but then the plus count would need to be 91 rather than 39. If b=2, k is 3 or 4. For k=3 the plus count would need to be 45 rather than 13, and for k=4 it would need to be 28 rather than 12. All fail.

**No order 3.** The linear action is nontrivial unipotent with block sizes at most 3. Fixed-space dimension 2,3 or 4 gives 3,12 or 39 occupied fixed lines. Vertex fixed counts 1,4,7,10 or 13 give 0,6,21,45 or 78 fixed edges. These are disjoint as an odd-order permutation cannot swap the endpoints of a fixed edge.

By Cauchy's theorem only orders 1,5,13,65 remain. A group of order 65 is cyclic (both Sylow counts force normality). But a linear element of order 65 over F₃ needs either a single primitive-order-65 eigenvalue of degree 12, or separate blocks of degrees at least ord₅(3)=4 and ord₁₃(3)=3. Both exceed dimension five. This excludes 65.

**An asymmetric optimum.** For the original certificate, every incident star has a different signature consisting of (1) the count of dependent triples, (2) the count of signed triples summing to zero using arcs oriented out from the vertex, (3) the sorted list of its intersections with all 121 hyperplanes. Coordinate changes preserve all three entries, so every vertex is fixed. In fact the first two entries alone already single out more than three vertices, which suffices by the order restriction: a five-cycle type on 16 vertices in this model fixes exactly one vertex, and a thirteen-cycle type fixes three. The replay verifies the stronger pairwise distinction of all sixteen full signatures.

```js
const data={W:[191,153,19,12,10,44,69,58,125,115,95,18,167,213,202,181,1,100,22,82,7,142,72,242,98,138,32,56,230,104,240,60,151,201,141,231,171,107,146,234,216,84,199,101,229,190,14,235,179,42,135,144,27,3,71,53,214,62,132,78,174,193,154,225,131,52,166,128,93,140,38,210,79,237,87,91,4,47,97,23,239,197,59,130,57,21,236,55,90,162,219,170,70,83,160,110,111,112,113,43,40,26,218,241,74,188,46,220,145,158,215,169,211,227,102,106,206,51,63,183]};

const pw=[1,3,9,27,81];
const add=(a,b)=>pw.reduce((s,k)=>s+(Math.floor(a/k)+Math.floor(b/k))%3*k,0);
const neg=a=>pw.reduce((s,k)=>s+(3-Math.floor(a/k)%3)%3*k,0);
const det3=(a,b,c)=>{const cand=new Set([0,a,neg(a),b,neg(b),add(a,b),add(a,neg(b)),add(neg(a),b),add(neg(a),neg(b))]);return !cand.has(c)};
const M=Array.from({length:16},()=>Array(16).fill(0));let k=0;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){M[i][j]=data.W[k++];M[j][i]=neg(M[i][j])}
function sig(x){
const ar=M[x].filter(y=>y);let tr=0, sg=0; const hs=[];
for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)for(let c=b+1;c<15;c++){if(!det3(ar[a],ar[b],ar[c]))tr++;if(add(add(ar[a],ar[b]),ar[c])===0)sg++;}
for(let a=1;a<243;a++)if(a<neg(a)){let q=0;for(const b of ar){if(pw.reduce((s,k)=>s+(Math.floor(a/k)%3)*(Math.floor(b/k)%3),0)%3===0)q++;}hs.push(q)}
return [tr,sg,hs.sort((a,b)=>a-b).join(",")].join(":");
}

const signatures=Array.from({length:16},(_,i)=>sig(i));
if(new Set(signatures).size!==16)throw Error("repeated signature");
console.log("all 16 stars distinguished");
```

All three allowed symmetry groups maintain the same optimal 100-generator readout. This supplies both cyclic-only and asymmetric examples in the **matching-code** model; it does not identify either with the separate rank-six seven-probe tensor target or the ordinary automorphism-tower reset.
