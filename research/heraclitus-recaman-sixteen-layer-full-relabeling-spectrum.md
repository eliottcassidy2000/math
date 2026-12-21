# Exact symmetry spectrum of optimal sixteen-layer ternary readouts

The full layer-relabeling group of an optimal sixteen-layer ternary matching bank for two erasures is exactly one of **1, C₅, C₁₃**, and all three occur. This is the group that can permute the layers while making one simultaneous invertible linear coordinate change with signs on reversed edges. It is not the full automorphism group of the decoded tournament, nor a claim about a rank-six tensor or an ordinary-Aut reset.

An optimal bank has 120 distinct occupied lines in F₃⁵, out of 121 projective lines; see [Riemann's optimal board](https://github.com/eliottcassidy2000/math/blob/449f9a740861d13abc5002c0f1433c9250011c4f/research/riemann-recaman-ternary-sixteen-layer-optimal-circulation.md). Its relabeling group injects both in S₁₆ and GL₅(3): identity on layer vertices forces identity on the spanning signed columns, while identity on the columns forces identity on unordered edges and hence on vertices. For each relabeling the number of fixed occupied lines is the number of fixed unordered layer edges. The unique missing line is always fixed, so add one to the latter count to obtain the number of fixed projective points.

* **Order two is impossible.** If a nonidentity layer involution has s transpositions, it fixes binom(16−2s,2)+s unordered edges. For s=1,…,8 this gives 92,68,48,32,20,12,8,8. On the projective side a nonscalar involution has two eigenspaces of dimensions 1+4 or 2+3, giving respectively 40 or 16 occupied fixed lines after subtracting the missing line. Neither occurs. A scalar would fix all 120, also impossible.
* **Order three is impossible.** [Riemann's fixed-point argument](https://github.com/eliottcassidy2000/math/blob/c3773d5d62b1d6061a6bc1f696c234d79e57fbcb/research/riemann-recaman-sixteen-layer-thirteenfold-optimal-circulation.md): Jordan blocks have size at most three, so a nonidentity map has fixed space of dimension 2,3,4. This gives 3,12,39 occupied fixed lines. Layer three-cycles allow only 0,6,21,45,78 fixed edges.
* **Orders seven and eleven are impossible.** A nontrivial seventh root over F₃ requires a block of degree ord₇(3)=6, impossible in dimension five. A nontrivial eleventh root requires degree ord₁₁(3)=5, leaving no invariant F₃-line for the unique missing direction.
* Thus only primes five and thirteen can divide the group order, by Cauchy's theorem and the S₁₆ embedding. In GL₅(3) each occurs to valuation one, from 3⁴−1 or 3³−1 respectively. A group of order 65 is cyclic (the two Sylow counts are each one), but S₁₆ has no element of order 65. This proves the list.

[Euclid's fivefold construction](https://github.com/eliottcassidy2000/math/blob/0dcdf247b61a599945d5c1d3cbda6a48c43d8a6e/research/euclid-recaman-sixteen-layer-fivefold-optimal-circulation.md) and Riemann's thirteenfold board supply the nontrivial cases. No symmetry-group enumeration for either is necessary once the abstract spectrum is known. Their respective layer cycle patterns are forced: order five has a 4+1 representation and no fixed occupied direction, so its layer action fixes one vertex; order thirteen has a 3+2 representation and fixes three occupied lines, so it fixes three vertices.

## Asymmetric optimum: verify with a 16-row signature

Riemann's original 120-column optimum is asymmetric. For each vertex take the multiset of intersection counts of its 15 incident lines with each of the 121 projective hyperplanes. A simultaneous coordinate change only permutes the hyperplanes, and orientations do not change line incidences. The sixteen histograms are distinct, so a relabeling fixes each layer. The replay verifies the original balance, projective packing and the sixteen separating signatures.

```js
const W=[191,153,19,12,10,44,69,58,125,115,95,18,167,213,202,181,1,100,22,82,7,142,72,242,98,138,32,56,230,104,240,60,151,201,141,231,171,107,146,234,216,84,199,101,229,190,14,235,179,42,135,144,27,3,71,53,214,62,132,78,174,193,154,225,131,52,166,128,93,140,38,210,79,237,87,91,4,47,97,23,239,197,59,130,57,21,236,55,90,162,219,170,70,83,160,110,111,112,113,43,40,26,218,241,74,188,46,220,145,158,215,169,211,227,102,106,206,51,63,183];
const pw=[1,3,9,27,81],digits=a=>pw.map(k=>Math.floor(a/k)%3);
const dig=Array.from({length:243},(_,a)=>digits(a));
const dot=(a,b)=>dig[a].reduce((s,x,i)=>s+x*dig[b][i],0)%3;
const neg=a=>dig[a].reduce((s,x,i)=>s+((3-x)%3)*pw[i],0);
const add=(a,b)=>dig[a].reduce((s,x,i)=>s+((x+dig[b][i])%3)*pw[i],0);
const reps=Array.from({length:242},(_,i)=>i+1).filter(a=>a<neg(a));
const star=Array.from({length:16},()=>[]);let z=0;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){let w=W[z++];star[i].push(w);star[j].push(neg(w));}
if(new Set(W.map(a=>Math.min(a,neg(a)))).size!==120||W.includes(0)||star.some(a=>a.reduce(add,0)!==0))throw Error("not valid");
const sig=star.map(ar=>{const b=Array(16).fill(0);for(const u of reps)b[ar.filter(v=>dot(u,v)===0).length]++;return b.join(",");});
if(new Set(sig).size!==16)throw Error("not separated");
console.log(sig);
```
