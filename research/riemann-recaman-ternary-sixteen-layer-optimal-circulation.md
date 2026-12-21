# The sixteen-layer ternary matching bank has exact capacity 100

This fills the near-saturated case left open in [Lagrange's small-field table](https://github.com/eliottcassidy2000/math/blob/c5e6342f57db5c8ec87b88c3de8c565331fb8460/research/lagrange-recaman-two-erasure-small-field-capacities.md) and the [ternary parabola atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2928b03c35b0d667aa3e7bd014995e5cff729420/abstract-concepts/recaman-ternary-two-erasure-optimal-parabola-circulations.md).

K₁₆ has 120 matching edges and cycle rank 105. Two erasures are repairable precisely when the chosen correction subspace projects onto the two erased coordinates for every pair. Its coordinate columns must therefore be nonzero and pairwise distinct up to scale. Over F₃ dimension four gives only 40 projective directions; dimension five gives 121, so 100 generators is an upper bound. The following balanced columns use 120 different directions, proving that bound is achieved. They span dimension five automatically: 120 directions cannot lie in dimension four. Quotient the cycle space by these rows; a correction vector can erase any two specified coordinates without changing the quotient. Degree decoding remains valid since the ambient translation group has order 3^100.

The search used signed permutations of projective representatives, preserving the distinctness requirement identically. The objective was the number of nonzero scalar entries in the vertex divergences, with swaps or sign flips updating only affected vertices. The explicit certificate, not the search, proves exactness.

## Replay

Encode each column as the integer whose **least significant** ternary digit is coordinate zero. Edges are ordered lexicographically by (a,b), a<b.

```js
const W=[191,153,19,12,10,44,69,58,125,115,95,18,167,213,202,181,1,100,22,82,7,142,72,242,98,138,32,56,230,104,240,60,151,201,141,231,171,107,146,234,216,84,199,101,229,190,14,235,179,42,135,144,27,3,71,53,214,62,132,78,174,193,154,225,131,52,166,128,93,140,38,210,79,237,87,91,4,47,97,23,239,197,59,130,57,21,236,55,90,162,219,170,70,83,160,110,111,112,113,43,40,26,218,241,74,188,46,220,145,158,215,169,211,227,102,106,206,51,63,183];
const h=16,s=5;
const diverg=Array.from({length:h},()=>Array(s).fill(0));
const addresses=new Set();
let e=0;
for(let a=0;a<h;a++) for(let b=a+1;b<h;b++){
 const word=W[e++];
 const col=Array.from({length:s},(_,k)=>Math.floor(word/3**k)%3);
 const first=col.find(x=>x!==0);
 if(first===undefined) throw Error("zero column");
 const addr=col.map(x=>x*first%3).join("");
 if(addresses.has(addr)) throw Error("repeated projective address");
 addresses.add(addr);
 for(let k=0;k<s;k++){diverg[a][k]+=col[k];diverg[b][k]-=col[k];}
}
if(W.length!==120 || addresses.size!==120 || diverg.flat().some(x=>x%3))
 throw Error("invalid certificate");
console.log("120 different addresses, all balanced; rank 105−5=100");
```

This proves the matching-only readout capacity, not a mechanism for updating a counter by ordinary group Aut. With the other certified cases, the ternary projective bound is now sharp for every layer count from 9 through 16.
