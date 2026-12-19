# The exact nonlinear packet cost at every distance for the seven-row Gilbreath sidecar

For both arithmetic models on the [fixed eight-address sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/718fd445deef2609a477e805f37559c1f73b18fc/abstract-concepts/gilbreath-seven-color-sidecar-exact-nonlinear-report-budgets.md), let L(d) be the least number of fixed Boolean reports that separate every translated forbidden input pair by Hamming distance at least d. This is a uniform packet condition, not recognition of a single known reference. The exact answer is

- L(1),…,L(6) = 5, 6, 9, 10, 12, 13.
- For d ≥ 7, set e to d rounded up to an even integer. Then **L(d) = ceil(31e/16) − (e−d)**.

In particular L(d+16)=L(d)+31 for d≥7. Compared with the [exact XOR-only cost](https://github.com/eliottcassidy2000/math/blob/73196435ecf447054c71bcf1e3709cd94be64cce/research/riemann-gilbreath-seven-row-all-distances-same-code-length.md), arbitrary Boolean reports save **two** at distances 17 and 18 and at their successive increments by 16. The distance-18 example uses 35 reports, not 37. There is no change to the physical addresses. This concerns a finite Gilbreath observation model, not the conjecture.

## Reduction and lower bound

The verified 32-clique of forbidden pair differences needs 32 distinct codewords of distance d. Conversely the verified five clean reports give 32 labels, and any 32-word binary code encodes them. Thus the packet problem equals the shortest length of a binary code with 32 words and distance d, with no linearity condition.

Each column contributes at most 16·16 = 256 to the sum of pair distances. With 496 pairs we have length at least ceil(31d/16). For d odd, appending overall parity raises distance to at least d+1, giving the bound ceil(31(d+1)/16)−1. The first six values use the sharper packing arguments and shortened codes in the linked note.

## Matching constructions for all d ≥ 7

Concatenate blocks on the same 32 labels; length and guaranteed distance add. The binary simplex block evaluating each five-bit label against the 31 nonzero columns has distance 16. Handle even e first:

- For residues 8, 10, 12, 14 modulo 16, the base lengths are 16, 20, 24, 28. Distance 8 comes from the 16 columns whose first bit is one; distance 10 uses rows and negatives of the order-20 Paley Hadamard matrix. Distances 12 and 14 come from deleting the seven or three nonzero columns of a dimension-three or dimension-two subspace from a simplex block. A nonzero functional removes at most four or two ones, respectively.
- For residues 2, 4, 6 use base distances 18, 20, 22 with lengths 35, 39, 43. Normalize the first coordinate of each row of a Hadamard matrix of order 36, 40, or 44 to +1, then delete that coordinate and keep any 32 rows. Normalization preserves orthogonality; deleting the common coordinate preserves pair distance. The orders are realized by Paley II at 17, the tensor product of orders 20 and 2, and Paley I at 43; see [Paley’s construction](https://doi.org/10.1002/sapm1933121311).
- For residue zero use only simplex blocks.

These bases cover every even e≥8. Add intact simplex blocks as needed. For odd d, delete one arbitrary coordinate of the code for e=d+1. The construction meets the bound in every case.

## Codebook replay (checks distances 7–100)

```js
console.log((()=>{

const V=Array.from({length:32},(_,i)=>i);
const par=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const evaluation=cols=>V.map(x=>cols.map(y=>par(x&y)));
function chi(q){const s=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q));return t=>{t=(t+q)%q;return t===0?0:s.has(t)?1:-1;};}
function paleyI(q){const X=chi(q);return Array.from({length:q+1},(_,i)=>Array.from({length:q+1},(_,j)=>!i?1:!j?-1:i===j?1:X(i-j)));}
function paleyII(q){
 const X=chi(q),m=q+1,C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?0:!i||!j?1:X(i-j)));
 const U=C.map((row,i)=>row.map((v,j)=>v+Number(i===j))), W=C.map((row,i)=>row.map((v,j)=>v-Number(i===j)));
 return [...U.map((r,i)=>[...r,...W[i]]),...W.map((r,i)=>[...r,...U[i].map(t=>-t)])];
}
const tensor2=H=>[...H.map(r=>[...r,...r]),...H.map(r=>[...r,...r.map(t=>-t)])];
const binary=row=>row.map(v=>Number(v===-1));
function full(H){return [...H,...H.map(r=>r.map(t=>-t))].slice(0,32).map(binary);}
function short(H){return H.slice(0,32).map(r=>binary(r.slice(1).map(t=>t*r[0])));}
const simple=evaluation(V.slice(1));
const small={
  8:evaluation(V.filter(x=>x&1)),10:full(paleyI(19)),
  12:evaluation(V.slice(8)),14:evaluation(V.slice(4)),
  18:short(paleyII(17)),20:short(tensor2(paleyI(19))),22:short(paleyI(43))
};
function code(d){
 let even=d+(d&1),k=(even/16)|0,r=even%16;
 if(r===2||r===4||r===6){k--;r+=16;}
 return V.map((_,i)=>{
  const x=[...Array(k).fill(simple[i]).flat(),...(r?small[r][i]:[])];
  if(d&1)x.pop();return x;
 });
}
function check(C){let m=Infinity;for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)m=Math.min(m,C[i].reduce((w,b,k)=>w+Number(b!==C[j][k]),0));return m;}
for(let d=7;d<=100;d++){
 const C=code(d),e=d+(d&1),want=Math.ceil(31*e/16)-(d&1);
 if(C.length!==32||C.some(x=>x.length!==want)||check(C)<d)throw Error("distance "+d);
}

return Array.from({length:16},(_,i)=>[i+7,code(i+7)[0].length,check(code(i+7))]);
})());
```
