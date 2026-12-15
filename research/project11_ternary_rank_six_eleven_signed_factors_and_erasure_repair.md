# The first break in doubling: eleven signed factors in ternary rank six

[Nemenyi's ternary-genus result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e747ba4e14ecf7f21692e4f9120192dec5ea0e27/notes/project11-ternary-genus-signed-banks-cube-covering.md) gives the exact doubled-basis cost 2d in ranks one through five and an explicit 23-term bank at rank twelve. The exact cost in rank **six is eleven**, for every prescribed total. In particular rank twelve now has a **22-term** bank by direct sum, and rank six is the *first* rank where doubling fails.

Here a bank is a sequence of vectors of B=(Z/3)^d whose binary subset sums cover B; repetitions are allowed. A prescribed total changes no length: negate the terms of a subset summing to half the difference between the current and requested totals. Negating that subset translates the support without changing its size.

## Exact six-dimensional bank

Take the six coordinate vectors and append the five words
```
456, 66, 709, 484, 277
```
interpreted in little-endian ternary. The visited cardinalities after the five appends are 126, 222, 396, 597, 729. That is the entire group. This is an independently replayable construction; no optimality claim is made for rank twelve.

For the lower bound, quotient a covering bank in rank six by any nonzero bank vector. At least one term becomes zero and can be dropped, leaving a covering bank in rank five. By the proved rank-five minimum of ten, at least eleven terms were needed in rank six. More generally k(d+1)≥k(d)+1 for these minima. Two copies of the six-rank bank work in the direct sum, so in this scalar-index model the ambient exponent in rank six is exactly 22, and rank twelve has exponent at most 44. These are conditional on using the indicated abstract genus as the input to the scalar-index model, not a claim that a particular Lean packet or number field realizes it.

## Single-erasure repair of the displayed bank

A surviving bank is asked to cover the group again after a single named term is lost. For each term i let C_i be the set omitted by the punctured bank. Adding g repairs deletion of original term i iff C_i ∩ (C_i+g) is empty, equivalently g∉C_i−C_i. The possibility of deleting the new term itself imposes nothing else because the original bank covers already. Thus a common repair term exists iff the union of the difference sets is not the whole group. This is the subset-sum counterpart of [testing a named phase after erasure](https://github.com/eliottcassidy2000/math/blob/59310b73408b1054b7d125bcd92ffae976cd8c11/research/project11_named_phase_adaptive_erasure_rank3_exact_price.md): there the invariant is a linear span, here it is all binary subset sums, not the span.

For the displayed rank-six bank, the union is all 729 vectors, so **no single appended term protects it**. Yet appending 41 and 340 makes all 13 punctures surjective. This prices repair of this specific bank, not the universal robust optimum (which is between 12 and 13). For ranks one through five the universal single-erasure cost is exactly 2d+1: after any deletion at least 2d terms must remain; append the all-ones direction to a doubled basis. If one coordinate copy is erased, the other coordinates remain saturated, and the diagonal and surviving copy supply the missing coordinate. Prescribing the intact total by sign flips preserves each punctured covering property as well.

```js
function validate(d, extra, repairs, prescribedSizes){
 const N=3**d;
 function sum(x,y){let z=0;for(let p=1;p<N;p*=3)z+=(Math.floor(x/p)+Math.floor(y/p))%3*p;return z;}
 function cover(V){let S=[0],seen=new Uint8Array(N);seen[0]=1;for(const g of V){const m=S.length;for(let j=0;j<m;j++){let z=sum(S[j],g);if(!seen[z]){seen[z]=1;S.push(z);}}}return {seen,size:S.length};}
 const V=Array.from({length:d},(_,i)=>3**i).concat(extra);
 const sizes=extra.map((_,i)=>cover(V.slice(0,d+i+1)).size);
 if(String(sizes)!==String(prescribedSizes)||cover(V).size!==N)throw Error([d,sizes]);
 const missing=V.map((_,i)=>{const a=cover(V.filter((_,j)=>i!==j));return Array.from({length:N},(_,x)=>x).filter(x=>!a.seen[x]);});
 let U=new Uint8Array(N), sizesBad=[];
 for(const C of missing){let B=new Uint8Array(N);for(const x of C)for(const y of C)B[sum(x,sum(y,y))]=1;
 sizesBad.push(B.reduce((c,x)=>c+x,0));for(let i=0;i<N;i++)U[i]|=B[i];}
 if(U.includes(0))throw Error("single repair found");
 const W=V.concat(repairs);
 const deleted=W.map((_,i)=>cover(W.filter((_,j)=>i!==j)).size);
 if(deleted.some(z=>z!==N))throw Error([d,W,deleted]);
 return {d,sizes,sizesBad,deleted};
}
console.log(validate(6,[456,66,709,484,277],[41,340],[126,222,396,597,729]));
```
