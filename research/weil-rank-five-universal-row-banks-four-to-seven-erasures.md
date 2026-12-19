# Exact universal integer row-bank sizes in rank five, from four to seven erasures

The [punctured-simplex result](https://github.com/eliottcassidy2000/math/blob/c750a5a688ad44be6361db5654dd5387f68bbe68/research/hardy-universal-integer-erasure-bank-punctured-simplex.md) asked whether an optimal binary bank for rank five and six erasures lifts over all primes. Yes: the same construction gives four consecutive optima, with just one binary nonexistence check needed.

| Erasures | Required distance | Minimum rows if 2 is tested | Same bank generates over Z |
|---|---:|---:|---|
| 4 | 5 | 13 | yes |
| 5 | 6 | 14 | yes |
| 6 | 7 | 15 | yes |
| 7 | 8 | 16 | yes |

Use the sixteen integer rows (1,x), x∈{0,1}^4, and delete any 7−e distinct rows. In any prime field, a nonzero affine functional on the cube is nonzero at least eight times: if a nonconstant coefficient is nonzero, pair vertices across its bit and at most one of each pair is zero; if all such coefficients are zero, the nonzero constant works everywhere. Therefore after punctures the distance is at least e+1 at every prime, and after any e more deletions the retained integer maximal minors have gcd one. That means generation of the whole lattice, not just full rational rank. It is the same physical integer array over every prime; CRT is not needed.

For distances 7 and 8, the usual binary Griesmer lower bound is 15 and 16. For distance 6 it is 13, but a binary [13,5,≥6] code cannot exist, as the replay below establishes. Shorter lengths are also impossible, by padding with zero coordinates. For distance 5, any length≤12 would yield a binary [13,5,≥6] code by padding to 12 and appending one overall parity bit. Thus the one nonexistence check closes both gaps.

## Short exhaustive lower certificate

A rank-five length-thirteen generator can be written [I|B] by selecting an information set and changing basis. Each row of B has eight bits and weight at least five. Two rows of B cannot be equal: their sum would have weight two. Choose one of minimum weight first and permute the eight nonsystematic positions to make it the initial segment of that weight. This loses no generality because rows can be permuted along with their systematic positions. Keep the remaining distinct rows in increasing bit-mask order. At extension, every new subset of chosen rows is the new row plus one old subset; the total weight is its B-part weight plus the number of rows in the subset. These are exactly the constraints used below. It finds no valid fifth row. Counts of accepted prefixes of lengths 1 to 5 in this normalization: 4, 70, 540, 1440, 0.

```js
const pc=n=>n?n%2+pc(n>>1):0;
function possible(N,D){
const L=N-5;
const counts=Array(6).fill(0);
const cand=Array.from({length:1<<L},(_,a)=>a).filter(a=>pc(a)>=D-1);
function visit(rows,words,options){
counts[rows.length]++;
if(rows.length===5)return rows;
for(let i=0;i<options.length;i++){
const a=options[i];
const q=words.map(([v,w])=>[v^a,w+1]);
if(!q.every(([v,w])=>pc(v)+w>=D))continue;
const r=visit([...rows,a],[...words,...q],options.slice(i+1));if(r)return r;
}return null;}
for(let w=D-1;w<=L;w++){
const a=(1<<w)-1;
const r=visit([a],[[0,0],[a,1]],cand.filter(b=>pc(b)>=w&&b!==a));
if(r)return {N,D,r,counts};
}return {N,D,r:null,counts};
}

const r=possible(13,6);
if(r.r!==null || r.counts.join()!=="0,4,70,540,1440,0") throw Error(JSON.stringify(r));
console.log(r);
```

This is an integer-lattice erasure result for synthesized rows, not Frobenius descent. The affine-cube upper bound and the punctured-simplex construction use related pairing proofs, but are optimal at different distances.
