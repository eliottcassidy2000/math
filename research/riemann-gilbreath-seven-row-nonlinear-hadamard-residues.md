# A nonlinear saving that repeats every sixteen distances

For either fixed eight-address, seven-row Gilbreath startup bank, use the uniform model in [the nonlinear sidecar replay](https://github.com/eliottcassidy2000/abstract-structures/blob/718fd445deef2609a477e805f37559c1f73b18fc/abstract-concepts/gilbreath-seven-color-sidecar-exact-nonlinear-report-budgets.md): every translated pair with a forbidden difference must be separated by at least d. The report cost for arbitrary fixed Boolean reports is exactly the shortest length of any binary code of size 32 and distance d, not necessarily a linear code. The size-32 clique gives the lower bound; on the other side the five clean XORs give a 32-coloring, and an encoding of its colors by any such code gives the reports. This applies to both banks, not to a decoder that only separates one known clean input.

In particular, if d=16q+r with q≥0 and 7≤r≤16, the exact cost is 31q plus the following:

| r | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Nonlinear reports | 15 | 16 | **19** | **20** | 23 | 24 | 27 | 28 | 30 | 31 |

Thus there are infinitely many nonlinear savings of one transmission relative to the [XOR-only formula](https://github.com/eliottcassidy2000/math/blob/73196435ecf447054c71bcf1e3709cd94be64cce/research/riemann-gilbreath-seven-row-all-distances-same-code-length.md), at distance congruent to **9 or 10 modulo 16**. The bits read remain the same.

## Bounds and construction

Across all 496 pairs among 32 codewords, a column contributes at most 16×16=256 to the sum of distances. Thus length at least ceil(31d/16) is necessary. Appending one overall parity coordinate to an odd-distance code raises its minimum distance by at least one, so the even-distance lower bound minus one applies at the preceding odd distance. These bounds give every entry in the table.

The even base cases 8,12,14,16 have the linear constructions already given in the XOR note. For distance 10, use the twenty rows of the order-20 Paley Hadamard array and their negatives; select any 32. Different non-antipodal rows are orthogonal and hence differ in ten positions; antipodal rows differ in all twenty. The order-20 array consists of a first all-one row and then, for each i in F19, a row beginning with 1 and having entries -1 if j=i and the quadratic character of i-j otherwise. The following finite check verifies all Gram products, so no conjecture on Hadamard orders is used. Puncturing an even base code gives the preceding odd case. For arbitrary q, concatenate q copies of the distance-16 simplex encoder on the same five-bit word. It adds exactly 16 to each pairwise distance and 31 to the length per copy, matching the lower bound.

This gives exact nonlinear values on ten residue classes, not on all positive distances; it concerns the fixed observer and does not assert a prime-gap theorem.

```js
const squares=new Set(Array.from({length:9},(_,i)=>(i+1)**2%19));
const H=[Array(20).fill(1),...Array.from({length:19},(_,i)=>[1,...Array.from({length:19},(_,j)=>i===j?-1:squares.has((i-j+19)%19)?1:-1)])];
for(let i=0;i<20;i++)for(let j=0;j<20;j++){
 const dot=H[i].reduce((s,x,k)=>s+x*H[j][k],0);
 if(dot!==(i===j?20:0))throw Error("non-Hadamard Gram matrix");
}
const C=H.concat(H.map(r=>r.map(x=>-x))).slice(0,32);
for(const [len,d] of [[19,9],[20,10]])for(let i=0;i<32;i++)for(let j=0;j<i;j++)
 if(C[i].slice(0,len).filter((x,k)=>x!==C[j][k]).length<d)throw Error("bad codebook");
```
