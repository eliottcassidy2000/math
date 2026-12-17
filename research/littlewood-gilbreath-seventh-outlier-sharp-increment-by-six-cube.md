# The seventh Pascal exception saves at most 5/16 of the paired lanes

**Sharp, in the synthetic paired-half model.** The seventh exception can save at most 5P/16 raw parity flips at width P=2^m, m≥7. At width 1,024 that is **320**, the same sharp ceiling as the fifth and sixth exceptions. Parity of seven named address bits attains it. The computation only needs **six** address bits: split the seven-bit target in two in a coordinate which appears in enough proposed monomials. This is a worst-case edit statement, not an observed saving on actual prime data.

## Reduction and exact finite core

Use the [three-outlier formulation](https://github.com/eliottcassidy2000/math/blob/d3d6a3c5274c670c9746b910b843439b3b355331/research/gilbreath-final-band-third-outlier-sharp-increment.md): C_j is the Hamming distance, leaving address zero free, to XORs of at most j squarefree address monomials. Triangle inequality shows that the largest one-step improvement equals the largest distance from a j-term codeword to the (j−1)-term code. Such a distance is attained by taking that codeword as the input.

If a seven-term codeword contains a term of degree at least two, simply drop it, paying at most P/4. If it contains the constant and six singleton variables, replace the constant and two singletons by their product; the error is confined to their double-zero subcube, costing ≤P/4−1. The remaining target is parity on seven singleton variables.

Here are the six-cube computations; the last row only needs its *unpunctured* distance:
 
| Six-bit target | Allowed monomials | Full distance | Distance deleting zero |
|---|---:|---:|---:|
| parity | 4 | 24 | 24 |
| parity | 5 | 20 | 20 |
| complement of parity | 6 | 16 | 15 |

The middle row independently agrees with the [sixth-exception proof](https://github.com/eliottcassidy2000/math/blob/653cc1deed1f81c20e3b2326a70cee9b74b370b8/research/hardy-gilbreath-sharp-fourth-fifth-sixth-outlier-increments.md). The replay tests 679,121, 8,303,633 and 83,278,001 normalized term sets, including the empty set.

## Split the seven-bit cube

If a trial six-term approximant has a singleton monomial, cancel that singleton against the seven-bit target. Then on the two slices of that coordinate the remaining approximant has at most five terms and the target is six-bit parity in both slices. This gives at least 20+20 mismatches, including when the zero address is not charged (only one slice loses its zero).

If the trial has no singleton monomials, choose a coordinate whose zero slice leaves at most four terms. This is automatic if the trial has ≤4 terms. Otherwise at least four of its at least five terms have degree at least two, so some coordinate appears in at least two of them. On its zero slice, the target is six-bit parity and there are at most four terms; that slice costs at least 24 even punctured. On its one slice, the target is the complement of six-bit parity and there are at most six terms; the whole slice is charged and costs at least 16. Again the total is ≥40. A best five-term approximant on six bits plus the seventh singleton attains 40 on the seven-cube.

For m>7, fixing all other variables can only reduce a trial's number of monomials. Each outside slice costs ≥40, including the unique slice carrying the globally free address; the lifted seven-bit construction attains 40 on every slice. Thus the exact cost is 40·2^(m−7)=5P/16 for all widths. The classification also shows that seventh-step extremizers can only have a nearest seven-term target consisting of seven singleton variables. It does not assert that a true gap tape has that structure.

## Exhaustive six-cube replay (JavaScript)

```js
function core(r,t,c){
 const P=1<<r,A=[],B=[];
 for(let u=0;u<P;u++){
  let a=0,b=0;
  for(let x=0;x<P;x++)if((x&u)===u){if(x<32)a|=1<<x;else b|=1<<(x-32)}
  A.push(a);B.push(b);
 }
 const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24};
 let rawA=c?A[0]:0,rawB=c?B[0]:0;
 for(let j=0;j<r;j++){rawA^=A[1<<j];rawB^=B[1<<j]}
 let full=P,punct=P,tests=0,argv=[],why=[];
 function visit(start,k,a,b){
   let w=pc(a)+pc(b),wp=w-(a&1);tests++;
   if(w<full)full=w;
   if(wp<punct){punct=wp;why=argv.slice()}
   if(k)for(let j=start;j<P;j++){argv.push(j);visit(j+1,k-1,a^A[j],b^B[j]);argv.pop()}
 }
 visit(0,t,rawA,rawB);
 return {r,t,c,full,punct,tests,why};
}

for (const [r,t,c] of [[6,4,0],[6,5,0],[6,6,1]]) console.log(core(r,t,c));
```
