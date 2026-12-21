# Exact tap law and width re-entry for CRT Gilbreath parity clocks

**PROVED** tap counts for the selected CRT family; **FINITE-EXACT** first re-entry widths for periods 21, 93 and 217. Inherit [the even trace-clock construction](https://github.com/eliottcassidy2000/math/blob/d4977fade5f4df8070567ec5618bfab79d39c8d1/research/cauchy-gilbreath-odd-sparse-crt-trace-cycles.md) and [the period-217 and one-slot survivor calculation](https://github.com/eliottcassidy2000/math/blob/4c3229940c2f3fafea7b7793c610e498877082ff/research/hardy-gilbreath-odd-clock-products-width-obstruction.md). The bridge to [the Fano clock atlas](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/micro_macro_descent_atlas_20261205/FANO-42-COLLATZ-AND-AFFINE-MOORE-SPECTRUM.md) is the rank of a named collection of powers in each binary field, not equality of the numerical counts.

Write p_i=2^(d_i)−1, P=product p_i; the degrees are pairwise coprime, and the number of active primitive components is nonzero and even. For all P nonzero phase tuples, consider the XOR trace word w. At any m named spatial offsets s_j, take a binary mask t. The signed sum over all phase tuples of (−1) to the power sum_j t_j w_(s_j) is the product over i of:
- p_i, if sum_j t_j lambda_i^(s_j) is zero in component i;
- −1, otherwise.

This follows from character orthogonality on the field under the nondegenerate trace pairing, with the zero phase removed. Consequently, if the named powers are independent in each component, asymmetry is concentrated exactly in the zero word: each nonzero m-bit pattern occurs (P−1)/2^m times, and the all-zero pattern occurs one more time. This also follows by Fourier inversion: the sum for the trivial mask is P and for every nontrivial mask it is +1. Contiguous taps of length m<=min_i d_i satisfy independence by the primitive polynomials' minimal degree. For dependent taps the coefficient formula is exact even when component ranks differ, and shows why equal-sized tap masks are not interchangeable. Where the temporal phase order is P, as in the three finite families below, these are counts within each orbit, not just pooled counts. Temporal succession rotates the word through all shifts, by CRT discrete **phase indexing** (only the existence of the shift is used).

## Trim, extend, and regain the band

At width H let the allowed weight be the strict-half budget floor((H−1)/2). We only ask which spatial windows lift *these prescribed full orbits*, not which other cycles might exist at that width. For H<P no lift can survive all phases: the average weight H(P−1)/(2P) is strictly larger than (H−1)/2. Likewise an even width P<H<2P has too large an average for its strict-half budget. For a near edge of the original window, the tap law makes the exact number of disallowed phases:
| width | bad phases |
|---:|---:|
| P−2 | (P+3)/4 |
| P−1 | (P+1)/2 |
| P | 0 |
| P+1 | (P−1)/2 |
| P+2 | (P−1)/4 |

For example a P+2 window can fail only when the extra pair is 11; a P−2 window fails only when the removed pair is 00. At 2P−1 and 2P the lifted orbit always survives: its windows have at most P−1 ones, already the strict-half budget. All such translations preserve the original overlap equations without adding a wrap assumption at the new width.

A complete scan of widths 1 through 2P gives the following within each indicated factor family:
| original period | factor choices | passing widths |
|---:|---:|---|
| 21 | 2 | 21, 41, 42 |
| 93 | 6 | 93, 185, 186 |
| 217 | 12 | 217, 433, 434 |

Thus the first one-slot obstruction does not mean the same cyclic structure can never lift; in these families the exact next width is 2P−1 when the budget grows with width. This is a finite arithmetic-tensor/automaton result and does not assert occurrence in consecutive primes or a census of unrelated cycles.

## Exact replay

Polynomials are represented by masks, including the leading bit. Each primitive choice generates its trace word, and all spatial shifts and widths are checked.
```js
console.log((()=> {
function traceWord(d,f){
 const Q=1<<d;
 function mul(a,b){let t=0;while(b){if(b&1)t^=a;b>>>=1;a<<=1;if(a&Q)a^=f;}return t;}
 const trace=x=>{let r=0;for(let i=0;i<d;i++){r^=x;x=mul(x,x);}if(r>1)throw Error("trace");return r;};
 let a=1;const out=[];for(let i=0;i<Q-1;i++){out.push(trace(a));a=mul(a,2);}if(a!==1)throw Error("period");return out;
}
function stats(d,f,other=2,g=7){
 const a=traceWord(other,g),b=traceWord(d,f),P=a.length*b.length;
 const w=Array.from({length:P},(_,i)=>a[i%a.length]^b[i%b.length]),ok=[],small={};
 for(let H=1;H<=2*P;H++){
  let sum=0;for(let i=0;i<H;i++)sum+=w[i%P];
  let bad=0;
  for(let i=0;i<P;i++){if(2*sum>=H)bad++;sum+=w[(i+H)%P]-w[i];}
  if(!bad)ok.push(H);
  if(Math.abs(H-P)<=2)small[H]=bad;
 }
 return {f,P,ok,small};
}
return [stats(3,11),stats(3,13),...[37,41,47,55,59,61].map(f=>stats(5,f)),...[11,13].flatMap(g=>[37,41,47,55,59,61].map(f=>stats(5,f,3,g)))];
})());
```
