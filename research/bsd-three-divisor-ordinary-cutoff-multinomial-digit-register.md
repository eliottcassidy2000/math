# A logarithmic-width digit register for the ordinary three-divisor cutoff

This combines [the scalar four-state optimizer](https://github.com/eliottcassidy2000/abstract-structures/blob/e4882c5862a091cecc6c9ebac1f4dfc11162af17/abstract-concepts/bsd-weighted-cutoff-four-state-borrow-optimizer.md) with [the two-monomial ordinary normalization](https://github.com/eliottcassidy2000/math/blob/11838e3d3a796efde5791d122ae8d3aac065093a/research/weil-bsd-nonzero-frobenius-sector-two-monomial-normal-form.md). It avoids expanding a polynomial or scanning the divisor thicknesses. No identification of the rank manuscript's mixed-family source or endpoint is asserted.

In the nonzero étale sector the normalized stencil is U−F−(pH+H^p), modulo U^A,F^C,H^B,p^D. The zero sector drops the pH term. At power K a surviving monomial is indexed by nonnegative (a,c,h,j) with a+c+h+j=K, a<A, c<C and h+pj<B. For fixed K and a,c, the H-degree distinguishes every pair h,j because h+j is fixed and p−1 is nonzero. The coefficient has valuation
```
h + v_p multinomial(K;a,c,h,j).
```
Thus the nested binomial/multinomial carries can be replaced by **one four-summand carry count**. Identity of actual H-degrees is the relevant test for cancellation, not alignment of two unlabelled minimizers.

## Digit recurrence

Process least significant digits first. Keep the incoming addition carry s for the four summands, the single borrows of A−1−a and C−1−c, the borrow b of B−1−h−pj, and the previous high-term digit J of j. Given the next digits of a,c,h, the digit of j is uniquely set by K modulo p. The outgoing addition carry S is the integer quotient after removing K's digit. An outgoing carry contributes S, not just its nonzero bit, to the coefficient valuation. The width borrow is max(0, ceil((h_i+J+b−(B−1)_i)/p)); it is at most two. Add h_i p^i for the pH usage price. Initialize and terminate with every state zero: a remaining J would cross the top width boundary. Retain the minimum cost at each state. Set every h_i to zero in the zero sector.

There are at most 48p states and at most p³ choices per state, so O(p⁴ log_p(2+A+B+C+K)) arithmetic steps for fixed p. Predecessors recover a named coefficient if needed. Binary search the first zero power, since multiplying by the stencil preserves a zero, with upper bound A+B+C−2. This gets around a full Ferrers scan without replacing the actual ordinary calculation by a one-coefficient heuristic.

For p=3, A=C=1024, B=4096 and K=4096, the minimum valuation in the nonzero sector is **1037**; in the zero sector the power is identically zero even integrally. The replay gives 12,672 small comparisons with an independent direct multinomial sum. In the [finite-difference atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b6151cc032ca8c911eb93fbc7abbc260caedbc/abstract-concepts/finite-difference-local-projection-hull.md), support alone is a no-carry Lucas read. Here the ordinary thickening needs a sum of the carries and a separate borrow that keeps the witness on the named diagonal.

```js
function minVal(p,A,C,B,k,zero=false){
 const ap=BigInt(p),a0=BigInt(A)-1n,c0=BigInt(C)-1n,b0=BigInt(B)-1n,K=BigInt(k); 
 let X=a0,Y=c0,Z=b0,Q=K,w=1n,dp=new Map([["0,0,0,0,0",0n]]);
 do {
  const A0=Number(X%ap),C0=Number(Y%ap),B0=Number(Z%ap),K0=Number(Q%ap),to=new Map();
  for(const [state,cost] of dp){
   const [s,x,y,b,J]=state.split(",").map(Number);
   for(let a=0;a<p;a++)for(let c=0;c<p;c++)for(let h=0;h<(zero?1:p);h++){
    const j=((K0-s-a-c-h)%p+p)%p;
    const carry=(a+c+h+j+s-K0)/p;
    const cut=Math.max(0,Math.ceil((h+J+b-B0)/p));
    const next=[carry,+(a+x>A0),+(c+y>C0),cut,j].join(",");
    const f=cost+BigInt(carry)+w*BigInt(h);
    if(!to.has(next)||f<to.get(next))to.set(next,f);
   }
  }
  dp=to;X/=ap;Y/=ap;Z/=ap;Q/=ap;w*=ap;
 }while(X||Y||Z||Q);
 // No high-order carry, borrow, or shifted digit may remain.
 return dp.get("0,0,0,0,0")??null;
}
function brute(p,A,C,B,k,zero){
 function val(n){let v=0n;for(n=BigInt(n);n;n/=BigInt(p)){if(n<BigInt(p))break;v+=n/BigInt(p);}return v;}
 let best=null;for(let a=0;a<A;a++)for(let c=0;c<C;c++)for(let j=0;p*j<B;j++){
  const h=k-a-c-j;if(h<0||h+p*j>=B||(zero&&h))continue;
  const e=BigInt(h)+val(k)-val(a)-val(c)-val(h)-val(j);
  if(best===null||e<best)best=e;
 }return best;
}
let n=0;for(const p of [2,3,5,7])for(let A=1;A<=4;A++)for(let C=1;C<=3;C++)for(let B=1;B<=12;B++)for(let k=0;k<A+B+C;k++)for(const s of [false,true]){if(minVal(p,A,C,B,k,s)!==brute(p,A,C,B,k,s))throw Error([p,A,C,B,k,s]);n++;}
if(n!==12672 || minVal(3,1024,1024,4096,4096)!==1037n)throw Error('replay');
```
