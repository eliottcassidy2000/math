# Three periodic addresses suffice for a universal no-zero Gilbreath lift

For every depth R≥1, every positive integer modulus Q, and every positive integer half-gap tape G, the same correction of period **three** does the following, regardless of tape length:

1. preserves every half-gap residue modulo Q;
2. preserves every previously nonzero signed subtraction through depth R;
3. makes every absolute-difference cell through depth R nonzero.

Put M=1+ceil(2^R/3), repeat the marks (0,1,M), and take

    G'_i = K G_i + Q C_i,       K = 1 + Q M 2^(R−1).

So the gap inflation is O(Q·4^R) for arbitrary integer tapes. This is not a primality claim. Integrating the half-gaps from an unchanged initial odd position keeps every site in its old residue class modulo 2Q. One can include a power of two in Q to preserve a requested finite valuation shadow. For a particular low-entropy language, [a smaller growth base is already known](https://github.com/eliottcassidy2000/math/blob/387af28efb8a8458569e453c0aef435289d2a887/research/ramanujan-gilbreath-universal-lift-entropy-exponential-base.md). The point here is three marks and no restriction at all on the source language. The previous [uniform two-cut construction](https://github.com/eliottcassidy2000/math/blob/4cd4cdcb59bea3101e326702fdab6cb0250b27a8/research/gilbreath-periodic-lift-two-cuts-exponential.md) used two staggered valuations and period 2R.

## Rule 90 gives a parity certificate for all signs at once

Freeze arbitrary ± signs at the interior subtraction gates of an r-edge dependency window, r≥1. The resulting stencil coefficients sum to zero, have total absolute value at most 2^r, and are bounded in absolute value at site j by the binomial coefficient binom(r,j). These facts follow by the usual left/right path recursion; the signs only affect the sign of contributions. In particular, modulo 2 the stencil is exactly the binomial row, regardless of the frozen signs.

Group the coefficients by the three absolute position classes and call the resulting integers a,b,c. Their sum is zero. Their mod-2 vector is nonzero: on the period-three circle the operator is I+S over F₂, with S the shift. The first application to an impulse has two ones, and on the even-weight subspace one has I+S+S²=0, so each subsequent application just rotates the previous nonzero vector. This is the Rule 90 evolution after the standard moving-coordinate identification, not a random-sign assumption.

Each address receives at most ceil(2^r/3) paths. Indeed the binomial sums modulo 3 differ from 2^r/3 by at most 2/3 via the two nontrivial cube roots of unity. Consequently |b|<M. The lifted stencil on the three numeric marks is b+Mc, which cannot vanish: vanishing would force b=c=0 and then a=0, contradicting the parity certificate.

## Sign preservation

On any zero-sum stencil the correction is at most Q M 2^(r−1) in absolute value: the sum of its positive coefficients equals the absolute sum of the negative ones and is at most 2^(r−1). This is strictly less than K. Induct on the depth. Freeze the signs actually used in the new tape. They agree at every old nonzero interior subtraction by induction, and at a previously zero subtraction either frozen sign evaluates to the same zero on the old tape. Hence the next original raw subtraction is evaluated correctly by the frozen stencil, and any nonzero integer value on the original tape dominates the correction after scaling. If the original raw value was zero, the three-address certificate supplies a nonzero correction instead.

Period three is optimal in this universal class for R≥2: take a constant positive source tape. A scaled constant plus a period-two correction still has a constant first absolute-difference row, so its second row is all zero. This distinguishes shortening the physical period from merely shrinking the marks.

## Small exact replay

The code exhausts signed stencils through depth six and all start phases. At each layer the common sign reversal is immaterial to whether the final stencil vanishes, so the first sign may be taken positive. The resulting minimal safe radix M for depths 1 through 6 in this (0,1,M) chart is 2,3,4,7,10,23. The proven closed form is a sufficient bound, not a claim of a sharp radix.

```js
const forbidden=new Set(), minima=[];
for(let r=1;r<=6;r++){
 const A=Array.from({length:r+1},(_,i)=>[+(i%3===1),+(i%3===2)]);
 function go(L){
  if(L.length===2){
   const b=L[1][0]-L[0][0],c=L[1][1]-L[0][1],a=-b-c;
   if(!(a%2||b%2||c%2))throw Error("lost binary certificate");
   for(const [x,y]of [[b,c],[a,b],[c,a]])if(y&&(-x)%y===0&&-x/y>1)forbidden.add(-x/y);
   return;
  }
  const B=L.slice(1).map((v,i)=>[v[0]-L[i][0],v[1]-L[i][1]]);
  for(let k=0;k<1<<(B.length-1);k++)go(B.map((v,i)=>i&&k>>(i-1)&1?[-v[0],-v[1]]:v));
 }
 go(A);
 const M=1+Math.ceil(2**r/3);if(forbidden.has(M))throw Error("radix bound");
 let m=2;while(forbidden.has(m))m++;minima.push(m);
}
if(minima.join()!=="2,3,4,7,10,23")throw Error("finite minima");
```
