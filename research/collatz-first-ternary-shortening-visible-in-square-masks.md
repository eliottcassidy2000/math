# The first shortening is visible in the square masks

At the [first ternary-shortening prime p=19,131,877](https://github.com/eliottcassidy2000/math/blob/92c37a3c85dfa0809c9ccb5322ee1dcc8ddc8b42/research/collatz-pell-first-ternary-period-shortening-at-square-plus-one-prime.md), the raw marked clocks have periods 9 and 36. The joint square test already sees most of the ternary clock before a refinement, although on the 12/13 chart it never sees the entire raw period. On the [through-83 atlas](https://github.com/eliottcassidy2000/math/blob/14ac075bf909a893916934c66deb4dbec6a44ff1/research/collatz-shared-prefix-square-repairs-through-83-sharp-banks.md), keep the genuine lifted origin but step with the **unshortened** stride. The least periods of the Boolean square-by-square masks are:

| Chart | Raw period | Least joint-mask periods (row counts) |
|---|---:|---|
| 5/13 | 9 | 1 (156), 3 (8), 9 (2658) |
| 12/13 | 36 | 1 (6), 6 (1), 9 (8), 18 (569) |

The half-period on 12/13 is structural. The order-36 norm-one unit in the split ring has eighteenth power −1: the norm-one group is cyclic, and −1 is its unique involution. Both endpoint values are affine functions of the seed, and the seed is an affine function of X², so both readings agree after 18 steps. This is why the raw 36-state board drops at least one binary digit even before any ternary shortening. In contrast, the ternary order nine is genuinely visible on almost every row. The unshortened comparison is a diagnostic over a relaxed orbit; it does not assert that points between the actual refined steps satisfy the repair's ternary integrality.

## Exact replay

Use the RAW-generating IIFE of the [cross-prime census](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md). Set cap 83, `pr=[19131877n]`, and replace `h=r.Odd*step*h3` by `h=r.Odd*step`, leaving the exponent origin c unchanged. Replace the explicit enumerated square set by this exact test:

```js
const sq={has:s=>{
 let n=BigInt(s),e=(p-1n)/2n,t=1n;
 for(;e;e>>=1n,n=n*n%p)if(e&1n)t=t*n%p;
 return t===0n||t===1n;
}};
```

After the IIFE check:
```js
function count(k){
 const M={};
 for(const r of R.filter(r=>r.kind===k)){
  const z=r.phases[0],B=new Set(z.B);
  if(z.n!==(k===5?9:36))throw Error("raw period");
  let d=1;while(!Array.from({length:z.n},(_,i)=>B.has(i)===B.has((i+d)%z.n)).every(Boolean))d++;
  M[d]=(M[d]??0)+1;
 }
 return M;
}
if(JSON.stringify([count(5),count(12)])!=='[{"1":156,"3":8,"9":2658},{"1":6,"6":1,"9":8,"18":569}]')throw Error("mask periods");
```
