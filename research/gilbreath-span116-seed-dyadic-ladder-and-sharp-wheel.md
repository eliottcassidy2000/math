# The span-116 prime seed extends to a sharp dyadic ladder

The [first actual span-116 pair](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md) uses half-gap windows

    A=(3,6,q+7,1,3), B=(3,6,7,q+1,3), q=2^s,

at s=3. For every s≥3 the windows agree mod 2^s and have the same complete valuation triangle. Their positive first-drop depths are (3,2) at s=3 and **(4,2)** at every s≥4.

Among disjoint windows in this family let g be the positive half-gap between the windows. The exact minimal g allowing an admissible prime support is:

| Exponent | A then B | B then A |
|---|---:|---:|
| s=0 or 1 mod 4 | impossible | impossible |
| s=2 or 6 mod 12 | 11 | 1 |
| s=10 mod 12 | 41 | 46 |
| s=7 mod 12 | 41 | 32 |
| remaining s=3 mod 4 | 2 | 2 |

The physical span is 4q+80+2g. Among the larger rungs, the first admissible one is s=6, where reversing the windows saves 20 on the total span (338 versus 358). This is admissibility, not a claimed actual prime occurrence. Every allowed rung has a fixed admissible tuple; Dickson's conjecture would realize it consecutively by preblocking each unmarked offset at a separate new prime via CRT.

## Exact calculation

Below A, successive rows are (3,q+1,q+6,2), (q−2,5,q+4), (q−7,q−1), (6). Below B they are (3,1,q−6,q−2), (2,q−7,4), (|q−9|,|q−11|), (2). This proves the valuation match directly, and the first-drop statement by the left edges.

The half-offset sets are U={0,3,9,q+16,q+17,q+20}, V={0,3,9,16,q+17,q+20}. Join U with V shifted by q+20+g (and swap for the reverse). The only odd primes that could see all their residues are 3,5,7,11, because there are only twelve marks. Multiplication by two does not change their residue-set sizes, and parity is automatically admissible. Check the entire bridge period 1155, and the exponent period 60 coming from the orders of 2. Exact replay:

```js
const primes=[3,5,7,11], M=1155;
let q=1;
for(let s=0;s<60;s++,q=2*q%M){
  const U=[0,3,9,q+16,q+17,q+20], V=[0,3,9,16,q+17,q+20];
  const first=(A,B)=>{
    for(let g=1;g<=M;g++){
      const W=[...A,...B.map(b=>b+q+20+g)];
      if(primes.every(p=>new Set(W.map(w=>w%p)).size<p))return g;
    }
    return 0;
  };
  const expect=s%4<2?[0,0]:s%12===10?[41,46]:
    s%12===7?[41,32]:s%4===2?[11,1]:[2,2];
  if([first(U,V),first(V,U)].join()!==expect.join())throw Error(s);
}
```

Unlike the already existing [span-168 swap family](https://github.com/eliottcassidy2000/math/blob/9accb5b5f1c9ddea37c36b1f6c8cbe9e1da5255a/research/gilbreath-actual-168-swap-family-exact-wheel-and-span.md), the base rung here **changes** its first-drop depth when inflated. These are marked interior statements and give no Gilbreath leading-column conclusion.
