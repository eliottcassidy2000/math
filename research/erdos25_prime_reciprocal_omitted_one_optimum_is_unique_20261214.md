# Actual prime reciprocals never tie in the omitted-one prefix bill

[The arbitrary-weight prefix formula](https://github.com/eliottcassidy2000/math/commit/b46116b77ae196a92afcc94e59a23b3529e7f1f3) and [the convexity/optimal-face classification](https://github.com/eliottcassidy2000/abstract-structures/commit/5309855f4f4e309a632524c86fb31108f3f0596b) allow two adjacent optimal prefix lengths for distinct real weights. **For distinct prime reciprocals even that tie is impossible.** Thus the canonical omitted-one fractional pair bank is unique for every packet of at least three distinct primes. If a packet has at least five primes, the optimum never uses the prime 2.

Write the increasing weights as w_1<...<w_n, F_t=2M_t for the doubled matching bill at prefix t, and V_t=F_t/(t−2). Recall that F_t is twice the reverse-pair dot product on even prefixes; on odd prefixes the outer pairs are counted twice and the three central triangle products once each.

## First handle odd primes, or any common 2-adic valuation

Scale all weights by the same power of two if necessary to make them 2-adic units. For rational numbers with odd denominators, reduction mod 4 is well defined. The pair and triangle formulas give
```
F_t = t mod 4 when t is even,
F_t is odd when t is odd.
```
There are t/2 pairs in the first case, each contributing twice an odd unit. In the second, three odd triangle products remain. Now let H_t=(t−2)F_(t+1)−(t−1)F_t. An even factor times an odd unit has the same residue as that even factor mod 4. An even F times an odd factor similarly retains F mod 4. For t even the two terms of H_t thus reduce to t−2 and t; for t odd they reduce to t+1 and t−1. In both cases H_t=2 mod 4. In particular adjacent prefix prices never tie; in this normalization the 2-adic valuation of V_(t+1)−V_t is exactly 1−v_2((t−2)(t−1)).

## A heavy new weight, and the exceptional prime 2

Suppose the current prefix length t>=3 and the sorted appended weight is x>=((t−1)/(t−2))w_t. Then V_(t+1)>=V_t, strictly if the original weights are distinct. Here is a direct bound with no arithmetic assumption. First append a duplicate w_t; writing S_t for the unrestricted reverse product sum and d_j=w_(j+1)−w_j, the increment in S is
```
w_1 w_t + sum_(j=1)^(t−1) d_j w_(t+1−j).
```
For each internal product w_i w_(t+1−i), 2<=i<=t−1, retain only the terms j<i: their weights are at least w_(t+1−i), and their sum together with w_1 is w_i. The initial w_1 w_t already exceeds w_1 w_(t+1−i) for strictly ordered weights. Thus the increment dominates each internal product. For even t the new triangle correction adds a nonnegative amount. For odd t=2m+1 the old correction d_m d_(m+1) is subtracted, but it can be paid out of the unused or surplus terms for **each** internal product. If i<=m+1, the j=m+1 term was unused and supplies d_(m+1) w_(m+1)>=d_m d_(m+1). If i>=m+2, the j=m term was used with multiplier w_(t+1-i)<=w_m, although its actual multiplier is w_(m+2), leaving at least d_(m+1) d_m in surplus. The strict contribution from w_1 w_t is unchanged. Therefore the same bound holds at either parity. Summing over the t−2 internal products gives
```
(t−2)(F_(t+1)(w_t)−F_t) >= F_t−2w_1w_t.
```
Moving the appended weight from w_t to x adds 2w_1(x−w_t) to F_(t+1), since it is paired with the smallest rank and the triangle does not use the end. The displayed threshold gives H_t>=0, strictly for distinct weights.

Now 1/2, if present, is the final weight and w_t<=1/3. For every t>=4 it meets the threshold since (t−1)/(t−2)<=3/2. For odd t the new even-prefix bill is odd in the 2-adic sense (the new outer pair contributes w_1; all other pairs contribute twice an odd unit). Hence H_t is odd and cannot vanish. This last parity check also covers t=3, where the heavy-weight threshold is not needed.

By the convex prefix law, the absence of adjacent equality at odd-prime steps and at the final 2 step gives a unique prefix length. The strict-weight optimal-face result then gives a unique guard bank. This prices the omitted-one certificate, not general Erdős #25.

## Replay

Direct integer arithmetic on common-denominator weights checks 16,263 packets drawn from the first 15 primes, 48,126 adjacent comparisons and the stated even-prefix heavy-weight condition.
```js
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function F(w,t){
 let z=0n;for(let i=0;i<t;i++)z+=w[i]*w[t-1-i];
 if(t&1){let m=t>>1;z+=(w[m]-w[m-1])*(w[m+1]-w[m]);}return z;
}
let packets=0,checks=0,evenGuard=0;
function test(P){
 const D=P.reduce((a,p)=>a*BigInt(p),1n),w=P.slice().reverse().map(p=>D/BigInt(p));packets++;
 for(let t=3;t<w.length;t++){
  const q=BigInt(t-2)*F(w,t+1)-BigInt(t-1)*F(w,t);
  if(q===0n)throw Error('tie '+P);
  if(P[0]!==2&&q%4n!==2n&&q%4n!==-2n)throw Error('mod 4 '+P);
  if(P[0]===2&&t===w.length-1&&t>=4){if(q<=0n)throw Error('included 2 '+P);evenGuard++;}
  checks++;
 }
}
function go(i,P){if(P.length>=3)test(P);if(P.length>=7)return;
 for(let j=i;j<primes.length;j++)go(j+1,[...P,primes[j]]);
}go(0,[]);
console.log({packets,checks,evenGuard});
```
