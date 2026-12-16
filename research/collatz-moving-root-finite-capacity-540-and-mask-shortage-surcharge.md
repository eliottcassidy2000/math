# Thirty-wrap moving roots: exact distance ceiling 540 and a stock surcharge

Keep the [original offsets and all 30 masks on the moving root](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md), with distinct products and P<31M. Then the full product pool has minimum distance **540**, attained uniquely by the singleton difference at zero-based site 9. The next two smallest distances are 792 (mask 128) and 1092 (mask 4). Since every product in the finite pool is an affine integer function of the same progression parameter, assign each one a fixed prime >62 and impose its divisibility as in the linked proof. On the resulting infinite progression the whole pool fits the centered square. Consequently 540 is both a hard cap and attainable there on both rails, allowing 269 wrong bits; the original fixed root's [441 ceiling](https://github.com/eliottcassidy2000/math/blob/6c2d488e8862c695ba91582858b19ccd8da2c53e/research/collatz-thirty-wrap-absolute-distance-finite-capacity-441.md) is a different factorization budget.

## Quantify the surcharge after the minimum-length horizon

Let n be the number of cells, d the achieved distance, D_v the actual cut distance at difference v, and c_W(a), c_H(a) the positive and signed charges of mask a in the linked replay. Their coefficient sums are 37 and 3. Nonnegative slack satisfies
```
S=8n-37d=sum_a (8-c_W(a)) n_a + sum_v W_v (D_v-d).
```
For all masks, `c_H(a) <= 8*1_(a=584) + 8 - c_W(a)`. On the weight-eight masks it is equality by the signed certificate; on the remaining four masks 16,32,64,18 the respective pairs (c_H, 8-c_W) are (2,2),(2,2),(2,2),(-4,4). Also -H_v<=W_v on every cut (extend H by zero). Summing the signed equations therefore gives
```
3d <= 8 n_584 + S <= 576 + 8n - 37d.
```
Thus **n >= max(ceil(37d/8), 5d-72)**. This gives at least 928 cells at d=200 and 2,628 at d=540, not asserted optimal. The even-distance and odd-distance integer-code lower bounds continue to apply separately. The stock surcharge is valid for all d, not only multiples of eight.

### Replay addition

In the previous note's replay, after the mask census, add:
```js
const D=[...Array(1023)].map((_,i)=>[i+1,[...masks].reduce((s,[a,n])=>s+n*p(a&(i+1)),0)]).sort((a,b)=>a[1]-b[1]);
if(JSON.stringify(D.slice(0,3))!==JSON.stringify([[512,540],[128,792],[4,1092]])) throw Error("capacity");
for(const [a] of masks) if(cut(a,H)>8*Number(a===584)+8-cut(a,W)) throw Error("mask surcharge");
for(const [v,h] of H) if(-h>W.find(([i])=>i===v)[1]) throw Error("cut surcharge");
```
Taking every `loc` item instead of just 24 copies of the increment gives the full finite pool for the same CRT solver. The arithmetic claim concerns the marked comparison model, not a bounded-time guarantee on actual orbit descent.
