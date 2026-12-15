# Eight-fold clock for a dominant gap

In the bounded-background problem, one entry is H and all other entries are in [0,M]. Let D be the adjacent absolute-difference operator. For d≥1, the sufficient bound

    H ≥ M · (12 z + 8(z−1)/7),   z = 8^(ceil(d/8)−1)

makes every D-row through d affine in H throughout that upper ray, with slopes exactly the binary Pascal support. The per-fold exponential base is 8^(1/8) ≈ 1.2968. This improves the asymptotic four-fold and Pell bounds, not necessarily the shallow thresholds. It does not give a uniform bound for actual primes.

## Eight-fold transfer

At depth divisible by 8 the live cells (slope one) are separated by at least 8, since the characteristic-two Pascal polynomial has exponents all divisible by 8. Suppose their values are H−a with 0≤a≤A, and cold values are H-independent in [0,B].

Use the elementary four-fold transfer for live cells separated by at least four: A'≤A+4B and B'≤max(B,A+2B). Indeed, through the first three steps the cold cap stays B: at the first and third input rows there are no adjacent live cells, and at the second, adjacent live cells come from a single old live cell, so their common live term cancels. For the fourth step, a cold cell can have two live parents. If they are siblings of one second-step live cell, their difference is at most B; otherwise the shared cold subtraction in the third step cancels and the remaining difference compares two second-step debts in [0,A+2B]. In the *single source* case this argument bounds the cold cells by 2B independent of A, by taking the original donor height itself as the reference H. If H≥A+4B, these comparisons are valid (ties at the endpoint are allowed).

Every four-fold output window of the eight-aligned row contains at most one old live cell. Hence the middle row has cold cap 2B, and live debts at most A+4B. Applying the four-fold bound again shows that H≥A+12B makes all eight folds follow the right slopes. Now improve the *output envelope*, rather than the comparison threshold:

* A live output at depth eight has exactly one old live input at a window endpoint, since (1+x)^8=1+x^8 over F₂. Its eight-step edge subtracts only cold entries whose ancestry excludes every old live cell, so each subtraction is at most B. Its final debt is at most A+8B.
* A cold output with zero or one old live input is at most 8B. For zero this follows immediately; for one, use the two four-fold transfers relative to that old source's own height, obtaining 2B at depth four and max(2B,4B+2·2B)=8B at depth eight.
* A cold output with two old live inputs has both at the ends of its nine-cell window. The penultimate step subtracts the *same* cold driver from the two edge paths. This cancels in the final difference. The two debts at depth six are both in [0,A+6B], because their off-edge cones exclude both old live cells. Thus the final cold height is at most A+6B.

The eight-step output pair is (A+8B, max(8B,A+6B)). Starting at (0,M), the invariant A≤(8/7)B makes the cold update exactly 8B in this envelope. Thus after k blocks B=8^k M and A=8(8^k−1)M/7. The next block needs H≥A+12B. For a last partial block use the full block estimate (pad the starting tape by zeros if needed). This gives the stated bound.

## Replay

For each d=1,…,12, all d+1 source positions and all 2^d Boolean backgrounds were checked at the stated sufficient threshold. Compare H and H+1 at each cell with their Rule 90 slope; 7,946,244 comparisons:
```js
const F=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
let checks=0;
for(let d=1;d<=12;d++){
 const z=8**(Math.ceil(d/8)-1), H=12*z+8*(z-1)/7;
 for(let j=0;j<=d;j++)for(let b=0;b<(1<<d);b++){
  let x=Array.from({length:d+1},(_,i)=>i===j?H:(b>>(i-(i>j)))&1);
  let y=x.slice(), p=x.map((_,i)=>+(i===j)); y[j]++;
  for(let t=0;t<=d;t++){
   for(let i=0;i<x.length;i++,checks++)
    if(y[i]-x[i]!==p[i])throw Error([d,j,b,t,i]);
   x=F(x); y=F(y); p=p.slice(1).map((v,i)=>v^p[i]);
  }
 }
}
if(checks!==7946244)throw Error(checks);
```

Related: [Pell two-fold bound](https://github.com/eliottcassidy2000/math/commit/fda1ebca0a12b8352a8558bd4cbef7bc18f7d000), [four-fold bound](https://github.com/eliottcassidy2000/each-problem/commit/a1bf903f5ae6d4c5fcab950ed893d1fcc56d6c74), [dyadic Pascal-rib toll](https://github.com/eliottcassidy2000/abstract-structures/commit/052fd2420c4d583b44676e3ed1d8776c976463d5). A separate next question is how much the two endpoint tolls can differ when their underlying gap word is a consecutive-prime wheel lift.
