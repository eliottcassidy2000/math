# The entire one-displacement cost law on an even Mersenne clock

Let m≥4 be even, N=2^m−1, and h a nonzero displacement. We extend the [even-clock one-site cost and sharp minimum](https://github.com/eliottcassidy2000/math/blob/8910e573f619440e19868f68513c4f6d8faff657/research/erdos-even-mersenne-one-site-trade-distance.md) from the optimum to the entire spectrum. We use the formal cost C(h)=Σ_i min(2^i, dist_N(2^i h)), where i runs from 0 to m−1. This is the physical replacement cost only when the move is admissible between two perfect packings.

**Exact distribution.** For each r=1,…,m−1 and each odd d=1,3,…,2^r−1 there are exactly two displacements in the class (r,d), namely h=±2^(m−r)d mod N. Their profile is 2^i for i<r, then 2^(i−r)d for i≥r. Their cost is
`(2^r−1)+d(2^{m−r}−1)`.
If costs coincide between different classes, add their multiplicities. In particular the mean cost for uniform nonzero h is **2N/3** exactly. The law is over displacements, not over legal trades.

## Why there is just one break

At layer r call a separation d below the clipping cap a deficit. For an odd d<2^r, the two solutions of 2^r h=±d modulo N have preceding shortest distance (N−d)/2, which is at least 2^(r−1). An earlier deficit is impossible: once any separation at layer i<r drops strictly below 2^i, it doubles exactly at all future layers. To see this, by integrality it begins at most 2^i−1; multiplying by powers of two keeps it below N/4 until layer m−2, so the next shorter arc is the doubled arc and does not fold. The deficit remains below its cap. This also applies when i=m−1, with no future step.

Thus each constructed (r,d) has its first deficit precisely at r. The classes are disjoint and they count Σ_r 2^r=2^m−2=N−1 displacements, so there are no others. Summing the profile gives the displayed law. This is the same kind of first-hit bookkeeping as a boundary-crossing certificate: a late overlap with small separation does not identify where the full-cap regime first ended.

For the mean, conditional on r the odd d values average 2^(r−1), giving conditional mean 2^(m−1)+2^(r−1)−1. Weight by 2^r/(N−1) and sum the geometric progression. The result is 2N/3. In normalized cost C/N, writing j=m−r shows a limiting mixture: give weight 2^(−j) to the uniform distribution on [2^(−j),1], for j=1,2,… . Indeed each fixed j has that limiting mass and equally spaced normalized costs inside the interval, and the mass at j beyond J tends to 2^(−J).

The law also recovers the known unique optimal pair ±2^(m/2), by first taking d=1 and then balancing r and m−r. Its value is 2^(m/2+1)−2. It says nothing about the optimum among moves that change at least two sites in every layer, and it does not settle admissibility of the formal minimizer on clocks with m divisible by four.

## Replay

Checks 1,398,078 displacements, every nonzero displacement for even m from 4 to 20.

```js
let checks=0;
for(let m=4;m<=20;m+=2){
 const N=2**m-1,winners=[];let best=Infinity;
 for(let h=1;h<N;h++){
  let x=h,total=0,k0=-1,d0;
  for(let k=0;k<m;k++){
   const d=Math.min(x,N-x),cap=2**k;
   if(k0<0&&d<cap){k0=k;d0=d;}
   total+=Math.min(d,cap);x=2*x%N;
  }
  if(k0<1||!(d0&1)||total!==2**k0-1+d0*(2**(m-k0)-1))throw Error('profile');
  if(total<best){best=total;winners.length=0;}
  if(total===best)winners.push(h);
  checks++;
 }
 if(best!==2*(2**(m/2)-1)||winners.join()!==[2**(m/2),N-2**(m/2)].join())throw Error('minimum');
}
console.log(checks);
```
