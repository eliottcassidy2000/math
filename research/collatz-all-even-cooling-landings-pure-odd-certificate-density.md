# All even cooling landings: the limit of the pure-odd fresh-arm bank

Continue the [last-two-landings result](https://github.com/eliottcassidy2000/math/blob/491e622d6e1fe4600bd6c357d8b10e45f508f057/research/collatz-even-cooling-all-odd-fresh-arms.md) and the [odd-cooling no-edge theorem](https://github.com/eliottcassidy2000/math/blob/1879b7075c18679141eacf634d87860b56ae0e6f/research/collatz-shifted-square-third-cooling-live-square-dead-join.md). Fix an initial odd-run length k. Ask whether *some* even-numbered cooling landing admits a fresh, smaller rival with a purely odd incoming arm, for infinitely many lifts of that length. No restriction on the rival's behavior before the recorded arm is assumed.

**Result.** Taking every eligible landing raises the run-length density from 43.064973% for the last two to about **43.073269%**. The same density holds along even run lengths when imposing a square shift n+1, and the meeting can be at the terminal cooling landing followed by any prescribed positive number of odd steps. On that terminal rail the rival itself cannot be square. This is a density over lengths within this particular certificate bank, not over natural numbers.

## Arithmetic and count

Write n=2^k u−1 (u odd), α=log₄(3/2), m=⌊kα⌋, x={kα}. For a positive even cooling index r=2s≤2m, the landing height relative to the seed tends to 4^(kα−s), which is strictly above 1. Any cooling index r>2m that is even is below the seed for all sufficiently large u. For the candidate at r=2(m−i) with i≥0 and m>i, the all-odd inverse of length h has output z=(2/3)^h(y+1)−1. Up to h≤k its legality is equivalent to 3^h dividing 2^r−1, so its maximal length is 1+v₃(s) by LTE. In the range here that maximum is less than k for all sufficiently large k, so no longer purely odd arm can bypass it. The limiting height factor of the rival is (2/3)^h 4^(i+x), and equality against 1 is impossible for integer k,h and r>0. Consequently this landing succeeds on every sufficiently large lift reaching it iff
```
m ≡ i mod 3^floor((i+x)/α).
```
When a landing succeeds, the all-odd arm enters by an odd edge while the original arrived by an even edge.

For finitely many i and fixed x away from the breakpoints hα−i, these events are ternary residue cylinders. They are disjoint or nested. To compute their union mass, scan in increasing i, adding 3^(-floor((i+x)/α)) only when that residue is not already contained in a previous cylinder. Integrate the result over 0≤x<1. This is exact by equidistribution: for each fixed modulus M, the pair (floor(kα) mod M, {kα}) is uniform on the M unit cells of kα mod M, because α is irrational. The same is true along even k.

The union over all i has a density, not merely a lower density. For k≤K, legality and s=m−i>0 imply 3^floor((i+x)/α) ≤ m−i≤αK, so only O(log K) offsets can occur. For offset i, the weaker congruence m≡i mod 3^floor(i/α) has at most O(K·3^(-floor(i/α))+1) hits, since each value of m is reached by at most 1+ceil(1/α) values of k. After dividing by K and letting K grow, the tail beyond any fixed offset tends uniformly to zero geometrically. Its *integral* mass from i≥J is at most 3·3^(-J/α)/(1−3^(-1/α)).

The first 1, 2, 4 and 8 offsets give approximately .427012037518, .430649734722, .430732638521, and .430732686707 respectively. The geometric integral tail after eight offsets is below 2.74×10⁻¹³.

## Terminal square-shift lifts

For even k write u=w² with w odd. To prescribe exactly r halvings and exactly ℓ≥1 subsequent odd shortcuts, choose y≡2^ℓ−1 mod 2^(ℓ+1), or equivalently prescribe w²≡3^(−k)[1+2^r(2^ℓ−1)] mod 2^(r+ℓ+1). For every even r≥4 this residue is 1 mod 8, hence an odd square modulo that power of two. Each solution class supplies arbitrarily large w. The smaller rival inequality is strict on those ordinates for large enough w whenever the ternary cylinder test passes. Removing r=2 from the list of eligible landings does not affect the density: the required inverse length at this fixed landing increases with k, while its available pure-odd length remains 1. For example, n=331775=2^12·9²−1 reaches y=672605 after twelve odds and six halvings; 298935 reaches y by two odd steps. The immediate odd predecessor is 448403, above the seed, so the second inverse genuinely matters.

On this terminal rail y is odd, so z+1=2^h(y+1)/3^h is divisible by 4 whenever h≥1. Thus z is 3 mod 4 and cannot itself be square. This does not contradict the [second-cooling square rival](https://github.com/eliottcassidy2000/math/blob/b081f639668b14c47f5209fc8e592ed8cdc47fc0/research/ramanujan-collatz-double-square-at-second-cooling.md), which meets at an *even* landing. A square rival for a terminal odd landing therefore needs an interleaved arm, not a longer all-odd arm.

```js
const a=Math.log(1.5)/Math.log(4);
function mass(J){
  let B=[0,1],z=0;
  for(let i=0;i<J;i++)
    for(let h=Math.floor(i/a)+1; h*a<i+1; h++)B.push(h*a-i);
  B.sort((u,v)=>u-v);
  for(let j=0;j+1<B.length;j++){
    let x=(B[j]+B[j+1])/2, keep=[];
    for(let i=0;i<J;i++){
      let h=Math.floor((i+x)/a);
      if(!keep.some(([u,v])=>(i-u)%3**v===0))keep.push([i,h]);
    }
    z+=(B[j+1]-B[j])*keep.reduce((s,[i,h])=>s+3**(-h),0);
  }
  return z;
}
console.log(mass(8), 3*3**(-8/a)/(1-3**(-1/a)));
```
