# The nondyadic pulse clock has a positive exact one-phase cost

In the [matched non-dyadic clock](./gilbreath-nondyadic-matched-clock-exact-prefix-pulse-profile.md), write s=2^r, r≥1, q=s+1. The 2^s binary feeder phases have a known pointwise minimum pulse count F(T). Unlike the constant-one clock, no single phase achieves that minimum at every deadline. The exact smallest possible *maximum excess* above F, for one fixed entrance phase, is
```
R_s = max over 0≤a≤s/2 of
      [(s/2)a − a(a−1)/2 − floor(a²/4)].
```
It is attained by taking the complement lane in the first s/2 lanes and the default lane in the last s/2. In particular R_s=s²/12+O(s), and R_16=24. This quantifies the distinction between choosing a phase for one deadline and keeping the same phase throughout a renewal. It concerns the marked binary feeder, not the full integer strip or a prime realization.

## Exact minimax argument

Use the same lanes as in the prefix formula: lane l=1,…,s, sample indices j=0,…,2q−1 in one period, default pulse bit one exactly when l≤j<l+q, and complement otherwise. Write k=s/2.

1. At a whole-round deadline T=sa, the cost change from complementing lane l is a−2 clamp(a−l,0,q), nondecreasing in l. So among phases with a specified number of complemented lanes, taking the earliest lanes minimizes the count at each whole round. If at least k are complemented and a≤k, this sorted choice has cost at least ka−a(a−1)/2: the default count is a(a−1)/2 and all its pulses lie in the complemented portion. Subtract F(sa)=floor(a²/4) to get the lower bound in the display.
2. Reversing the whole period and then complementing all bits sends lane l to lane q−l and changes a phase with j complemented lanes into one with s−j. Every phase has exactly half a period's worth of ones, so excess at T is carried to excess at the reflected deadline. If a phase complements fewer than k lanes, its reflected-complement phase complements more than k, and the same lower bound applies. The phase with the first k complemented is invariant under this combined operation.
3. For that invariant phase it suffices to check rounds a≤q. For a≤k the whole-round excess is the displayed function. For k≤a≤q it is a(a−1)/2−floor(a²/4)−ka+k(k+1), convex as a function on the integers and zero at q, so cannot exceed the maximum on a≤k.
4. No partial round creates an extra maximum. For a≤k, as the next round's lanes l arrive, the excess increments are 0 up to floor(a/2), then −1 through a, then +1 through k, then 0. The maximum within that round is therefore at an endpoint. For k≤a<q, the increments are −1 only for floor(a/2)<l≤k and 0 otherwise, so the beginning is largest. Reflection handles the other half of the period. Complete periods add the same count to every phase.

The main term follows by maximizing ka−3a²/4+O(a) at a near 2k/3. The exact values for s=2,4,8,16,32,64,128 are 1,2,7,24,91,352,1387.

## Exhaustive small-period check

```js
for(const s of [2,4,8]){
 const q=s+1,k=s/2,ideal=[];
 for(let t=0;t<=2*s*q;t++){
  let sum=0;
  for(let l=1;l<=s;l++){
   const n=Math.max(0,Math.ceil((t+1-l)/s));
   const c=Math.max(0,Math.min(q,n-l));sum+=Math.min(c,n-c);
  }
  ideal.push(sum);
 }
 let best=Infinity,chosen;
 for(let m=0;m<1<<s;m++){
  let worst=0,got=0;
  for(let t=1;t<ideal.length;t++){
   const l=1+(t-1)%s,j=Math.floor((t-1)/s);
   got+=Number(l<=j&&j<l+q)^((m>>(l-1))&1);
   worst=Math.max(worst,got-ideal[t]);
  }
  best=Math.min(best,worst);
  if(m===(1<<k)-1)chosen=worst;
 }
 let target=0;
 for(let a=0;a<=k;a++)target=Math.max(target,k*a-a*(a-1)/2-Math.floor(a*a/4));
 if(best!==target||chosen!==target)throw Error([s,best,chosen,target]);
}
```
