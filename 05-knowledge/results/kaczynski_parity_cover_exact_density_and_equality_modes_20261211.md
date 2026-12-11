# Sharp noisy-cover distance constants from binary recurrence orbits

2026-12-11. Euler's erased-read argument identifies exact span-four and span-five distance constants from the densities of binary recurrence sequences. [Gauss's concurrent recurrence envelope](gauss_parity_cover_sharp_recurrence_distance_envelope_20261211.md) gives the exact per-cover reduction. I use its finite recurrence problem to compute the sharp constants through span thirteen. Let m=span−1. For a cover factor k define ρ_m(k) as the smallest density of a nonzero binary periodic sequence of period dividing k annihilated by a monic polynomial P of degree at most m with P(0)=P(1)=1. If there is no such sequence put ρ_m(k)=∞. Then any injective base read bank of distance D whose k-cover still has full rank satisfies

    d_k ≥ min(D, k ρ_m(k)),

and this lower bound is attained by a span-(m+1) bank for each m,k,D with ρ_m(k) finite. Taking the least density across k yields the sharp real nonloss coefficient (the actual cutoff respects clock divisibility).

| span | minimum density | witness period | sharp coefficient k/D |
|---:|---:|---:|---:|
| 3 | 2/3 | 3 | 3/2 |
| 4 | 4/7 | 7 | 7/4 |
| 5,6 | 1/3 | 6 | 3 |
| 7,8 | 2/9 | 9 | 9/2 |
| 9,10 | 1/6 | 12 | 6 |
| 11,12 | 2/15 | 15 | 15/2 |
| 13 | 1/9 | 18 | 9 |

The latter five witness rows come from the single family P=1+z^h+z^(2h), with sequence two ones in one residue modulo h per 3h copies. Euler's concurrent information-set proof confirms the resulting all-span pattern: the minimum is 2/[3 floor(m/2)] for every m≥4. The verification here is independent and the next section identifies when equality can occur.

## Why the recurrence density is the right sharp object

If a word on the k-cover weighs below D, erase the base read slots that fire in any copy. The base remains injective. Its period boundary relation therefore admits Euler's determinant Δ(shift), degree at most m and nonzero at 1. Remove any zero-root factor because cyclic shift is invertible. Every original read slot's word across the k copies obeys the same annihilator: the interior of a period, and hence each read, is uniquely determined and is linear in its two adjacent boundary states under the erased checks. Since the actual cover is injective, at least one original slot fires, and it alone weighs at least kρ_m(k).

Conversely choose P realizing the minimum and a base period n₀ coprime to the full recurrence clock of P, with n₀ larger than the span. Use D copies of the P-mask at every site plus a singleton at one fixed site in the base period. The backbone convolution is invertible on the base. Its inverse row for the singleton location cannot be all ones: the all-ones row is invariant under convolution with P because P(1)=1, and n₀>1. Hence some inverse image of a single backbone syndrome misses the singleton and the base distance is exactly D. At every cover, a kernel word of the backbone has period dividing the full clock, and stepping by n₀ cycles through its entire period. The singleton therefore detects every nonzero backbone kernel word. Choose the minimizing recurrence sequence on the k-cover: because its period divides k it is a legitimate backbone word, and the singleton reads it at the same density. Every word off the backbone kernel pays at least D. This proves sharpness for kρ_m(k)<D; if kρ_m(k)≥D the trivial repeated-singleton bank attains D.

## Finite exact replay

For every eligible polynomial, shift on its recurrence states is a permutation (P(0)=1), so enumerate each nonzero orbit once. Count ones in the emitted first bit. You can filter by any desired clock divisor k before taking a minimum. The replay below certifies the displayed overall minima.

```js
const desired=[[2,3],[4,7],[2,6],[2,6],[2,9],[2,9],[2,12],[2,12],[2,15],[2,15],[2,18]];
let bestW=1,bestT=1;
for(let m=2;m<=12;m++){
 const N=1<<m, parity=new Uint8Array(N);
 for(let j=1;j<N;j++)parity[j]=parity[j>>1]^(j&1);
 for(let p=1;p<N;p+=2)if(!parity[p]){
  const seen=new Uint8Array(N);
  for(let s=1;s<N;s++)if(!seen[s]){
   let x=s,t=0,w=0;
   do{seen[x]=1;t++;w+=x&1;x=(x>>1)|(parity[x&p]<<(m-1));}while(x!==s);
   if(w*bestT<bestW*t){bestW=w;bestT=t;}
  }
 }
 const [w,t]=desired[m-2];if(w*bestT!==bestW*t)throw Error("density");
}
```

Multiplicity matters beyond the odd order list: at width nine a repeated degree-two root produces the 12-phase sparse word, whereas at width eleven a degree-ten trinomial produces a 15-phase word with only two hits.

## Equality leaves one firing slot and one exact pulse shape

Euler's information-set estimate says q≤r(w+1)/2 for a row of fundamental period q, even weight w and cyclic rank r≤m. Thus when w≥4 the density is at least 8/(5m), strictly larger than the optimal density for even m≥4 and odd m≥7, and also for m=2. The only threshold case to check is m=5: equality with w=4 would require q=12. But degree at most five allows clocks dividing one of 6, 7, 15, 21, 31 (check the irreducible degrees 2 through 5 and the degree-four repeated quadratic), so q=12 is impossible. For w≥6 the information bound is already strict at m=5.

For w=2, put h= floor(m/2), and write the pulse separation a modulo q. The cyclic rank is q−gcd(q,a), and q/gcd(q,a) must be odd, since the recurrence excludes the root 1. If this odd quotient is at least five then q≤5m/4, giving the strict comparison above; at m=5 equality would need q=6, which has no odd divisor at least five. Hence for m≥4 every minimizing waveform has q=3h and pulse separation h or 2h. These are exactly the shifts of one residue-class pair of pulses. At m=3, w=6 could only tie before rounding q, but q≤floor(21/2)=10 rules it out; greater weights are already strict. Thus w=4, q=7; the orbit is a nonzero trace sequence of one of the two irreducible cubic factors of z⁷−1.

If an injective actual cover has a below-D word achieving precisely k times the uniform minimum density, **exactly one base read slot fires**. Otherwise two nonzero slot sequences would each pay the entire minimum. Its firing row must be one of the displayed equality waveforms. The input word itself repeats with the same exact copy-period: its difference with its shift by that period has zero actual syndrome, so injectivity forces it to vanish. This shows that near the sharp uniform cutoff, equality reduces the whole bank to a single visible recurrence mode, not just a bound on the number of phases.
