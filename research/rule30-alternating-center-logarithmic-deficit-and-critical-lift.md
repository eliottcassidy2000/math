# A moving-edge logarithmic deficit under actual Rule 30 alternation

Suppose the center of the **single-cell Rule 30 impulse** eventually alternates. Let K of its first m complete retained-mark gaps, starting in the alternating tail, have exactly three zeros. Let L=Σ(g+1) be the number of sample intervals used by these gaps, so real duration is 2L. Then

    m − 4K ≥ (2/11) log₂ m − O(1),
    L − 13K ≥ (7/11) log₂ m − O(1).

The constants hidden in O(1) may depend on the onset and initial mark. This goes beyond the optimal free-strip rates: a strip can repeat the optimizer forever or splice deviations at essentially arbitrary sparse positions. The actual moving edge forbids arbitrarily long critical slabs relative to their start time. The logarithmic losses still do **not** rule out attaining the same limiting rates, or rule out eventual alternation.

## The edge makes departures recur on at most a geometric scale

Use the [unique critical cycle 3411](https://github.com/eliottcassidy2000/math/blob/3ed67e7061588ca614ea38d7667d3a83b530a129/research/rule30-width21-unique-gap-three-extremizer-and-stability.md). A run using just its four distinguished edges is a slab on which the masked first-right column is 26-periodic, in real ticks. The [masked left inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md) compares start times s and s+26. If the slab beginning at s lasted to time 2s+51 inclusive, the requisite s+26 masked samples would agree in the shifted comparison, and the center samples already agree by alternation. The later row has an occupied edge at −(s+26); the earlier row cannot. In particular the duration of a critical run starting at s is at most s+52 (a deliberately loose endpoint convention).

Let a_j be the starting tick of the j-th off-critical gap. Its duration is at most 10 ticks. Therefore a_(j+1)≤2(a_j+10)+52, or

    a_(j+1)+72 ≤ 2(a_j+72).

There must be infinitely many departures, since otherwise there would be an infinite critical slab. If T is the last tick of a block of m complete gaps, the departure count O(T) is at least log₂ T−O(1), equivalently log₂ m−O(1), because all gap durations are between 4 and 10 ticks. Whether one counts a last partial gap changes this only by a bounded amount.

The [sharp second-potential inequalities](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) give cumulative slack S₁≥(2O−82)/11 and S₂≥(7O−301)/11. Each original weight is a bounded potential difference minus its cumulative slack. Substituting the departure bound yields the two logarithmic deficits.

## The critical periodic trace is itself not a whole-line time-periodic torus

For the repeated marked gap pattern 3411 the 26-tick mask has ones at 0, 8, 18 and 22. The center/mask determine the first left column exactly. Under [the sideways finite period map](https://github.com/eliottcassidy2000/math/blob/b9c2c2391988ad7d57034fda66ac2d172e93a5ef/research/rule30-periodic-center-mask-exact-lifting-and-gap-three.md) the distinguished period-26 pair has **preperiod 2149** and spatial cycle length **75998**, not a return to the original pair. Therefore it admits no whole-line time-periodic lift at any multiple of 26. This separate finite orbit assertion also does not exclude a time-aperiodic right half carrying the specified mask without the singleton's initial condition.

~~~js
const p=26,M=2**p-1;
const C=Array.from({length:p},(_,i)=>i%2?2**i:0).reduce((a,b)=>a+b,0);
const A=[0,8,18,22].reduce((a,i)=>a+2**i,0);
let L=M^A,R=C,S=new Map(),j=0;
for(;;j++){
 const k=L*2**p+R;
 if(S.has(k)){if(S.get(k)!==2149||j-S.get(k)!==75998)throw Error("trace");console.log([S.get(k),j-S.get(k)]);break;}
 S.set(k,j);
 [L,R]=[(((L>>>1)|(L<<(p-1)))^(L|R))&M,L];
}
~~~
