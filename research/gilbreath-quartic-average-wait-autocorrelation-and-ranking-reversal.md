# Quartic mean waits measure cyclic autocorrelation, not worst waits

The [arbitrary-exception theorem](https://github.com/eliottcassidy2000/math/blob/67d5d959725a15bcfbc72460f46ee559d88a21cf/research/fermat-quartic-alias-all-exception-wait-law.md) maximizes over starting checkpoints. At a fixed intercept, choose the start uniformly over a lap instead. The exact mean measures a different invariant and can reverse the ordering of palettes.

For positive cyclic stop gaps g_i, i modulo M, with sum Q, let μ_s be the mean inclusive window length to see s stops. Write C_j=Σ_i g_i g_(i+j). Then μ_1=(Q+C_0)/(2Q), μ_(s+1)−μ_s=C_s/Q, and μ_(s+M)=μ_s+Q. Indeed the g_i possible starts in the interval ending at stop i give one-stop waits 1,…,g_i; extending from s to s+1 stops adds g_(i+s) for each of those starts. For known Q and M the complete mean curve is equivalent to the gap autocorrelation. This is the nonnegative analogue of the [cyclic tournament simplex metric](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md): Fourier magnitudes survive, phases do not. The worst window, by contrast, uses the largest sum of s successive gaps.

At b=0, set the request masks to 9 and 33 in order (60,62,66,68,−30,−28,−24,−22), with all unrequested owners duplicated. The masks request {60,68} and {60,−28}. The exact stops give:

| Requests | Stops | Max one-stop wait | Sum of one-stop waits | Sum of two-stop waits |
|---|---:|---:|---:|---:|
| 60, 68 | 69 | 385 | 2,345,834 | 4,694,333 |
| 60, −28 | 69 | 385 | 2,123,626 | 5,429,284 |

Divide the last columns by Q=15,015 to get their uniform means. The second palette is faster on average when waiting for one stop, but slower when waiting for two. The stop count and sharp one-stop maximum at this phase are identical. This explains why the [two-count palette decoder](https://github.com/eliottcassidy2000/math/blob/13494f96cfa567ef765d3bf14afbd2e7c4b80eda/research/gilbreath-quartic-alias-two-count-palette-decoder.md) requires another marked phase.

Replay: restrict the checkpoint code in the prior waiting theorem to E=9,33 and b=0, then:
```js
const g=J.map((x,i)=>i?x-J[i-1]:x+Q-J.at(-1));
const a=g.reduce((s,x)=>s+x*(x+1)/2,0);
const b2=a+g.reduce((s,x,i)=>s+x*g[(i+1)%g.length],0);
console.log(J.length,Math.max(...g),a,b2);
```

Even *all* means need not give the worst guarantee: synthetic cyclic gap words (2,2,2,1,1,2,1,1) and (2,2,1,2,2,1,1,1) share Q=12 and autocorrelation (20,18,17,18,18,18,17,18). Their respective worst waits for three stops are 6 and 5. Exhaustive enumeration of binary gap words through eight stops shows eight is the smallest such length. A direct replay also averaged the first twelve waits from all twelve starting positions in both examples and got identical values. This separates timing laws, not actual primes or Gilbreath's anchored wall. The [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) motivates keeping the starting phase, and the [three-state waiting transient](https://github.com/eliottcassidy2000/math/blob/6ae73c04cedad60a8fac152301434e7f13e50f29/research/periodic-checkpoint-minimum-density-sharp-transient.md) highlights why averaging and maximizing are distinct from the number of stops alone.
