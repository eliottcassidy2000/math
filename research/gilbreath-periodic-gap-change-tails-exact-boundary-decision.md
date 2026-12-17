# Gilbreath on periodic gap-change tails: exact decision and period doubling

The [finite-shock recovery theorem](https://github.com/eliottcassidy2000/math/blob/991c610ee61cf0159251aa5236fb67c9ff172693/research/gilbreath-eventual-recovery-after-finitely-many-large-gap-changes.md) uses a nondyadically-periodic parity tail. For a different class, when the *integer* gap-change tail is eventually periodic, there is an exact finite decision for whether the physical leading boundary returns to 1 and stays there. A one-sided prefix can double a temporal period even if the periodic tail itself is zero.

## Finite recurrence and the complete decision

Let g be the sequence of positive half-gaps from 3 onward, and w_i=|g_(i+1)−g_i|. Suppose w is specified by a finite prefix of length m and an integer period of spatial length p after it. Put B=max w. Work with the m prefix coordinates followed by one copy of the p tail coordinates. Under adjacent absolute difference only the tail wraps around to itself; no wrap is allowed from its last coordinate into the prefix. This finite state exactly evolves w. The tail alone is the classical cyclic Ducci map, as in [Breuer's primary treatment](https://doi.org/10.1017/S0004972719000212). In the mixed system the leftmost entry of the row after r differences is exactly the complete half-gap tip on the first r+2 half-gaps, not just its parity.

For the full triangle starting at 2,3, track the odd boundary A. Each new half-gap tip T updates it by A↦|A−2T|. Values stay in a bounded interval, even if the half-gaps themselves are unbounded, because every T after the first is at most B. Once the tip sequence enters a cycle, the decision has three cases:
- If the cycle contains T>=2, eventual leading 1 is impossible: any run that stayed at 1 would break at the next such tip.
- If the cycle is binary and has a 1, each 1 lowers any current odd value above 1 by two, so eventual leading 1 is guaranteed.
- If the cycle is all zero, the value at the start of that cycle stays forever; test whether it equals 1.

This decides the full boundary of each specified eventual-periodic input. It does not give a stopping rule for arbitrary prime gaps.

## Period bound from a one-dimensional return map

Let Q be the temporal period of the eventual tail orbit (not necessarily p). Suppose a coordinate is fed from the right by a word of temporal period q after some time. At one fixed phase its one-period return is a composition of maps x↦|x−a|. Each map is 1-Lipschitz. Every permutation cycle of a 1-Lipschitz map on a finite subset of the real line is an isometry: follow any pair until both have returned, and none of the weakly decreasing distances could have decreased strictly. On a finite line the only isometries are the identity and reversal, since the unique pair at the diameter must be fixed or exchanged, and distances from an endpoint determine the remaining images. Therefore the new coordinate is eventually periodic with period dividing 2q. Entering that scalar cycle takes at most B+1 one-period returns.

Inducting from right to left gives a period dividing Q·2^m for the entire mixed row and for its first-coordinate tip. After the tail has stabilized, a conservative transient bound for the prefix is (B+1)Q(2^m−1). The same return-map argument applied to the odd boundary supplies at most one more factor of two. This is the contrast with an [affine Collatz inverse branch](https://github.com/eliottcassidy2000/math/blob/fe54e95aea30920b2b6b5a7954264ea3ce615d2f/research/heraclitus_collatz_third_square_join_exclusion_85_whole_initial_ascent.md): here every step is nonexpansive on the one retained integer, whereas an inverse Collatz branch has variable affine slope. The period argument does not carry over to Collatz.

If p is a power of two, after p cyclic differences the whole tail is even because the parity operator is 1+shift. Divide by 2 and repeat; the integer maximum decreases by at least a factor of two at each such stage. The tail therefore becomes zero after at most p·ceil(log₂(B+1)) rows. For a zero tail the rightmost of the m prefix coordinates then stays constant, sharpening its period bound to 2^(m−1) for m>=1.

## Exact integer period can exceed the binary one

Take w=(23,28,16,45,67,52,0,0,...). It is realized by positive half-gaps g₀=1 and g_(i+1)=g_i+w_i. Iterating with the zero right boundary enters an exact period 16 after 13 iterations, at state (2,24,15,22,15,52). The tip orbit is
```
2,22,13,11,9,19,6,0,6,18,9,7,5,23,10,4.
```
Modulo 2 it has period 8, and a binary-only zero-boundary system with six coordinates cannot exceed period 8 because (1+shift)^8=1 there. The integer carrier doubles the observed clock without adding coordinates. It is not equivalent to the cyclic six-position Ducci problem.

```js
const a0=[23,28,16,45,67,52], want=[2,22,13,11,9,19,6,0,6,18,9,7,5,23,10,4];
let a=a0,t=0;const seen=new Map(),tip=[];
while(!seen.has(a.join())){
 seen.set(a.join(),t++);tip.push(a[0]);
 a=a.map((x,i)=>Math.abs(x-(a[i+1]??0)));
}
const start=seen.get(a.join());
if(start!==13||t-start!==16||tip.slice(start).join()!==want.join())throw Error("period");
console.log(start,t-start,tip.slice(start));
```
