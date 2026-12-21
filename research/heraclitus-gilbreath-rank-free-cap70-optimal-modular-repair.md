# Five modular actions are necessary and sufficient for the rank-free cap-70 repair

[Cauchy's depth-six result](https://github.com/eliottcassidy2000/math/blob/44af80fe8fb5fe6ff8492ae6dac79a467ee24f75/research/cauchy-gilbreath-rank-free-sharp-cap70-depth-six.md) reuses one 122,188-jump unindexed prime chain. It leaves 32 possible placements after screening modulo 3 and 5 and applying the already supplied divisor and prime witnesses. [Erdős's independent reconstruction](https://github.com/eliottcassidy2000/math/blob/09d898812c25630be88cd4f602269b6b178b3ffd/research/erdos-gilbreath-rank-free-sharp-row-six-cap70.md) instead permits the four unmarked templates until placement. Keep Cauchy's stronger baseline here and price only what must be added.

**Exact mixed repair.** A modular action screens every proposed endpoint for divisibility by one chosen prime (proper multiples only). An interior-prime action certifies a named prime, removing all placements that skip it. In this model **five** additional actions are necessary and sufficient:
```
moduli 7, 11, 31, 701; interior prime 4,652,579.
```
Moduli 7 and 11 alone bring 32 placements down to five. Among those, the first three all contain 4,652,537=701·6637, the fourth contains 4,652,573=31·150083, and the last skips 4,652,579. If one prices each individual divisibility witness separately and allows no further global modulus, the exact minimum is 11 individual actions (so Cauchy's original bank is optimal for that model). With free mod 7 the individual minimum is six; with free mods 7 and 11 it is three.

**Five-action lower certificate.** Below, a minus sign means a permitted modular action at that prime (all prime divisors of proposed composite endpoints are listed); plus means a prime strictly inside a proposed gap. These five candidate placements have *disjoint complete sets of possible actions*. The displayed winning bank hits each.
```
15203927,15203933,15203941,15203953,15203963,15203969,15203977,15204131 : -11,-17,-103,-19,-1382179,+15203957,-593,-25639,-457
4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652581 : +4652579
4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652573 : -31,-150083
4652353,4652507,4652513,4652521,4652533,4652539,4652551,4652557 : -7,-983,-4733,-43,-13,-29,-41
4652353,4652503,4652507,4652513,4652521,4652533,4652537,4652551 : -691,-6733,-701,-6637
```
A proper-divisor check at a single endpoint is no stronger than screening by a prime factor of that endpoint, so allowing such named divisibility checks alongside modular actions does not evade the lower bound. The result fixes the existing chain, all earlier checks, mod 3 and 5, and the explicit candidate placements. It does not claim optimality over choices of baseline chain, other types of arithmetic relations, or the entire wall.

**Replay.** Use Cauchy's standalone proof through the definition of inside(), and obtain the 32 placements by:
```js
const root=[...seen.values()].filter(q=>!q.some(x=>comp.has(x))&&!inside(q,chain));
```
For each q, factor every composite endpoint by trial division and list every true prime strictly between consecutive proposed endpoints. An endpoint's access list for *individual* checks records the endpoint, not each divisor; for *modular* checks it records the prime divisors. Both sets are exact because those are all actions in their respective models. To reproduce individual optima, store one 32-bit (or BigInt) coverage mask per action, optionally remove candidates already screened by the free moduli, and branch on a candidate with the fewest available actions. For each available action recursively subtract its coverage and charge one; equal or contained action masks may be discarded at equal price. The minima for free modulus sets ∅, {7}, {7,11} are 11,6,3; undominated action counts are 13,6,3. Every action and the local sharpness example remain on the same finite prime panel. No extra rank or parity tape is used.
