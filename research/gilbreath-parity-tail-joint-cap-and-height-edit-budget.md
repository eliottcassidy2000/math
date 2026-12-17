# A joint cap and height-edit budget for Gilbreath parity tails

This combines the [exact cap-only wheel horizon](https://github.com/eliottcassidy2000/math/blob/774be70f60f1d123119957951900be8652a0ff31/research/gilbreath-constant-parity-wheel-exact-capped-horizons.md) with the [marked two-offset span tax for near-half-edit tails](https://github.com/eliottcassidy2000/math/blob/1eab782e9fc9835528e75065e268116a6c86bfb4/research/gilbreath-parity-tail-edit-minimal-wheel-span-tax.md). The cap, edit budget, and total span are distinct constraints.

Let W be an odd squarefree wheel containing 3. In half-gap coordinates take a=1 for odd gaps or a=2 for even gaps. A gap equal to a is untouched; every other gap of that parity is an edit. Denote a cap on half-gaps by K. As before the survivors are gcd(x,W)=1 after a translation; the result applies to actual consecutive primes above the wheel factors as a necessary constraint.

## The exact cap for asymptotically half edits

The start of an untouched gap lies in the two-offset sieve gcd(x,W)=gcd(x+a,W)=1. Two consecutive untouched gaps are impossible mod 3. Moreover, if two untouched gaps are separated by just one edit, their starts have the same parity and belong to the same unique residue modulo 3. Thus their start distance is a multiple of 6, necessarily ≥6, and their intervening edit equals that distance minus a. For either a=1 or 2 that is greater than a.

Fix a parity and sort the two-offset survivors of that parity on the number line, periodically with period 2W. Let D_max be the maximum gap between these starts, including wrap. Then the exact half-gap cap permitting L/2+o(L) edits for arbitrarily large L on the wheel is

    K_* = D_max − a.

For K≥K_* use all consecutive two-offset starts, inserting the untouched-step landing just after each start. This yields an infinite alternating path with exactly half the steps edited over whole periods. For K<K_*, let H be the longest number of starts in an uninterrupted chain whose successive distances are at most K+a. This is finite and is computed by the longest consecutive run of allowed gaps plus one. No chain can jump an over-cap gap between consecutive sieve starts. The other parity has the same H and D_max by translation by W.

If a finite path has U>0 untouched gaps and E edits, split the untouched gaps into b blocks separated internally by exactly one edited gap. Each block has ≤H untouched gaps. Between blocks there are at least two edits, hence

    E ≥ U+b−2 ≥ U+ceil(U/H)−2.

In particular, for fixed K<K_* and L=U+E→∞ one has liminf E/L≥(H+1)/(2H+1)>1/2. This gives necessity without assuming the path is exactly alternating. The bound on edit fraction need not be sharp below K_*.

On the wheel through 13, D_max=60 in the odd branch and 66 in the even branch, so the near-half-edit caps are **59** and **64**. This is much larger than the caps 13 and 22 required for infinite parity-only wheel paths.

## Finite optimum at width 64

One can solve the exact finite tradeoff without forcing alternation. Build the wheel digraph with edges x→x+g mod W for each allowed gap g∈{a,a+2,…,K}, marking the edge with ([g≠a],g). The lexicographically least sum along L steps gives the fewest edits and, among those paths, the least half-gap span. Initialize zero at every starting residue and update one step at a time. Finite residue paths lift uniquely once the initial integer site and the marked gaps are fixed, so the optimization is exact for the wheel.

Here are selected rows for L=64 and W=15015:

| parity | cap K | minimum edits | least half-gap span at that edit count |
|---|---:|---:|---:|
| odd | 7 | 45 | 238 |
| odd | 9 | 41 | 232 |
| odd | 17 | 36 | 286 |
| odd | 27 | 35 | 340 |
| odd | 29 | 32 | 562 |
| even | 10 | 42 | 380 |
| even | 16 | 37 | 440 |
| even | 26 | 34 | 482 |
| even | 28 | 32 | 554 |

Thus **exactly half the gaps edited** first becomes feasible at cap 29 when odd and 28 when even, by monotonicity and the immediately preceding cap row. At those caps a minimally edited 64-gap tail needs full span respectively 1,124 or 1,108 in prime-value coordinates. An arbitrarily long near-half-edited tail needs the stricter caps above. Neither statement claims wheel-optimal positions are consecutive primes.

## Replay

The two entries of the lexicographic weight fit into one exact integer by multiplying the edit count by K L+1, which exceeds every possible half-gap span.

```js
undefined
for(const a of [1,2]) {
  for(const K of (a===1 ? [7,9,17,27,29] : [10,16,26,28]))
    console.log(a,K,exact(15015,a,K,64));
  const [threshold]=blocks(15015,a,200);
  console.log("sharp asymptotic cap",a,threshold);
}
```

The finite wheel calculation does not bound tails with larger gaps or settle the prime-2 leading wall. For literal recurring prime gaps, the complementary [Selberg interval argument](https://github.com/eliottcassidy2000/math/blob/aa910d193e0908911111bcde3ad97c72b7a0d685/research/gilbreath-literal-gap-edit-selberg-logarithmic-span-bounds.md) addresses how the required span grows with tail length.
