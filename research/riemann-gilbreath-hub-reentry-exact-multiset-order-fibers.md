# The reopened hub witnesses are rigid within their word multisets

Take the [named cap-291 witnesses at depths eight, nine and ten](https://github.com/eliottcassidy2000/math/blob/614e70847ffc6ee40421b4c46546fd664b4c7ec3/research/heraclitus-gilbreath-hub-admissibility-reopens-at-eight.md). Fix each multiset of physical return word IDs and vary the order. The full depth-specific prime banks admit **two of 40,320 orders at depth eight; one of 181,440 at depth nine; and one of 907,200 at depth ten**. In the eight-return fiber the only other order swaps word 0 and word 24 at returns 3 and 4. Those labels differ only in the second mixed-radix block, so the swap moves a single block setting between two physical positions. No nontrivial rotation survives in any of these fibers.

## Replay and exact counts

Take O in the [five-block compiler's order](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), and obtain phase boxes using collect(O,m) from the [depth four–seven census](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md). Choose the prime bank **before** restricting to the words of the multiset. At each prefix keep the remaining multiplicity of each word and a separate mask of feasible start phases per prime. Trying a word in the next position consumes one copy (try each distinct word only once) and intersects every prime mask with the phases in which the word is legal in that slot. As soon as a mask is zero reject that prefix. This pruning is exact because no suffix can add phases to a prefix's mask.

Counts of feasible prefixes of each length (including root):
```
8:  1,1,2,8,25,36,24,10,2
9:  1,8,4,8,34,25,11,1,1,1
10: 1,7,20,87,436,37,18,9,8,1,1
```
Full words:
```
8:  37,3,0,24,14,1,39,25
    37,3,24,0,14,1,39,25
9:  0,24,3,3,78,2,51,12,6
10: 3,0,0,30,75,72,14,3,15,7
```
The [symmetric return gauge](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md) distinguishes a commutative travel ledger from ordered guards. These counts show that the distinction persists one level higher, with equal-advance return words: even the entire word multiset is not a certificate. The [exact full counts](https://github.com/eliottcassidy2000/math/blob/79365894e2253718f3a3bb111c86b8322d35ef20/research/littlewood-gilbreath-hub-exact-reopened-nine-ten-counts.md) refer to all multisets combined; the present result makes no claim of rigidity under substitutions of new words. This is a phase-wheel result, not actual consecutive-prime realization.
