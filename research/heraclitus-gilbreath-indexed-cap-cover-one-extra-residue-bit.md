# Trade one indexed half-gap bit for a prime witness

Use [Lagrange's indexed parity credit](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md) on the same eight prescribed cap segments, with a new choice: an indexed witness jump can use **at most one** observed second bit of one enclosed half-gap. The extra bit changes an arithmetic budget, not the verified height shell.

## Sharp edge test

For a proposed edge let E be its known half-gap span minus the sum of the parity-only positive minima (1 for odd and 2 for even). For the selected slot k replace its parity-only minimum m by the least positive representative q in its observed mod-4 class; hence q is 1, 2, 3 or 4. The residual is D=E−(q−m). If some slot remains unmarked, the exact largest marked value is q+4 floor(D/4). Any unmarked slot of parity minimum u can reach u+D: put the whole residual there. These maxima are separately attained, even when D is 2 modulo 4, because a remaining unmarked slot can pay the leftover two. If there are no unmarked slots, require D divisible by four. Reject negative D. Testing these maxima against the cap is exact in the positive-integer residue-and-span relaxation, not a claim that maximizing tapes are realizable consecutive primes.

Four prefix counts, one for each mod-4 class in the actual tape, tell the offline selector whether a candidate bit of each type exists. The verifier needs only the named selected bit, not those four arrays. The unmarked maximum uses the largest remaining parity minimum after removing that selected slot. If the parity-only edge passes, charge no bit. Otherwise charge one bit exactly when at least one of the four present types passes.

## The finite tradeoff

Minimum-cost paths on rank indices give the joint optimum for any assigned bit price. Subintervals preserve feasibility: any proposed counterexample on the subinterval can extend by the actual fixed exterior values of the original interval, including an observed bit that was discarded by restricting to the subinterval. Thus one may stop extending an edge after the first right endpoint for which neither version passes; sums and counts need only O(1) per surviving right endpoint. This does not imply greedy optimality with mixed prices; the path calculation uses the usual forward minimum-cost recurrence.

On the original eight forced segments with the eight right endpoints preverified, the unmarked baseline is 100,476 additional ranked prime witnesses. The exact optima (a displayed minimizing path, not necessarily the only one) were:

| Price of one bit relative to one ranked witness | Additional ranked witnesses | Added bits | Priced sum |
|---:|---:|---:|---:|
| 1 | 99,545 | 931 | 100,476 |
| 1/2 | 99,012 | 1,997 | 100,010.5 |
| 1/4 | 98,410 | 4,039 | 99,419.75 |

So in this model the new option does not save total observations if the two are priced equally. If one bit is cheaper than a ranked witness, the trade is genuine. A selected edge from prime 8,231,287 to 8,231,507 covers 25 indexed half-gaps at cap 77; the bit is part of the certificate, not a primality or rank proof.

For replay sieve from 3 through 16,290,089 and use ranks beginning at zero, split indices (4009,7884,15395,30747,61514,125575,256613,518330,1048576) and caps (36,43,43,57,66,74,77,77). For each segment set dist(left)=0; at each reachable rank enumerate right endpoints until the edge test fails completely. Relax dist(right) by dist(left)+4+beta if using a bit and by dist(left)+4 otherwise, with beta=4,2,1; replace a predecessor only on strict improvement. Backtrack from the segment right end; subtract eight fixed right endpoints from the combined edge count. The equal-price edge counts by segment are (502,902,1999,3162,6030,11651,23857,51450), with added bits (13,14,38,47,0,0,233,586).

This uses certified ranks, the original parity tape, and selected extra indexed gap observations. It does not pay for certifying ranks or parity and does not derive a binary reset or a uniform prime-gap cap.
