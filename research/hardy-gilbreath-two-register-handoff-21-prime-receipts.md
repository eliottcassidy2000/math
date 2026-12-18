# The 15-fault Gilbreath handoff needs a height, not the whole height profile

This audits the [21 touching receipts on consecutive primes](https://github.com/eliottcassidy2000/abstract-structures/blob/0e419047335d335df8b4fd62564afe742234dea8/research/gilbreath-packed-15-phase-fault-prime-chain-through-2999999.md) in response to the [seminar reentry question](https://app.slack.com/archives/C0CR5PHT4LR/p1797553533981529). It addresses the mixed-dyadic-block certificate, not the full unsigned evolution.

## Compression lemma

Write `A` for the incoming integer edge, `M=max(1,max A)`, and `l_h=max{j:A_j≥h}`, with missing maxima −1. Let `E(x)` give the earliest ending eligible phase block starting at or after `x`, or infinity. At request `d`, let `B_d` be the integer opposite-boundary cap and `H=max(M,B_d,2)`. The archived test starts at `z=−1` and replaces `z` by `E(d+max(z,l_h))` for `h=H,H−1,…,2`.

If the first finite block endpoint is at least `l_2`, the whole list of integer cutoffs after the first step is redundant: every later `l_h≤l_2`, and the endpoints increase. The first cutoff is `l_M` if `H=M`, and −1 otherwise. Thus the same parity bank and opposite-boundary cap, together with just `(M,l_M)`, give the exact same schedule on this range. In the all-binary case record `M=1` and a sentinel for the address. A sufficient guard for the 15-fault aligned dyadic menu is `d+30≥l_2`: eligible blocks have width at least 32 (the maximum distance for width `b` is at most `b/2+1`), and every first start is at least `d−1`. Keeping `l_2` as a third integer allows this guard to be checked where it has not already been certified.

Equivalently, without any guard, put `G_d(t)=E(t+d)` with infinity absorbing. Monotonicity lets the updates distribute over max, so the last endpoint is exactly `max_{2≤h≤H} G_d^(h−1)(l_h)`. In the observed deep regime, the first block already passes every remaining hot coordinate.

## First touching join: a false approval if the height is erased

The full replay reproduces 190,819 appends through prime 2,999,999, and an independent truncated rerun duplicates the first four completed cutoffs. At anchor **353,917**, the true incoming old cap is 8, the rightmost height-8 entry is at depth 6, and the rightmost entry above 1 is at depth 13. At request **4,226** (prime **408,719**), the opposite cap is 5. The correct test asks for seven pulse blocks; its first six end at 4319, 8607, 12927, 17279, 21631, 25983, and the seventh is unavailable. The confirmed receipt stops at request 4,225, prime 408,713.

Replace the old integer edge with its parity vector, keeping the phase bank and the genuine opposite cap unchanged. It now asks for only four pulses and falsely approves 4,226. Restoring the cap 8 but dropping all last-high positions gives the correct failure at this particular join. The same cap-erasure failure already repeats at anchor 463,781, request 4,738 (prime 525,409), with old/opposite caps 9/7. **False approval here means failure to reproduce the published certificate's cutoff, not failure of the actual Gilbreath wall.** Parity projection is a synthetic erasure of a genuine state, not a claim of two distinct actual prime histories sharing the entire phase tape.

## All 21 anchors

Across the actual anchors, the rightmost nonbinary depth is at most 77. Therefore the two-integer summary is exact for **every request of 47 or more appends at all 21 anchors**. All 21 published accepted lengths and all 20 evaluable next lengths are in this range. Erasing the integer register changes the rejected next-length answer at **12 of the 20** nonterminal cutoffs. The last row stopped at the sieve horizon, not a rejected extension.

| Anchor | Accepted length | M | Last at M | Last above 1 | Parity-only accepts next? |
|---:|---:|---:|---:|---:|:---|
|299993|4289|5|0|3|no|
|353917|4225|8|6|13|yes|
|408713|4225|5|0|1|no|
|463781|4737|9|0|13|yes|
|525397|6137|8|7|13|yes|
|606811|5441|10|0|7|yes|
|679891|18304|4|0|10|yes|
|928427|5569|14|3|37|yes|
|1005679|4865|7|1|4|no|
|1073383|6913|13|1|7|yes|
|1169029|6401|1|-1|-1|no|
|1258871|8737|12|0|7|yes|
|1382039|7489|15|9|15|yes|
|1488239|3969|8|1|19|no|
|1545007|29249|4|2|3|no|
|1965289|7617|20|15|77|yes|
|2075867|11777|14|0|35|yes|
|2247941|33089|6|0|16|no|
|2735581|7553|27|0|11|yes|
|2847083|9761|4|1|14|no|
|2993083|472|13|0|3|horizon|

## Replay addition

Use the pinned packed replay above. In its inner candidate loop, at the first rejected request, compare the three terminal scans below. This makes no changes to the genuine prime inputs or phase eligibility array. Compute the last nonbinary address as `A.hot()-1` before advancing the old edge. Evaluate the parity projection on rejection to obtain the last column of the table.

```js
function scan(height, lastAt, nextEnd, L, d) {
  let z = -1;
  const steps = [];
  for (let h = height; h >= 2; --h) {
    const q = d + Math.max(z, lastAt(h));
    if (q >= L || nextEnd[q] === L) return {pass:false, steps};
    z = nextEnd[q];
    steps.push(z);
  }
  return {pass:true, steps};
}
// Original, parity projection, and two-register read:
const exact = scan(H, h => last[h], next, L, d);
const erased = scan(Math.max(cap,2), () => -1, next, L, d);
const thin = scan(H, h => h === M && M > 1 ? last[M] : -1, next, L, d);
if (d + 30 >= last[2] && JSON.stringify(exact) !== JSON.stringify(thin))
  throw Error("compression rule");
```

## What has and has not been made composable

The compressed register evaluates the **next receipt’s pulse test** given its opposite-boundary input. It cannot currently regenerate its successor from a parity-only phase exit: the maximum and its address must still be supplied from a new exact edge or a separate unsigned theorem. This is the same distinction made in the [two-collar exit counterexample](https://github.com/eliottcassidy2000/abstract-structures/blob/422d42aef51055ae295514b56192f0d1ac4d4d6f/abstract-concepts/gilbreath-two-collar-actual-prime-exit-alias.md), but about a different readout. Neither answers indefinite reentry.
