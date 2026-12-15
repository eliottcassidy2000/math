# Exact sparse-edge verification of Gilbreath apices and midpoint reads through 100 million

The [fixed-depth binary-tail certificate](https://github.com/eliottcassidy2000/math/blob/49cdde40c23dda694aae16009be9b366832f07de/research/weil-gilbreath-binary-tail-both-reference-apices-ten-million.md) through ten million only stores 160 right-edge entries. To extend the finite verification without fixing a depth in advance, store the actual early nonbinary band and use Lucas parity to recover any missing binary entries that a later gap needs. This is an exact continuation algorithm, not a new verification-record claim.

**Verified window:** all 5,761,455 prime labels ≤100,000,000, ending at 99,999,989. There were no actual apex failures on odd-prime prefixes and no failures of the artificial midpoint-apex-zero test (hence no failure of either gap-0 or gap-2 representative). The largest depth with an even interior value above 2 was **174**, first attained at 93,688,457. Extending the stored edge beyond the previous cutoff was necessary for the incoming actual gap at 361,298 updates and for the midpoint at 539,701 updates; these counts can overlap. The maximum number of binary-tail entries read in one update was 128, at the append of 20,831,533. The adaptive trace was compared against 58,240 direct triangular entries on sampled prefixes.

## Why a binary entry can be reconstructed, not guessed

For an odd-prime endpoint p_j with old interior depth d≤j−1, all source primes in its window are odd. Let q_l=(p_l−1)/2. Reduction modulo two turns absolute difference of the q sequence into ordinary addition. Therefore

    r_d(j)/2 mod 2 = XOR of (q_(j−s) mod 2), over submasks s of d.

Lucas's theorem gives precisely the submask list. In a tail *already certified binary* this bit determines r_d(j) itself, either 0 or 2. In a hot region it does not, and the algorithm never substitutes the parity for an unverified value.

Keep exact old edge entries through H, where H is at least the deepest known hot interior entry. Start the real continuation at the new even gap and simultaneously start the odd midpoint read of the old prefix at 1. Consume the old stored entries first. Past H, reconstruct binary entries by the submask rule until the real continuation is 0 or 2 **and** the odd midpoint is 1. From then on all remaining old binary entries keep both families in those respective states, so skip them. If you reach the old apex without skipping, explicitly check both states. The last old apex 1 gives the real next apex 1 and the artificial midpoint apex 0. While updating, retain the new hot entries and certify that every skipped depth was binary. Thus the required old-tail invariant holds at the next step. The prefix (2,3), with no interior coordinates and apex 1, starts the induction.

The final prime has no subsequent update in the sieve. A separate direct triangle using its last 257 genuine primes gives midpoint value 1 by depth 256. The already verified binary tail keeps it there until the apex. This checks the final midpoint without treating a composite label as a prime.

## Reproduction core

Starting with the increasing sieve array P indexed from 0 and containing 2,3, use an integer array R initially empty and H=32. This code leaves the base check at p_1=3 explicit and makes the retained-band invariant visible.

```js
const R = [];
const baseDepth = 32;
let H = baseDepth, maxHot = 0;
for (let i = 2; i < P.length; i++) {
  let x = P[i]-P[i-1], mid=1, d=1, newH=baseDepth;
  const lastOldInterior=i-2;
  const record = () => {
    R[d]=x;
    if (x>2) { newH=Math.max(newH,d); maxHot=Math.max(maxHot,d); }
  };
  for (; d<=H && d<=lastOldInterior; d++) {
    const a=R[d]; record();
    x=Math.abs(a-x); mid=Math.abs(a-mid);
  }
  let skipped=false;
  for (; d<=lastOldInterior; d++) {
    if (x<=2 && mid===1) { skipped=true; break; }
    let bit=0;
    for (let s=d;;s=(s-1)&d) {
      bit ^= (P[i-1-s]>>1)&1;
      if (!s) break;
    }
    const a=2*bit; record();
    x=Math.abs(a-x); mid=Math.abs(a-mid);
  }
  if (!skipped) record(); // d=i−1, the last new even entry
  if (x>2 || mid!==1) throw Error("finite certificate failed at "+P[i]);
  H=newH;
}
```

This has work proportional to the actually traversed prefix of each edge, plus the submask lengths of recovered tail entries. It does not assume a uniform bound on the band, on the first entry into the binary tail, or on the next genuine gap. In particular it supplies no uniform run or Cramér-scale estimate. The connection to [staircase survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) is the separately marked odd strand; the [shallow prospective cap](https://github.com/eliottcassidy2000/each-problem/blob/17bd339588a132afc2c3852a4b3a9f8e2dfcaeda/gilbreath/predictive-right-edge-parity-cap.md) is unnecessary for this exact verification, although useful for localizing individual candidate-gap queries.
