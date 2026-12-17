# Upgrading a shared-start calibration costs exactly one residue

Use the slots, normalized anchor bits, and minimum literal exception sets in the [three-width frontier](https://github.com/eliottcassidy2000/math/blob/171165d9d17c004616ef5c504c13a54b407cec50/research/gilbreath-three-sharp-widths-common-calibration-period-frontier.md) and its [exact count](https://github.com/eliottcassidy2000/math/blob/09a8ade5fce9d46ab45f5c37581de7989e8f8b9a/research/gilbreath-three-width-105-calibration-exact-count.md). Both actual bits at the seven literal anchors are normalized to the same vector, including at 12. Count distances between the **periodic backgrounds**, equivalently the number of disagreement classes of the two actual readers outside their finite exception lists. A background with smaller least period is allowed.

For period d=105, summing over ordered pairs (shared calibration A, separate calibration B), with both normalized, the Hamming enumerator is
```
             2^58 z (1+z)^69.
```
For d=105k with no extra odd wheel prime dividing k, it is
```
             2^(62k-4) z (1+z)^(74k-5).
```
Consequently every separate-start calibration has exactly one nearest shared-start calibration, obtained by changing **only the class 12 mod d** in the background. The actual result at the literal 12 does not change: that is an exception for the separate-start reader. At 105 the minimum asymptotic disagreement density is 1/105, and a uniform normalized shared calibration is one flip away from an optimal separate calibration with probability exactly 2^(-11). The mean distance of independent uniform backgrounds is 71/2 at 105.

## Proof

A shared-start comparison is a legitimate separate-start comparison, but not conversely. Except at the literals in the exception lists, a comparison compares at most one unknown background value to an already pinned anchor. Thus each normalized family is a subcube described by forced background coordinates, not a general parity system.

At every allowed d (a multiple of 105), a separate-start background can be converted to a shared-start background by changing its bit at class 12 mod d to one and removing the exception at the literal 12. All actual readings outside that class are untouched. The exact period-105 shared-start constraint table identifies 12 as an isolated literal, not a forced tail class; every finite nonexceptional comparison involving a free value falls in the tail classes, not 12 mod 105. Thus no allowed shared-start comparison at another integer in 12 mod d is spoiled. The shared-start literal forces the background bit there to be one. In the separate model, the width-13 unbounded family forcing the exception at 12 admits every wheel residue of the literal 12 itself. CRT allows arbitrarily large observations in 12 mod d, where the separate background is forced to zero. This proves the flip is necessary as well as sufficient. The other exceptions, at 2 and 16, are common and their background bits are forced by the unbounded constraints.

Consequently the shared fixed set is contained in the separate fixed set, with exactly one opposite fixed coordinate, 12 mod d. Indeed if a shared fixed coordinate other than 12 were free in the separate family, the conversion just proved would send one legal separate background to an illegal shared one. If a shared coordinate is free and a separate one fixed, the two options contribute (1+z); where both are free, the four options contribute 2(1+z). The uniquely opposed coordinate contributes z; every other joint fixed coordinate contributes one. Therefore the exact enumerator for *every* multiple d of 105 is 2^b z(1+z)^a, where a and b are the respective counts of free coordinates. The cited census supplies a and b for the stated formulas. For instance its extra-prime example at 1155 gives 2^692 z(1+z)^842 rather than the smooth-period formula.

Archive checks: the [raw Ferrers CRT split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) motivates preserving the marked cut before declaring coordinates independent; [frozen outside reads](https://github.com/eliottcassidy2000/math/blob/492665aa62e7670a11557b009e04d1709a482e92/research/gilbreath-off-core-two-flag-minimal-census-and-permanence.md) distinguish a change of bank from a change of conditioning; and [terminal-offset audits](https://github.com/eliottcassidy2000/math/blob/6271807d3d2e9fbbfb790dfc1860b7eee7a4cb76/research/gilbreath-seven-hulls-499-wheel-optimal-terminal-offset-bank.md) demonstrate why a shorter audit does not move the fold's first hit. These are wheel calibrations, not actual-prime occurrence or a prime-2 wall proof.

## Replay check

Take K, R and solve from the exact-count replay. No new tape inventory is needed.

```js
for (const [d,a,b] of [[105,69,58],[210,143,120],[1155,842,692],[1365,962,802]]) {
  const j=solve(K,R,true,d), s=solve(K,R,false,d);
  const X=new Map(j.forced),Y=new Map(s.forced);
  if(j.free.length!==a||s.free.length!==b||[...X].some(([k])=>!Y.has(k)))throw Error("subcube");
  if(String([...X].filter(([k,v])=>Y.get(k)!==v))!=="12,1")throw Error("flip");
  if(j.tails.includes(12)||j.finite.includes(12)||!s.tails.includes(12))throw Error("marked class");
}
```
