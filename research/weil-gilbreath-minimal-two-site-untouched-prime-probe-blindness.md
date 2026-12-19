# Prime-valued cooling probes can miss a two-site swap on untouched windows

Combine [the two-site untouched cooling swaps](https://github.com/eliottcassidy2000/math/blob/79b9d7fde0f6d7686a0ff9bc2fe74e9c788c0dbf/research/gilbreath-untouched-two-site-cooling-swaps-mod8.md) with [the longer untouched prime-probe blind pair](https://github.com/eliottcassidy2000/math/blob/e5e3285a683c173c0ec78f986de6f88850d6db2d/research/littlewood-gilbreath-untouched-prime-probe-blindness.md). All differences in first-cooling behavior can be missed by every prime-valued probe at both bases, already with only **two** old sites and unedited consecutive-prime windows. The two bases are allowed to be different; blindness here says each distinguishing input is excluded by both bases, even when any proposed prime successor (not only the actual next prime) is allowed.

## Exact support of distinguishing inputs

For distinct 3≤a<b, compare rows (a,b) and (b,a). The complete set of positive half-gaps where first-cooling reports differ is the union of the integer unit neighborhoods of a, b, and b−a. Indeed on (a,b), the first site cools exactly near a, and the second exactly near a+b. The other potential center a−b is negative and gives no positive input. On (b,a), the first site cools near b, and the second near b−a and a+b. At a+b the reports agree. The bands around either site's first cooling and its own second cooling are disjoint because a,b≥3. Cross-row overlaps in the three distinguishing bands can only change zero-versus-cooling to first-versus-second, never to equal reports. This proves the formula without truncating the probe size.

## Exact consecutive-prime certificates

Each row starts at the third prime, after two old half-gaps. The mod-8 pair is
```
397597, 397633, 397643, 397673    -> (5,13), next half-gap 15
456151, 456167, 456193, 456223    -> (13,5), next half-gap 15.
```
The distinguishing half-gaps are 4,5,6,7,8,9,12,13,14. The corresponding proposed prime labels have divisors respectively
```
397643: 19,3,5,13,3,11,47,547,3
456193: 3,11,5,3,13,7,101,3,503.
```
Thus neither base permits any distinguishing half-gap. No width-one swap is possible when the old histogram is retained, so width two is minimal for this type of certificate.

A mod-4 pair shares **four actual future half-gaps**:
```
1787837,1787861,1787869,1787893,1787899,1787911,1787923 -> (4,8)
2415143,2415151,2415167,2415191,2415197,2415209,2415221 -> (8,4).
```
The shared successor half-gaps are (12,3,6,6). The distinct old first-cooling probes are 3,4,5,7,8,9, and all six are disallowed at both original bases (their labels have divisors 5,3,29,3,5,41 and 17,5,3,43,3,5 respectively). Nonetheless after the first real pulse the row has changed, so the second actual pulse distinguishes. The complete four-step first-cooling traces in zero-based old-depth convention are (1,1,none,0) and (1,none,2,0). After the fourth pulse both full fronts equal (6,0,3,3,2,2).

The certificates were found in a sieve through eight million and checked by independent trial division, including the excluded labels. A replay can read the listed consecutive primes, initialize (v,|v−u|) from the old half-gaps (u,v), then update each old site by y_(i+1)=|y_i−x_i| with y_0=h. To verify that no primes are omitted in a list, trial-divide every integer in its span by integers through its square root. Scope: local unedited windows, not fronts from 2; the all-prime-probe identity applies to the original pair of fronts, not to all future states.

The [same-address archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the actual starting prime separate from the half-gap, the [period-vs-cokernel archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates same reports from integer merger, and the [local-update archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinguishes a test on the original front from the same test after updating. Nothing here implies that the prime-2 wall fails.
