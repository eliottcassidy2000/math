# A sharp wide-quotient budget for broken Collatz table seams

Work in the chart m=4n+s with s=±1, and use the **full**, unhalved odd letter O and the even letter E. This is the chart in the [top-three quotient calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/35e0cf3dd950189ee54df0f1aae6828ff93aae5e/concepts/same-address-descent/collatz-top-three-quotient-returns-and-clock-collisions.md), not the reflected chart m=4n−s. Between two consecutive O's in a legal word there is at least one E. Call an internal gap broken if its number of E's is *even*: this is a broken 00 tile when the preceding odd step and its compulsory first halving are combined into one shortcut step.

**Sharp result.** Among all t-letter words with at least b≥1 broken gaps, the largest possible starting/ending table gcd is
```
D_max(t,b) = 17·2^(t−b−1) − 6·3^b·2^(t−3b) − 3^(b+1),
```
for t≥3b+1. No such word exists at a shorter duration. The unique extremal word is an initial E-run followed by O(EEO)^b, with initial length t−3b−1. Each sign rail realizes the bound on an explicit CRT progression. Thus a larger observed quotient rules out b broken gaps even away from the narrow top-three band.

## Count gaps on the same word

Write o for the number of odd letters, e for the even letters, and lambda_j for the number of E's after the j-th O counted from the right. The endpoint table update is 2^e m_end=3^o m_start+sB, with B positive for a nonempty word. Its exact normalized carry, from the affine branch composition, is
```
B / 2^t = 2^(−o) [1 + 4 Σ_(j=1)^o 3^(j−1) 2^(−lambda_j)] − 3^o/2^t.
```
Indeed in height coordinates 2^e n_end=3^o n_start+s Σ_j 3^(j−1) 2^(e−lambda_j); adding s to the two table ends gives the normalized expression. The actual gcd is gcd(m_start,B), since m_start is odd.

With at least b broken gaps and fixed o≥b+1, necessarily
```
lambda_j >= j−1 + max(0, j−o+b).
```
Of the internal gaps, at most o−j are on the side not counted for this suffix; the rest of the required breaks each spend one extra E above the mandatory one. These bounds are attained together by ending in O, placing the b two-E gaps first (furthest from the end), and using one E for the other gaps. Any spare E's go at the very beginning. Every coefficient in the sum is positive, so this is the unique carry maximizer for the given o.

Put c=o−b. Substituting the attained bounds gives
```
B / 2^t <= 2^(−b) [8(3/4)^c (2−(3/4)^b) − 7/2^c] − 3^(c+b)/2^t.
```
For b≥1 the bracket decreases strictly with c≥1: its difference at c+1 is negative exactly when (3/2)^c>7/[4(2−(3/4)^b)], whose right side is at most 7/5. The subtracted term also decreases. Thus c=1 is the global maximizer for the specified threshold b, giving precisely the displayed value and word. The maximizing carry is odd. The parity cylinder is a nonempty class modulo a power of two (compress every O followed by its compulsory E into a shortcut odd transition, prescribing a final compulsory E if needed). Forcing 4n+s≡0 modulo B is independently a class modulo that odd B, giving equality on infinitely many positive starts by CRT. Exhaustive replay over all legal words through t=16 checked all 35 feasible (t,b) bound pairs.

## Wider marks, and their limitation

A convenient envelope is D<= (17/2)·2^(t−b) when b≥1. In particular if D≥2^(t−r), then b≤r+log₂(17/2), with the exact formula stronger at a specified length. For example, at duration 8 the maximum with even one broken gap is 503, below the top-three 613 threshold; the maximum when two breaks are required is 301. The loss counted here is a *bad gap*, not each failed endpoint quotient: an odd halving distance restores the mod-three label to its destination, so the number of failed mod-three seams is at most 2b+1, with the 1 allowing an unmarked first table. This is the convention appropriate to the [finite-lookahead Fibonacci occupancy](https://github.com/eliottcassidy2000/math/blob/8478bcc0bfbbdb67af190b6e43fd123690e8d75e/research/collatz-fibonacci-mark-sharp-entropy-orbit-occupancy.md).

A quotient comparable to 2^t still cannot certify a long odd-to-odd block. Even with no breaks, fixing o≥1 bounds B/2^t by 8(3/4)^o−7/2^o, so a fixed high normalized quotient bounds o as well. The bound on b is useful at lower relative thresholds, and it does not force a trajectory to hit those thresholds or solve Collatz.

## The named adjacent keeper cannot carry the mark on both paths

For persistence from a marked odd height in this chart, that height is −s modulo 3. On the plus rail, an odd lower start congruent to 2 modulo 3 has its even upper neighbor divisible by 3; its odd core is then also divisible by 3, so it cannot carry the mark from that first odd landing. On the minus rail, the odd upper start is 1 modulo 3, so the even lower neighbor has the same obstruction. These are the two orientations of the [adjacent delayed-merger keepers](https://github.com/eliottcassidy2000/abstract-structures/blob/34dbc15a3463966e399d62da3a961107560e46f9/abstract-concepts/collatz-adjacent-starts-arbitrarily-late-mergers.md). In the opposite orientations both paths can pass the initial local test only if the even neighbor takes an odd number of halvings to its odd core. This rules out the named construction under bilateral persistence, not all delayed mergers or persistence after a later loss and regain.
