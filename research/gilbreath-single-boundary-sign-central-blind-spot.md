# A unique single boundary sign makes both central sources invisible

In the dyadic signed Pascal transport of the [midpoint construction](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md), let the width be $P=2A$, $A=2^r\ge4$, and move the unique negative reference gate to ((H,0)). Among the boundary positions $1\le H<P$, **exactly $H=3A/2-1$ makes either central source individually invisible to all mod-four-invisible sign edits read at the next digit. It makes both invisible simultaneously.** In particular this reference has rank at most $P-5$, whereas $H=A$ has rank $P-3$. Here invisible means the divided mod-eight response vanishes in that source coordinate, not that the original coefficient vanishes.

Use $n=P-1-u$ at gate ((u,i)), with unsigned downstream count $\binom ni$. Eligible gates have $v=v_2\binom ni>0$. Such a gate is active iff exactly one of the following holds: $v=1$, or $H>u$ and $i$ is a binary submask of $H-u$. Its incident sources are $i+s$ with $s$ a binary submask of $u$. The [simultaneous edit theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) makes these also the exact coordinatewise visibility tests for arbitrary eligible subsets.

For a gate seeing source $A-1$, write $i=A-1-s$ and $t=u-s$, so (s,t) have disjoint binary supports. A gate with $u=A+w\ge A$ has $s\le A-1$, hence $s$ is a submask of $w$; the constraint $i\le n=A-1-w$ forces $s=w$, an endpoint and ineligible. Reflection $i\mapsto n-i$ gives the same exclusion for source $A$. Thus assume $u<A$. The reflected gate at source $A$ has $i'=A-t$. The case $t=0$ is ineligible: the counts have odd parity by the binary submask test. Otherwise the factorial valuation formula gives
$
v=\operatorname{wt}$i$+\operatorname{wt}$n-i$-\operatorname{wt}$n$
 =\operatorname{wt}$A-t$+\operatorname{wt}$t$-1=r-v_2$t$.
$
In particular $v=1$ exactly at $t=A/2$.

Now set $H=3A/2-1$.
- For $i=A-1-s$, the needed difference ($H-u$-i) is $A/2-t$. It is negative for $t>A/2$ and zero for $t=A/2$. For $0<t<A/2$, its lowest set bit is a bit of $t$, hence of $i$. Adding the difference therefore involves a carry and $i$ is not a submask of $H-u$.
- For $i'=A-t$, the needed difference is $A/2-1-s$. At $t=A/2$, it is nonnegative and strictly smaller than $i'=A/2$, so the submask test passes. Otherwise a negative difference fails outright. If the difference is nonnegative, then $s<A/2$; its low bits complement those of $s$, so the bit at (v_2$t$<r-1) is set. The same bit is set in $i'=A-t$, again forcing a carry.

Thus exactly the valuation-one gates incident to either central source lose activation, and none is gained there. All eligible masks have even parity and miss the two outer sources, giving the stated rank upper bound after the two further coordinates are removed.

**Uniqueness.** The gate $u=A/2,i=A-1$ sees the left central source, has valuation one, and can deactivate only when $H-u=A-1$ (the only possible number containing all the low $r$ bits). For the right source, the valuation-one gates $u=A/2,i=A/2$ and $u=A-1,i=A/2$ each see it. Their deactivation intervals are respectively $[A,3A/2-1]$ and $[3A/2-1,2A-2]$; both disappear only at the intersection.

**Replay.** For widths 8, 16, 32, 64, 128, 256 and all 504 choices $0\le H<P$ (including the inert reference $H=0$), compute downstream rows from top to bottom by prepending/appending a zero and adding the two shifted copies mod 4; before propagating from depth $H$, negate its leftmost entry. Mark a gate active precisely when the resulting downstream count excluding its own sign is 2 mod 4. For each active gate, test whether $A-1-i$ or $A-i$ is a nonnegative submask of $u$. This reproduced the exceptional position at every width and checked the activation formula on all interior gates, with 1,688,523 active occurrences.

**Scope.** Frozen signed transport only. The argument is not a realization by prime gaps, a full rank classification at the exceptional gate, or a proof of Gilbreath.
